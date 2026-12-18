//! Straight-line AVX2 and FMA code which evaluates an [`AxisProgram`] at four
//! points at once.
//!
//! A `ymm` register holds one component of a value at all four points: a scalar
//! takes one register and a pair two, one per component. The points never mix,
//! so a product of two pairs costs two multiplications and two fused
//! multiply-additions for all four of them, and factors of `i` only choose and
//! negate components. Registers are assigned one component at a time as in
//! [`super::x64`]: when none is free, the component with the most distant next
//! use moves to scratch memory.
//!
//! The entry point has the interface of a complex Symbolica evaluator whose
//! inputs and outputs are those of the four points one after the other. It is
//! compiled for AVX2 and FMA alone, so the library still loads on other
//! processors, which must not call it.

use std::cmp::Reverse;
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write;
use std::mem;

use color_eyre::Result;
use eyre::bail;
use itertools::Itertools;

use super::x64::check_displacements;
use super::{AxisProgram, Function, Operand, Operation, Rotated};

/// Points evaluated by one call.
pub(crate) const LANES: usize = 4;
const REGISTERS: usize = 16;
/// Bytes of one component at all points.
const UNIT: usize = 8 * LANES;
/// Offset of each base address, which centres the range of one-byte
/// displacements. The biased addresses stay integers in C++.
const BIAS: isize = 128;

/// Constants in front of those of the program, in units of four `f64`.
const NEGATE: usize = 0;
const ABSOLUTE: usize = 1;
const ONE: usize = 2;
const SIGN: u64 = 1 << 63;
const LEADING_CONSTANTS: [u64; 3] = [SIGN, !SIGN, 1.0_f64.to_bits()];

impl AxisProgram {
    /// C++ source of `function_name`, which evaluates this program at four
    /// points with the interface of a complex Symbolica evaluator. Programs
    /// whose memory lies beyond 32-bit displacements are rejected, and so are
    /// programs of fewer than `minimum_instructions` instructions.
    pub(in crate::integrands::process::evaluators) fn export_avx2(
        &self,
        function_name: &str,
        minimum_instructions: usize,
    ) -> Result<String> {
        Generator::new(self, function_name).run(minimum_instructions)
    }
}

/// One component of an operand. Scalars only have the real one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Part {
    operand: Operand,
    imaginary: bool,
}

impl Part {
    fn real(operand: Operand) -> Self {
        Self {
            operand,
            imaginary: false,
        }
    }

    fn imaginary(operand: Operand) -> Self {
        Self {
            operand,
            imaginary: true,
        }
    }

    /// The components of `i^turns * operand`, each with its sign.
    fn rotated(operand: Operand, turns: u8) -> [(Self, bool); 2] {
        let (real, imaginary) = (Self::real(operand), Self::imaginary(operand));
        match turns % 4 {
            0 => [(real, false), (imaginary, false)],
            1 => [(imaginary, true), (real, false)],
            2 => [(real, true), (imaginary, true)],
            _ => [(imaginary, false), (real, true)],
        }
    }
}

/// Current places of one component. Its memory copy stays valid once written.
#[derive(Clone, Copy, Default)]
struct Location {
    register: Option<usize>,
    memory: Option<usize>,
}

struct Generator<'a> {
    program: &'a AxisProgram,
    function_name: &'a str,
    /// Bits of the constants, each repeated for every point.
    constants: Vec<u64>,
    /// Unit of each program constant in `constants`.
    scalar_constants: Vec<usize>,
    pair_constants: usize,
    /// Library functions which the program calls.
    functions: BTreeSet<Function>,

    /// Remaining uses of each value, the next one last.
    uses: Vec<Vec<usize>>,
    locations: Vec<[Location; 2]>,
    /// The value and component in each register.
    registers: [Option<(usize, bool)>; REGISTERS],
    /// Registers which the current operation writes or still reads.
    pinned: [bool; REGISTERS],
    /// Free scratch memory in units of one component.
    free_memory: BTreeSet<usize>,
    memory: usize,

    code: String,
    in_assembly: bool,
    /// Instructions emitted in assembly blocks.
    instructions: usize,
}

impl<'a> Generator<'a> {
    fn new(program: &'a AxisProgram, function_name: &'a str) -> Self {
        let count = program.operations.len();
        let mut is_live = vec![false; count];
        let outputs = program.outputs.iter().flatten();
        for index in outputs.filter_map(|output| output.operand.definition()) {
            is_live[index] = true;
        }
        let mut uses = vec![Vec::new(); count];
        let mut constant_uses = vec![0_usize; program.constants.len()];
        for (position, operation) in program.operations.iter().enumerate().rev() {
            if !is_live[position] {
                continue;
            }
            for operand in operation.operands() {
                if let Some(index) = operand.definition() {
                    is_live[index] = true;
                    uses[index].push(position);
                } else if let Operand::Constant(index) = operand {
                    constant_uses[index] += 1;
                }
            }
        }

        let mut units = LEADING_CONSTANTS.to_vec();
        let pair_constants = units.len();
        units.extend(program.constant_pairs.iter().flatten().map(|c| c.to_bits()));
        let mut scalar_constants = vec![0; program.constants.len()];
        let by_use = (0..constant_uses.len()).sorted_by_key(|&index| Reverse(constant_uses[index]));
        for index in by_use {
            scalar_constants[index] = units.len();
            units.push(program.constants[index].to_bits());
        }
        Self {
            program,
            function_name,
            constants: units.into_iter().flat_map(|bits| [bits; LANES]).collect(),
            scalar_constants,
            pair_constants,
            functions: BTreeSet::new(),
            uses,
            locations: vec![[Location::default(); 2]; count],
            registers: [None; REGISTERS],
            pinned: [false; REGISTERS],
            free_memory: BTreeSet::new(),
            memory: 0,
            code: String::new(),
            in_assembly: false,
            instructions: 0,
        }
    }

    fn run(mut self, minimum_instructions: usize) -> Result<String> {
        let program = self.program;
        let function_name = self.function_name;
        let mut outputs: HashMap<_, Vec<_>> = HashMap::new();
        for (index, output) in program.outputs.iter().enumerate() {
            if let Some(output) = output {
                let definition = output.operand.definition();
                outputs
                    .entry(definition)
                    .or_default()
                    .push((index, *output));
            }
        }
        for (position, operation) in program.operations.iter().enumerate() {
            let outputs = outputs.remove(&Some(position)).unwrap_or_default();
            if self.uses[position].is_empty() && outputs.is_empty() {
                continue;
            }
            self.operation(position, operation);
            self.pinned = [false; REGISTERS];
            self.store_outputs(&outputs);
            if self.uses[position].is_empty() {
                self.release(position);
            }
        }
        // The remaining outputs are inputs or constants.
        self.store_outputs(&outputs.remove(&None).unwrap_or_default());
        self.leave_assembly();
        if self.instructions < minimum_instructions {
            bail!(
                "the program needs {} instructions, fewer than the {minimum_instructions} which pay for evaluating four points per call",
                self.instructions
            );
        }

        let input_count = program.input_count;
        let output_count = program.outputs.len();
        let constant_count = self.constants.len();
        check_displacements(input_count, 2 * UNIT, "input memory")?;
        check_displacements(output_count, 2 * UNIT, "output memory")?;
        check_displacements(constant_count, 8, "constant memory")?;
        check_displacements(self.memory, UNIT, "scratch memory")?;

        let lane_inputs = LANES * input_count;
        let lane_outputs = LANES * output_count;
        let input_doubles = 2 * LANES * input_count;
        let output_doubles = 2 * LANES * output_count;
        // In complex numbers, with room to align the memory to 32 bytes.
        let buffer_len = (input_doubles + output_doubles + LANES * self.memory) / 2 + 2;
        let constants = self.constants.iter().map(|bits| format!("{bits:#x}"));
        let constants = constants.format(",");
        let helpers = self
            .functions
            .iter()
            .map(|function| {
                let name = function.name();
                let (parameters, arguments) = if *function == Function::Pow {
                    ("double x, double y", "x, y")
                } else {
                    ("double x", "x")
                };
                // A call per point leaves the library function as precise as in the
                // scalar program: a vectorised loop could call a vector variant.
                format!(
                    "__attribute__((noinline)) static double {function_name}_{name}({parameters}) {{ return std::{name}({arguments}); }}\n"
                )
            })
            .join("");
        let transpose = if input_count == 0 {
            String::new()
        } else {
            format!(
                "\tfor (std::size_t i = 0; i < {input_count}; i++)
		for (std::size_t l = 0; l < {LANES}; l++) {{
			inputs[{doubles} * i + l] = params[l * {input_count} + i].real();
			inputs[{doubles} * i + {LANES} + l] = params[l * {input_count} + i].imag();
		}}
",
                doubles = 2 * LANES,
            )
        };
        let clear = if output_count == 0 {
            String::new()
        } else {
            format!("\tfor (std::size_t k = 0; k < {output_doubles}; k++) outputs[k] = 0.;\n")
        };
        let scatter = if output_count == 0 {
            String::new()
        } else {
            format!(
                "\tfor (std::size_t l = 0; l < {LANES}; l++)
		for (std::size_t j = 0; j < {output_count}; j++)
			out[l * {output_count} + j] = std::complex<double>(outputs[{doubles} * j + l], outputs[{doubles} * j + {LANES} + l]);
",
                doubles = 2 * LANES,
            )
        };
        let header = format!(
            r#"#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>

extern "C" unsigned long {function_name}_get_buffer_len() {{ return {buffer_len}; }}
extern "C" std::size_t {function_name}_get_input_len() {{ return {lane_inputs}; }}
extern "C" std::size_t {function_name}_get_output_len() {{ return {lane_outputs}; }}

alignas(32) static const std::uint64_t {function_name}_CONSTANTS[{constant_count}] = {{{constants}}};

// The constant in `unit`, whose bits are not accessed as a double.
static inline double {function_name}_constant(std::size_t unit)
{{
	double value;
	std::memcpy(&value, &{function_name}_CONSTANTS[{LANES} * unit], sizeof value);
	return value;
}}

{helpers}
// Point `l` reads `params[l * {input_count} + i]` and writes `out[l * {output_count} + j]`.
extern "C" __attribute__((target("avx2,fma"))) void {function_name}(const std::complex<double> *params __attribute__((unused)), std::complex<double> *Z, std::complex<double> *out __attribute__((unused)))
{{
	// Each component holds {LANES} consecutive values, one per point, aligned to 32 bytes.
	double *const inputs = reinterpret_cast<double *>((reinterpret_cast<std::uintptr_t>(Z) + 31) / 32 * 32);
	double *const outputs = inputs + {input_doubles};
	double *const scratch __attribute__((unused)) = outputs + {output_doubles};
{transpose}{clear}	// Base addresses for the assembly, offset by {BIAS} bytes.
	const std::uintptr_t scratch_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>(scratch) + {BIAS};
	const std::uintptr_t constants_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>({function_name}_CONSTANTS) + {BIAS};
	const std::uintptr_t inputs_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>(inputs) + {BIAS};
	const std::uintptr_t outputs_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>(outputs) + {BIAS};
"#
        );
        // The body is most of the source, so it grows in place rather than
        // being copied into a second string.
        let mut source = mem::take(&mut self.code);
        source.insert_str(0, &header);
        source.push_str(&scatter);
        source.push_str("}\n");
        Ok(source)
    }

    fn operation(&mut self, position: usize, operation: &Operation) {
        let result = match operation {
            Operation::Sum(terms) => {
                let terms = terms
                    .iter()
                    .map(|term| (Part::real(term.operand), term.negative))
                    .collect_vec();
                [Some(self.sum(&terms, None)), None]
            }
            Operation::Product(factors) => [Some(self.product(factors)), None],
            Operation::Inverse(value) => {
                let inverse = self.allocate();
                self.emit("vmovapd", &Self::constant(ONE), None, inverse);
                let source = self.source(Part::real(*value));
                self.emit("vdivpd", &source, Some(inverse), inverse);
                [Some(inverse), None]
            }
            Operation::SquareRoot(value) => {
                let root = self.allocate();
                let source = self.source(Part::real(*value));
                self.emit("vsqrtpd", &source, None, root);
                [Some(root), None]
            }
            Operation::Absolute(value) => [
                Some(self.masked("vandpd", ABSOLUTE, Part::real(*value))),
                None,
            ],
            Operation::Call(function, arguments) => {
                self.call(position, *function, arguments);
                return;
            }
            Operation::PairSum { axes, pairs } => {
                let mut terms = [Vec::new(), Vec::new()];
                for pair in pairs {
                    for (component, term) in Part::rotated(pair.operand, pair.turns)
                        .into_iter()
                        .enumerate()
                    {
                        terms[component].push(term);
                    }
                }
                for (component, axis) in axes.iter().enumerate() {
                    if let Some(axis) = axis {
                        terms[component].push((Part::real(axis.operand), axis.negative));
                    }
                }
                let real = self.sum(&terms[0], None);
                let imaginary = self.sum(&terms[1], Some(real));
                [Some(real), Some(imaginary)]
            }
            Operation::PairProduct(left, right) => {
                let [real, imaginary] = self.pair_product(*left, *right);
                [Some(real), Some(imaginary)]
            }
            Operation::Scale { pair, scalar } => {
                let factor = self.register(Part::real(*scalar));
                let real = self.allocate();
                let source = self.source(Part::real(*pair));
                self.emit("vmulpd", &source, Some(factor), real);
                let imaginary = self.allocate();
                let source = self.source(Part::imaginary(*pair));
                self.emit("vmulpd", &source, Some(factor), imaginary);
                [Some(real), Some(imaginary)]
            }
            Operation::Conjugate(pair) => {
                let real = self.signed_copy(Part::real(*pair), false);
                let imaginary = self.signed_copy(Part::imaginary(*pair), true);
                [Some(real), Some(imaginary)]
            }
        };
        for (component, register) in result.into_iter().enumerate() {
            if let Some(register) = register {
                self.registers[register] = Some((position, component == 1));
                self.locations[position][component].register = Some(register);
            }
        }
        for operand in operation.operands() {
            self.consume(operand);
        }
    }

    /// Sum of signed components into a new register. `keep` stays pinned.
    fn sum(&mut self, terms: &[(Part, bool)], keep: Option<usize>) -> usize {
        let Some((&(first, negative), rest)) = terms.split_first() else {
            unreachable!("a sum has a term");
        };
        let mut rest = rest.iter().copied().peekable();
        let sum = self.allocate();
        let fused = match rest.peek() {
            Some(&(second, subtract)) if !negative => {
                if let Some(register) = self.register_of(first) {
                    self.pinned[register] = true;
                    let source = self.source(second);
                    self.emit(Self::addition(subtract), &source, Some(register), sum);
                    true
                } else if let Some(register) = self.register_of(second).filter(|_| !subtract) {
                    self.pinned[register] = true;
                    let source = self.source(first);
                    self.emit("vaddpd", &source, Some(register), sum);
                    true
                } else {
                    false
                }
            }
            _ => false,
        };
        if fused {
            rest.next();
        } else {
            self.copy_into(first, negative, sum);
        }
        for (term, subtract) in rest {
            self.pin_only([Some(sum), keep]);
            let source = self.source(term);
            self.emit(Self::addition(subtract), &source, Some(sum), sum);
        }
        self.pin_only([Some(sum), keep]);
        sum
    }

    fn addition(subtract: bool) -> &'static str {
        if subtract { "vsubpd" } else { "vaddpd" }
    }

    fn product(&mut self, factors: &[Operand]) -> usize {
        let mut factors = factors
            .iter()
            .map(|&factor| Part::real(factor))
            .collect_vec();
        // A factor in a register can be the first operand of the multiplication.
        if let Some(first) = factors
            .iter()
            .position(|&factor| self.register_of(factor).is_some())
        {
            factors.swap(0, first);
        }
        let product = self.allocate();
        let mut rest = factors[1..].iter().copied();
        match (self.register_of(factors[0]), rest.next()) {
            (Some(register), Some(second)) => {
                self.pinned[register] = true;
                let source = self.source(second);
                self.emit("vmulpd", &source, Some(register), product);
            }
            (_, second) => {
                self.copy_into(factors[0], false, product);
                if let Some(second) = second {
                    let source = self.source(second);
                    self.emit("vmulpd", &source, Some(product), product);
                }
            }
        }
        for factor in rest {
            self.pin_only([Some(product), None]);
            let source = self.source(factor);
            self.emit("vmulpd", &source, Some(product), product);
        }
        product
    }

    fn pair_product(&mut self, left: Operand, right: Operand) -> [usize; 2] {
        // The first factor is read from registers; the second may stay in memory.
        let in_registers = |operand: Operand| {
            [Part::real(operand), Part::imaginary(operand)]
                .into_iter()
                .filter(|&part| self.register_of(part).is_some())
                .count()
        };
        let (left, right) = if in_registers(right) > in_registers(left) {
            (right, left)
        } else {
            (left, right)
        };
        let left_real = self.register(Part::real(left));
        let left_imaginary = self.register(Part::imaginary(left));
        let real = self.allocate();
        let source = self.source(Part::real(right));
        self.emit("vmulpd", &source, Some(left_real), real);
        let source = self.source(Part::imaginary(right));
        self.emit("vfnmadd231pd", &source, Some(left_imaginary), real);
        let imaginary = self.allocate();
        let source = self.source(Part::imaginary(right));
        self.emit("vmulpd", &source, Some(left_real), imaginary);
        let source = self.source(Part::real(right));
        self.emit("vfmadd231pd", &source, Some(left_imaginary), imaginary);
        [real, imaginary]
    }

    /// Evaluate a library function at each point. It may overwrite every register.
    fn call(&mut self, position: usize, function: Function, arguments: &[Operand]) {
        for register in 0..REGISTERS {
            self.spill(register);
        }
        self.leave_assembly();
        self.functions.insert(function);
        // C++ reads every value through its declared type and within its array.
        let function_name = self.function_name;
        let values = arguments
            .iter()
            .map(|argument| match argument {
                Operand::Input { index, imaginary } => {
                    format!(
                        "inputs[{} + l]",
                        LANES * (2 * index + usize::from(*imaginary))
                    )
                }
                Operand::Constant(index) => {
                    format!(
                        "{function_name}_constant({})",
                        self.scalar_constants[*index]
                    )
                }
                Operand::Scalar(index) => {
                    let memory = self.locations[*index][0].memory;
                    let memory = memory.expect("every live value has been spilled");
                    format!("scratch[{} + l]", LANES * memory)
                }
                Operand::InputPair(_) | Operand::ConstantPair(_) | Operand::Pair(_) => {
                    unreachable!("library functions take scalars")
                }
            })
            .join(", ");
        for &argument in arguments {
            self.consume(argument);
        }
        let memory = self.allocate_memory();
        self.locations[position][0].memory = Some(memory);
        writeln!(
            self.code,
            "\tfor (std::size_t l = 0; l < {LANES}; l++) scratch[{} + l] = {function_name}_{}({values});",
            LANES * memory,
            function.name(),
        )
        .expect("writing to a string cannot fail");
    }

    fn store_outputs(&mut self, outputs: &[(usize, Rotated)]) {
        for (index, Rotated { operand, turns }) in outputs {
            let components = if operand.is_pair() {
                Part::rotated(*operand, *turns).map(Some)
            } else {
                // A scalar sits on one axis; the other component stays zero.
                let term = Some((Part::real(*operand), *turns >= 2));
                if turns % 2 == 0 {
                    [term, None]
                } else {
                    [None, term]
                }
            };
            for (component, term) in components.into_iter().enumerate() {
                let Some((part, negative)) = term else {
                    continue;
                };
                let register = match self.register_of(part) {
                    Some(register) if !negative => register,
                    _ => self.signed_copy(part, negative),
                };
                let address = Self::displacement(2 * index + component);
                self.line(&format!(
                    "vmovapd {}, {address}(%3)",
                    Self::register_name(register)
                ));
                self.pinned = [false; REGISTERS];
            }
        }
    }

    /// `part`, negated if `negative`, in a new register.
    fn signed_copy(&mut self, part: Part, negative: bool) -> usize {
        if negative {
            self.masked("vxorpd", NEGATE, part)
        } else {
            let copy = self.allocate();
            self.copy_into(part, false, copy);
            copy
        }
    }

    /// `part` combined with a constant mask, in a new register.
    fn masked(&mut self, instruction: &str, mask: usize, part: Part) -> usize {
        let result = self.allocate();
        let value = match self.register_of(part) {
            Some(register) => {
                self.pinned[register] = true;
                register
            }
            None => {
                let source = self.source(part);
                self.emit("vmovapd", &source, None, result);
                result
            }
        };
        self.emit(instruction, &Self::constant(mask), Some(value), result);
        result
    }

    fn copy_into(&mut self, part: Part, negative: bool, register: usize) {
        let source = self.source(part);
        self.emit("vmovapd", &source, None, register);
        if negative {
            self.emit("vxorpd", &Self::constant(NEGATE), Some(register), register);
        }
    }

    /// A register holding `part`, which stays unchanged.
    fn register(&mut self, part: Part) -> usize {
        if let Some(register) = self.register_of(part) {
            self.pinned[register] = true;
            return register;
        }
        let register = self.allocate();
        let source = self.source(part);
        self.emit("vmovapd", &source, None, register);
        if let Some(index) = part.operand.definition() {
            self.registers[register] = Some((index, part.imaginary));
            self.locations[index][usize::from(part.imaginary)].register = Some(register);
        }
        register
    }

    fn register_of(&self, part: Part) -> Option<usize> {
        self.locations[part.operand.definition()?][usize::from(part.imaginary)].register
    }

    fn consume(&mut self, operand: Operand) {
        if let Some(index) = operand.definition() {
            self.uses[index].pop();
            if self.uses[index].is_empty() {
                self.release(index);
            }
        }
    }

    fn release(&mut self, index: usize) {
        for location in mem::take(&mut self.locations[index]) {
            if let Some(register) = location.register {
                self.registers[register] = None;
            }
            if let Some(memory) = location.memory {
                self.free_memory.insert(memory);
            }
        }
    }

    fn pin_only(&mut self, registers: [Option<usize>; 2]) {
        self.pinned = [false; REGISTERS];
        for register in registers.into_iter().flatten() {
            self.pinned[register] = true;
        }
    }

    /// A pinned register without a value.
    fn allocate(&mut self) -> usize {
        let unpinned = (0..REGISTERS).filter(|&register| !self.pinned[register]);
        let register = unpinned
            .max_by_key(|&register| match self.registers[register] {
                None => (usize::MAX, Reverse(register)),
                Some((index, _)) => (
                    self.uses[index].last().copied().unwrap_or(usize::MAX - 1),
                    Reverse(register),
                ),
            })
            .expect("an operation pins fewer registers than there are");
        self.spill(register);
        self.pinned[register] = true;
        register
    }

    /// Vacate `register`, keeping its value in memory while it is needed.
    fn spill(&mut self, register: usize) {
        let Some((index, imaginary)) = self.registers[register].take() else {
            return;
        };
        let location = &mut self.locations[index][usize::from(imaginary)];
        location.register = None;
        if location.memory.is_none() {
            let memory = self.allocate_memory();
            self.locations[index][usize::from(imaginary)].memory = Some(memory);
            self.line(&format!(
                "vmovapd {}, {}(%0)",
                Self::register_name(register),
                Self::displacement(memory)
            ));
        }
    }

    fn allocate_memory(&mut self) -> usize {
        self.free_memory.pop_first().unwrap_or_else(|| {
            self.memory += 1;
            self.memory - 1
        })
    }

    fn register_name(register: usize) -> String {
        format!("%%ymm{register}")
    }

    fn constant(unit: usize) -> String {
        format!("{}(%1)", Self::displacement(unit))
    }

    fn displacement(unit: usize) -> isize {
        (UNIT * unit) as isize - BIAS
    }

    /// Current place of `part`. A register is pinned for the current operation.
    fn source(&mut self, part: Part) -> String {
        if let Some(register) = self.register_of(part) {
            self.pinned[register] = true;
            return Self::register_name(register);
        }
        let component = usize::from(part.imaginary);
        let (unit, base) = match part.operand {
            Operand::Input { index, imaginary } => (2 * index + usize::from(imaginary), 2),
            Operand::InputPair(index) => (2 * index + component, 2),
            Operand::Constant(index) => (self.scalar_constants[index], 1),
            Operand::ConstantPair(index) => (self.pair_constants + 2 * index + component, 1),
            Operand::Scalar(index) | Operand::Pair(index) => {
                let memory = self.locations[index][component].memory;
                (memory.expect("a live value has a place"), 0)
            }
        };
        format!("{}(%{base})", Self::displacement(unit))
    }

    /// `instruction source, [first,] destination`, in the operand order of AT&T.
    fn emit(&mut self, instruction: &str, source: &str, first: Option<usize>, destination: usize) {
        let first = first.map_or_else(String::new, |first| {
            format!(", {}", Self::register_name(first))
        });
        self.line(&format!(
            "{instruction} {source}{first}, {}",
            Self::register_name(destination)
        ));
    }

    fn line(&mut self, instruction: &str) {
        if !self.in_assembly {
            self.code.push_str("\t__asm__ volatile(\n");
            self.in_assembly = true;
        }
        writeln!(self.code, "\t\t\"{instruction}\\n\\t\"")
            .expect("writing to a string cannot fail");
        self.instructions += 1;
    }

    fn leave_assembly(&mut self) {
        if self.in_assembly {
            // Clean upper halves keep later SSE code free of transition penalties.
            self.line("vzeroupper");
            let clobbers = (0..REGISTERS).map(|register| format!("\"ymm{register}\""));
            let clobbers = clobbers.format(", ");
            writeln!(
                self.code,
                "\t\t:\n\t\t: \"r\"(scratch_base), \"r\"(constants_base), \"r\"(inputs_base), \"r\"(outputs_base)\n\t\t: \"memory\", {clobbers});"
            )
            .expect("writing to a string cannot fail");
            self.in_assembly = false;
        }
    }
}
