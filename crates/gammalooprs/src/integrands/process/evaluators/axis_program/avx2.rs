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
//! The constants of the program are stored once and broadcast to all points
//! where an instruction needs them, so that four times as many of them lie
//! within one displacement byte. Only the masks in front of them, which
//! instructions read from memory, are repeated for every point.
//!
//! The entry point has the interface of a complex Symbolica evaluator whose
//! inputs and outputs are those of the four points one after the other. It is
//! compiled for AVX2 and FMA alone, so the library still loads on other
//! processors, which must not call it.

use std::cmp::Reverse;
use std::collections::{BTreeSet, HashMap};
use std::io::Write;
use std::mem;

use itertools::Itertools;

use super::assembly::{Address, Assembly, Base, EntryPoint, ExportError, check_displacements};
use super::{AxisProgram, Function, Operand, Operation, Rotated};

/// Points evaluated by one call.
pub(crate) const LANES: usize = 4;
const REGISTERS: usize = 16;
/// Bytes of one component at all points.
const UNIT: usize = 8 * LANES;

/// Constants in front of those of the program, in units of four `f64`, one
/// per point.
const NEGATE: usize = 0;
const ABSOLUTE: usize = 1;
const ONE: usize = 2;
const SIGN: u64 = 1 << 63;
const LEADING_CONSTANTS: [u64; 3] = [SIGN, !SIGN, 1.0_f64.to_bits()];
/// Bytes of the constants in front of those of the program.
const LEADING_BYTES: usize = UNIT * LEADING_CONSTANTS.len();

impl AxisProgram {
    /// Write the assembly of the body of `function_name`, which evaluates this
    /// program at four points, to `assembly`. Returns the C++ entry
    /// point, which has the interface of a complex Symbolica evaluator
    /// and calls the body. Programs whose memory lies beyond 32-bit
    /// displacements are rejected, those of their inputs, outputs and
    /// constants before anything is written, and so are programs of fewer than
    /// `minimum_instructions` instructions. A failed write is reported as such,
    /// rather than any later reason to reject the program.
    pub(in crate::integrands::process::evaluators) fn export_avx2(
        &self,
        function_name: &str,
        minimum_instructions: usize,
        assembly: &mut dyn Write,
    ) -> Result<EntryPoint, ExportError> {
        Generator::new(self, function_name, assembly)?.run(minimum_instructions)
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
    assembly: Assembly<'a>,
    /// Bits of the constants: the leading ones repeated for every point, then
    /// the components of the constant pairs and the scalar constants once.
    constants: Vec<u64>,
    /// Position of each scalar constant among those of the program, in units
    /// of `f64`.
    scalar_constants: Vec<usize>,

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
}

impl<'a> Generator<'a> {
    fn new(
        program: &'a AxisProgram,
        function_name: &'a str,
        out: &'a mut dyn Write,
    ) -> Result<Self, ExportError> {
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

        let mut values = program
            .constant_pairs
            .iter()
            .flatten()
            .map(|c| c.to_bits())
            .collect_vec();
        let mut scalar_constants = vec![0; program.constants.len()];
        let by_use = (0..constant_uses.len()).sorted_by_key(|&index| Reverse(constant_uses[index]));
        for index in by_use {
            scalar_constants[index] = values.len();
            values.push(program.constants[index].to_bits());
        }
        let leading = LEADING_CONSTANTS.into_iter().flat_map(|bits| [bits; LANES]);
        let constants = leading.chain(values).collect_vec();
        check_displacements(program.input_count, 2 * UNIT, "input memory")?;
        check_displacements(program.outputs.len(), 2 * UNIT, "output memory")?;
        check_displacements(constants.len(), 8, "constant memory")?;
        Ok(Self {
            program,
            function_name,
            assembly: Assembly::begin(out, function_name),
            constants,
            scalar_constants,
            uses,
            locations: vec![[Location::default(); 2]; count],
            registers: [None; REGISTERS],
            pinned: [false; REGISTERS],
            free_memory: BTreeSet::new(),
            memory: 0,
        })
    }

    fn run(mut self, minimum_instructions: usize) -> Result<EntryPoint, ExportError> {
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
        // Clean upper halves keep the SSE code of the caller free of transition
        // penalties.
        self.line("vzeroupper");
        let instructions = self.assembly.instructions();
        if instructions < minimum_instructions {
            return Err(self.assembly.abandon(ExportError::Unsuitable(format!(
                "the program needs {instructions} instructions, fewer than the {minimum_instructions} which pay for evaluating four points per call"
            ))));
        }

        let input_count = program.input_count;
        let output_count = program.outputs.len();
        if let Err(error) = check_displacements(self.memory, UNIT, "scratch memory") {
            return Err(self.assembly.abandon(error));
        }
        let declarations = self.assembly.finish(&self.constants, UNIT)?;

        let lane_inputs = LANES * input_count;
        let lane_outputs = LANES * output_count;
        let input_doubles = 2 * LANES * input_count;
        let output_doubles = 2 * LANES * output_count;
        // In complex numbers, with room to align the memory to 32 bytes.
        let buffer_len = (input_doubles + output_doubles + LANES * self.memory) / 2 + 2;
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
        let cpp = format!(
            r#"
{declarations}
extern "C" unsigned long {function_name}_get_buffer_len() {{ return {buffer_len}; }}
extern "C" std::size_t {function_name}_get_input_len() {{ return {lane_inputs}; }}
extern "C" std::size_t {function_name}_get_output_len() {{ return {lane_outputs}; }}

// Point `l` reads `params[l * {input_count} + i]` and writes `out[l * {output_count} + j]`.
extern "C" __attribute__((target("avx2,fma"))) void {function_name}(const std::complex<double> *params __attribute__((unused)), std::complex<double> *Z, std::complex<double> *out __attribute__((unused)))
{{
	// Each component holds {LANES} consecutive values, one per point, aligned to 32 bytes.
	double *const inputs = reinterpret_cast<double *>((reinterpret_cast<std::uintptr_t>(Z) + 31) / 32 * 32);
	double *const outputs = inputs + {input_doubles};
	double *const scratch = outputs + {output_doubles};
{transpose}{clear}	{function_name}_body(scratch, inputs, outputs);
{scatter}}}
"#
        );
        Ok(EntryPoint { cpp, instructions })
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
                self.emit("vmovapd", &Self::leading_constant(ONE), None, inverse);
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
        // Each component of the second factor is read twice from one place, so
        // that a constant is broadcast once.
        let right_real = self.source(Part::real(right));
        let right_imaginary = self.source(Part::imaginary(right));
        let real = self.allocate();
        self.emit("vmulpd", &right_real, Some(left_real), real);
        self.emit("vfnmadd231pd", &right_imaginary, Some(left_imaginary), real);
        let imaginary = self.allocate();
        self.emit("vmulpd", &right_imaginary, Some(left_real), imaginary);
        self.emit("vfmadd231pd", &right_real, Some(left_imaginary), imaginary);
        [real, imaginary]
    }

    /// Evaluate a library function at each point. It may overwrite every register.
    fn call(&mut self, position: usize, function: Function, arguments: &[Operand]) {
        for register in 0..REGISTERS {
            self.spill(register);
        }
        // The library function runs with clean upper halves.
        self.line("vzeroupper");
        let arguments_in_memory = arguments
            .iter()
            .map(|&argument| self.lane_zero(argument))
            .collect_vec();
        for &argument in arguments {
            self.consume(argument);
        }
        let memory = self.allocate_memory();
        self.locations[position][0].memory = Some(memory);
        let result = Self::scratch(memory);
        // One call per point leaves the function as precise as in the scalar
        // program: a vectorised loop could call a vector variant.
        for lane in 0..LANES {
            for (register, (address, per_lane)) in arguments_in_memory.iter().enumerate() {
                let address = if *per_lane {
                    address.after(8 * lane)
                } else {
                    *address
                };
                self.line(&format!("vmovsd {address}, %xmm{register}"));
            }
            self.assembly.call(function);
            self.line(&format!("vmovsd %xmm0, {}", result.after(8 * lane)));
        }
    }

    /// Address of the value of a scalar `argument` at the first point, and
    /// whether the values at the other points follow it.
    fn lane_zero(&self, argument: Operand) -> (Address, bool) {
        match argument {
            Operand::Input { index, imaginary } => (
                Address::new(Base::Inputs, UNIT * (2 * index + usize::from(imaginary))),
                true,
            ),
            Operand::Constant(index) => (Self::constant(self.scalar_constants[index]), false),
            Operand::Scalar(index) => {
                let memory = self.locations[index][0].memory;
                (
                    Self::scratch(memory.expect("every live value has been spilled")),
                    true,
                )
            }
            Operand::InputPair(_) | Operand::ConstantPair(_) | Operand::Pair(_) => {
                unreachable!("library functions take scalars")
            }
        }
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
                let address = Address::new(Base::Outputs, UNIT * (2 * index + component));
                self.line(&format!(
                    "vmovapd {}, {address}",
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
                self.load(part, result);
                result
            }
        };
        self.emit(
            instruction,
            &Self::leading_constant(mask),
            Some(value),
            result,
        );
        result
    }

    fn copy_into(&mut self, part: Part, negative: bool, register: usize) {
        self.load(part, register);
        if negative {
            self.emit(
                "vxorpd",
                &Self::leading_constant(NEGATE),
                Some(register),
                register,
            );
        }
    }

    /// A register holding `part`, which stays unchanged.
    fn register(&mut self, part: Part) -> usize {
        if let Some(register) = self.register_of(part) {
            self.pinned[register] = true;
            return register;
        }
        let register = self.allocate();
        self.load(part, register);
        if let Some(index) = part.operand.definition() {
            self.registers[register] = Some((index, part.imaginary));
            self.locations[index][usize::from(part.imaginary)].register = Some(register);
        }
        register
    }

    /// Load `part` into `register`, broadcasting a constant to all points.
    fn load(&mut self, part: Part, register: usize) {
        match self.constant_of(part) {
            Some(address) => self.emit("vbroadcastsd", &address.to_string(), None, register),
            None => {
                let source = self.source(part);
                self.emit("vmovapd", &source, None, register);
            }
        }
    }

    /// Address of `part` if it is a constant of the program, which is stored
    /// once for all points.
    fn constant_of(&self, part: Part) -> Option<Address> {
        let position = match part.operand {
            Operand::Constant(index) => self.scalar_constants[index],
            Operand::ConstantPair(index) => 2 * index + usize::from(part.imaginary),
            Operand::Input { .. }
            | Operand::InputPair(_)
            | Operand::Scalar(_)
            | Operand::Pair(_) => return None,
        };
        Some(Self::constant(position))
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
                "vmovapd {}, {}",
                Self::register_name(register),
                Self::scratch(memory)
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
        format!("%ymm{register}")
    }

    /// The constant of the program at `position`, in units of `f64`.
    fn constant(position: usize) -> Address {
        Address::new(Base::Constants, LEADING_BYTES + 8 * position)
    }

    /// One of the constants in front of those of the program, such as a mask,
    /// which is repeated for every point.
    fn leading_constant(unit: usize) -> String {
        Address::new(Base::Constants, UNIT * unit).to_string()
    }

    fn scratch(unit: usize) -> Address {
        Address::new(Base::Scratch, UNIT * unit)
    }

    /// Current place of `part`. A register is pinned for the current operation.
    /// A constant is first broadcast to a register of its own.
    fn source(&mut self, part: Part) -> String {
        if let Some(register) = self.register_of(part) {
            self.pinned[register] = true;
            return Self::register_name(register);
        }
        if self.constant_of(part).is_some() {
            let register = self.allocate();
            self.load(part, register);
            return Self::register_name(register);
        }
        let component = usize::from(part.imaginary);
        let address = match part.operand {
            Operand::Input { index, imaginary } => {
                Address::new(Base::Inputs, UNIT * (2 * index + usize::from(imaginary)))
            }
            Operand::InputPair(index) => Address::new(Base::Inputs, UNIT * (2 * index + component)),
            Operand::Scalar(index) | Operand::Pair(index) => {
                let memory = self.locations[index][component].memory;
                Self::scratch(memory.expect("a live value has a place"))
            }
            Operand::Constant(_) | Operand::ConstantPair(_) => {
                unreachable!("a constant is broadcast to a register")
            }
        };
        address.to_string()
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
        self.assembly.instruction(instruction);
    }
}
