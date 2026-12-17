//! Straight-line SSE3 code for an [`AxisProgram`].
//!
//! Every value lives in one `xmm` register: a scalar in the low half, whose high
//! half is then undefined, and a pair in both. When no register is free, the
//! value with the most distant next use moves to scratch memory. Large programs
//! are limited by instruction fetch, so the generator favours short encodings:
//! often used memory is addressed within one displacement byte.

use std::cmp::Reverse;
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write;
use std::mem;

use color_eyre::Result;
use eyre::eyre;
use itertools::Itertools;

use super::{AxisProgram, Function, Operand, Operation, Rotated, Signed};

const REGISTERS: usize = 16;
/// Offset of each base address, which centres the range of one-byte
/// displacements. The biased addresses stay integers in C++: as pointers they
/// could lie outside of their arrays.
const BIAS: isize = 128;

/// Constants in front of those of the program, in units of `f64`.
const NEGATE_REAL: usize = 0;
const NEGATE_IMAGINARY: usize = 2;
const NEGATE_BOTH: usize = 4;
const ABSOLUTE: usize = 6;
const ONE: usize = 7;
const SIGN: u64 = 1 << 63;
const LEADING_CONSTANTS: [u64; 8] = [SIGN, 0, 0, SIGN, SIGN, SIGN, !SIGN, 1.0_f64.to_bits()];

impl AxisProgram {
    /// C++ source of `function_name`, which has the interface of a complex
    /// Symbolica evaluator. A stored library therefore loads like any other one.
    /// Programs whose memory lies beyond 32-bit displacements are rejected.
    pub(in crate::integrands::process::evaluators) fn export_x64(
        &self,
        function_name: &str,
    ) -> Result<String> {
        Generator::new(self, function_name).run()
    }
}

/// Fail unless every displacement into `count` values of `bytes` each fits into
/// the 32 bits which an x86-64 address encodes.
fn check_displacements(count: usize, bytes: usize, memory: &str) -> Result<()> {
    count
        .checked_mul(bytes)
        .and_then(|extent| i32::try_from(extent).ok())
        .map(|_| ())
        .ok_or_else(|| eyre!("{memory} of {count} values exceeds 32-bit displacements"))
}

/// Current places of a value. Its memory copy stays valid once written.
#[derive(Clone, Copy, Default)]
struct Location {
    register: Option<usize>,
    memory: Option<usize>,
}

struct Generator<'a> {
    program: &'a AxisProgram,
    function_name: &'a str,
    constants: Vec<u64>,
    /// Position of each program constant in `constants`.
    scalar_constants: Vec<usize>,
    pair_constants: usize,

    /// Remaining uses of each value, the next one last.
    uses: Vec<Vec<usize>>,
    locations: Vec<Location>,
    registers: [Option<usize>; REGISTERS],
    /// Registers which the current operation writes or still reads.
    pinned: [bool; REGISTERS],
    /// Free scratch memory in units of `f64`. A pair takes two aligned units.
    free_pairs: BTreeSet<usize>,
    free_scalars: BTreeSet<usize>,
    memory: usize,

    code: String,
    in_assembly: bool,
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

        let mut constants = LEADING_CONSTANTS.to_vec();
        let pair_constants = constants.len();
        constants.extend(program.constant_pairs.iter().flatten().map(|c| c.to_bits()));
        let mut scalar_constants = vec![0; program.constants.len()];
        let by_use = (0..constant_uses.len()).sorted_by_key(|&index| Reverse(constant_uses[index]));
        for index in by_use {
            scalar_constants[index] = constants.len();
            constants.push(program.constants[index].to_bits());
        }
        Self {
            program,
            function_name,
            constants,
            scalar_constants,
            pair_constants,
            uses,
            locations: vec![Location::default(); count],
            registers: [None; REGISTERS],
            pinned: [false; REGISTERS],
            free_pairs: BTreeSet::new(),
            free_scalars: BTreeSet::new(),
            memory: 0,
            code: String::new(),
            in_assembly: false,
        }
    }

    fn run(mut self) -> Result<String> {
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

        let input_count = program.input_count;
        let output_count = program.outputs.len();
        let constant_count = self.constants.len();
        check_displacements(input_count, 16, "input memory")?;
        check_displacements(output_count, 16, "output memory")?;
        check_displacements(constant_count, 8, "constant memory")?;
        check_displacements(self.memory, 8, "scratch memory")?;
        // One more pair leaves room to align the scratch memory.
        let buffer_len = self.memory.div_ceil(2) + 1;
        let constants = self.constants.iter().map(|bits| format!("{bits:#x}"));
        let constants = constants.format(",");
        let code = &self.code;
        Ok(format!(
            r#"#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>

extern "C" unsigned long {function_name}_get_buffer_len() {{ return {buffer_len}; }}
extern "C" std::size_t {function_name}_get_input_len() {{ return {input_count}; }}
extern "C" std::size_t {function_name}_get_output_len() {{ return {output_count}; }}

alignas(16) static const std::uint64_t {function_name}_CONSTANTS[{constant_count}] = {{{constants}}};

// The constant at `position`, whose bits are not accessed as a double.
static inline double {function_name}_constant(std::size_t position)
{{
	double value;
	std::memcpy(&value, &{function_name}_CONSTANTS[position], sizeof value);
	return value;
}}

extern "C" void {function_name}(const std::complex<double> *params, std::complex<double> *Z, std::complex<double> *out)
{{
	double *scratch __attribute__((unused)) = reinterpret_cast<double *>((reinterpret_cast<std::uintptr_t>(Z) + 15) / 16 * 16);
	// Base addresses for the assembly, offset by {BIAS} bytes.
	const std::uintptr_t scratch_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>(scratch) + {BIAS};
	const std::uintptr_t constants_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>({function_name}_CONSTANTS) + {BIAS};
	const std::uintptr_t inputs_base __attribute__((unused)) = reinterpret_cast<std::uintptr_t>(params) + {BIAS};
	for (std::size_t i = 0; i < {output_count}; i++) out[i] = 0.;
{code}}}
"#
        ))
    }

    fn operation(&mut self, position: usize, operation: &Operation) {
        let result = match operation {
            Operation::Sum(terms) => {
                let mut terms = terms.clone();
                if let [first, second, ..] = terms[..]
                    && !first.negative
                    && !second.negative
                    && self.is_last_register_use(second.operand)
                {
                    terms.swap(0, 1);
                }
                let sum = self.take(terms[0].operand);
                if terms[0].negative {
                    self.negate(sum, true, false);
                }
                for term in &terms[1..] {
                    self.add_scalar(*term, sum);
                }
                sum
            }
            Operation::Product(factors) => {
                let mut factors = factors.clone();
                if let Some(first) =
                    (0..factors.len()).find(|&index| self.is_last_register_use(factors[index]))
                {
                    factors.swap(0, first);
                }
                let product = self.take(factors[0]);
                for &factor in &factors[1..] {
                    self.emit("mulsd", &self.source(factor), product);
                    self.consume(factor);
                }
                product
            }
            Operation::Inverse(value) => {
                let inverse = self.allocate();
                self.emit("movsd", &Self::constant(ONE), inverse);
                self.emit("divsd", &self.source(*value), inverse);
                self.consume(*value);
                inverse
            }
            Operation::SquareRoot(value) => {
                let root = self.allocate();
                self.emit("sqrtsd", &self.source(*value), root);
                self.consume(*value);
                root
            }
            Operation::Absolute(value) => {
                let absolute = self.take(*value);
                // The mask only has to cover the low half, yet SSE reads both.
                let mask = self.allocate();
                self.emit("movsd", &Self::constant(ABSOLUTE), mask);
                self.emit("andps", &Self::register(mask), absolute);
                absolute
            }
            Operation::Call(function, arguments) => {
                self.call(position, *function, arguments);
                return;
            }
            Operation::PairSum { axes, pairs } => self.pair_sum(axes, pairs),
            Operation::PairProduct(left, right) => self.pair_product(*left, *right),
            Operation::Scale { pair, scalar } => {
                let product = self.allocate();
                self.emit("movddup", &self.source(*scalar), product);
                self.consume(*scalar);
                let source = self.pair_source(*pair);
                self.emit("mulpd", &source, product);
                self.consume(*pair);
                product
            }
            Operation::Conjugate(pair) => {
                let conjugate = self.take(*pair);
                self.negate(conjugate, false, true);
                conjugate
            }
        };
        self.registers[result] = Some(position);
        self.locations[position].register = Some(result);
    }

    fn add_scalar(&mut self, term: Signed, sum: usize) {
        let instruction = if term.negative { "subsd" } else { "addsd" };
        self.emit(instruction, &self.source(term.operand), sum);
        self.consume(term.operand);
    }

    fn pair_sum(&mut self, axes: &[Option<Signed>; 2], pairs: &[Rotated]) -> usize {
        let Some((first, pairs)) = pairs.split_first() else {
            let [Some(real), Some(imaginary)] = *axes else {
                unreachable!("a sum on one axis is a scalar");
            };
            return self.pack(real, imaginary);
        };
        let sum = self.take(first.operand);
        for pair in pairs {
            if pair.turns % 2 == 0 {
                let source = self.pair_source(pair.operand);
                let instruction = if pair.turns == 0 { "addpd" } else { "subpd" };
                self.emit(instruction, &source, sum);
                self.consume(pair.operand);
                self.pin_only(sum);
                continue;
            }
            let term = self.take(pair.operand);
            self.emit("shufpd $1,", &Self::register(term), term);
            // `addsubpd` subtracts the low half, as multiplication by `i` does.
            if pair.turns == 1 {
                self.emit("addsubpd", &Self::register(term), sum);
            } else {
                self.negate(term, false, true);
                self.emit("addpd", &Self::register(term), sum);
            }
            self.pin_only(sum);
        }
        match *axes {
            [Some(real), Some(imaginary)] => {
                let term = self.pack(real, imaginary);
                self.emit("addpd", &Self::register(term), sum);
            }
            [real, imaginary] => {
                if let Some(real) = real {
                    self.add_scalar(real, sum);
                }
                if let Some(imaginary) = imaginary {
                    let term = self.allocate();
                    self.emit("xorps", &Self::register(term), term);
                    self.load_high(imaginary.operand, term);
                    let instruction = if imaginary.negative { "subpd" } else { "addpd" };
                    self.emit(instruction, &Self::register(term), sum);
                }
            }
        }
        sum
    }

    fn pack(&mut self, real: Signed, imaginary: Signed) -> usize {
        let pair = self.take(real.operand);
        self.load_high(imaginary.operand, pair);
        self.negate(pair, real.negative, imaginary.negative);
        pair
    }

    fn load_high(&mut self, operand: Operand, register: usize) {
        let source = self.source(operand);
        let instruction = if self.register_of(operand).is_some() {
            "movlhps"
        } else {
            "movhpd"
        };
        self.emit(instruction, &source, register);
        self.consume(operand);
    }

    fn pair_product(&mut self, left: Operand, right: Operand) -> usize {
        // The first factor is split into its components, which memory provides
        // directly. The second is read twice and belongs in a register.
        let (split, factor) =
            if self.register_of(right).is_none() && self.register_of(left).is_some() {
                (right, left)
            } else {
                (left, right)
            };
        if let Some(register) = self.register_of(split) {
            self.pinned[register] = true;
        }
        let factor_register = self.pair_register(factor);
        let factor_source = Self::register(factor_register);

        let product = self.allocate();
        let cross = if self.register_of(split).is_some() {
            self.emit("movddup", &self.source(split), product);
            let cross = self.take(split);
            self.emit("unpckhpd", &Self::register(cross), cross);
            cross
        } else {
            let cross = self.allocate();
            let [low, high] = self.halves(split);
            self.emit("movddup", &low, product);
            self.emit("movddup", &high, cross);
            self.consume(split);
            cross
        };
        self.emit("mulpd", &factor_source, product);
        self.emit("mulpd", &factor_source, cross);
        self.emit("shufpd $1,", &Self::register(cross), cross);
        self.emit("addsubpd", &Self::register(cross), product);
        self.consume(factor);
        product
    }

    /// Evaluate a library function, which may overwrite every register.
    fn call(&mut self, position: usize, function: Function, arguments: &[Operand]) {
        for register in 0..REGISTERS {
            self.spill(register);
        }
        self.leave_assembly();
        let name = match function {
            Function::Exp => "exp",
            Function::Log => "log",
            Function::Sin => "sin",
            Function::Cos => "cos",
            Function::Pow => "pow",
        };
        // C++ reads every value through its declared type and within its array.
        let function_name = self.function_name;
        let values = arguments
            .iter()
            .map(|argument| match argument {
                Operand::Input { index, imaginary } => {
                    let component = if *imaginary { "imag" } else { "real" };
                    format!("params[{index}].{component}()")
                }
                Operand::Constant(index) => {
                    format!(
                        "{function_name}_constant({})",
                        self.scalar_constants[*index]
                    )
                }
                Operand::Scalar(index) => {
                    let memory = self.locations[*index].memory;
                    let memory = memory.expect("every live value has been spilled");
                    format!("scratch[{memory}]")
                }
                Operand::InputPair(_) | Operand::ConstantPair(_) | Operand::Pair(_) => {
                    unreachable!("library functions take scalars")
                }
            })
            .join(", ");
        for &argument in arguments {
            self.consume(argument);
        }
        let memory = self.allocate_memory(false);
        self.locations[position].memory = Some(memory);
        writeln!(self.code, "\tscratch[{memory}] = std::{name}({values});")
            .expect("writing to a string cannot fail");
    }

    fn store_outputs(&mut self, outputs: &[(usize, Rotated)]) {
        for (index, Rotated { operand, turns }) in outputs {
            let value = self.allocate();
            self.load(*operand, value);
            let is_imaginary = turns % 2 == 1;
            let address = 16 * index + 8 * usize::from(is_imaginary && !operand.is_pair());
            let store = if operand.is_pair() {
                if is_imaginary {
                    self.emit("shufpd $1,", &Self::register(value), value);
                }
                self.negate(value, *turns == 1 || *turns == 2, *turns >= 2);
                "movupd"
            } else {
                self.negate(value, *turns >= 2, false);
                "movsd"
            };
            self.line(&format!("{store} {}, {address}(%3)", Self::register(value)));
            self.pinned[value] = false;
        }
    }

    /// Move `operand` into a register which the current operation may overwrite.
    fn take(&mut self, operand: Operand) -> usize {
        if self.is_last_register_use(operand)
            && let Some(register) = self.register_of(operand)
        {
            self.consume(operand);
            self.pinned[register] = true;
            return register;
        }
        let register = self.allocate();
        self.load(operand, register);
        self.consume(operand);
        register
    }

    /// A register holding both components of `operand`, which stays unchanged.
    fn pair_register(&mut self, operand: Operand) -> usize {
        if let Some(register) = self.register_of(operand) {
            self.pinned[register] = true;
            return register;
        }
        let register = self.allocate();
        self.load(operand, register);
        if let Some(index) = operand.definition() {
            self.registers[register] = Some(index);
            self.locations[index].register = Some(register);
        }
        register
    }

    /// `operand` as the source of an instruction on pairs, whose memory has to be
    /// aligned. This is not known of the evaluator inputs.
    fn pair_source(&mut self, operand: Operand) -> String {
        if matches!(operand, Operand::InputPair(_)) {
            Self::register(self.pair_register(operand))
        } else {
            self.source(operand)
        }
    }

    fn load(&mut self, operand: Operand, register: usize) {
        let instruction = if self.register_of(operand).is_some() {
            "movaps"
        } else {
            match operand {
                Operand::InputPair(_) => "movupd",
                Operand::ConstantPair(_) | Operand::Pair(_) => "movaps",
                Operand::Input { .. } | Operand::Constant(_) | Operand::Scalar(_) => "movsd",
            }
        };
        self.emit(instruction, &self.source(operand), register);
    }

    /// Change the signs of the low (real) and high (imaginary) component.
    fn negate(&mut self, register: usize, real: bool, imaginary: bool) {
        let mask = match (real, imaginary) {
            (false, false) => return,
            (true, false) => NEGATE_REAL,
            (false, true) => NEGATE_IMAGINARY,
            (true, true) => NEGATE_BOTH,
        };
        self.emit("xorps", &Self::constant(mask), register);
    }

    fn register_of(&self, operand: Operand) -> Option<usize> {
        self.locations[operand.definition()?].register
    }

    fn is_last_register_use(&self, operand: Operand) -> bool {
        self.register_of(operand).is_some()
            && operand
                .definition()
                .is_some_and(|index| self.uses[index].len() == 1)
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
        let Location { register, memory } = mem::take(&mut self.locations[index]);
        if let Some(register) = register {
            self.registers[register] = None;
        }
        let Some(memory) = memory else {
            return;
        };
        if self.is_pair(index) {
            self.free_pairs.insert(memory);
        } else if self.free_scalars.remove(&(memory ^ 1)) {
            self.free_pairs.insert(memory & !1);
        } else {
            self.free_scalars.insert(memory);
        }
    }

    fn is_pair(&self, index: usize) -> bool {
        matches!(
            self.program.operations[index],
            Operation::PairSum { .. }
                | Operation::PairProduct(..)
                | Operation::Scale { .. }
                | Operation::Conjugate(_)
        )
    }

    fn pin_only(&mut self, register: usize) {
        self.pinned = [false; REGISTERS];
        self.pinned[register] = true;
    }

    /// A pinned register without a value.
    fn allocate(&mut self) -> usize {
        let unpinned = (0..REGISTERS).filter(|&register| !self.pinned[register]);
        let register = unpinned
            .max_by_key(|&register| match self.registers[register] {
                None => (usize::MAX, Reverse(register)),
                Some(index) => (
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
        let Some(index) = self.registers[register].take() else {
            return;
        };
        self.locations[index].register = None;
        if self.locations[index].memory.is_none() {
            let is_pair = self.is_pair(index);
            let memory = self.allocate_memory(is_pair);
            self.locations[index].memory = Some(memory);
            let store = if is_pair { "movaps" } else { "movsd" };
            let source = Self::register(register);
            self.line(&format!(
                "{store} {source}, {}(%0)",
                Self::displacement(memory)
            ));
        }
    }

    fn allocate_memory(&mut self, is_pair: bool) -> usize {
        if !is_pair && let Some(memory) = self.free_scalars.pop_first() {
            return memory;
        }
        let memory = self.free_pairs.pop_first().unwrap_or_else(|| {
            self.memory += 2;
            self.memory - 2
        });
        if !is_pair {
            self.free_scalars.insert(memory + 1);
        }
        memory
    }

    fn register(register: usize) -> String {
        format!("%%xmm{register}")
    }

    fn constant(position: usize) -> String {
        format!("{}(%1)", Self::displacement(position))
    }

    fn displacement(position: usize) -> isize {
        8 * position as isize - BIAS
    }

    /// Current place of `operand`, valid until the next register allocation.
    fn source(&self, operand: Operand) -> String {
        if let Some(register) = self.register_of(operand) {
            return Self::register(register);
        }
        let [low, _] = self.halves(operand);
        low
    }

    /// Addresses of the two components of an operand in memory.
    fn halves(&self, operand: Operand) -> [String; 2] {
        let (position, base) = match operand {
            Operand::Input { index, imaginary } => (2 * index + usize::from(imaginary), 2),
            Operand::InputPair(index) => (2 * index, 2),
            Operand::Constant(index) => (self.scalar_constants[index], 1),
            Operand::ConstantPair(index) => (self.pair_constants + 2 * index, 1),
            Operand::Scalar(index) | Operand::Pair(index) => {
                let memory = self.locations[index].memory;
                (memory.expect("a live value has a place"), 0)
            }
        };
        [position, position + 1]
            .map(|position| format!("{}(%{base})", Self::displacement(position)))
    }

    fn emit(&mut self, instruction: &str, source: &str, register: usize) {
        self.line(&format!(
            "{instruction} {source}, {}",
            Self::register(register)
        ));
    }

    fn line(&mut self, instruction: &str) {
        if !self.in_assembly {
            self.code.push_str("\t__asm__ volatile(\n");
            self.in_assembly = true;
        }
        writeln!(self.code, "\t\t\"{instruction}\\n\\t\"")
            .expect("writing to a string cannot fail");
    }

    fn leave_assembly(&mut self) {
        if self.in_assembly {
            let clobbers = (0..REGISTERS).map(|register| format!("\"xmm{register}\""));
            let clobbers = clobbers.format(", ");
            writeln!(
                self.code,
                "\t\t:\n\t\t: \"r\"(scratch_base), \"r\"(constants_base), \"r\"(inputs_base), \"r\"(out)\n\t\t: \"memory\", {clobbers});"
            )
            .expect("writing to a string cannot fail");
            self.in_assembly = false;
        }
    }
}
