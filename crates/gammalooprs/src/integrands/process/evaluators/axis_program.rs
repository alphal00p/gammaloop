//! Native code for complex evaluator programs whose values are mostly real.
//!
//! Symbolica evaluates a program in complex arithmetic as soon as one value may
//! be complex: every product of a real and a complex number then costs a
//! complete complex multiplication. The inputs of a physical program are
//! however real kinematics and UFO couplings, each of which is a real number or
//! a real number times `i`. Many intermediate values therefore lie on the real
//! or the imaginary axis, and others only leave it through the explicit `i` in
//! a Dirac matrix.
//!
//! [`AxisProgram`] tracks the axis of each value. Values on an axis are stored as
//! one `f64`, the others as a pair, and factors of `i` and signs are moved into
//! the instructions which use the value. Roots, logarithms and non-integer
//! powers stay on the real axis when their argument is provably non-negative,
//! as sums of squares are. The [`x64`] generator then assigns SSE registers.

use std::collections::{HashMap, HashSet};

use color_eyre::Result;
use eyre::eyre;
use itertools::Itertools;
use spenso::algebra::complex::Complex;
use symbolica::coefficient::Coefficient;
use symbolica::evaluate::{ExportedInstructions, Instruction, Slot};
use symbolica::prelude::{Atom, AtomView, Symbol};

use crate::utils::F;

mod x64;

/// Axis of the complex plane to which an evaluator input is confined.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum InputPhase {
    Real,
    /// Real and never negative, such as the square of a scale.
    NonNegative,
    Imaginary,
    #[default]
    Complex,
}

impl InputPhase {
    /// Axis which `expression` cannot leave, given the axes of the atoms in
    /// `known`. This is a statement about the form of the expression alone. A
    /// root of a real value counts as real, so the axis must also be checked
    /// against each value which the expression takes.
    pub(crate) fn of_expression(expression: AtomView<'_>, known: &HashMap<Atom, Self>) -> Self {
        match expression {
            AtomView::Num(number) => match number.get_coeff_view().to_owned() {
                Coefficient::Complex(value) if value.im.is_zero() => Self::Real,
                Coefficient::Complex(value) if value.re.is_zero() => Self::Imaginary,
                _ => Self::Complex,
            },
            AtomView::Var(variable) => {
                known
                    .get(&expression.to_owned())
                    .copied()
                    .unwrap_or_else(|| {
                        if variable.get_symbol().is_real() {
                            Self::Real
                        } else {
                            Self::Complex
                        }
                    })
            }
            AtomView::Add(sum) => sum
                .iter()
                .map(|term| Self::of_expression(term, known))
                .all_equal_value()
                .unwrap_or_default(),
            AtomView::Mul(product) => product
                .iter()
                .map(|factor| Self::of_expression(factor, known))
                .fold(Self::Real, Self::times),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                match Self::of_expression(base, known) {
                    Self::Real if Self::of_expression(exponent, known) == Self::Real => Self::Real,
                    Self::Imaginary => match i64::try_from(exponent) {
                        Ok(exponent) if exponent % 2 == 0 => Self::Real,
                        Ok(_) => Self::Imaginary,
                        Err(_) => Self::Complex,
                    },
                    _ => Self::Complex,
                }
            }
            AtomView::Fun(function) => {
                let keeps_real_axis = [
                    Symbol::EXP,
                    Symbol::SIN,
                    Symbol::COS,
                    Symbol::SQRT,
                    Symbol::ABS,
                    Symbol::CONJ,
                ]
                .contains(&function.get_symbol());
                if keeps_real_axis
                    && function
                        .iter()
                        .all(|argument| Self::of_expression(argument, known) == Self::Real)
                {
                    Self::Real
                } else {
                    Self::Complex
                }
            }
        }
    }

    fn times(self, other: Self) -> Self {
        match (self, other) {
            (Self::Complex, _) | (_, Self::Complex) => Self::Complex,
            _ if self == other => Self::Real,
            _ => Self::Imaginary,
        }
    }
}

/// Where an instruction finds one of its arguments.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Operand {
    /// One component of the complex evaluator input `index`.
    Input {
        index: usize,
        imaginary: bool,
    },
    /// Both components of an evaluator input.
    InputPair(usize),
    Constant(usize),
    ConstantPair(usize),
    Scalar(usize),
    Pair(usize),
}

impl Operand {
    fn is_pair(self) -> bool {
        matches!(
            self,
            Self::InputPair(_) | Self::ConstantPair(_) | Self::Pair(_)
        )
    }

    /// Position of the instruction which computes this operand.
    fn definition(self) -> Option<usize> {
        match self {
            Self::Scalar(index) | Self::Pair(index) => Some(index),
            _ => None,
        }
    }
}

/// The value `i^turns * operand`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rotated {
    operand: Operand,
    turns: u8,
}

impl Rotated {
    fn new(operand: Operand) -> Self {
        Self { operand, turns: 0 }
    }

    fn turned(self, turns: u8) -> Self {
        Self {
            turns: (self.turns + turns) % 4,
            ..self
        }
    }

    /// This value divided by `i^turns`.
    fn relative_to(self, turns: u8) -> Self {
        self.turned(4 - turns)
    }
}

/// A scalar operand, or its negative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Signed {
    operand: Operand,
    negative: bool,
}

/// Real functions evaluated by the C++ standard library.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Function {
    Exp,
    Log,
    Sin,
    Cos,
    Pow,
}

/// An instruction. Its result is named by its position, as a scalar or a pair.
#[derive(Clone, Debug)]
enum Operation {
    Sum(Vec<Signed>),
    Product(Vec<Operand>),
    Inverse(Operand),
    SquareRoot(Operand),
    Absolute(Operand),
    Call(Function, Vec<Operand>),
    /// Sum of at most one scalar per axis and any number of rotated pairs. The
    /// first pair is not rotated.
    PairSum {
        axes: [Option<Signed>; 2],
        pairs: Vec<Rotated>,
    },
    PairProduct(Operand, Operand),
    Scale {
        pair: Operand,
        scalar: Operand,
    },
    Conjugate(Operand),
}

impl Operation {
    fn operands(&self) -> Vec<Operand> {
        match self {
            Self::Sum(terms) => terms.iter().map(|term| term.operand).collect(),
            Self::Product(factors) | Self::Call(_, factors) => factors.clone(),
            Self::Inverse(value)
            | Self::SquareRoot(value)
            | Self::Absolute(value)
            | Self::Conjugate(value) => vec![*value],
            Self::PairSum { axes, pairs } => axes
                .iter()
                .flatten()
                .map(|term| term.operand)
                .chain(pairs.iter().map(|pair| pair.operand))
                .collect(),
            Self::PairProduct(left, right) => vec![*left, *right],
            Self::Scale { pair, scalar } => vec![*pair, *scalar],
        }
    }
}

/// A straight-line program on axis-confined scalars and complex pairs.
#[derive(Clone, Debug)]
pub(super) struct AxisProgram {
    input_count: usize,
    constants: Vec<f64>,
    constant_pairs: Vec<[f64; 2]>,
    operations: Vec<Operation>,
    /// `None` is an exact zero.
    outputs: Vec<Option<Rotated>>,
}

impl AxisProgram {
    /// Rewrite `program` for inputs confined to `phases`. Programs with branches
    /// or with operations which cannot be followed along the axes are rejected
    /// with the reason.
    pub(super) fn new(
        program: &ExportedInstructions<Complex<F<f64>>>,
        phases: &[InputPhase],
    ) -> Result<Self> {
        if phases.len() != program.input_count {
            return Err(eyre!(
                "received phases for {} of {} inputs",
                phases.len(),
                program.input_count
            ));
        }
        if !program.sub_evaluators.is_empty() {
            return Err(eyre!("program calls separately compiled functions"));
        }
        let mut lowering = Lowering::new(program, phases);
        for instruction in &program.instructions {
            lowering.lower(instruction)?;
        }
        lowering.finish()
    }
}

/// `None` is an exact zero.
type Value = Option<Rotated>;

struct Lowering<'a> {
    program: &'a ExportedInstructions<Complex<F<f64>>>,
    phases: &'a [InputPhase],
    /// Values of the source temporaries and outputs assigned so far.
    temporaries: Vec<Option<Value>>,
    outputs: Vec<Option<Value>>,

    constants: Vec<f64>,
    constant_positions: HashMap<u64, usize>,
    constant_pairs: Vec<[f64; 2]>,
    constant_pair_positions: HashMap<usize, usize>,
    operations: Vec<Operation>,
    /// Inputs and results which are never negative.
    nonnegative: HashSet<Operand>,
}

impl<'a> Lowering<'a> {
    fn new(program: &'a ExportedInstructions<Complex<F<f64>>>, phases: &'a [InputPhase]) -> Self {
        Self {
            program,
            phases,
            temporaries: vec![None; program.temporary_count],
            outputs: vec![None; program.output_count],
            constants: Vec::new(),
            constant_positions: HashMap::new(),
            constant_pairs: Vec::new(),
            constant_pair_positions: HashMap::new(),
            operations: Vec::with_capacity(program.instructions.len()),
            nonnegative: HashSet::new(),
        }
    }

    fn lower(&mut self, instruction: &Instruction) -> Result<()> {
        let (output, value) = match instruction {
            Instruction::Add(output, arguments, _) => {
                let terms = self.values(arguments)?;
                (output, self.sum(terms.into_iter().flatten().collect()))
            }
            Instruction::Mul(output, arguments, _) => {
                let factors = self.values(arguments)?;
                let factors: Option<Vec<_>> = factors.into_iter().collect();
                (output, factors.map(|factors| self.product(&factors)))
            }
            Instruction::Pow(output, base, exponent, _) => {
                let base = self.value(*base)?;
                (output, self.power(base, *exponent)?)
            }
            Instruction::Powf(output, base, exponent, _) => {
                let base = self.real(*base)?;
                if !self.is_nonnegative(base) {
                    return Err(eyre!("non-integer power may leave the real axis"));
                }
                let exponent = self.real(*exponent)?;
                let power = self.emit(Operation::Call(Function::Pow, vec![base, exponent]));
                self.nonnegative.insert(power);
                (output, Some(Rotated::new(power)))
            }
            Instruction::Fun(output, function, is_real) => {
                let (symbol, _, arguments) = &**function;
                let [argument] = arguments[..] else {
                    return Err(eyre!("function {symbol} has no axis"));
                };
                (output, self.function(*symbol, argument, *is_real)?)
            }
            Instruction::Assign(output, value) => (output, self.value(*value)?),
            Instruction::IfElse(..)
            | Instruction::Goto(_)
            | Instruction::Label(_)
            | Instruction::Join(..) => return Err(eyre!("program has branches")),
        };
        match *output {
            Slot::Temp(index) => self.temporaries[index] = Some(value),
            Slot::Out(index) => self.outputs[index] = Some(value),
            Slot::Param(_) | Slot::Const(_) => {
                return Err(eyre!("assignment to immutable slot {output}"));
            }
        }
        Ok(())
    }

    fn values(&mut self, slots: &[Slot]) -> Result<Vec<Value>> {
        slots.iter().map(|&slot| self.value(slot)).collect()
    }

    fn value(&mut self, slot: Slot) -> Result<Value> {
        match slot {
            Slot::Param(index) => {
                let phase = self.phases[index];
                if phase == InputPhase::Complex {
                    return Ok(Some(Rotated::new(Operand::InputPair(index))));
                }
                let imaginary = phase == InputPhase::Imaginary;
                let operand = Operand::Input { index, imaginary };
                if phase == InputPhase::NonNegative {
                    self.nonnegative.insert(operand);
                }
                Ok(Some(Rotated::new(operand).turned(u8::from(imaginary))))
            }
            Slot::Const(index) => {
                let Complex {
                    re: F(re),
                    im: F(im),
                } = self.program.constants[index];
                Ok(if im == 0.0 {
                    (re != 0.0).then(|| Rotated::new(self.constant(re)))
                } else if re == 0.0 {
                    Some(Rotated::new(self.constant(im)).turned(1))
                } else {
                    let pairs = &mut self.constant_pairs;
                    let position =
                        *self
                            .constant_pair_positions
                            .entry(index)
                            .or_insert_with(|| {
                                pairs.push([re, im]);
                                pairs.len() - 1
                            });
                    Some(Rotated::new(Operand::ConstantPair(position)))
                })
            }
            Slot::Temp(index) => self.temporaries[index]
                .ok_or_else(|| eyre!("slot {slot} is read before its assignment")),
            Slot::Out(index) => self.outputs[index]
                .ok_or_else(|| eyre!("slot {slot} is read before its assignment")),
        }
    }

    fn constant(&mut self, value: f64) -> Operand {
        let constants = &mut self.constants;
        Operand::Constant(
            *self
                .constant_positions
                .entry(value.to_bits())
                .or_insert_with(|| {
                    constants.push(value);
                    constants.len() - 1
                }),
        )
    }

    fn emit(&mut self, operation: Operation) -> Operand {
        let index = self.operations.len();
        let result = match operation {
            Operation::PairSum { .. }
            | Operation::PairProduct(..)
            | Operation::Scale { .. }
            | Operation::Conjugate(_) => Operand::Pair(index),
            _ => Operand::Scalar(index),
        };
        self.operations.push(operation);
        result
    }

    fn is_nonnegative(&self, operand: Operand) -> bool {
        match operand {
            Operand::Constant(index) => self.constants[index] >= 0.0,
            _ => self.nonnegative.contains(&operand),
        }
    }

    /// The operand holding the value of `slot`, which must be real.
    fn real(&mut self, slot: Slot) -> Result<Operand> {
        match self.value(slot)? {
            None => Ok(self.constant(0.0)),
            Some(value) if value.operand.is_pair() || value.turns % 2 == 1 => {
                Err(eyre!("function of a complex value"))
            }
            Some(value) => Ok(self.signed(Signed {
                operand: value.operand,
                negative: value.turns == 2,
            })),
        }
    }

    fn signed(&mut self, value: Signed) -> Operand {
        match value.operand {
            operand if !value.negative => operand,
            Operand::Constant(index) => self.constant(-self.constants[index]),
            _ => self.emit(Operation::Sum(vec![value])),
        }
    }

    fn sum(&mut self, terms: Vec<Rotated>) -> Value {
        if terms.len() < 2 {
            return terms.into_iter().next();
        }
        let (pairs, scalars): (Vec<_>, Vec<_>) =
            terms.into_iter().partition(|term| term.operand.is_pair());
        let axes = [0, 1].map(|axis| {
            let terms = scalars.iter().filter(|term| term.turns % 2 == axis);
            self.axis_sum(
                terms
                    .map(|term| Signed {
                        operand: term.operand,
                        negative: term.turns >= 2,
                    })
                    .collect(),
            )
        });
        if pairs.is_empty() {
            match axes {
                [Some(value), None] | [None, Some(value)] => {
                    let turns = u8::from(axes[0].is_none()) + 2 * u8::from(value.negative);
                    return Some(Rotated::new(value.operand).turned(turns));
                }
                _ => {}
            }
        }
        // Measure every rotation from the one which most pairs share.
        let turns = pairs.iter().map(|pair| pair.turns).counts();
        let turns = turns
            .into_iter()
            .max_by_key(|&(turns, count)| (count, turns))
            .map_or(0, |(turns, _)| turns);
        let mut pairs = pairs
            .into_iter()
            .map(|pair| pair.relative_to(turns))
            .collect_vec();
        let mut rotated_axes = [None; 2];
        for (axis, value) in (0..).zip(axes) {
            if let Some(value) = value {
                let position = axis + 2 * u8::from(value.negative) + 4 - turns;
                rotated_axes[usize::from(position % 2)] = Some(Signed {
                    operand: value.operand,
                    negative: position % 4 >= 2,
                });
            }
        }
        if let Some(first) = pairs.iter().position(|pair| pair.turns == 0) {
            pairs[..=first].rotate_right(1);
        }
        let sum = self.emit(Operation::PairSum {
            axes: rotated_axes,
            pairs,
        });
        Some(Rotated::new(sum).turned(turns))
    }

    /// Sum in the given order, with the overall sign which negates fewest terms.
    fn axis_sum(&mut self, mut terms: Vec<Signed>) -> Option<Signed> {
        if terms.len() < 2 {
            return terms.pop();
        }
        let negative = 2 * terms.iter().filter(|term| term.negative).count() > terms.len();
        for term in &mut terms {
            term.negative ^= negative;
        }
        // Exchanging the first two terms is exact and avoids a separate negation.
        if terms[0].negative && !terms[1].negative {
            terms.swap(0, 1);
        }
        let nonnegative = terms
            .iter()
            .all(|term| !term.negative && self.is_nonnegative(term.operand));
        let operand = self.emit(Operation::Sum(terms));
        if nonnegative {
            self.nonnegative.insert(operand);
        }
        Some(Signed { operand, negative })
    }

    fn product(&mut self, factors: &[Rotated]) -> Rotated {
        let turns = factors
            .iter()
            .fold(0, |turns, factor| (turns + factor.turns) % 4);
        let (pairs, scalars): (Vec<_>, Vec<_>) = factors
            .iter()
            .map(|factor| factor.operand)
            .partition(|operand| operand.is_pair());
        let pair = pairs
            .into_iter()
            .reduce(|left, right| self.emit(Operation::PairProduct(left, right)));
        let scalar = (!scalars.is_empty()).then(|| self.multiply(scalars));
        let product = match (pair, scalar) {
            (Some(pair), Some(scalar)) => self.emit(Operation::Scale { pair, scalar }),
            (Some(product), None) | (None, Some(product)) => product,
            (None, None) => self.constant(1.0),
        };
        Rotated::new(product).turned(turns)
    }

    fn multiply(&mut self, factors: Vec<Operand>) -> Operand {
        if let [factor] = factors[..] {
            return factor;
        }
        // A factor which appears an even number of times cannot change the sign.
        let nonnegative = factors
            .iter()
            .counts()
            .into_iter()
            .all(|(&factor, count)| count % 2 == 0 || self.is_nonnegative(factor));
        let product = self.emit(Operation::Product(factors));
        if nonnegative {
            self.nonnegative.insert(product);
        }
        product
    }

    fn power(&mut self, base: Value, exponent: i64) -> Result<Value> {
        let Some(base) = base else {
            return if exponent > 0 {
                Ok(None)
            } else {
                Err(eyre!("power {exponent} of zero"))
            };
        };
        if base.operand.is_pair() {
            return Err(eyre!("power {exponent} of a complex value"));
        }
        let mut power = self.integer_power(base.operand, exponent.unsigned_abs());
        if exponent < 0 {
            let nonnegative = self.is_nonnegative(power);
            power = self.emit(Operation::Inverse(power));
            if nonnegative {
                self.nonnegative.insert(power);
            }
        }
        // `i` has order four, so only the remainder of the exponent counts.
        let turns = (i64::from(base.turns) * exponent.rem_euclid(4)) % 4;
        Ok(Some(Rotated::new(power).turned(turns as u8)))
    }

    fn integer_power(&mut self, base: Operand, exponent: u64) -> Operand {
        match exponent {
            0 => self.constant(1.0),
            1..=3 => self.multiply(vec![base; exponent as usize]),
            _ => {
                let half = self.integer_power(base, exponent / 2);
                let mut factors = vec![half; 2];
                if exponent % 2 == 1 {
                    factors.push(base);
                }
                self.multiply(factors)
            }
        }
    }

    fn function(&mut self, symbol: Symbol, argument: Slot, is_real: bool) -> Result<Value> {
        if symbol == Symbol::CONJ {
            return Ok(self.value(argument)?.map(|value| {
                let operand = if value.operand.is_pair() {
                    self.emit(Operation::Conjugate(value.operand))
                } else {
                    value.operand
                };
                Rotated::new(operand).relative_to(value.turns)
            }));
        }
        let argument = self.real(argument)?;
        // Roots and logarithms are real only for a non-negative argument. It is
        // proven here, or the complex program carries that assumption already.
        let is_real = is_real || self.is_nonnegative(argument);
        let (operation, is_nonnegative) = if symbol == Symbol::EXP {
            (Operation::Call(Function::Exp, vec![argument]), true)
        } else if symbol == Symbol::SIN {
            (Operation::Call(Function::Sin, vec![argument]), false)
        } else if symbol == Symbol::COS {
            (Operation::Call(Function::Cos, vec![argument]), false)
        } else if symbol == Symbol::ABS {
            (Operation::Absolute(argument), true)
        } else if symbol == Symbol::SQRT && is_real {
            (Operation::SquareRoot(argument), true)
        } else if symbol == Symbol::LOG && is_real {
            (Operation::Call(Function::Log, vec![argument]), false)
        } else {
            return Err(eyre!("function {symbol} may leave the real axis"));
        };
        let value = self.emit(operation);
        if is_nonnegative {
            self.nonnegative.insert(value);
        }
        Ok(Some(Rotated::new(value)))
    }

    fn finish(self) -> Result<AxisProgram> {
        let outputs = self
            .outputs
            .into_iter()
            .map(|value| value.ok_or_else(|| eyre!("program leaves an output unassigned")))
            .collect::<Result<_>>()?;
        crate::debug_tags!(#generation, #compile, #summary;
            source_instructions = self.program.instructions.len(),
            operations = self.operations.len(),
            pair_products = self.operations.iter().filter(|operation| matches!(operation, Operation::PairProduct(..))).count(),
            scaled_pairs = self.operations.iter().filter(|operation| matches!(operation, Operation::Scale { .. })).count(),
            complex_inputs = self.phases.iter().filter(|phase| **phase == InputPhase::Complex).count(),
            "Evaluator keeps real values in real arithmetic"
        );
        Ok(AxisProgram {
            input_count: self.program.input_count,
            constants: self.constants,
            constant_pairs: self.constant_pairs,
            operations: self.operations,
            outputs,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::{fs, process};

    use symbolica::evaluate::{FunctionMap, OptimizationSettings};
    use symbolica::parse;

    use crate::initialisation::test_initialise;
    use crate::integrands::process::evaluators::{
        ActiveF64Backend, GenericEvaluator, GenericEvaluatorFloat,
    };
    use crate::processes::EvaluatorSettings;
    use crate::settings::global::{FrozenCompilationMode, GammaloopCompileOptions};
    use crate::utils::hyperdual_utils::DualOrNot;

    use super::*;

    /// Kinematics `x`, `y`, a selector `s`, couplings `g` on the imaginary and
    /// `h` on the real axis, a generic complex input `c` and a squared scale `m`.
    const PARAMETERS: [(&str, InputPhase); 7] = [
        ("x", InputPhase::Real),
        ("y", InputPhase::Real),
        ("s", InputPhase::Real),
        ("g", InputPhase::Imaginary),
        ("h", InputPhase::Real),
        ("c", InputPhase::Complex),
        ("m", InputPhase::NonNegative),
    ];

    /// Expressions with every combination of axes in sums, products, powers,
    /// functions and branches.
    const EXPRESSIONS: [&str; 16] = [
        "g^2*h*x*y/(x+y)-x^3",
        "g*(x+2*y)+𝑖*x*h-3*𝑖*g^2*y",
        "g^3*x/(g*y)+g^4-g^6*h",
        "(x^2+y^2)^(1/2)*g*h^2/(1+x)",
        "c*g*x+c*h*(x-y)-y*c^2",
        "(x+𝑖*y)*(y-g)*(h+𝑖*x)+𝑖*(x+g*y)-(y+𝑖*h)",
        "𝑖*(x+g)*(y+𝑖)-𝑖*(h+g)+(2-3*𝑖)*c-𝑖*c*(x+g)",
        "-x-y-g*(x-c)-𝑖*(y+c)+3",
        "-((x+𝑖*y)*(h+g))^2*x*h-(x+g)*𝑖",
        "abs(g*𝑖)*x-(2+𝑖)*(x+g)*h",
        "(1+2*𝑖)*𝜋^2*x+𝜋*g",
        "𝑖*exp(-x^2)+cos(y)*g+sin(x*y)",
        "conj(g*x+h)*y+conj(c)",
        "g*x+y*h-g*x*h^2",
        "log((x^2+3)/m)*(x^2+m*y^2)^(-5/2)*g+m^(1/3)",
        "0",
    ];

    fn parameters() -> Vec<Atom> {
        PARAMETERS.iter().map(|(name, _)| parse!(*name)).collect()
    }

    fn phases() -> Vec<InputPhase> {
        PARAMETERS.iter().map(|(_, phase)| *phase).collect()
    }

    fn evaluator(expressions: &[&str]) -> GenericEvaluator {
        test_initialise().unwrap();
        let real: Vec<_> = phases()
            .iter()
            .positions(|phase| matches!(phase, InputPhase::Real | InputPhase::NonNegative))
            .collect();
        let mut evaluator = GenericEvaluator::new_from_raw_params_impl(
            expressions.iter().map(|source| parse!(*source)),
            &parameters(),
            &FunctionMap::default(),
            Vec::new(),
            OptimizationSettings::default(),
            None,
            &real,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        evaluator.bind_input_phases(&phases());
        evaluator
    }

    fn points() -> Vec<Vec<Complex<F<f64>>>> {
        [
            (0.37, 1.91, 1.0, -1.22, -1.22, (0.31, -0.77)),
            (5.1e2, 3.3e-3, 0.0, 0.65, 0.11, (-2.5, 1.5)),
            (2.7, 0.83, 0.0, -1.22, 1.22, (0.0, 4.0)),
            (1.6, 4.4e1, 1.0, 0.0, 0.3, (3.0, 0.0)),
        ]
        .into_iter()
        .map(|(x, y, s, g, h, c)| {
            vec![
                Complex::new_re(F(x)),
                Complex::new_re(F(y)),
                Complex::new_re(F(s)),
                Complex::new(F(0.0), F(g)),
                Complex::new_re(F(h)),
                Complex::new(F(c.0), F(c.1)),
                Complex::new_re(F(2.3)),
            ]
        })
        .collect()
    }

    fn values(evaluator: &mut GenericEvaluator, point: &[Complex<F<f64>>]) -> Vec<Complex<F<f64>>> {
        f64::get_evaluator(evaluator)(point)
            .into_iter()
            .map(|value| match value {
                DualOrNot::NonDual(value) => value,
                DualOrNot::Dual(_) => panic!("expected scalar outputs"),
            })
            .collect()
    }

    fn assert_agreement(actual: &[Complex<F<f64>>], expected: &[Complex<F<f64>>], label: &str) {
        for (index, (actual, expected)) in actual.iter().zip_eq(expected).enumerate() {
            let scale = expected.re.0.hypot(expected.im.0);
            let difference = (actual.re.0 - expected.re.0).hypot(actual.im.0 - expected.im.0);
            assert!(
                difference <= 1e-13 * scale,
                "{label}, output {index}: {actual} instead of {expected}"
            );
        }
    }

    /// Compile `evaluator` natively and compare it with the interpreter.
    fn assert_compiled_agreement(mut evaluator: GenericEvaluator, name: &str) {
        let expected: Vec<_> = points()
            .iter()
            .map(|point| values(&mut evaluator, point))
            .collect();
        let directory = std::env::temp_dir().join(format!("gammaloop-{name}-{}", process::id()));
        fs::create_dir_all(&directory).unwrap();
        let mode =
            FrozenCompilationMode::Assembly(GammaloopCompileOptions::default().options_snapshot());
        evaluator
            .compile_external(
                directory.join("program.cpp"),
                name,
                directory.join("program.so"),
                &mode,
            )
            .unwrap();
        // A stored library is loaded without knowing how it was generated.
        evaluator.activate_eager();
        evaluator
            .activate_external_from_artifact(ActiveF64Backend::Assembly)
            .unwrap();
        for (point, expected) in points().iter().zip(&expected) {
            assert_agreement(&values(&mut evaluator, point), expected, name);
        }
        fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn native_code_matches_complex_arithmetic() {
        let evaluator = evaluator(&EXPRESSIONS);
        assert!(evaluator.axis_program().is_some());
        assert_compiled_agreement(evaluator, "axis_program");
    }

    /// More live values than registers, on both axes and off them.
    #[test]
    fn spilled_values_keep_their_value() {
        let terms = (1..40).map(|n| format!("(x+{n}*y+{n}*g*h)*(y+h^2/{n}+𝑖*x*{n})"));
        let factors = (1..40).map(|n| format!("(x*{n}+y)^2*(𝑖*y+{n}*h*x*(g+x))"));
        let sum = terms.clone().chain(factors.clone()).join("+");
        let nested = terms
            .zip(factors)
            .fold("c".to_owned(), |nested, (term, factor)| {
                format!("({nested}*𝑖/1000+{term})*(x+y)+{factor}/(x+3*y)")
            });
        let evaluator = evaluator(&[&sum, &nested]);
        let program = evaluator.axis_program().unwrap();
        assert!(program.operations.len() > 200);
        assert_compiled_agreement(evaluator, "axis_program_spills");
    }

    /// Products of values on the axes never involve a pair.
    #[test]
    fn axis_values_are_scalars() {
        let evaluator = evaluator(&["g^2*h*x*y/(x+y)-x^3", "g*x*y*h+g*x"]);
        let program = evaluator.axis_program().unwrap();
        assert!(
            program
                .operations
                .iter()
                .flat_map(Operation::operands)
                .all(|operand| !operand.is_pair())
        );
        let axes = program
            .outputs
            .iter()
            .map(|output| output.unwrap().turns % 2);
        assert_eq!(axes.collect_vec(), [0, 1]);
    }

    #[test]
    fn programs_which_cannot_be_followed_stay_complex() {
        let reject = |expression: &str| {
            let evaluator = evaluator(&[expression]);
            AxisProgram::new(&evaluator.f64_eager.export_instructions(), &phases())
                .unwrap_err()
                .to_string()
        };
        for (expression, reason) in [
            ("log(x-y)", "may leave the real axis"),
            ("log(-x^2)", "may leave the real axis"),
            ("x^y", "non-integer power"),
            ("exp(g)", "of a complex value"),
            ("1/(x+c)", "of a complex value"),
            ("if(s,x,y)", "branches"),
        ] {
            let error = reject(expression);
            assert!(error.contains(reason), "{expression}: {error}");
        }
        // The complex program serves these, as it does without known axes.
        assert_compiled_agreement(evaluator(&["exp(g)*c/(x+c)"]), "complex_fallback");
        let mut unbound = evaluator(&["g*x+c"]);
        unbound.input_phases.invalidate();
        assert!(unbound.axis_program().is_none());
        assert_compiled_agreement(unbound, "unbound_axes");
    }

    /// An evaluator generated without real parameters does not assume that the
    /// argument of a root is non-negative, so this must follow from its form.
    #[test]
    fn roots_need_a_provably_non_negative_argument() {
        test_initialise().unwrap();
        let program = |source: &str| {
            let root = GenericEvaluator::new_from_raw_params(
                [parse!(source)],
                &parameters(),
                &FunctionMap::default(),
                Vec::new(),
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            AxisProgram::new(&root.f64_eager.export_instructions(), &phases())
        };
        for real in [
            "(x^2+y^2)^(1/2)",
            "(2*x^4/m+h^2*y^2)^(1/2)",
            "log(exp(x)+m)",
        ] {
            assert!(program(real).is_ok(), "{real}");
        }
        for open in [
            "(x-y)^(1/2)",
            "(x^2-y^2)^(1/2)",
            "(x*y+1)^(1/2)",
            "log(-m)",
            "(x^3)^(1/2)",
        ] {
            assert!(program(open).is_err(), "{open}");
        }
    }

    #[test]
    fn expression_axes_follow_from_their_factors() {
        test_initialise().unwrap();
        let known: HashMap<_, _> = parameters().into_iter().zip(phases()).collect();
        for (source, expected) in [
            ("-x*y^2/3", InputPhase::Real),
            ("2/3*𝑖*x", InputPhase::Imaginary),
            ("(1/2)^(1/2)*𝑖*x*y^(-1)", InputPhase::Imaginary),
            ("g^2*x+y", InputPhase::Real),
            ("g^(-3)*x+𝑖*y", InputPhase::Imaginary),
            ("g*𝑖*(x+y)", InputPhase::Real),
            ("x+𝑖*y", InputPhase::Complex),
            ("(1+𝑖)*x", InputPhase::Complex),
            ("c*x", InputPhase::Complex),
            ("conj(c)*𝑖", InputPhase::Complex),
            ("unknown_symbol*x", InputPhase::Complex),
            ("unknown_function(x)", InputPhase::Complex),
            ("log(x)", InputPhase::Complex),
            ("g^(1/2)", InputPhase::Complex),
        ] {
            assert_eq!(
                InputPhase::of_expression(parse!(source).as_view(), &known),
                expected,
                "{source}"
            );
        }
    }
}
