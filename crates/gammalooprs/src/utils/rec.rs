//! A number that computes in binary64 and writes every operation to a tape.
//!
//! The integrand is generic in its number type. One evaluation with [`Rec`] at a point gives the complete list of
//! operations behind the result, which `integrands::process::replay` runs for blocks of other points with the same
//! existing thresholds. Constants are folded, products with zero and one vanish, and equal operations are stored once.
//!
//! Inputs are the loop momenta and the centers of the counterterm rays. A radial root is recorded as one operation
//! with its own short list for the function and its derivative. Every comparison of recorded numbers is kept as a guard:
//! a point for which a guard has another outcome needs another tape.
use super::*;
use crate::integrands::process::GenericEvaluator;
use crate::integrands::process::evaluators::block::BlockProgram;
use crate::observables::AdditionalWeightKey;
use std::cell::Cell;
use std::sync::Arc;
use symbolica::evaluate::ExpressionEvaluator;

pub(crate) const CONST: u32 = u32::MAX;

#[derive(Clone, Copy)]
pub struct Rec {
    pub(crate) v: f64,
    /// node of the tape, or `CONST`
    pub(crate) id: u32,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
#[repr(u8)]
pub(crate) enum Op {
    /// `a`: number of the input
    Input,
    /// `a`: index in `constants`
    Const,
    Add,
    Sub,
    Mul,
    Div,
    Neg,
    Sqrt,
    Exp,
    Log,
    Sin,
    Cos,
    Tan,
    Abs,
    Atan2,
    Powf,
    Asin,
    Acos,
    Sinh,
    Cosh,
    Tanh,
    Floor,
    /// entry `a` of `selects`
    Select,
    /// solution of radial root `a`
    Root,
    /// variable of the function whose root is searched
    RootVariable,
    /// output `b` of call `a`; the imaginary part has bit 31 of `b` set
    Output,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Node {
    pub(crate) op: Op,
    pub(crate) a: u32,
    pub(crate) b: u32,
}

/// `f(x) = 0` with `f`, `f'` given by the nodes `first..last`, which use `variable`.
#[derive(Clone, Debug)]
pub(crate) struct RootRecord {
    pub(crate) variable: u32,
    pub(crate) first: u32,
    pub(crate) last: u32,
    pub(crate) value: u32,
    pub(crate) slope: u32,
    pub(crate) guess: u32,
}

#[derive(Clone)]
pub(crate) struct CallRecord {
    pub(crate) program: Arc<ExpressionEvaluator<Complex<F<f64>>>>,
    /// the same instructions with double-double coefficients
    pub(crate) precise: Arc<ExpressionEvaluator<Complex<F<f128>>>>,
    pub(crate) block: Option<Arc<BlockProgram>>,
    /// real and imaginary part of every parameter
    pub(crate) inputs: Vec<(u32, u32)>,
    pub(crate) outputs: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Guard {
    pub(crate) a: u32,
    pub(crate) b: u32,
    pub(crate) ordering: Option<Ordering>,
}

/// The event of one cut: every operand is a node of the tape.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct EventRecord {
    pub(crate) cut: usize,
    pub(crate) pdgs: Vec<isize>,
    /// energy and spatial momentum of every outgoing particle
    pub(crate) momenta: Vec<[u32; 4]>,
    /// weight of the event, then those of `AdditionalWeightKey::ObservableDerivative`
    pub(crate) weights: Vec<u32>,
}

#[derive(Default, Clone)]
pub(crate) struct Tape {
    pub(crate) nodes: Vec<Node>,
    pub(crate) values: Vec<f64>,
    pub(crate) constants: Vec<f64>,
    pub(crate) roots: Vec<RootRecord>,
    pub(crate) calls: Vec<CallRecord>,
    pub(crate) guards: Vec<Guard>,
    /// `[condition, value, other]`: `value` where the condition is positive
    pub(crate) selects: Vec<[u32; 3]>,
    pub(crate) input_count: usize,
    /// events of all cuts of the point
    pub(crate) events: Vec<EventRecord>,
    seen: ahash::HashMap<Node, u32>,
    constant_nodes: ahash::HashMap<u64, u32>,
    call_nodes: ahash::HashMap<(usize, Vec<(u32, u32)>), usize>,
    guard_seen: ahash::HashSet<(u32, u32)>,
    /// binary64 patterns of registered inputs (centers), looked up by [`FloatLike::from_f64_exact_binary`]
    registered: ahash::HashMap<u64, u32>,
    /// reason why this evaluation cannot be replayed
    pub(crate) failure: Option<String>,
    /// with `GL55_TAPE_TRACE=1`, the functions around every comparison
    pub(crate) guard_origins: Vec<String>,
}

fn origin() -> String {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if !*ON.get_or_init(|| std::env::var("GL55_TAPE_TRACE").is_ok_and(|v| v == "1")) {
        return String::new();
    }
    let trace = std::backtrace::Backtrace::force_capture().to_string();
    trace
        .lines()
        .filter(|l| l.contains("gammalooprs") && !l.trim_start().starts_with("at "))
        .map(|l| l.split_once(':').map_or(l, |x| x.1).trim().replace("gammalooprs::", "").replace("utils::rec::Rec", "Rec"))
        .filter(|l| !l.starts_with("utils::rec::") && !l.starts_with("<Rec") && !l.contains("with_borrow_mut") && !l.starts_with("<&Rec"))
        .take(5)
        .collect::<Vec<_>>()
        .join(" < ")
}

thread_local! {
    static TAPE: RefCell<Option<Box<Tape>>> = const { RefCell::new(None) };
    static PAUSED: Cell<bool> = const { Cell::new(false) };
    static UNGUARDED: Cell<bool> = const { Cell::new(false) };
}

fn with_tape<X>(f: impl FnOnce(&mut Tape) -> X) -> Option<X> {
    if PAUSED.get() {
        return None;
    }
    TAPE.with_borrow_mut(|tape| tape.as_deref_mut().map(f))
}

impl Tape {
    /// Values of the inputs at the recorded point.
    pub(crate) fn input_values(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.input_count];
        for (node, value) in self.nodes.iter().zip(&self.values) {
            if node.op == Op::Input {
                out[node.a as usize] = *value;
            }
        }
        out
    }

    fn push(&mut self, node: Node, value: f64) -> u32 {
        if let Some(&id) = self.seen.get(&node) {
            return id;
        }
        let id = self.nodes.len() as u32;
        self.nodes.push(node);
        self.values.push(value);
        self.seen.insert(node, id);
        id
    }
    pub(crate) fn operand(&mut self, x: Rec) -> u32 {
        if x.id != CONST {
            return x.id;
        }
        let bits = x.v.to_bits();
        if let Some(&id) = self.constant_nodes.get(&bits) {
            return id;
        }
        self.constants.push(x.v);
        let node = Node { op: Op::Const, a: self.constants.len() as u32 - 1, b: 0 };
        let id = self.push(node, x.v);
        self.constant_nodes.insert(bits, id);
        id
    }
    fn input(&mut self, value: f64) -> Rec {
        let node = Node { op: Op::Input, a: self.input_count as u32, b: 0 };
        self.input_count += 1;
        Rec { v: value, id: self.push(node, value) }
    }
}

/// Start a tape on this thread.
pub(crate) fn start() {
    PAUSED.set(false);
    TAPE.set(Some(Box::default()));
}
/// Take the tape of this thread.
pub(crate) fn finish() -> Option<Box<Tape>> {
    TAPE.take()
}
/// A new input with this value.
pub(crate) fn input(value: f64) -> Rec {
    with_tape(|tape| tape.input(value)).expect("inputs belong to an active tape")
}
/// Declare values which enter the evaluation through `from_f64_exact_binary` as inputs. They must differ, because the
/// evaluation finds them by their values.
pub(crate) fn register(values: &[f64]) {
    with_tape(|tape| {
        for &value in values {
            let x = tape.input(value);
            // Zero is a frequent constant; such a component stays constant and is checked by the caller.
            if value != 0.0 && tape.registered.insert(value.to_bits(), x.id).is_some() {
                tape.failure.get_or_insert_with(|| "two inputs have the same value".to_string());
            }
        }
    });
}
pub(crate) fn fail(reason: &str) {
    with_tape(|tape| {
        tape.failure.get_or_insert_with(|| reason.to_string());
    });
}

impl Rec {
    pub(crate) const fn constant(v: f64) -> Self {
        Self { v, id: CONST }
    }
    fn unary(self, op: Op, v: f64) -> Self {
        if self.id == CONST {
            return Self::constant(v);
        }
        let id = with_tape(|tape| tape.push(Node { op, a: self.id, b: 0 }, v)).unwrap_or(CONST);
        Self { v, id }
    }
    fn binary(self, op: Op, other: Self, v: f64) -> Self {
        if self.id == CONST && other.id == CONST {
            return Self::constant(v);
        }
        // Algebra with exact zeros and ones of the generic code (dual numbers, external momenta).
        let (x, y) = (self.id == CONST, other.id == CONST);
        match op {
            Op::Add if x && self.v == 0.0 => return other,
            Op::Add | Op::Sub if y && other.v == 0.0 => return self,
            Op::Sub if x && self.v == 0.0 => return other.unary(Op::Neg, v),
            Op::Mul if (x && self.v == 0.0) || (y && other.v == 0.0) => return Self::constant(0.0),
            Op::Mul if x && self.v == 1.0 => return other,
            Op::Mul | Op::Div if y && other.v == 1.0 => return self,
            Op::Mul if x && self.v == -1.0 => return other.unary(Op::Neg, v),
            Op::Mul | Op::Div if y && other.v == -1.0 => return self.unary(Op::Neg, v),
            Op::Div if x && self.v == 0.0 => return Self::constant(0.0),
            _ => {}
        }
        let id = with_tape(|tape| {
            let (mut a, mut b) = (tape.operand(self), tape.operand(other));
            if matches!(op, Op::Add | Op::Mul) && b < a {
                std::mem::swap(&mut a, &mut b);
            }
            tape.push(Node { op, a, b }, v)
        })
        .unwrap_or(CONST);
        Self { v, id }
    }
    fn power(self, e: u64) -> Self {
        if e == 0 {
            return Self::constant(1.0);
        }
        let (mut base, mut result, mut e) = (self, None::<Self>, e);
        loop {
            if e & 1 == 1 {
                result = Some(result.map_or(base, |r| r * base));
            }
            e >>= 1;
            if e == 0 {
                return result.unwrap();
            }
            base = base * base;
        }
    }
    fn compare(&self, other: &Self) -> Option<Ordering> {
        let ordering = self.v.partial_cmp(&other.v);
        if (self.id != CONST || other.id != CONST) && self.id != other.id && !UNGUARDED.get() {
            with_tape(|tape| {
                let (a, b) = (tape.operand(*self), tape.operand(*other));
                if tape.guard_seen.insert((a, b)) {
                    tape.guards.push(Guard { a, b, ordering });
                    tape.guard_origins.push(origin());
                }
            });
        }
        ordering
    }
}

/// Record one radial root search. `solve` runs the generic solver without recording and returns the solution, the
/// value and the slope there; `f` is the function with its derivative.
pub(crate) fn root(
    guess: Rec,
    solve: impl FnOnce() -> Option<f64>,
    f: impl Fn(Rec) -> (Rec, Rec),
) -> Option<(Rec, Rec, Rec)> {
    let was_paused = PAUSED.replace(true);
    let solution = solve();
    PAUSED.set(was_paused);
    let solution = solution?;
    let id = with_tape(|tape| {
        let guess = tape.operand(guess);
        let node = Node { op: Op::RootVariable, a: tape.roots.len() as u32, b: 0 };
        let variable = tape.push(node, solution);
        let first = tape.nodes.len() as u32;
        tape.roots.push(RootRecord { variable, first, last: first, value: 0, slope: 0, guess });
        (tape.roots.len() - 1, variable)
    });
    let Some((index, variable)) = id else {
        let x = Rec::constant(solution);
        let (value, slope) = f(x);
        return Some((x, value, slope));
    };
    let (value, slope) = f(Rec { v: solution, id: variable });
    let id = with_tape(|tape| {
        let (value, slope) = (tape.operand(value), tape.operand(slope));
        let last = tape.nodes.len() as u32;
        let record = &mut tape.roots[index];
        (record.value, record.slope, record.last) = (value, slope, last);
        tape.push(Node { op: Op::Root, a: index as u32, b: 0 }, solution)
    })
    .unwrap();
    // Outside the search the function is recorded again at the solution itself.
    let x = Rec { v: solution, id };
    let (value, slope) = f(x);
    Some((x, value, slope))
}

/// Record one call of a program with its outputs.
pub(crate) fn call(
    evaluator: &mut GenericEvaluator,
    params: &[Complex<F<Rec>>],
    outputs: usize,
) -> Vec<Complex<F<Rec>>> {
    let numbers: Vec<Complex<F<f64>>> = params.iter().map(|p| Complex::new(F(p.re.0.v), F(p.im.0.v))).collect();
    let mut out = vec![Complex::new(F(0.0), F(0.0)); outputs];
    evaluator.f64_eager.evaluate(&numbers, &mut out);
    let program = evaluator.f64_eager.program();
    let precise = evaluator.f128.program();
    let block = evaluator.block.get(&program, &numbers);
    // Outputs which are real for every point, such as threshold multipliers.
    let real: Vec<bool> = out
        .iter()
        .enumerate()
        .map(|(i, z)| z.im.0 == 0.0 && (z.re.0 != 0.0 || block.as_ref().is_some_and(|b| b.is_real(i))))
        .collect();
    let first = with_tape(|tape| {
        let inputs: Vec<(u32, u32)> = params.iter().map(|p| (tape.operand(p.re.0), tape.operand(p.im.0))).collect();
        let key = (Arc::as_ptr(&program) as usize, inputs);
        if let Some(&index) = tape.call_nodes.get(&key) {
            return index;
        }
        let index = tape.calls.len();
        tape.calls.push(CallRecord { program, precise, block, inputs: key.1.clone(), outputs });
        tape.call_nodes.insert(key, index);
        index
    });
    out.iter()
        .enumerate()
        .map(|(i, z)| {
            let Some(call) = first else {
                return Complex::new(F(Rec::constant(z.re.0)), F(Rec::constant(z.im.0)));
            };
            with_tape(|tape| {
                let re = tape.push(Node { op: Op::Output, a: call as u32, b: i as u32 }, z.re.0);
                let im = if real[i] {
                    Rec::constant(0.0)
                } else {
                    let node = Node { op: Op::Output, a: call as u32, b: i as u32 | 1 << 31 };
                    Rec { v: z.im.0, id: tape.push(node, z.im.0) }
                };
                Complex::new(F(Rec { v: z.re.0, id: re }), F(im))
            })
            .unwrap()
        })
        .collect()
}

impl Default for Rec {
    fn default() -> Self {
        Self::constant(0.0)
    }
}
impl Debug for Rec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        Debug::fmt(&self.v, f)
    }
}
impl Display for Rec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        Display::fmt(&self.v, f)
    }
}
impl std::fmt::LowerExp for Rec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::LowerExp::fmt(&self.v, f)
    }
}
impl Serialize for Rec {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.v.serialize(serializer)
    }
}
impl PartialEq for Rec {
    /// Recorded numbers are equal only as the same node: equality by accident must not change the list of operations.
    fn eq(&self, other: &Self) -> bool {
        if self.id == CONST && other.id == CONST { self.v == other.v } else { self.id == other.id }
    }
}
impl PartialOrd for Rec {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.compare(other)
    }
}

macro_rules! arithmetic {
    ($($trait:ident $method:ident $assign:ident $assign_method:ident $op:expr, $sign:tt;)*) => {$(
        impl $trait for Rec {
            type Output = Rec;
            fn $method(self, other: Rec) -> Rec { self.binary($op, other, self.v $sign other.v) }
        }
        impl $trait<&Rec> for Rec {
            type Output = Rec;
            fn $method(self, other: &Rec) -> Rec { $trait::$method(self, *other) }
        }
        impl $trait<Rec> for &Rec {
            type Output = Rec;
            fn $method(self, other: Rec) -> Rec { $trait::$method(*self, other) }
        }
        impl $trait<&Rec> for &Rec {
            type Output = Rec;
            fn $method(self, other: &Rec) -> Rec { $trait::$method(*self, *other) }
        }
        impl $assign for Rec {
            fn $assign_method(&mut self, other: Rec) { *self = $trait::$method(*self, other); }
        }
        impl $assign<&Rec> for Rec {
            fn $assign_method(&mut self, other: &Rec) { *self = $trait::$method(*self, *other); }
        }
    )*};
}
arithmetic! {
    Add add AddAssign add_assign Op::Add, +;
    Sub sub SubAssign sub_assign Op::Sub, -;
    Mul mul MulAssign mul_assign Op::Mul, *;
    Div div DivAssign div_assign Op::Div, /;
}
impl Neg for Rec {
    type Output = Rec;
    fn neg(self) -> Rec {
        self.unary(Op::Neg, -self.v)
    }
}
impl Neg for &Rec {
    type Output = Rec;
    fn neg(self) -> Rec {
        self.unary(Op::Neg, -self.v)
    }
}
impl Rem<&Rec> for &Rec {
    type Output = Rec;
    fn rem(self, other: &Rec) -> Rec {
        if self.id != CONST || other.id != CONST {
            fail("remainder of recorded numbers");
        }
        Rec::constant(self.v % other.v)
    }
}

impl From<Rec> for SymbolicaFloat {
    fn from(value: Rec) -> Self {
        value.v.into()
    }
}
impl From<&Rec> for SymbolicaFloat {
    fn from(value: &Rec) -> Self {
        value.v.into()
    }
}
impl RefZero for Rec {
    fn ref_zero(&self) -> Self {
        Self::constant(0.0)
    }
}
impl RefOne for Rec {
    fn ref_one(&self) -> Self {
        Self::constant(1.0)
    }
}
impl R for Rec {}

impl SymFloatLike for Rec {
    fn set_precision(&mut self, _precision: u32) {}
    fn needs_rescaling(&self) -> bool {
        false
    }
    fn set_from(&mut self, other: &Self) {
        *self = *other;
    }
    fn mul_add(&self, a: &Self, b: &Self) -> Self {
        *self * *a + *b
    }
    fn is_fully_zero(&self) -> bool {
        SingleFloat::is_zero(self)
    }
    fn from_i64(&self, a: i64) -> Self {
        Self::constant(a as f64)
    }
    fn from_usize(&self, a: usize) -> Self {
        Self::constant(a as f64)
    }
    fn get_precision(&self) -> u32 {
        53
    }
    fn zero(&self) -> Self {
        Self::constant(0.0)
    }
    fn one(&self) -> Self {
        Self::constant(1.0)
    }
    fn new_zero() -> Self {
        Self::constant(0.0)
    }
    fn inv(&self) -> Self {
        Self::constant(1.0) / *self
    }
    fn pow(&self, e: u64) -> Self {
        self.power(e)
    }
    fn sample_unit<G: Rng + ?Sized>(&self, rng: &mut G) -> Self {
        Self::constant(self.v.sample_unit(rng))
    }
    fn neg(&self) -> Self {
        -*self
    }
    fn get_epsilon(&self) -> f64 {
        f64::EPSILON
    }
    fn fixed_precision(&self) -> bool {
        true
    }
}
impl Conjugate for Rec {
    fn conjugate(&self) -> Self {
        *self
    }
}
impl SingleFloat for Rec {
    fn is_finite(&self) -> bool {
        self.v.is_finite()
    }
    fn is_one(&self) -> bool {
        self.id == CONST && self.v == 1.0
    }
    fn is_zero(&self) -> bool {
        // A recorded number is zero only by accident (a momentum along an axis), other points are not.
        self.id == CONST && self.v == 0.0
    }
    fn from_rational(&self, rat: &Rational) -> Self {
        Self::constant(self.v.from_rational(rat))
    }
}
impl RealLike for Rec {
    fn absolute_magnitude(&self) -> Magnitude {
        self.v.absolute_magnitude()
    }
    fn to_f64(&self) -> f64 {
        self.v
    }
    fn round_to_nearest_integer(&self) -> Integer {
        self.v.round_to_nearest_integer()
    }
    fn to_usize_clamped(&self) -> usize {
        self.v.to_usize_clamped()
    }
}
macro_rules! unary {
    ($($name:ident $op:expr;)*) => {$(
        fn $name(&self) -> Self { self.unary($op, f64::$name(self.v)) }
    )*};
}
impl Real for Rec {
    fn i(&self) -> Option<Self> {
        None
    }
    // Required by the deprecated trait item; prefer Conjugate::conjugate.
    fn conj(&self) -> Self {
        *self
    }
    fn pi(&self) -> Self {
        Self::constant(std::f64::consts::PI)
    }
    fn e(&self) -> Self {
        Self::constant(std::f64::consts::E)
    }
    fn euler(&self) -> Self {
        Self::constant(self.v.euler())
    }
    fn phi(&self) -> Self {
        Self::constant(self.v.phi())
    }
    fn atan2(&self, x: &Self) -> Self {
        self.binary(Op::Atan2, *x, f64::atan2(self.v, x.v))
    }
    fn powf(&self, e: &Self) -> Self {
        self.binary(Op::Powf, *e, f64::powf(self.v, e.v))
    }
    fn log(&self) -> Self {
        self.unary(Op::Log, f64::ln(self.v))
    }
    fn norm(&self) -> Self {
        self.unary(Op::Abs, f64::abs(self.v))
    }
    unary! {
        sqrt Op::Sqrt;
        exp Op::Exp;
        sin Op::Sin;
        cos Op::Cos;
        tan Op::Tan;
        asin Op::Asin;
        acos Op::Acos;
        sinh Op::Sinh;
        cosh Op::Cosh;
        tanh Op::Tanh;
    }
    fn asinh(&self) -> Self {
        fail("asinh");
        Self::constant(f64::asinh(self.v))
    }
    fn acosh(&self) -> Self {
        fail("acosh");
        Self::constant(f64::acosh(self.v))
    }
    fn atanh(&self) -> Self {
        fail("atanh");
        Self::constant(f64::atanh(self.v))
    }
}
impl PrecisionUpgradable for Rec {
    type Higher = f128;
    type Lower = f64;
    fn higher(&self) -> f128 {
        f128::from_f64(self.v)
    }
    fn lower(&self) -> f64 {
        self.v
    }
}
impl FixedPrecision for Rec {
    const BINARY_PRECISION: usize = 53;
}

impl FloatLike for Rec {
    fn mpfr_enclosure(&self, precision: u32) -> (Float, Float) {
        self.v.mpfr_enclosure(precision)
    }
    fn PI(&self) -> Self {
        Self::constant(std::f64::consts::PI)
    }
    fn E(&self) -> Self {
        Self::constant(std::f64::consts::E)
    }
    fn TAU(&self) -> Self {
        Self::constant(std::f64::consts::TAU)
    }
    fn SQRT_2(&self) -> Self {
        Self::constant(std::f64::consts::SQRT_2)
    }
    fn SQRT_2_HALF(&self) -> Self {
        Self::constant(std::f64::consts::SQRT_2 / 2.0)
    }
    fn PIHALF(&self) -> Self {
        Self::constant(std::f64::consts::PI / 2.0)
    }
    fn FRAC_1_PI(&self) -> Self {
        Self::constant(std::f64::consts::FRAC_1_PI)
    }
    fn from_f64(x: f64) -> Self {
        Self::constant(x)
    }
    fn from_f64_exact_binary(x: f64) -> Self {
        let id = with_tape(|tape| tape.registered.get(&x.to_bits()).copied()).flatten().unwrap_or(CONST);
        Self { v: x, id }
    }
    fn from_arb(value: &ArbPrec) -> Self {
        Self::constant(value.float.to_f64())
    }
    fn sampling_precision() -> SamplingPrecision {
        SamplingPrecision::Double
    }
    fn sampling_bridge_cache(
        _setup: &LmbMultiChannelingSetup,
    ) -> &RuntimeCache<std::result::Result<SamplingChannelBridge<Self>, SamplingEvaluationError>> {
        unreachable!("recorded evaluations start from momenta")
    }
    fn sampling_bridge_cache_mut(
        _setup: &mut LmbMultiChannelingSetup,
    ) -> &mut RuntimeCache<std::result::Result<SamplingChannelBridge<Self>, SamplingEvaluationError>> {
        unreachable!("recorded evaluations start from momenta")
    }
    fn into_f64(&self) -> f64 {
        self.v
    }
    fn is_nan(&self) -> bool {
        self.v.is_nan()
    }
    fn is_infinite(&self) -> bool {
        self.v.is_infinite()
    }
    fn floor(&self) -> Self {
        self.unary(Op::Floor, f64::floor(self.v))
    }
    fn epsilon(&self) -> Self {
        Self::constant(f64::EPSILON)
    }
    fn rem_euclid(&self, rhs: &Self) -> Self {
        fail("rem_euclid");
        Self::constant(f64::rem_euclid(self.v, rhs.v))
    }
    fn try_extract_externals_from_cache(
        _externals: &Externals,
    ) -> Option<&TiVec<ExternalIndex, FourMomentum<F<Self>>>> {
        None
    }
    const RECORDING: bool = true;
    fn vanishes(x: &F<Self>) -> bool {
        if x.0.id == CONST || x.0.v != 0.0 {
            return x.0.v == 0.0;
        }
        with_tape(|tape| {
            let (a, b) = (tape.operand(x.0), tape.operand(Self::constant(0.0)));
            if tape.guard_seen.insert((a, b)) {
                tape.guards.push(Guard { a, b, ordering: Some(Ordering::Equal) });
                tape.guard_origins.push(origin());
            }
        });
        true
    }
    fn unguarded<X>(f: impl FnOnce() -> X) -> X {
        let before = UNGUARDED.replace(true);
        let x = f();
        UNGUARDED.set(before);
        x
    }
    fn select_positive(condition: &F<Self>, value: F<Self>, other: F<Self>) -> F<Self> {
        let v = if condition.0.v > 0.0 { value.0.v } else { other.0.v };
        if condition.0.id == CONST {
            return if condition.0.v > 0.0 { value } else { other };
        }
        let id = with_tape(|tape| {
            let operands = [condition.0, value.0, other.0].map(|x| tape.operand(x));
            let index = tape.selects.iter().position(|x| *x == operands).unwrap_or_else(|| {
                tape.selects.push(operands);
                tape.selects.len() - 1
            });
            tape.push(Node { op: Op::Select, a: index as u32, b: 0 }, v)
        });
        F(Self { v, id: id.unwrap_or(CONST) })
    }
    fn record_event(event: &crate::observables::GenericEvent<Self>) {
        with_tape(|tape| {
            let outgoing = &event.kinematic_configuration.1;
            let momenta = outgoing
                .iter()
                .map(|p| [&p.temporal.value, &p.spatial.px, &p.spatial.py, &p.spatial.pz].map(|x| tape.operand(x.0)))
                .collect();
            let derivatives = event.additional_weights.weights.iter().filter_map(|(key, weight)| {
                matches!(key, AdditionalWeightKey::ObservableDerivative { .. }).then_some(weight)
            });
            let weights = std::iter::once(&event.weight).chain(derivatives).map(|w| tape.operand(w.re.0)).collect();
            let pdgs = event.cut_info.particle_pdgs.1.to_vec();
            tape.events.push(EventRecord { cut: event.cut_info.cut_id, pdgs, momenta, weights });
        });
    }
    fn record_root(
        guess: &F<Self>,
        solve: &mut dyn FnMut() -> Option<F<Self>>,
        f: &dyn Fn(&F<Self>) -> (F<Self>, F<Self>),
    ) -> Option<Option<(F<Self>, F<Self>, F<Self>)>> {
        Some(
            root(guess.0, || solve().map(|x| x.0.v), |x| {
                let (value, slope) = f(&F(x));
                (value.0, slope.0)
            })
            .map(|(x, value, slope)| (F(x), F(value), F(slope))),
        )
    }
}
