//! The second, independent decider of zeros: the partner of `gammalooprs::uv::exact_zero` on the groups of terms
//! that the module finds to be exactly zero.
//!
//! It shares no code with `gammalooprs::uv::exact_zero` (the first decider): it reads the canonical TEXT of a sum
//! (`Atom::to_canonical_string`, the form in which the removed groups are logged) with its own parser and its own
//! tables, and decides it in characteristic zero (exact Gaussian rationals with checked `i128` arithmetic; no prime
//! field, no numeric sampling).
//!
//! # The typed grammar (the only admitted input)
//!
//! A sum of terms (top-level `+`); a term is a product (top-level `*`) of
//! - exact Gaussian rationals (Symbolica's canonical print: `3/190`, `-2`, `(-𝑖/770)`, `(3-2𝑖/3)`; a mixed number
//!   only in its brackets);
//! - the DECLARED commuting scalars ([`COUPLINGS`] with a positive integer power, `𝜋` with a non-zero integer power,
//!   the two declared logarithms [`LOGARITHMS`] with a positive integer power, [`ZETA3`] with a positive integer
//!   power, the two factors of a constant of massive integrals, [`ROOT3`] and [`POLYLOG`] (rule E8 below), each with a
//!   positive integer power, [`GENERATIONS`] with a positive integer power) and the row labels [`ROW_LABEL`] (rule E9
//!   below): nothing else is a scalar (no other `zeta(n)`, no other root, no other word of `HI`, no other name of the
//!   model);
//! - at most [`MAX_EPSILONS`] written Levi-Civita tensors [`EPS`] (`epsilon^{0123} = +1`, upper indices) whose four
//!   slots are barred dummies `mink(4, d_N)` or external full slots `mink(dim, hedge(n,1))` (a full dummy is refused,
//!   never projected);
//! - [`PIBAR`] `PiBar(mink(dim, hedge(n,1)), mink(4, d_N))`, the other carrier of an external full slot (component
//!   `eta^{mm}` on the barred diagonal, zero elsewhere), one per external slot it carries;
//! - external momenta [`MOMENTUM`] `P(n, mink(4, d_N))` (`n` a canonical decimal below [`MAX_LABEL`], the slot a barred
//!   dummy; a full momentum slot is refused, never projected): their barred components `p_n^a` are independent
//!   commuting formal variables, never numbers;
//! - in a slot of a written epsilon, and nowhere else, also a barred momentum without a label, `P(n, mink(4))` (the
//!   engine's short form of a contraction, rule E7 below);
//! - barred gamma matrices [`GAMMA`] `gamma(bis(4,a), bis(4,b), mink(4, d_N))` and the projectors [`PROJM`],
//!   [`PROJP`] `proj(bis(4,a), bis(4,b))` (`(1 -+ gamma5)/2`, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`), chained
//!   by their spinor labels into ONE directed open line from one external spinor label to another.
//!
//! Validated before anything is summed: exact qualified heads and arities; dimensions (`4` barred, `dim` full;
//! spinor slots `bis(4, .)`); legal label constructors (`hedge(n,1)` external, `d_N` dummy) and ranges; full input
//! consumption; zero to [`MAX_EXTERNALS`] external Lorentz slots per term, each full and used exactly once, on an
//! epsilon or as the first slot of a `PiBar` (never on a gamma or a momentum); every Lorentz dummy exactly twice and
//! barred; no label in two spaces; one open spinor line with every spinor dummy once in and once out (no branch, no
//! closed line, no second line); the same free signature (the sorted external Lorentz labels, the two spinor ends)
//! in every term.
//!
//! # Rule E7: a momentum in a slot of an epsilon
//!
//! `epsilon(.., P(n, mink(4)), ..)` is read as `epsilon(.., mink(4, d), ..) P(n, mink(4, d))` with a new barred dummy
//! `d`, one for each such momentum. The momentum gives its place to `d` and no slot moves, so there is no sign. Both
//! sides are the one sum `sum_a eta_aa epsilon^{..a..} p_n^a` over the four barred values: the left side is the
//! notation of the right one. Nothing is projected, since the momentum is written with the barred dimension 4. The new
//! dummies are numbered from [`MAX_LABEL`] on. Every label of a text is below it ([`SecondRefusal::Label`] otherwise),
//! so a new dummy is never one that the term uses. They count in [`MAX_DUMMIES`], [`MAX_ASSIGNMENTS`] and
//! [`MAX_WORK`] as any other.
//!
//! Every other form is refused by name: a momentum of the full or the hatted dimension, one with a label, a power or
//! a sum in the slot, and a momentum in a slot of a gamma or of `PiBar`.
//!
//! ZERO stays a proof: after the rule the term is one of the grammar without it, in the same independent variables
//! `p_n^a`, and the decision below is made on that term.
//!
//! # Rule E9: the number of generations and the row labels
//!
//! `UFO::{}::N_g` is a declared scalar: a formal variable, never the number 3.
//!
//! `UFO::{}::lab(a,b)`, `a` and `b` canonical decimals below [`MAX_LABEL`], names a row of a vertex rule (`a` the
//! structure of colour or weak indices, `b` the vertex of the graph that brings it). Each pair `(a,b)` is a formal
//! variable of its own: no label is set to 1 and no two different labels are identified. A term has at most
//! [`MAX_ROW_LABELS`] labels, each to the first power and with different `b`: a vertex brings one row, two vertices may
//! each bring one. Refused by name: a power of a label, the same label twice in a term, two labels with the same `b`,
//! one label more, another number of arguments, another spelling of a decimal.
//!
//! ZERO stays a proof: it is the vanishing of the coefficient of every power of `N_g` and of every product of labels,
//! so the sum vanishes for every number of generations and row by row, whatever commuting objects the labels stand for.
//!
//! Rule E8 is the one for the constant `3^(1/2)*HI(1,0,om1)` of massive integrals: the root of three
//! ([`ROOT3`]) and the number `HI(1,0,om1)` ([`POLYLOG`]) are two formal variables. No relation is used, neither between
//! them nor with another number: the square of the root is not 3 here.
//!
//! A file of verdicts names the SHA-256 of the source text of the decider that wrote it. Files written by another
//! build of the decider, with another source text, are refused by their readers.
//!
//! # The decision
//!
//! The hatted complement of every external full slot vanishes symbolically: both admitted carriers (the written
//! epsilons, `PiBar`) are zero when that slot is hatted, and no other factor may carry it. For each tuple `m` of
//! barred values of the external slots (`4^K` tuples for `K` slots, one for none), each assignment of the barred
//! dummies and each ordered word of the line, the term is reduced onto the 16 blades of the barred Clifford algebra
//! (generators in increasing order, `e_a e_a = eta_aa`), the projectors multiplied in; the coefficients are
//! accumulated per admitted scalar monomial, per monomial of momentum components (the sorted `(momentum, component)`
//! multiset), per tuple `m` and per blade. The epsilons are evaluated component by component (the weight carries the
//! product of their permutation signs), so the four-dimensional identities among them (Schouten, epsilon-epsilon)
//! hold exactly without being written.
//!
//! ZERO only when every accumulated coefficient is exactly zero, and ONLY ZERO IS A PROOF. Every symbol of the grammar
//! besides the numbers (the couplings, the logarithms, `pi`, `zeta(3)`, `3^(1/2)`, `HI(1,0,om1)`, `N_g`, the row
//! labels, the momentum components, the components of the external slots) is an independent formal variable: a ZERO is
//! the vanishing of every coefficient of every monomial in them, per tuple and per blade (the barred blades stay
//! linearly independent in every BMHV extension of the spinor space). The sum then vanishes for every value of these
//! variables, so also at the actual values of `pi`, `zeta(3)`, `3^(1/2)` and `HI(1,0,om1)` and under any relation the
//! physics imposes among the momenta (conservation, on-shell legs, Gram relations): the variables of the three-loop
//! grammar (these constants, momenta, several external slots) keep ZERO sound with no further assumption.
//!
//! A non-zero accumulated coefficient gives [`SecondDecision::NonZero`] with a LABELLED witness
//! ([`NonZeroWitness::admitted`]). It is ADMITTED, a proof that the sum is not zero, iff (a) its free part (couplings,
//! logarithms, momentum components, component tuple, blade) holds no momentum component, and (b) among the non-zero
//! coefficients of that same free part, either all share one power of `zeta(3)`, or all share one power of `pi` and the
//! powers of `zeta(3)` lie in {0, 1}: the couplings and the logarithms of the independent masses `mUV` and `mu_R` are
//! independent parameters, `pi` is transcendental and `zeta(3)` is irrational (Apery) and not zero, while the algebraic
//! independence of `pi` and `zeta(3)` is open and the momenta may obey relations. And (c) those non-zero coefficients
//! all share one power of `N_g` (a positive integer: `N_g - 3` is not zero here and may be zero in the theory), and (d)
//! none of them, taken over all products of labels with the rest of the free part the same, has a label: rows are
//! independent in a basis of the networks, but this decider cannot know that they are one, so a non-zero that rests on
//! a label, or that a term with a label could cancel, is no proof. And (e) none of them has a power of `HI(1,0,om1)`, of
//! which nothing is known here as a number, or of `3^(1/2)`, which is algebraic. Otherwise it is NOT SHOWN ZERO. The
//! witness given is the first non-zero coefficient (in the order of the accumulation keys) whose free part is
//! admitted, else the first non-zero coefficient. No consumer reads a non-zero as a decision.
//!
//! Everything outside the grammar, a checked-arithmetic overflow and every size limit is a NAMED refusal
//! ([`SecondRefusal`]); a refusal is never a zero.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

/// The written Levi-Civita tensor (the engine's, `epsilon^{0123} = +1`), exact qualified head.
pub const EPS: &str = "gammalooprs::{antisymmetric,spenso::tensor}::levi_civita";
/// An external momentum `P(n, mink(4, d_N))`, exact qualified head (the engine's print with its attribute list).
pub const MOMENTUM: &str = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P";
/// The gamma matrix, exact qualified head.
pub const GAMMA: &str = "spenso::{linear,spenso::tensor}::gamma";
/// The embedding of the full space onto the barred one, exact qualified head.
pub const PIBAR: &str = "spenso::{spenso::tensor}::PiBar";
/// The left projector `(1 - gamma5)/2`, exact qualified head.
pub const PROJM: &str = "spenso::{spenso::tensor}::projm";
/// The right projector `(1 + gamma5)/2`, exact qualified head.
pub const PROJP: &str = "spenso::{spenso::tensor}::projp";
/// The Minkowski representation, exact qualified head.
pub const MINK: &str = "spenso::{spenso::representation,spenso::self_dual}::mink";
/// The bispinor representation, exact qualified head.
pub const BIS: &str = "spenso::{spenso::representation,spenso::self_dual}::bis";
/// The full dimension of a Minkowski slot.
pub const FULL_DIMENSION: &str = "gammalooprs::{}::dim";
/// The barred dimension of a Minkowski slot and the dimension of a bispinor slot.
pub const BARRED_DIMENSION: &str = "4";
/// The external label constructor (`hedge(n,1)`).
pub const EXTERNAL: &str = "gammalooprs::{spenso::index}::hedge";
/// The dummy label constructor (`d_N`).
pub const DUMMY: &str = "spenso::{spenso::dummy-index}::d_";
/// The declared couplings (commuting real parameters).
pub const COUPLINGS: [&str; 3] = ["UFO::{}::g", "UFO::{}::gp", "UFO::{}::g_s"];
/// The declared logarithms (of the independent masses `mUV` and `mu_R`).
pub const LOGARITHMS: [&str; 2] = [
    "log(gammalooprs::{}::mUV^(-2))",
    "log(gammalooprs::{}::μᵣ²)",
];
/// The number `pi`.
pub const PI: &str = "𝜋";
/// The number `zeta(3)` (Apery's constant), exact text; no other `zeta(n)` is a scalar.
pub const ZETA3: &str = "symbolica::{}::zeta(3)";
/// The square root of three, exact text (rule E8); no other root is a scalar.
pub const ROOT3: &str = "3^(1/2)";
/// Vakint's number `HI(1,0,om1)`, exact text (rule E8); no other word of `HI` is a scalar. The engine writes it beside
/// [`ROOT3`].
pub const POLYLOG: &str = "vakint::{}::HI(1,0,vakint::{}::om1)";
/// The number of generations, exact qualified name (rule E9).
pub const GENERATIONS: &str = "UFO::{}::N_g";
/// The label of a row of a vertex rule `lab(a,b)`, exact qualified head (rule E9).
pub const ROW_LABEL: &str = "UFO::{}::lab";

/// The largest number of terms of one sum.
pub const MAX_TERMS: usize = 4096;
/// The largest number of factors on the spinor line of one term.
pub const MAX_LINE: usize = 24;
/// The largest number of Lorentz dummies of one term.
pub const MAX_DUMMIES: usize = 12;
/// The largest number of external full Lorentz slots of one term.
pub const MAX_EXTERNALS: usize = 3;
/// The largest number of written epsilons of one term.
pub const MAX_EPSILONS: usize = 3;
/// The largest number of row labels of one term.
pub const MAX_ROW_LABELS: usize = 2;
/// The largest number of label assignments evaluated for one term.
pub const MAX_ASSIGNMENTS: u64 = 1 << 22;
/// The largest work of one group, checked before anything is evaluated: the sum over its terms of the label
/// assignments `4^(dummies + external slots)` times the line length (at least 1).
pub const MAX_WORK: u64 = 1 << 32;
/// The largest absolute power of a declared scalar.
pub const MAX_POWER: i64 = 64;
/// The largest label number (`hedge(n, 1)`, `d_N`, `lab(a, b)`).
pub const MAX_LABEL: u32 = 1 << 20;

const SCALARS: usize = 10;
const SCALAR_NAMES: [&str; SCALARS] = [
    "UFO::{}::g",
    "UFO::{}::gp",
    "UFO::{}::g_s",
    "𝜋",
    "log(gammalooprs::{}::mUV^(-2))",
    "log(gammalooprs::{}::μᵣ²)",
    "symbolica::{}::zeta(3)",
    ROOT3,
    POLYLOG,
    "UFO::{}::N_g",
];
const PI_INDEX: usize = 3;
const ZETA3_INDEX: usize = 6;
const ROOT3_INDEX: usize = 7;
const POLYLOG_INDEX: usize = 8;
const GENERATIONS_INDEX: usize = 9;

/// Why the second decider did not decide (never a zero). Every variant is a NAMED refusal ([`SecondRefusal::name`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SecondRefusal {
    /// The text is not of the canonical form (brackets, empty factor, leftover input).
    Malformed(String),
    /// A number that is not an exact Gaussian rational of the canonical print (a float among them).
    Number(String),
    /// A factor whose head is not admitted (an unknown tensor, a vector, a metric, a hatted object, `gamma5`, ...).
    Head(String),
    /// A scalar outside the declared table, or an unsupported power (of a tensor, a fractional or symbolic power, a
    /// non-positive power of a scalar other than `pi`, an inverse), or a row label twice, with a power, beside another
    /// one of the same vertex or not of the form `lab(a,b)`.
    Scalar(String),
    /// A slot of the wrong representation, dimension or arity.
    Slot(String),
    /// A label of an illegal constructor or range.
    Label(String),
    /// A dummy not used exactly twice, a label in two spaces, an external full Lorentz slot not used exactly once.
    Incidence(String),
    /// Not one directed open spinor line (a branch, a closed line, a second line, no line).
    SpinTopology(String),
    /// Terms with different free signatures (sorted external Lorentz labels, spinor ends).
    Signature(String),
    /// A size limit.
    Limit(String),
    /// A checked-arithmetic overflow.
    Overflow(String),
}

impl SecondRefusal {
    /// The name of the refusal.
    pub fn name(&self) -> &'static str {
        match self {
            SecondRefusal::Malformed(_) => "Malformed",
            SecondRefusal::Number(_) => "Number",
            SecondRefusal::Head(_) => "Head",
            SecondRefusal::Scalar(_) => "Scalar",
            SecondRefusal::Slot(_) => "Slot",
            SecondRefusal::Label(_) => "Label",
            SecondRefusal::Incidence(_) => "Incidence",
            SecondRefusal::SpinTopology(_) => "SpinTopology",
            SecondRefusal::Signature(_) => "Signature",
            SecondRefusal::Limit(_) => "Limit",
            SecondRefusal::Overflow(_) => "Overflow",
        }
    }

    fn detail(&self) -> &str {
        match self {
            SecondRefusal::Malformed(s)
            | SecondRefusal::Number(s)
            | SecondRefusal::Head(s)
            | SecondRefusal::Scalar(s)
            | SecondRefusal::Slot(s)
            | SecondRefusal::Label(s)
            | SecondRefusal::Incidence(s)
            | SecondRefusal::SpinTopology(s)
            | SecondRefusal::Signature(s)
            | SecondRefusal::Limit(s)
            | SecondRefusal::Overflow(s) => s,
        }
    }
}

impl fmt::Display for SecondRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let detail = self.detail();
        let cut: String = detail.chars().take(240).collect();
        let more = if cut.len() < detail.len() { "..." } else { "" };
        write!(f, "{}: {cut}{more}", self.name())
    }
}

/// A non-zero witness: the accumulated coefficient of one blade, at one tuple of barred values of the external slots,
/// of one scalar monomial and one monomial of momentum components, with its label (module doc).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NonZeroWitness {
    /// `true`: ADMITTED (a proof that the sum is not zero); `false`: NOT SHOWN ZERO only.
    pub admitted: bool,
    /// The barred components (0 to 3) of the external full slots, in the order of their sorted labels (empty: none).
    pub components: Vec<u8>,
    /// The blade (bit `a` set: `gammabar^a` in the ordered product).
    pub blade: u8,
    /// The scalar monomial (declared scalars with their powers, then the row labels; `1` for none).
    pub monomial: String,
    /// The momentum components `(momentum, barred component)`, sorted (a commuting multiset; empty for none).
    pub momenta: Vec<(u32, u8)>,
    /// The exact non-zero coefficient.
    pub coefficient: String,
}

impl fmt::Display for NonZeroWitness {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let label = if self.admitted { "admitted" } else { "not_shown_zero" };
        write!(f, "{label}; ")?;
        match self.components.as_slice() {
            [m] => write!(f, "external component {m}")?,
            all => write!(f, "external components {all:?}")?,
        }
        write!(f, ", blade {:04b}, monomial {}", self.blade, self.monomial)?;
        if !self.momenta.is_empty() {
            write!(f, ", momentum components {}", momenta_text(&self.momenta))?;
        }
        write!(f, ": coefficient {}", self.coefficient)
    }
}

/// The momentum components as a product `p0[1]^2*p1[3]` (momentum `n`, barred component in brackets, multiplicity as
/// the power).
fn momenta_text(momenta: &[(u32, u8)]) -> String {
    let parts: Vec<String> = momenta
        .chunk_by(|a, b| a == b)
        .map(|run| {
            let (p, c) = run[0];
            if run.len() == 1 {
                format!("p{p}[{c}]")
            } else {
                format!("p{p}[{c}]^{}", run.len())
            }
        })
        .collect();
    parts.join("*")
}

/// The decision of the second decider.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SecondDecision {
    /// Exactly zero: every accumulated coefficient cancelled.
    Zero,
    /// A non-zero accumulated coefficient, with its witness: ADMITTED (a proof) or NOT SHOWN ZERO (module doc).
    NonZero(NonZeroWitness),
    /// Not decided (never a zero).
    Refused(SecondRefusal),
}

impl SecondDecision {
    /// The decision is [`SecondDecision::Zero`].
    pub fn is_zero(&self) -> bool {
        matches!(self, SecondDecision::Zero)
    }
}

impl fmt::Display for SecondDecision {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SecondDecision::Zero => write!(f, "zero"),
            SecondDecision::NonZero(w) => write!(f, "non-zero ({w})"),
            SecondDecision::Refused(r) => write!(f, "refused ({r})"),
        }
    }
}

/// Decide the sum written as `text` (the canonical text of a Symbolica expression).
pub fn decide(text: &str) -> SecondDecision {
    match decide_inner(text) {
        Ok(decision) => decision,
        Err(refusal) => SecondDecision::Refused(refusal),
    }
}

/// Decide the sum of the COMPLETE original term list of a group, `terms` (each the canonical text of one original
/// term as written, nothing added or removed): every term is read and validated in the grammar ON ITS OWN before
/// anything is summed, so that no common collection (a sum formed before the decision) can erase a term outside the
/// grammar (`[L*X, -L*X]` with an undeclared tensor `X` is a refusal, not the literal zero). An empty list and a
/// term that is the literal `0` are refusals. The terms are then accumulated exactly as in [`decide`].
pub fn decide_terms<S: AsRef<str>>(terms: &[S]) -> SecondDecision {
    match decide_terms_inner(terms) {
        Ok(decision) => decision,
        Err(refusal) => SecondDecision::Refused(refusal),
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Exact Gaussian rationals with checked i128 arithmetic.
// ---------------------------------------------------------------------------------------------------------------

fn overflow(what: &str) -> SecondRefusal {
    SecondRefusal::Overflow(format!("checked i128 arithmetic: {what}"))
}

fn gcd(a: i128, b: i128) -> Result<i128, SecondRefusal> {
    let (mut a, mut b) = (
        a.checked_abs().ok_or_else(|| overflow("abs"))?,
        b.checked_abs().ok_or_else(|| overflow("abs"))?,
    );
    while b != 0 {
        (a, b) = (b, a % b);
    }
    Ok(a)
}

/// A rational `n/d`, `d > 0`, in lowest terms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Q {
    n: i128,
    d: i128,
}

impl Q {
    const ZERO: Q = Q { n: 0, d: 1 };
    const ONE: Q = Q { n: 1, d: 1 };

    fn new(n: i128, d: i128) -> Result<Q, SecondRefusal> {
        if d == 0 {
            return Err(SecondRefusal::Number("a zero denominator".into()));
        }
        let g = gcd(n, d)?;
        let (mut n, mut d) = if g == 0 { (0, 1) } else { (n / g, d / g) };
        if d < 0 {
            n = n.checked_neg().ok_or_else(|| overflow("negation"))?;
            d = d.checked_neg().ok_or_else(|| overflow("negation"))?;
        }
        Ok(Q { n, d })
    }

    fn add(self, o: Q) -> Result<Q, SecondRefusal> {
        let g = gcd(self.d, o.d)?;
        let l = self.d / g;
        let r = o.d / g;
        let n = self
            .n
            .checked_mul(r)
            .and_then(|x| o.n.checked_mul(l).and_then(|y| x.checked_add(y)))
            .ok_or_else(|| overflow("sum"))?;
        let d = self.d.checked_mul(r).ok_or_else(|| overflow("sum"))?;
        Q::new(n, d)
    }

    fn mul(self, o: Q) -> Result<Q, SecondRefusal> {
        let g1 = gcd(self.n, o.d)?.max(1);
        let g2 = gcd(o.n, self.d)?.max(1);
        let n = (self.n / g1)
            .checked_mul(o.n / g2)
            .ok_or_else(|| overflow("product"))?;
        let d = (self.d / g2)
            .checked_mul(o.d / g1)
            .ok_or_else(|| overflow("product"))?;
        Q::new(n, d)
    }

    fn neg(self) -> Result<Q, SecondRefusal> {
        Ok(Q {
            n: self.n.checked_neg().ok_or_else(|| overflow("negation"))?,
            d: self.d,
        })
    }

    fn is_zero(self) -> bool {
        self.n == 0
    }
}

impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

/// A Gaussian rational `re + i im`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct G {
    re: Q,
    im: Q,
}

impl G {
    const ZERO: G = G {
        re: Q::ZERO,
        im: Q::ZERO,
    };
    const ONE: G = G {
        re: Q::ONE,
        im: Q::ZERO,
    };

    fn add(self, o: G) -> Result<G, SecondRefusal> {
        Ok(G {
            re: self.re.add(o.re)?,
            im: self.im.add(o.im)?,
        })
    }

    fn mul(self, o: G) -> Result<G, SecondRefusal> {
        Ok(G {
            re: self.re.mul(o.re)?.add(self.im.mul(o.im)?.neg()?)?,
            im: self.re.mul(o.im)?.add(self.im.mul(o.re)?)?,
        })
    }

    fn is_zero(self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
}

impl fmt::Display for G {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({})+({})i", self.re, self.im)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The reader of the canonical text (its own: no Symbolica parser).
// ---------------------------------------------------------------------------------------------------------------

fn malformed(what: impl Into<String>) -> SecondRefusal {
    SecondRefusal::Malformed(what.into())
}

/// `text` split at the top-level occurrences of `separator` (brackets `()` and `{}` nested, each closed by its own
/// kind: unbalanced or mismatched brackets such as `(...}` are malformed). Every text the decider reads passes here
/// first, so the other bracket counters only see well-formed text.
fn split_top(text: &str, separator: char) -> Result<Vec<&str>, SecondRefusal> {
    let mut open: Vec<char> = Vec::new();
    let mut start = 0;
    let mut out = Vec::new();
    for (i, c) in text.char_indices() {
        match c {
            '(' | '{' => open.push(c),
            ')' | '}' => {
                let expected = if c == ')' { '(' } else { '{' };
                if open.pop() != Some(expected) {
                    return Err(malformed(format!("unbalanced or mismatched bracket in {text:?}")));
                }
            }
            c if c == separator && open.is_empty() => {
                out.push(&text[start..i]);
                start = i + c.len_utf8();
            }
            _ => {}
        }
    }
    if !open.is_empty() {
        return Err(malformed(format!("unbalanced bracket in {text:?}")));
    }
    out.push(&text[start..]);
    if out.iter().any(|p| p.is_empty()) {
        return Err(malformed(format!(
            "an empty part split at {separator:?} in {text:?}"
        )));
    }
    Ok(out)
}

/// `head(args)` with `head` exactly `expected`: the top-level arguments (exactly `arity` of them).
fn call<'a>(text: &'a str, expected: &str, arity: usize) -> Result<Vec<&'a str>, SecondRefusal> {
    let inside = text
        .strip_prefix(expected)
        .and_then(|rest| rest.strip_prefix('('))
        .and_then(|rest| rest.strip_suffix(')'))
        .ok_or_else(|| SecondRefusal::Slot(format!("not {expected}(...): {text}")))?;
    // the closing bracket must close the head's own bracket
    let mut depth: i64 = 0;
    for c in inside.chars() {
        match c {
            '(' | '{' => depth += 1,
            ')' | '}' => {
                depth -= 1;
                if depth < 0 {
                    return Err(malformed(format!("brackets of {text}")));
                }
            }
            _ => {}
        }
    }
    let args = split_top(inside, ',')?;
    if args.len() != arity {
        return Err(SecondRefusal::Slot(format!(
            "{expected} with {} arguments (not {arity}): {text}",
            args.len()
        )));
    }
    Ok(args)
}

/// A non-negative decimal in its ONE canonical spelling (digits only, no leading zero except `0` itself): two
/// spellings of one number never both pass, so two distinct symbols (`d_3`, `d_03`) can never be read as one
/// label.
fn decimal(text: &str, what: &str) -> Result<i128, SecondRefusal> {
    if text.is_empty()
        || text.len() > 30
        || (text.len() > 1 && text.starts_with('0'))
        || !text.bytes().all(|b| b.is_ascii_digit())
    {
        return Err(SecondRefusal::Number(format!("{what}: {text:?}")));
    }
    text.parse::<i128>()
        .map_err(|_| SecondRefusal::Number(format!("{what}: {text:?}")))
}

/// A rational `a` or `a/b` (digits only).
fn unsigned_rational(text: &str) -> Result<Q, SecondRefusal> {
    match text.split_once('/') {
        Some((n, d)) => {
            let d = decimal(d, "a denominator")?;
            if d == 0 {
                return Err(SecondRefusal::Number(format!(
                    "a zero denominator in {text:?}"
                )));
            }
            Q::new(decimal(n, "a numerator")?, d)
        }
        None => Q::new(decimal(text, "an integer")?, 1),
    }
}

/// The imaginary part `[a]𝑖[/b]` (without its sign).
fn unsigned_imaginary(text: &str) -> Result<Q, SecondRefusal> {
    let (n, d) = text
        .split_once('𝑖')
        .ok_or_else(|| SecondRefusal::Number(format!("no imaginary unit in {text:?}")))?;
    let n = if n.is_empty() {
        1
    } else {
        decimal(n, "an imaginary numerator")?
    };
    let d = match d {
        "" => 1,
        d => decimal(
            d.strip_prefix('/')
                .ok_or_else(|| SecondRefusal::Number(format!("{text:?}")))?,
            "an imaginary denominator",
        )?,
    };
    if d == 0 {
        return Err(SecondRefusal::Number(format!(
            "a zero denominator in {text:?}"
        )));
    }
    Q::new(n, d)
}

/// An exact Gaussian rational of the canonical print: `[-]a[/b]`, `[-][a]𝑖[/b]`, `[-]a[/b](+|-)[c]𝑖[/d]`, each
/// possibly in one pair of brackets. `None` when `text` is not a number at all (a float is a [`SecondRefusal`]).
///
/// A mixed number (a real and an imaginary part) is admitted ONLY in its brackets, `(a[/b](+|-)[c]𝑖[/d])`, as the
/// pinned printer writes every non-real number in a product. Unbracketed, its inner sign would bind differently
/// under ordinary precedence (`1-𝑖*Z*L` is `1 - (𝑖 Z L)`), so it is a [`SecondRefusal::Number`].
fn number(text: &str) -> Result<Option<G>, SecondRefusal> {
    let (bracketed, inner) = match text.strip_prefix('(').and_then(|t| t.strip_suffix(')')) {
        Some(inner) => (true, inner),
        None => (false, text),
    };
    let first = inner.chars().next();
    let numeric_start = matches!(first, Some(c) if c == '-' || c == '𝑖' || c.is_ascii_digit());
    // only the characters of a number (a float's among them): anything else is not a number at all (a bracketed
    // sum, a negated symbol), refused later by its head
    let numeric_characters = inner
        .chars()
        .all(|c| c.is_ascii_digit() || matches!(c, '-' | '+' | '/' | '𝑖' | '.' | 'e' | 'E'));
    if !numeric_start || !numeric_characters {
        return Ok(None);
    }
    if inner.contains(['.', 'e', 'E']) {
        return Err(SecondRefusal::Number(format!(
            "not an exact rational (a float?): {text:?}"
        )));
    }
    // the leading sign belongs to the FIRST part only (Symbolica prints a mixed number `-3+𝑖/2` as the real part
    // with its sign, then the imaginary part with its own sign)
    let (negative, body) = match inner.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, inner),
    };
    let signed = |q: Q, minus: bool| if minus { q.neg() } else { Ok(q) };
    let split = body.find(['+', '-']);
    let (re, im) = match split {
        Some(at) => {
            let (r, rest) = body.split_at(at);
            if r.contains('𝑖') || r.is_empty() {
                return Err(SecondRefusal::Number(format!(
                    "not a number of the canonical print: {text:?}"
                )));
            }
            let im_negative = rest.starts_with('-');
            let im = unsigned_imaginary(&rest[1..])?;
            let mixed = (
                signed(unsigned_rational(r)?, negative)?,
                signed(im, im_negative)?,
            );
            if !bracketed {
                return Err(SecondRefusal::Number(format!(
                    "a mixed number without its brackets: {text:?}"
                )));
            }
            mixed
        }
        None if body.contains('𝑖') => (Q::ZERO, signed(unsigned_imaginary(body)?, negative)?),
        None => (signed(unsigned_rational(body)?, negative)?, Q::ZERO),
    };
    let value = G { re, im };
    if value.is_zero() {
        return Err(SecondRefusal::Number(format!("a zero factor {text:?}")));
    }
    Ok(Some(value))
}

/// An integer exponent `^N`, `^(N)`, `^(-N)` (the text after `^`).
fn exponent(text: &str) -> Result<i64, SecondRefusal> {
    let inner = text
        .strip_prefix('(')
        .and_then(|t| t.strip_suffix(')'))
        .unwrap_or(text);
    let (negative, digits) = match inner.strip_prefix('-') {
        Some(d) => (true, d),
        None => (false, inner),
    };
    let value = decimal(digits, "an exponent")
        .map_err(|_| SecondRefusal::Scalar(format!("not an integer power: ^{text}")))?;
    if value == 0 || value > i128::from(MAX_POWER) {
        return Err(SecondRefusal::Scalar(format!(
            "an unsupported power ^{text}"
        )));
    }
    let value = i64::try_from(value).map_err(|_| SecondRefusal::Scalar(format!("^{text}")))?;
    Ok(if negative { -value } else { value })
}

/// A label `hedge(n,1)` (external) or `d_N` (dummy).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Label {
    External(u32),
    Dummy(u32),
}

fn label(text: &str) -> Result<Label, SecondRefusal> {
    let bounded = |n: i128| -> Result<u32, SecondRefusal> {
        u32::try_from(n)
            .ok()
            .filter(|n| *n < MAX_LABEL)
            .ok_or_else(|| SecondRefusal::Label(format!("out of range: {text}")))
    };
    // a label is admitted only in its exact canonical spelling (it is re-written from the number read and compared
    // with the text): distinct symbols never merge into one label
    let exact = |label: Label, canonical: String| -> Result<Label, SecondRefusal> {
        if canonical == text {
            Ok(label)
        } else {
            Err(SecondRefusal::Label(format!(
                "not the canonical spelling {canonical}: {text}"
            )))
        }
    };
    if let Some(n) = text.strip_prefix(DUMMY) {
        let n = decimal(n, "a dummy label")
            .map_err(|_| SecondRefusal::Label(format!("dummy {text}")))?;
        let n = bounded(n)?;
        return exact(Label::Dummy(n), format!("{DUMMY}{n}"));
    }
    if text.starts_with(EXTERNAL) {
        let args = call(text, EXTERNAL, 2)
            .map_err(|_| SecondRefusal::Label(format!("external {text}")))?;
        if args[1] != "1" {
            return Err(SecondRefusal::Label(format!(
                "an external label not of the form hedge(n,1): {text}"
            )));
        }
        let n = decimal(args[0], "an external label")
            .map_err(|_| SecondRefusal::Label(format!("external {text}")))?;
        let n = bounded(n)?;
        return exact(Label::External(n), format!("{EXTERNAL}({n},1)"));
    }
    Err(SecondRefusal::Label(format!(
        "not a legal label constructor: {text}"
    )))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Dimension {
    Barred,
    Full,
}

/// A Minkowski slot `mink(D, label)`.
fn lorentz_slot(text: &str) -> Result<(Dimension, Label), SecondRefusal> {
    let args = call(text, MINK, 2)
        .map_err(|_| SecondRefusal::Slot(format!("not a Minkowski slot: {text}")))?;
    let dimension = match args[0] {
        BARRED_DIMENSION => Dimension::Barred,
        FULL_DIMENSION => Dimension::Full,
        other => {
            return Err(SecondRefusal::Slot(format!(
                "a Minkowski dimension {other} (neither 4 nor dim): {text}"
            )));
        }
    };
    Ok((dimension, label(args[1])?))
}

/// A bispinor slot `bis(4, label)`.
fn spin_slot(text: &str) -> Result<Label, SecondRefusal> {
    let args = call(text, BIS, 2)
        .map_err(|_| SecondRefusal::Slot(format!("not a bispinor slot: {text}")))?;
    if args[0] != BARRED_DIMENSION {
        return Err(SecondRefusal::Slot(format!(
            "a bispinor dimension {} (not 4): {text}",
            args[0]
        )));
    }
    label(args[1])
}

/// One slot of an epsilon or of `PiBar`: a barred dummy, or an external full slot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Slot {
    Dummy(u32),
    External(u32),
}

fn carrier_slot(text: &str) -> Result<Slot, SecondRefusal> {
    match lorentz_slot(text)? {
        (Dimension::Barred, Label::Dummy(n)) => Ok(Slot::Dummy(n)),
        (Dimension::Full, Label::External(n)) => Ok(Slot::External(n)),
        (Dimension::Full, Label::Dummy(_)) => Err(SecondRefusal::Slot(format!(
            "a full dummy slot (hatted part not admitted): {text}"
        ))),
        (Dimension::Barred, Label::External(_)) => Err(SecondRefusal::Slot(format!(
            "a barred external slot (only the full one is admitted): {text}"
        ))),
    }
}

/// The label `n` of a momentum.
fn momentum_label(text: &str, factor: &str) -> Result<u32, SecondRefusal> {
    let n = decimal(text, "a momentum label")?;
    u32::try_from(n)
        .ok()
        .filter(|n| *n < MAX_LABEL)
        .ok_or_else(|| SecondRefusal::Label(format!("a momentum label out of range: {factor}")))
}

/// A barred momentum in the place of a slot, `P(n, mink(4))` (rule E7): its label `n`; `None` when `text` does not start
/// with the head of a momentum.
fn slot_momentum(text: &str) -> Result<Option<u32>, SecondRefusal> {
    if !(text.starts_with(MOMENTUM) && text[MOMENTUM.len()..].starts_with('(')) {
        return Ok(None);
    }
    let args = call(text, MOMENTUM, 2)?;
    if args[1] != format!("{MINK}({BARRED_DIMENSION})") {
        return Err(SecondRefusal::Slot(format!(
            "a momentum in a slot that is not P(n, mink(4)) (a full momentum is never projected): {text}"
        )));
    }
    momentum_label(args[0], text).map(Some)
}

fn barred_dummy(text: &str) -> Result<u32, SecondRefusal> {
    match lorentz_slot(text)? {
        (Dimension::Barred, Label::Dummy(n)) => Ok(n),
        _ => Err(SecondRefusal::Slot(format!(
            "not a barred dummy slot: {text}"
        ))),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LineFactor {
    Gamma(u32),
    ProjM,
    ProjP,
}

/// One term read and validated.
#[derive(Debug, Clone)]
struct Term {
    coefficient: G,
    monomial: [i64; SCALARS],
    /// The row labels `lab(a,b)`, sorted, all different (at most MAX_ROW_LABELS).
    rows: Vec<(u32, u32)>,
    /// The external full Lorentz labels, sorted (each used exactly once).
    externals: Vec<u32>,
    /// The spinor ends (start, end).
    ends: (u32, u32),
    /// The written epsilons (at most MAX_EPSILONS).
    epsilons: Vec<[Slot; 4]>,
    /// Every `PiBar(external, dummy)`: `(external, dummy)`.
    pibars: Vec<(u32, u32)>,
    /// The external momenta `P(momentum, dummy)`: `(momentum, dummy)`.
    momenta: Vec<(u32, u32)>,
    /// The ordered line.
    line: Vec<LineFactor>,
    /// The Lorentz dummies, each used twice.
    dummies: Vec<u32>,
}

/// A declared scalar factor (with its power) as `(index, power)`, `None` when `text` is not a scalar of the table.
fn scalar(text: &str) -> Result<Option<(usize, i64)>, SecondRefusal> {
    if text == ROOT3 {
        // the one name of the table that is written as a power itself
        return Ok(Some((ROOT3_INDEX, 1)));
    }
    // the base and the exponent: `base^e` or `(base)^e`
    let (base, power) = if let Some(rest) = text.strip_prefix('(') {
        // `(log(...))^e`: the bracket closing the first one
        let mut depth = 1i64;
        let mut close = None;
        for (i, c) in rest.char_indices() {
            match c {
                '(' | '{' => depth += 1,
                ')' | '}' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(close) = close else {
            return Err(malformed(format!("brackets of {text}")));
        };
        let base = &rest[..close];
        let after = &rest[close + 1..];
        match after.strip_prefix('^') {
            Some(e) => (base, exponent(e)?),
            None => return Ok(None),
        }
    } else {
        match top_level_caret(text) {
            Some(at) => (&text[..at], exponent(&text[at + 1..])?),
            None => (text, 1),
        }
    };
    let Some(index) = SCALAR_NAMES.iter().position(|name| *name == base) else {
        return Ok(None);
    };
    if index == ROOT3_INDEX && !text.starts_with('(') {
        // `3^(1/2)^2` without the brackets is not the square of the root
        return Err(SecondRefusal::Scalar(format!("a power of a power without brackets: {text}")));
    }
    if index != PI_INDEX && power <= 0 {
        return Err(SecondRefusal::Scalar(format!(
            "a non-positive power of {base}: {text}"
        )));
    }
    Ok(Some((index, power)))
}

/// A row label `lab(a,b)` (rule E9) as `(a, b)`; `None` when `text` does not start with its head.
fn row_label(text: &str) -> Result<Option<(u32, u32)>, SecondRefusal> {
    if !(text.starts_with(ROW_LABEL) && text[ROW_LABEL.len()..].starts_with('(')) {
        return Ok(None);
    }
    if top_level_caret(text).is_some() {
        return Err(SecondRefusal::Scalar(format!("a power of a row label: {text}")));
    }
    let args = call(text, ROW_LABEL, 2)
        .map_err(|_| SecondRefusal::Scalar(format!("not a row label lab(a,b): {text}")))?;
    let part = |arg: &str| {
        u32::try_from(decimal(arg, "a row label")?)
            .ok()
            .filter(|n| *n < MAX_LABEL)
            .ok_or_else(|| SecondRefusal::Label(format!("a row label out of range: {text}")))
    };
    Ok(Some((part(args[0])?, part(args[1])?)))
}

/// The position of the last top-level `^` of `text`.
fn top_level_caret(text: &str) -> Option<usize> {
    let mut depth = 0i64;
    let mut at = None;
    for (i, c) in text.char_indices() {
        match c {
            '(' | '{' => depth += 1,
            ')' | '}' => depth -= 1,
            '^' if depth == 0 => at = Some(i),
            _ => {}
        }
    }
    at
}

fn read_term(text: &str) -> Result<Term, SecondRefusal> {
    let mut coefficient = G::ONE;
    let mut monomial = [0i64; SCALARS];
    let mut rows: Vec<(u32, u32)> = Vec::new();
    let mut epsilons: Vec<[Slot; 4]> = Vec::new();
    let mut pibars: Vec<(u32, u32)> = Vec::new();
    let mut momenta: Vec<(u32, u32)> = Vec::new();
    // the number of momenta in slots of epsilons so far (rule E7)
    let mut contracted = 0u32;
    // spinor edges: source label -> (target label, factor)
    let mut edges: BTreeMap<Label, (Label, LineFactor)> = BTreeMap::new();
    let mut targets: BTreeSet<Label> = BTreeSet::new();
    let mut lorentz_uses: BTreeMap<Label, usize> = BTreeMap::new();
    let mut spin_labels: BTreeSet<Label> = BTreeSet::new();
    let mut edge =
        |from: Label, to: Label, factor: LineFactor, text: &str| -> Result<(), SecondRefusal> {
            if from == to {
                return Err(SecondRefusal::SpinTopology(format!(
                    "a spinor factor closed on itself: {text}"
                )));
            }
            if edges.insert(from, (to, factor)).is_some() {
                return Err(SecondRefusal::SpinTopology(format!(
                    "a branch: two factors leave {from:?}"
                )));
            }
            if !targets.insert(to) {
                return Err(SecondRefusal::SpinTopology(format!(
                    "a branch: two factors enter {to:?}"
                )));
            }
            spin_labels.insert(from);
            spin_labels.insert(to);
            Ok(())
        };
    for factor in split_top(text, '*')? {
        if let Some(value) = number(factor)? {
            coefficient = coefficient.mul(value)?;
            continue;
        }
        if factor.starts_with(EPS) && factor[EPS.len()..].starts_with('(') {
            if epsilons.len() == MAX_EPSILONS {
                return Err(SecondRefusal::Limit(format!(
                    "more than {MAX_EPSILONS} epsilons: {factor}"
                )));
            }
            let args = call(factor, EPS, 4)?;
            let mut slots = [Slot::Dummy(0); 4];
            for (slot, arg) in slots.iter_mut().zip(args) {
                if let Some(momentum) = slot_momentum(arg)? {
                    // rule E7: a new dummy, used by this slot and by the momentum
                    let new = MAX_LABEL + contracted;
                    contracted += 1;
                    *slot = Slot::Dummy(new);
                    *lorentz_uses.entry(Label::Dummy(new)).or_default() += 2;
                    momenta.push((momentum, new));
                    continue;
                }
                *slot = carrier_slot(arg)?;
                let l = match *slot {
                    Slot::Dummy(n) => Label::Dummy(n),
                    Slot::External(n) => Label::External(n),
                };
                *lorentz_uses.entry(l).or_default() += 1;
            }
            epsilons.push(slots);
            continue;
        }
        if factor.starts_with(PIBAR) && factor[PIBAR.len()..].starts_with('(') {
            let args = call(factor, PIBAR, 2)?;
            let full = match carrier_slot(args[0])? {
                Slot::External(n) => n,
                Slot::Dummy(_) => {
                    return Err(SecondRefusal::Slot(format!(
                        "PiBar's first slot is not an external full slot: {factor}"
                    )));
                }
            };
            let bar = barred_dummy(args[1])?;
            *lorentz_uses.entry(Label::External(full)).or_default() += 1;
            *lorentz_uses.entry(Label::Dummy(bar)).or_default() += 1;
            pibars.push((full, bar));
            continue;
        }
        if factor.starts_with(MOMENTUM) && factor[MOMENTUM.len()..].starts_with('(') {
            let args = call(factor, MOMENTUM, 2)?;
            let momentum = momentum_label(args[0], factor)?;
            let a = match lorentz_slot(args[1])? {
                (Dimension::Barred, Label::Dummy(n)) => n,
                _ => {
                    return Err(SecondRefusal::Slot(format!(
                        "a momentum slot that is not a barred dummy (a full momentum slot is never projected): {factor}"
                    )));
                }
            };
            *lorentz_uses.entry(Label::Dummy(a)).or_default() += 1;
            momenta.push((momentum, a));
            continue;
        }
        if factor.starts_with(GAMMA) && factor[GAMMA.len()..].starts_with('(') {
            let args = call(factor, GAMMA, 3)?;
            let (from, to) = (spin_slot(args[0])?, spin_slot(args[1])?);
            let a = barred_dummy(args[2]).map_err(|_| {
                SecondRefusal::Slot(format!(
                    "a gamma whose Lorentz slot is not a barred dummy: {factor}"
                ))
            })?;
            *lorentz_uses.entry(Label::Dummy(a)).or_default() += 1;
            edge(from, to, LineFactor::Gamma(a), factor)?;
            continue;
        }
        let projector = if factor.starts_with(PROJM) && factor[PROJM.len()..].starts_with('(') {
            Some((PROJM, LineFactor::ProjM))
        } else if factor.starts_with(PROJP) && factor[PROJP.len()..].starts_with('(') {
            Some((PROJP, LineFactor::ProjP))
        } else {
            None
        };
        if let Some((head, kind)) = projector {
            let args = call(factor, head, 2)?;
            edge(spin_slot(args[0])?, spin_slot(args[1])?, kind, factor)?;
            continue;
        }
        if let Some(row) = row_label(factor)? {
            if rows.contains(&row) {
                return Err(SecondRefusal::Scalar(format!("a row label twice in a term: {factor}")));
            }
            if rows.iter().any(|(_, vertex)| *vertex == row.1) {
                return Err(SecondRefusal::Scalar(format!("two row labels of one vertex in a term: {factor}")));
            }
            if rows.len() == MAX_ROW_LABELS {
                return Err(SecondRefusal::Limit(format!(
                    "more than {MAX_ROW_LABELS} row labels: {factor}"
                )));
            }
            rows.push(row);
            continue;
        }
        if let Some((index, power)) = scalar(factor)? {
            monomial[index] = monomial[index]
                .checked_add(power)
                .filter(|p| p.abs() <= MAX_POWER)
                .ok_or_else(|| {
                    SecondRefusal::Scalar(format!("a power beyond {MAX_POWER}: {factor}"))
                })?;
            continue;
        }
        if top_level_caret(factor).is_some() {
            return Err(SecondRefusal::Scalar(format!(
                "an unsupported power: {factor}"
            )));
        }
        return Err(SecondRefusal::Head(format!(
            "a factor outside the grammar: {factor}"
        )));
    }
    rows.sort_unstable();
    // (1) typed incidence: no label in two spaces
    if let Some(l) = lorentz_uses.keys().find(|l| spin_labels.contains(l)) {
        return Err(SecondRefusal::Incidence(format!(
            "the label {l:?} is both a Lorentz and a spinor label"
        )));
    }
    // (2) one directed open line between two external spinor labels
    let starts: Vec<Label> = edges
        .keys()
        .filter(|l| !targets.contains(l))
        .copied()
        .collect();
    let ends: Vec<Label> = targets
        .iter()
        .filter(|l| !edges.contains_key(l))
        .copied()
        .collect();
    let (start, end) = match (starts.as_slice(), ends.as_slice()) {
        ([Label::External(s)], [Label::External(e)]) => (*s, *e),
        ([], []) if edges.is_empty() => {
            return Err(SecondRefusal::SpinTopology("no spinor line".into()));
        }
        _ => {
            return Err(SecondRefusal::SpinTopology(format!(
                "not one open line between two external labels: starts {starts:?}, ends {ends:?}"
            )));
        }
    };
    if let Some(l) = spin_labels
        .iter()
        .find(|l| matches!(l, Label::External(n) if *n != start && *n != end))
    {
        return Err(SecondRefusal::SpinTopology(format!(
            "an external spinor label inside the line: {l:?}"
        )));
    }
    let mut line = Vec::new();
    let mut at = Label::External(start);
    while let Some((next, factor)) = edges.get(&at) {
        line.push(*factor);
        if line.len() > edges.len() {
            return Err(SecondRefusal::SpinTopology("a closed line".into()));
        }
        at = *next;
    }
    if at != Label::External(end) || line.len() != edges.len() {
        return Err(SecondRefusal::SpinTopology(format!(
            "the open line covers {} of {} spinor factors (a closed line or a second line)",
            line.len(),
            edges.len()
        )));
    }
    if line.len() > MAX_LINE {
        return Err(SecondRefusal::Limit(format!(
            "a line of {} factors > {MAX_LINE}",
            line.len()
        )));
    }
    // (3) every external full Lorentz slot used exactly once (on a carrier: the parser admits it nowhere else), at
    // most MAX_EXTERNALS of them; every Lorentz dummy exactly twice
    let mut externals = Vec::new();
    for (l, uses) in &lorentz_uses {
        if let Label::External(n) = l {
            if *uses != 1 {
                return Err(SecondRefusal::Incidence(format!(
                    "the external full Lorentz slot hedge({n},1) used {uses} times"
                )));
            }
            externals.push(*n);
        }
    }
    if externals.len() > MAX_EXTERNALS {
        return Err(SecondRefusal::Limit(format!(
            "{} external full Lorentz slots > {MAX_EXTERNALS}",
            externals.len()
        )));
    }
    let mut dummies = Vec::new();
    for (l, uses) in &lorentz_uses {
        if let Label::Dummy(n) = l {
            if *uses != 2 {
                return Err(SecondRefusal::Incidence(format!(
                    "the Lorentz dummy d_{n} used {uses} times"
                )));
            }
            dummies.push(*n);
        }
    }
    if dummies.len() > MAX_DUMMIES {
        return Err(SecondRefusal::Limit(format!(
            "{} Lorentz dummies > {MAX_DUMMIES}",
            dummies.len()
        )));
    }
    Ok(Term {
        coefficient,
        monomial,
        rows,
        externals,
        ends: (start, end),
        epsilons,
        pibars,
        momenta,
        line,
        dummies,
    })
}

// ---------------------------------------------------------------------------------------------------------------
// The barred Clifford algebra: 16 blades, generators e_0..e_3 with e_a e_a = eta_aa = (+1, -1, -1, -1).
// ---------------------------------------------------------------------------------------------------------------

fn eta(a: usize) -> i64 {
    if a == 0 { 1 } else { -1 }
}

/// The product of the blades `x` and `y` (bit masks): `(sign, blade)`.
fn blade_product(x: usize, y: usize) -> (i64, usize) {
    let mut swaps = 0u32;
    let mut a = x >> 1;
    while a != 0 {
        swaps += (a & y).count_ones();
        a >>= 1;
    }
    let mut sign = if swaps % 2 == 0 { 1 } else { -1 };
    let common = x & y;
    if (common & 0b1110).count_ones() % 2 == 1 {
        sign = -sign;
    }
    (sign, x ^ y)
}

/// A Clifford element with Gaussian-integer coefficients (scaled by an implicit power of 1/2 per projector).
type Element = [(i64, i64); 16];

fn times_generator(x: &Element, a: usize) -> Element {
    let mut out = [(0, 0); 16];
    for (blade, &(re, im)) in x.iter().enumerate() {
        if re == 0 && im == 0 {
            continue;
        }
        let (sign, b) = blade_product(blade, 1 << a);
        out[b].0 += sign * re;
        out[b].1 += sign * im;
    }
    out
}

/// `x (1 + s i E)` with `E = e_0 e_1 e_2 e_3`, `s = -1` for `projm`, `+1` for `projp` (times 1/2, implicit).
fn times_projector(x: &Element, s: i64) -> Result<Element, SecondRefusal> {
    let mut out = *x;
    for (blade, &(re, im)) in x.iter().enumerate() {
        if re == 0 && im == 0 {
            continue;
        }
        let (sign, b) = blade_product(blade, 0b1111);
        // (re + i im) * s i sign = s sign (-im + i re)
        let f = s * sign;
        out[b].0 = out[b]
            .0
            .checked_sub(f.checked_mul(im).ok_or_else(|| overflow("projector"))?)
            .ok_or_else(|| overflow("projector"))?;
        out[b].1 = out[b]
            .1
            .checked_add(f.checked_mul(re).ok_or_else(|| overflow("projector"))?)
            .ok_or_else(|| overflow("projector"))?;
    }
    Ok(out)
}

/// The sign of the permutation `values` of four distinct numbers 0..3 (`0` when two are equal).
fn permutation_sign(values: [usize; 4]) -> i64 {
    for i in 0..4 {
        for j in i + 1..4 {
            if values[i] == values[j] {
                return 0;
            }
        }
    }
    let mut sign = 1;
    for i in 0..4 {
        for j in i + 1..4 {
            if values[i] > values[j] {
                sign = -sign;
            }
        }
    }
    sign
}

/// The free part of an accumulated coefficient besides the scalar monomial: the momentum components (the sorted
/// `(momentum, component)` pairs, a commuting multiset of independent formal variables) and the barred components of
/// the external full slots (in the order of the sorted external labels).
type Free = (Vec<(u32, u8)>, Vec<u8>);

/// Per free part and per blade: the term's value without its coefficient and scalars, as Gaussian integers over
/// `2^projectors`.
fn term_blades(term: &Term) -> Result<BTreeMap<Free, Element>, SecondRefusal> {
    let externals = &term.externals;
    let (n, k) = (term.dummies.len(), externals.len());
    let assignments = 4u64.checked_pow((n + k) as u32).unwrap_or(u64::MAX);
    if assignments > MAX_ASSIGNMENTS {
        return Err(SecondRefusal::Limit(format!(
            "{assignments} label assignments > {MAX_ASSIGNMENTS}"
        )));
    }
    let index: BTreeMap<u32, usize> = term
        .dummies
        .iter()
        .enumerate()
        .map(|(i, d)| (*d, i))
        .collect();
    let external_index: BTreeMap<u32, usize> = externals
        .iter()
        .enumerate()
        .map(|(i, e)| (*e, i))
        .collect();
    // the momentum factors sorted by momentum label, each with the position of its dummy
    let mut momenta: Vec<(u32, usize)> = term.momenta.iter().map(|(p, a)| (*p, index[a])).collect();
    momenta.sort_unstable();
    // per (component tuple code, momentum code); the momentum code is the base-4 number of the components of the
    // sorted (momentum, component) pairs, whose labels are always the sorted labels of `momenta`
    let mut sums: BTreeMap<(u64, u64), Element> = BTreeMap::new();
    let mut values = vec![0usize; n];
    let mut components = vec![0usize; k];
    let mut pairs: Vec<(u32, usize)> = Vec::with_capacity(momenta.len());
    for tuple in 0..4u64.pow(k as u32) {
        let mut t = tuple;
        for c in components.iter_mut() {
            *c = (t % 4) as usize;
            t /= 4;
        }
        for code in 0..4u64.pow(n as u32) {
            let mut c = code;
            for v in values.iter_mut() {
                *v = (c % 4) as usize;
                c /= 4;
            }
            let value_of = |slot: Slot| match slot {
                Slot::Dummy(d) => values[index[&d]],
                Slot::External(e) => components[external_index[&e]],
            };
            // the metric of every contracted dummy pair
            let mut weight: i64 = values.iter().map(|v| eta(*v)).product();
            for &slots in &term.epsilons {
                weight *= permutation_sign(slots.map(&value_of));
            }
            if weight == 0 {
                continue;
            }
            // every PiBar(external, dummy): eta^{mm} on the barred diagonal, zero elsewhere
            if term
                .pibars
                .iter()
                .any(|&(e, bar)| values[index[&bar]] != components[external_index[&e]])
            {
                continue;
            }
            for &(e, _) in &term.pibars {
                weight *= eta(components[external_index[&e]]);
            }
            pairs.clear();
            pairs.extend(momenta.iter().map(|&(p, i)| (p, values[i])));
            pairs.sort_unstable();
            let momentum_code = pairs.iter().fold(0u64, |acc, &(_, c)| acc * 4 + c as u64);
            let mut element: Element = [(0, 0); 16];
            element[0] = (weight, 0);
            for factor in &term.line {
                element = match factor {
                    LineFactor::Gamma(d) => times_generator(&element, values[index[d]]),
                    LineFactor::ProjM => times_projector(&element, -1)?,
                    LineFactor::ProjP => times_projector(&element, 1)?,
                };
            }
            let acc = sums.entry((tuple, momentum_code)).or_insert([(0, 0); 16]);
            for (a, (re, im)) in acc.iter_mut().zip(element) {
                a.0 = a.0.checked_add(re).ok_or_else(|| overflow("blade sum"))?;
                a.1 = a.1.checked_add(im).ok_or_else(|| overflow("blade sum"))?;
            }
        }
    }
    // the codes back to the free parts
    let labels: Vec<u32> = momenta.iter().map(|(p, _)| *p).collect();
    let mut out = BTreeMap::new();
    for ((tuple, momentum_code), element) in sums {
        let mut t = tuple;
        let components: Vec<u8> = (0..k)
            .map(|_| {
                let c = (t % 4) as u8;
                t /= 4;
                c
            })
            .collect();
        let mut c = momentum_code;
        let mut free_momenta: Vec<(u32, u8)> = vec![(0, 0); labels.len()];
        for (slot, label) in free_momenta.iter_mut().zip(&labels).rev() {
            *slot = (*label, (c % 4) as u8);
            c /= 4;
        }
        out.insert((free_momenta, components), element);
    }
    Ok(out)
}

fn monomial_text(monomial: &[i64; SCALARS], rows: &[(u32, u32)]) -> String {
    let mut parts: Vec<String> = monomial
        .iter()
        .zip(SCALAR_NAMES)
        .filter(|(p, _)| **p != 0)
        .map(|(p, name)| {
            if *p == 1 {
                name.to_string()
            } else {
                format!("{name}^{p}")
            }
        })
        .collect();
    parts.extend(rows.iter().map(|(a, b)| format!("{ROW_LABEL}({a},{b})")));
    if parts.is_empty() {
        "1".into()
    } else {
        parts.join("*")
    }
}

fn decide_inner(text: &str) -> Result<SecondDecision, SecondRefusal> {
    if text == "0" {
        // the empty sum
        return Ok(SecondDecision::Zero);
    }
    decide_read(read_sum(text)?)
}

/// The terms of the sum written as `text`, each read and validated (never the literal `0`: the caller decides that).
fn read_sum(text: &str) -> Result<Vec<Term>, SecondRefusal> {
    if text.is_empty() || text.chars().any(char::is_whitespace) {
        return Err(malformed("an empty text or white space"));
    }
    let terms = split_top(text, '+')?;
    if terms.len() > MAX_TERMS {
        return Err(SecondRefusal::Limit(format!(
            "{} terms > {MAX_TERMS}",
            terms.len()
        )));
    }
    terms.iter().map(|t| read_term(t)).collect()
}

fn decide_terms_inner<S: AsRef<str>>(terms: &[S]) -> Result<SecondDecision, SecondRefusal> {
    if terms.is_empty() {
        return Err(malformed("an empty term list"));
    }
    let mut read: Vec<Term> = Vec::new();
    for (i, term) in terms.iter().enumerate() {
        let text = term.as_ref();
        if text == "0" {
            return Err(malformed(format!(
                "term {i} of the list is the literal 0"
            )));
        }
        read.extend(read_sum(text)?);
        if read.len() > MAX_TERMS {
            return Err(SecondRefusal::Limit(format!(
                "more than {MAX_TERMS} terms"
            )));
        }
    }
    decide_read(read)
}

/// The decision on validated terms: one free signature, then the exact accumulation.
fn decide_read(read: Vec<Term>) -> Result<SecondDecision, SecondRefusal> {
    let Some(first) = read.first() else {
        return Err(malformed("no term"));
    };
    let signature = (&first.externals, first.ends);
    if let Some(other) = read.iter().find(|t| (&t.externals, t.ends) != signature) {
        return Err(SecondRefusal::Signature(format!(
            "free signatures (external labels, spinor ends) {:?} and {:?}",
            signature,
            (&other.externals, other.ends)
        )));
    }
    // the work budget of the group, before anything is evaluated
    let mut work: u64 = 0;
    for term in &read {
        let assignments = 4u64.saturating_pow((term.dummies.len() + term.externals.len()) as u32);
        work = work.saturating_add(assignments.saturating_mul(term.line.len().max(1) as u64));
    }
    if work > MAX_WORK {
        return Err(SecondRefusal::Limit(format!(
            "a group work of {work} > {MAX_WORK} (label assignments times line length, summed over the terms)"
        )));
    }
    // per scalar monomial (with its row labels) and free part (momentum components, external components), per blade
    type Scalars<'a> = ([i64; SCALARS], &'a [(u32, u32)]);
    let mut sums: BTreeMap<(Scalars, Free), [G; 16]> = BTreeMap::new();
    for term in &read {
        let projectors = term
            .line
            .iter()
            .filter(|f| !matches!(f, LineFactor::Gamma(_)))
            .count();
        let scale = Q::new(1, 1i128 << projectors)?;
        for (free, element) in term_blades(term)? {
            let entry = sums.entry(((term.monomial, term.rows.as_slice()), free)).or_insert([G::ZERO; 16]);
            for (blade, (re, im)) in element.iter().enumerate() {
                if *re == 0 && *im == 0 {
                    continue;
                }
                let value = G {
                    re: Q::new(i128::from(*re), 1)?.mul(scale)?,
                    im: Q::new(i128::from(*im), 1)?.mul(scale)?,
                };
                entry[blade] = entry[blade].add(term.coefficient.mul(value)?)?;
            }
        }
    }
    // the label of a witness (module doc): the powers of pi, zeta(3) and N_g of the non-zero coefficients per free part
    // (the scalar monomial without them and without 3^(1/2) and HI(1,0,om1), the momentum components, the component
    // tuple, the blade), and whether the coefficient is free of these two constants and of row labels
    let reduced = |monomial: &[i64; SCALARS]| {
        let mut rest = *monomial;
        for number in [PI_INDEX, ZETA3_INDEX, ROOT3_INDEX, POLYLOG_INDEX, GENERATIONS_INDEX] {
            rest[number] = 0;
        }
        rest
    };
    let mut powers: BTreeMap<([i64; SCALARS], &Free, usize), Vec<(i64, i64, i64, bool)>> = BTreeMap::new();
    for (((monomial, rows), free), row) in &sums {
        for (blade, value) in row.iter().enumerate() {
            if !value.is_zero() {
                powers
                    .entry((reduced(monomial), free, blade))
                    .or_default()
                    .push((
                        monomial[PI_INDEX],
                        monomial[ZETA3_INDEX],
                        monomial[GENERATIONS_INDEX],
                        rows.is_empty() && monomial[ROOT3_INDEX] == 0 && monomial[POLYLOG_INDEX] == 0,
                    ));
            }
        }
    }
    let witness = |admitted: bool, (monomial, rows): &Scalars, free: &Free, blade: usize, value: &G| NonZeroWitness {
        admitted,
        components: free.1.clone(),
        blade: blade as u8,
        monomial: monomial_text(monomial, rows),
        momenta: free.0.clone(),
        coefficient: value.to_string(),
    };
    // the first admitted witness, else the first non-zero coefficient (not shown zero)
    let mut not_shown = None;
    for ((scalars, free), row) in &sums {
        for (blade, value) in row.iter().enumerate() {
            if value.is_zero() {
                continue;
            }
            // (a) no momentum component in the free part; among the free part's non-zero coefficients (b) one zeta(3)
            // power, or one pi power with zeta(3) powers in {0, 1}, (c) one N_g power, (d) no row label, (e) no
            // 3^(1/2) and no HI(1,0,om1) (a missing list is never admitted)
            let admitted = free.0.is_empty()
                && powers.get(&(reduced(&scalars.0), free, blade)).is_some_and(|list| {
                    let one_zeta3 = list.iter().all(|(_, z, _, _)| *z == list[0].1);
                    let one_pi = list.iter().all(|(p, z, _, _)| *p == list[0].0 && (*z == 0 || *z == 1));
                    let one_generations = list.iter().all(|(_, _, n, _)| *n == list[0].2);
                    let known = list.iter().all(|(_, _, _, known)| *known);
                    (one_zeta3 || one_pi) && one_generations && known
                });
            if admitted {
                return Ok(SecondDecision::NonZero(witness(true, scalars, free, blade, value)));
            }
            if not_shown.is_none() {
                not_shown = Some(witness(false, scalars, free, blade, value));
            }
        }
    }
    Ok(match not_shown {
        Some(w) => SecondDecision::NonZero(w),
        None => SecondDecision::Zero,
    })
}

#[cfg(test)]
mod tests {
    //! The three-loop extensions: per extension at least one ZERO, one non-zero and the named refusals that bound it.
    //! Spinor ends `hedge(2,1)` (start) and `hedge(1,1)` (end), spinor dummies from `d_100`, Lorentz dummies below
    //! 100, external full Lorentz slots `hedge(3..,1)`.

    use super::*;

    fn mink(dimension: &str, label: &str) -> String {
        format!("{MINK}({dimension},{label})")
    }

    fn d(n: u32) -> String {
        format!("{DUMMY}{n}")
    }

    fn hedge(n: u32) -> String {
        format!("{EXTERNAL}({n},1)")
    }

    /// The barred dummy slot `mink(4, d_n)`.
    fn bar(n: u32) -> String {
        mink(BARRED_DIMENSION, &d(n))
    }

    /// The external full slot `mink(dim, hedge(n,1))`.
    fn full(n: u32) -> String {
        mink(FULL_DIMENSION, &hedge(n))
    }

    fn bis(label: &str) -> String {
        format!("{BIS}(4,{label})")
    }

    fn gamma(from: &str, to: &str, mu: u32) -> String {
        format!("{GAMMA}({},{},{})", bis(from), bis(to), bar(mu))
    }

    fn pibar(external: u32, mu: u32) -> String {
        format!("{PIBAR}({},{})", full(external), bar(mu))
    }

    fn epsilon(slots: [String; 4]) -> String {
        format!("{EPS}({},{},{},{})", slots[0], slots[1], slots[2], slots[3])
    }

    fn momentum(n: u32, mu: u32) -> String {
        format!("{MOMENTUM}({n},{})", bar(mu))
    }

    /// The barred gammas `gamma(d_mu)` in order on the open line from `hedge(2,1)` to `hedge(1,1)`.
    fn line(mus: &[u32]) -> String {
        let mut labels = vec![hedge(2)];
        labels.extend((1..mus.len()).map(|i| d(99 + i as u32)));
        labels.push(hedge(1));
        let factors: Vec<String> = mus
            .iter()
            .enumerate()
            .map(|(i, mu)| gamma(&labels[i], &labels[i + 1], *mu))
            .collect();
        factors.join("*")
    }

    fn zero(what: &str, text: &str) {
        match decide(text) {
            SecondDecision::Zero => {}
            other => panic!("{what}: {other}"),
        }
    }

    fn non_zero(what: &str, text: &str) -> NonZeroWitness {
        match decide(text) {
            SecondDecision::NonZero(w) => w,
            other => panic!("{what}: {other}"),
        }
    }

    fn refused(what: &str, text: &str, name: &str) {
        match decide(text) {
            SecondDecision::Refused(r) => assert_eq!(r.name(), name, "{what}: {r}"),
            other => panic!("{what} was decided ({other}), not refused"),
        }
    }

    /// `PiBar(hedge(3), d_mu) gammabar(d_mu)`: the barred generator `e_m` at the external component `m`.
    fn x(mu: u32) -> String {
        format!("{}*{}", pibar(3, mu), line(&[mu]))
    }

    // -----------------------------------------------------------------------------------------------------------
    // E1: zeta(3) as a declared scalar.
    // -----------------------------------------------------------------------------------------------------------

    #[test]
    fn e1_zeta3_cancels_after_relabelling_and_alone_is_non_zero() {
        let g = COUPLINGS[0];
        let one = format!("{g}*{ZETA3}*{}", x(0));
        let other = format!("-1*{g}*{ZETA3}*{}", x(5));
        zero("zeta(3) X - zeta(3) X'", &format!("{one}+{other}"));
        let w = non_zero("zeta(3) X", &one);
        assert!(w.monomial.contains(ZETA3), "{w}");
        // zeta(3) and zeta(3)^2 are distinct monomials: they never cancel each other
        let squared = format!("-1*{g}*{ZETA3}^2*{}", x(5));
        non_zero("zeta(3) X - zeta(3)^2 X'", &format!("{one}+{squared}"));
        zero(
            "zeta(3)^2 X - zeta(3)^2 X'",
            &format!("{g}*{ZETA3}^2*{}+{squared}", x(0)),
        );
    }

    #[test]
    fn e1_only_zeta3_with_a_positive_power_is_a_scalar() {
        let x0 = x(0);
        refused("zeta(5)", &format!("symbolica::{{}}::zeta(5)*{x0}"), "Head");
        refused("zeta(3) of another namespace", &format!("zeta(3)*{x0}"), "Head");
        refused("zeta(3)^0", &format!("{ZETA3}^0*{x0}"), "Scalar");
        refused("zeta(3)^(-1)", &format!("{ZETA3}^(-1)*{x0}"), "Scalar");
        refused("zeta(3)^65", &format!("{ZETA3}^65*{x0}"), "Scalar");
        refused("zeta(3)^(1/2)", &format!("{ZETA3}^(1/2)*{x0}"), "Scalar");
    }

    // -----------------------------------------------------------------------------------------------------------
    // E2: barred external momenta.
    // -----------------------------------------------------------------------------------------------------------

    /// `P(n, d_a) PiBar(hedge(3), d_b) gammabar(d_a) gammabar(d_b)`.
    fn p_slash(n: u32, a: u32, b: u32) -> String {
        format!("{}*{}*{}", momentum(n, a), pibar(3, b), line(&[a, b]))
    }

    #[test]
    fn e2_momenta_cancel_after_relabelling_and_alone_are_non_zero() {
        let g = COUPLINGS[0];
        let one = format!("{g}*{}", p_slash(0, 0, 1));
        zero("P X - P X'", &format!("{one}+-1*{g}*{}", p_slash(0, 5, 6)));
        let w = non_zero("P X", &one);
        assert_eq!(w.momenta.len(), 1, "{w}");
        assert!(w.to_string().contains("momentum components p0["), "{w}");
        // two momenta are independent: they never cancel each other
        non_zero("P(0) X - P(1) X'", &format!("{one}+-1*{g}*{}", p_slash(1, 5, 6)));
    }

    #[test]
    fn e2_momentum_components_commute() {
        // P(0,a) P(0,b) gammabar_a gammabar_b = p0.p0: the antisymmetric part cancels only if p0[a] p0[b] = p0[b] p0[a]
        let tail = |mus: &[u32]| format!("{}*{}", pibar(3, 9), line(mus));
        let slashed = format!("{}*{}*{}", momentum(0, 0), momentum(0, 1), tail(&[0, 1, 9]));
        let square = format!("-1*{}*{}*{}", momentum(0, 0), momentum(0, 0), tail(&[9]));
        zero("pslash pslash - p.p", &format!("{slashed}+{square}"));
        non_zero("pslash pslash alone", &slashed);
    }

    #[test]
    fn e2_the_momentum_grammar_is_exact() {
        let rest = format!("{}*{}", pibar(3, 1), line(&[0, 1]));
        let with = |p: String| format!("{p}*{rest}");
        let full_dummy = mink(FULL_DIMENSION, &d(0));
        refused("a full momentum slot (dummy)", &with(format!("{MOMENTUM}(0,{full_dummy})")), "Slot");
        refused(
            "a full momentum slot (external)",
            &format!("{MOMENTUM}(0,{})*{}*{}", full(4), pibar(3, 0), line(&[0])),
            "Slot",
        );
        refused("a non-canonical momentum label", &with(format!("{MOMENTUM}(01,{})", bar(0))), "Number");
        refused("a negative momentum label", &with(format!("{MOMENTUM}(-1,{})", bar(0))), "Number");
        refused("a momentum label out of range", &with(format!("{MOMENTUM}({MAX_LABEL},{})", bar(0))), "Label");
        refused("a momentum of arity 1", &with(format!("{MOMENTUM}({})", bar(0))), "Slot");
        refused("a momentum head of another print", &with(format!("gammalooprs::{{}}::P(0,{})", bar(0))), "Head");
        refused("a squared momentum factor", &with(format!("{}^2", momentum(0, 0))), "Slot");
        refused(
            "an unpaired momentum dummy",
            &format!("{}*{}*{}", momentum(0, 7), pibar(3, 0), line(&[0])),
            "Incidence",
        );
    }

    /// The four-dimensional Schouten identity with one epsilon and one momentum: the antisymmetrisation of
    /// `p^mu eps^{abcd}` over five barred indices vanishes. Here `mu, a, b, c, d = d_0 .. d_4`, contracted with the
    /// line `gammabar_mu gammabar_a gammabar_b gammabar_c gammabar_d gammabar_9` and `PiBar(hedge(3), d_9)`.
    fn schouten_with_a_momentum() -> Vec<String> {
        let tail = format!("{}*{}", pibar(3, 9), line(&[0, 1, 2, 3, 4, 9]));
        [
            ("1", [1, 2, 3, 4], 0),
            ("-1", [0, 2, 3, 4], 1),
            ("-1", [1, 0, 3, 4], 2),
            ("-1", [1, 2, 0, 4], 3),
            ("-1", [1, 2, 3, 0], 4),
        ]
        .iter()
        .map(|(c, slots, mu)| format!("{c}*{}*{}*{tail}", epsilon(slots.map(bar)), momentum(0, *mu)))
        .collect()
    }

    #[test]
    fn e2_the_schouten_identity_with_a_momentum_is_zero() {
        let terms = schouten_with_a_momentum();
        zero("Schouten (one epsilon, one momentum)", &terms.join("+"));
        non_zero("Schouten without its last term", &terms[..4].join("+"));
    }

    // -----------------------------------------------------------------------------------------------------------
    // E3: zero to three external full slots.
    // -----------------------------------------------------------------------------------------------------------

    fn projector(head: &str, from: &str, to: &str) -> String {
        format!("{head}({},{})", bis(from), bis(to))
    }

    /// A term with one momentum and no external full slot: `P(n, d_0) gammabar(d_0) projm` on the open line
    /// `hedge(2,1) -> d_1 -> hedge(1,1)`, times made-up powers of two couplings, `zeta(3)` and `pi^-6`.
    fn one_momentum_term(coefficient: &str, n: u32) -> String {
        format!(
            "{coefficient}*{}^4*{}^3*{}*{}*{}*{ZETA3}*{PI}^(-6)",
            COUPLINGS[0],
            COUPLINGS[2],
            momentum(n, 0),
            gamma(&hedge(2), &d(1), 0),
            projector(PROJM, &d(1), &hedge(1)),
        )
    }

    #[test]
    fn e3_no_external_slot_with_one_momentum_is_non_zero() {
        let text = format!("{}+{}", one_momentum_term("(17𝑖/3500)", 1), one_momentum_term("(17𝑖/110)", 0));
        let w = non_zero("two terms with one momentum each", &text);
        assert!(w.components.is_empty(), "{w}");
        assert!(!w.momenta.is_empty(), "{w}");
        assert!(w.to_string().contains("external components []"), "{w}");
        let relabelled = one_momentum_term("-1", 0).replace(&d(0), &d(7));
        zero("the term minus itself relabelled", &format!("{}+{relabelled}", one_momentum_term("1", 0)));
    }

    #[test]
    fn e3_no_external_slot_gammabar_contracted_is_four() {
        // gammabar_a gammabar^a = 4 = 4 (projm + projp) on the open line
        let contracted = line(&[0, 0]);
        let minus = |head: &str| format!("-4*{}", projector(head, &hedge(2), &hedge(1)));
        zero("gammabar.gammabar - 4", &format!("{contracted}+{}+{}", minus(PROJM), minus(PROJP)));
        let w = non_zero("gammabar.gammabar - 4 projm", &format!("{contracted}+{}", minus(PROJM)));
        assert!(w.components.is_empty(), "{w}");
    }

    #[test]
    fn e3_two_external_slots_on_two_pibars() {
        // {gammabar^m, gammabar^n} = 2 eta^{mn} (projm + projp), m and n the components of hedge(3) and hedge(4)
        let two = |a: u32, b: u32| format!("{}*{}", pibar(3, a), pibar(4, b));
        let anticommutator = [
            format!("{}*{}", two(0, 1), line(&[0, 1])),
            format!("{}*{}", two(1, 0), line(&[0, 1])),
        ];
        let metric = |head: &str| format!("-2*{}*{}", two(0, 0), projector(head, &hedge(2), &hedge(1)));
        let mut terms = anticommutator.to_vec();
        terms.push(metric(PROJM));
        terms.push(metric(PROJP));
        zero("{gammabar^m, gammabar^n} - 2 eta^{mn}", &terms.join("+"));
        let w = non_zero("gammabar^m gammabar^n", &anticommutator[0]);
        assert_eq!(w.components.len(), 2, "{w}");
        assert!(w.to_string().contains("external components [0, 0]"), "{w}");
    }

    #[test]
    fn e3_two_external_slots_on_one_epsilon() {
        let term = |first: u32, second: u32| {
            format!("{}*{}", epsilon([full(first), full(second), bar(0), bar(1)]), line(&[0, 1]))
        };
        zero("eps antisymmetric in its two external slots", &format!("{}+{}", term(3, 4), term(4, 3)));
        non_zero("eps with two external slots", &term(3, 4));
    }

    #[test]
    fn e3_the_external_slots_are_bounded() {
        let ends = || projector(PROJM, &hedge(2), &hedge(1));
        refused(
            "a full external slot on a gamma",
            &format!("{GAMMA}({},{},{})", bis(&hedge(2)), bis(&hedge(1)), full(3)),
            "Slot",
        );
        refused(
            "mismatched external sets",
            &format!("{}+{}*{}", x(0), pibar(4, 0), line(&[0])),
            "Signature",
        );
        refused("one external and none", &format!("{}+{}", x(0), line(&[0, 0])), "Signature");
        refused(
            "an external slot used twice",
            &format!("{}*{}*{}", pibar(3, 0), pibar(3, 1), line(&[0, 1])),
            "Incidence",
        );
        refused(
            "four external slots",
            &format!("{}*{}", epsilon([full(3), full(4), full(5), full(6)]), ends()),
            "Limit",
        );
        // the external slots count in the assignments: 4^(11 + 2) > MAX_ASSIGNMENTS
        let mut mus = vec![0, 1];
        for mu in 2..11 {
            mus.extend([mu, mu]);
        }
        refused(
            "4^(11 + 2) assignments",
            &format!("{}*{}", epsilon([full(3), full(4), bar(0), bar(1)]), line(&mus)),
            "Limit",
        );
    }

    // -----------------------------------------------------------------------------------------------------------
    // E4: up to three epsilons.
    // -----------------------------------------------------------------------------------------------------------

    #[test]
    fn e4_epsilon_epsilon_is_minus_six_delta() {
        // eps^{abcd} eps_{abce} = -6 delta^d_e (eps^{0123} = +1, metric (+,-,-,-)): contracted with
        // gammabar_d gammabar^e it is -6 . 4 = -24, cancelled by 6 gammabar_f gammabar^f
        let pair = format!("{}*{}", epsilon([0, 1, 2, 3].map(bar)), epsilon([0, 1, 2, 4].map(bar)));
        let contracted = format!("{pair}*{}", line(&[3, 4]));
        zero("eps.eps gammabar gammabar + 6 gammabar.gammabar", &format!("{contracted}+6*{}", line(&[5, 5])));
        non_zero("eps.eps gammabar gammabar + 5 gammabar.gammabar", &format!("{contracted}+5*{}", line(&[5, 5])));
        non_zero("eps.eps gammabar gammabar alone", &contracted);
    }

    #[test]
    fn e4_epsilon_epsilon_with_two_external_slots_is_minus_six_eta() {
        // eps^{m abc} eps^{n}_{abc} = -6 eta^{mn}, and PiBar(hedge(3), d_5) PiBar(hedge(4), d_5) = eta^{mn}
        let both = |head: &str| projector(head, &hedge(2), &hedge(1));
        let pair = format!(
            "{}*{}",
            epsilon([full(3), bar(0), bar(1), bar(2)]),
            epsilon([full(4), bar(0), bar(1), bar(2)])
        );
        let metric = format!("{}*{}", pibar(3, 5), pibar(4, 5));
        let terms = [
            format!("{pair}*{}", both(PROJM)),
            format!("{pair}*{}", both(PROJP)),
            format!("6*{metric}*{}", both(PROJM)),
            format!("6*{metric}*{}", both(PROJP)),
        ];
        zero("eps eps + 6 eta (two external slots)", &terms.join("+"));
        non_zero("eps eps (two external slots) alone", &terms[..2].join("+"));
    }

    /// The Schouten identity with two epsilons: `p^mu` of [`schouten_with_a_momentum`] replaced by the vector
    /// `V^mu = eps^{mu e f g} p0_e p1_f p2_g` (`e, f, g = d_5, d_6, d_7`), no external slot, the line
    /// `gammabar_mu gammabar_a gammabar_b gammabar_c gammabar_d`.
    fn schouten_with_two_epsilons() -> Vec<String> {
        let vector = |mu: u32| {
            format!(
                "{}*{}*{}*{}",
                epsilon([mu, 5, 6, 7].map(bar)),
                momentum(0, 5),
                momentum(1, 6),
                momentum(2, 7)
            )
        };
        let tail = line(&[0, 1, 2, 3, 4]);
        [
            ("1", [1, 2, 3, 4], 0),
            ("-1", [0, 2, 3, 4], 1),
            ("-1", [1, 0, 3, 4], 2),
            ("-1", [1, 2, 0, 4], 3),
            ("-1", [1, 2, 3, 0], 4),
        ]
        .iter()
        .map(|(c, slots, mu)| format!("{c}*{}*{}*{tail}", epsilon(slots.map(bar)), vector(*mu)))
        .collect()
    }

    #[test]
    fn e4_the_schouten_identity_with_two_epsilons_is_zero() {
        let terms = schouten_with_two_epsilons();
        zero("Schouten (two epsilons)", &terms.join("+"));
        non_zero("Schouten (two epsilons) without its last term", &terms[..4].join("+"));
    }

    #[test]
    fn e4_the_epsilons_are_bounded() {
        let ends = projector(PROJM, &hedge(2), &hedge(1));
        let four = [[0, 1, 2, 3], [0, 1, 2, 3], [4, 5, 6, 7], [4, 5, 6, 7]].map(|s| epsilon(s.map(bar)));
        refused("four epsilons", &format!("{}*{ends}", four.join("*")), "Limit");
        let three = format!("{}*{}", four[..3].join("*"), line(&[4, 5, 6, 7]));
        non_zero("three epsilons", &three);
        let full_dummy = mink(FULL_DIMENSION, &d(0));
        refused(
            "a full dummy on the second epsilon",
            &format!("{}*{}*{ends}", epsilon([0, 1, 2, 3].map(bar)), epsilon([full_dummy, bar(1), bar(2), bar(3)])),
            "Slot",
        );
    }

    // -----------------------------------------------------------------------------------------------------------
    // E5: the work budget of a group.
    // -----------------------------------------------------------------------------------------------------------

    #[test]
    fn e5_an_over_budget_group_is_refused_before_evaluation() {
        // 11 dummies (4^11 = MAX_ASSIGNMENTS: admitted per term), a line of 22 gammas: work 22 . 2^22 per term;
        // 50 terms give 1100 . 2^22 > 2^32
        let mut mus = Vec::new();
        for mu in 0..11 {
            mus.extend([mu, mu]);
        }
        let group = vec![line(&mus); 50].join("+");
        match decide(&group) {
            SecondDecision::Refused(r) => {
                assert_eq!(r.name(), "Limit", "{r}");
                assert!(r.to_string().contains("a group work of"), "{r}");
            }
            other => panic!("the over-budget group was decided ({other}), not refused"),
        }
    }

    // -----------------------------------------------------------------------------------------------------------
    // A mixed number is a factor only in its brackets.
    // -----------------------------------------------------------------------------------------------------------

    /// The counterexample `F*Z*L+S*Z*R+(-1+𝑖)*Z*L+(1+𝑖)*Z*R`, with `F` and `S` the first two coefficients, `Z` =
    /// zeta(3), and `L` and `R` the projectors `projm` and `projp` between the open line's two ends.
    fn mixed_number_terms(first: &str, second: &str) -> String {
        let l = projector(PROJM, &hedge(2), &hedge(1));
        let r = projector(PROJP, &hedge(2), &hedge(1));
        format!("{first}*{ZETA3}*{l}+{second}*{ZETA3}*{r}+(-1+𝑖)*{ZETA3}*{l}+(1+𝑖)*{ZETA3}*{r}")
    }

    #[test]
    fn a_mixed_number_without_its_brackets_is_refused() {
        // read as whole factors, 1-𝑖 and -1-𝑖 cancel the bracketed terms (a false ZERO); under ordinary precedence
        // the sum is zeta(3) (projp - projm)
        let text = mixed_number_terms("1-𝑖", "-1-𝑖");
        match decide(&text) {
            SecondDecision::Refused(r) => {
                assert_eq!(r.name(), "Number", "{r}");
                assert!(r.to_string().contains("a mixed number without its brackets"), "{r}");
            }
            other => panic!("the counterexample was decided ({other}), not refused"),
        }
        zero("the counterexample with its mixed numbers bracketed", &mixed_number_terms("(1-𝑖)", "(-1-𝑖)"));
    }

    #[test]
    fn a_bracketed_mixed_number_is_one_factor() {
        let x0 = x(0);
        non_zero("(3/2-𝑖/4) X", &format!("(3/2-𝑖/4)*{x0}"));
        zero("(3/2-𝑖/4) X + (-3/2+𝑖/4) X", &format!("(3/2-𝑖/4)*{x0}+(-3/2+𝑖/4)*{x0}"));
        refused("3/2-𝑖/4 X without brackets", &format!("3/2-𝑖/4*{x0}"), "Number");
    }

    // -----------------------------------------------------------------------------------------------------------
    // The witness label: admitted or not shown zero.
    // -----------------------------------------------------------------------------------------------------------

    #[test]
    fn witness_admitted_without_momenta_with_one_zeta3_power_or_one_pi_power() {
        let g = COUPLINGS[0];
        // no zeta(3), several pi powers
        let w = non_zero("pi^-2 X + pi^-4 X'", &format!("{PI}^(-2)*{}+{PI}^(-4)*{}", x(0), x(5)));
        assert!(w.admitted, "{w}");
        assert!(w.to_string().starts_with("admitted; external component 0, blade "), "{w}");
        // zeta(3) alone
        let w = non_zero("zeta(3) X", &format!("{g}*{ZETA3}*{}", x(0)));
        assert!(w.admitted, "{w}");
        // a pi^-6 + b zeta(3) pi^-6: one pi power, zeta(3) powers 0 and 1 (Apery)
        let w = non_zero("a pi^-6 X + b zeta(3) pi^-6 X'", &format!("{PI}^(-6)*{}+3*{ZETA3}*{PI}^(-6)*{}", x(0), x(5)));
        assert!(w.admitted, "{w}");
        // one zeta(3) power under several pi powers
        let w = non_zero(
            "zeta(3)^2 (pi^-2 X + pi^-4 X')",
            &format!("{ZETA3}^2*{PI}^(-2)*{}+{ZETA3}^2*{PI}^(-4)*{}", x(0), x(5)),
        );
        assert!(w.admitted, "{w}");
    }

    #[test]
    fn witness_not_shown_zero() {
        // a zeta(3) pi^-3 + b pi^-6: two pi powers and two zeta(3) powers in one free part
        let w = non_zero("a zeta(3) pi^-3 X + b pi^-6 X'", &format!("{ZETA3}*{PI}^(-3)*{}+2*{PI}^(-6)*{}", x(0), x(5)));
        assert!(!w.admitted, "{w}");
        assert!(w.to_string().starts_with("not_shown_zero; external component "), "{w}");
        // zeta(3)^0 beside zeta(3)^2 under one pi power
        let w = non_zero("(1 + zeta(3)^2) pi^-6 X", &format!("{PI}^(-6)*{}+{ZETA3}^2*{PI}^(-6)*{}", x(0), x(5)));
        assert!(!w.admitted, "{w}");
        // momentum components in every free part
        let two = format!("{}+{}", one_momentum_term("(17𝑖/3500)", 1), one_momentum_term("(17𝑖/110)", 0));
        let w = non_zero("two terms with one momentum each", &two);
        assert!(!w.admitted, "{w}");
        assert!(w.to_string().starts_with("not_shown_zero; external components [], blade "), "{w}");
        assert!(w.to_string().contains(", momentum components p"), "{w}");
    }

    #[test]
    fn witness_an_admitted_free_part_is_preferred() {
        // the momentum term's coefficients come first in the key order (monomial 1 before g) and are not shown zero;
        // the g X term's are admitted, so the sum is provably not zero
        let g = COUPLINGS[0];
        let w = non_zero("P X + g X'", &format!("{}+{g}*{}", p_slash(0, 0, 1), x(5)));
        assert!(w.admitted, "{w}");
        assert!(w.momenta.is_empty() && w.monomial == g, "{w}");
    }

    // -----------------------------------------------------------------------------------------------------------
    // E7: a barred momentum in a slot of an epsilon.
    // -----------------------------------------------------------------------------------------------------------

    /// `P(n, mink(4))`, in the place of a slot.
    fn inserted(n: u32) -> String {
        format!("{MOMENTUM}({n},{MINK}({BARRED_DIMENSION}))")
    }

    #[test]
    fn e7_a_momentum_in_a_slot_is_the_contraction_written_out() {
        for at in 0..4usize {
            let free: Vec<u32> = vec![1, 2, 3];
            let slots = |own: String| {
                let mut rest = free.iter().map(|n| bar(*n));
                std::array::from_fn(|i| if i == at { own.clone() } else { rest.next().expect("three others") })
            };
            let short = format!("{}*{}", epsilon(slots(inserted(1))), line(&free));
            let written = format!("{}*{}*{}", momentum(1, 7), epsilon(slots(bar(7))), line(&free));
            zero("short - written", &format!("{short}+-1*{written}"));
            non_zero("short + written", &format!("{short}+{written}"));
            let w = non_zero("short alone", &short);
            assert!(!w.admitted && w.momenta.len() == 1, "{w}");
            // another momentum does not cancel it
            non_zero("P(1) - P(0)", &format!("{short}+-1*{}*{}", epsilon(slots(inserted(0))), line(&free)));
        }
        // moved by one slot: the sign of the epsilon
        let first = format!("{}*{}", epsilon([inserted(0), bar(1), bar(2), bar(3)]), line(&[1, 2, 3]));
        let second = format!("{}*{}", epsilon([bar(1), inserted(0), bar(2), bar(3)]), line(&[1, 2, 3]));
        zero("eps(P,a,b,c) + eps(a,P,b,c)", &format!("{first}+{second}"));
        non_zero("eps(P,a,b,c) - eps(a,P,b,c)", &format!("{first}+-1*{second}"));
    }

    #[test]
    fn e7_two_momenta_in_slots_are_two_contractions() {
        // P(0)^a P(1)^b is antisymmetrised by the epsilon: the same momentum twice vanishes, two exchanged change sign
        let with = |p: u32, q: u32| format!("{}*{}", epsilon([inserted(p), inserted(q), bar(1), bar(2)]), line(&[1, 2]));
        zero("eps(P,P,a,b)", &with(0, 0));
        zero("eps(P,Q,a,b) + eps(Q,P,a,b)", &format!("{}+{}", with(0, 1), with(1, 0)));
        non_zero("eps(P,Q,a,b)", &with(0, 1));
        let written = format!(
            "{}*{}*{}*{}",
            momentum(0, 8),
            momentum(1, 9),
            epsilon([bar(8), bar(9), bar(1), bar(2)]),
            line(&[1, 2])
        );
        zero("eps(P,Q,a,b) - written out", &format!("{}+-1*{written}", with(0, 1)));
        // on two epsilons: their new dummies are two
        let pair = |a: [String; 4], b: [String; 4]| format!("{}*{}*{}", epsilon(a), epsilon(b), line(&[1, 4]));
        let short = pair([inserted(0), bar(1), bar(2), bar(3)], [inserted(0), bar(4), bar(2), bar(3)]);
        let written = format!(
            "{}*{}*{}",
            momentum(0, 8),
            momentum(0, 9),
            pair([bar(8), bar(1), bar(2), bar(3)], [bar(9), bar(4), bar(2), bar(3)])
        );
        zero("two epsilons - written out", &format!("{short}+-1*{written}"));
        non_zero("two epsilons", &short);
    }

    #[test]
    fn e7_only_a_barred_momentum_and_only_in_an_epsilon() {
        let with = |slot: String| format!("{}*{}", epsilon([slot, bar(1), bar(2), bar(3)]), line(&[1, 2, 3]));
        refused("a full momentum", &with(format!("{MOMENTUM}(0,{MINK}({FULL_DIMENSION}))")), "Slot");
        refused("a hatted momentum", &with(format!("{MOMENTUM}(0,{MINK}(-4+{FULL_DIMENSION}))")), "Slot");
        refused("a barred slot without a label or a momentum", &with(format!("{MINK}({BARRED_DIMENSION})")), "Slot");
        refused("a momentum with an index of its own", &with(momentum(0, 4)), "Slot");
        refused("a momentum with a label of another spelling", &with(format!("{MOMENTUM}(01,{MINK}(4))")), "Number");
        refused("a momentum label out of range", &with(format!("{MOMENTUM}({MAX_LABEL},{MINK}(4))")), "Label");
        refused("a momentum head of another print", &with(format!("gammalooprs::{{}}::P(0,{MINK}(4))")), "Slot");
        refused("a power of a momentum", &with(format!("{}^2", inserted(0))), "Slot");
        refused("a sum of momenta", &with(format!("{}+{}", inserted(0), inserted(1))), "Malformed");
        let slashed = format!("{GAMMA}({},{},{})", bis(&hedge(2)), bis(&hedge(1)), inserted(0));
        refused("a momentum in a gamma", &slashed, "Slot");
        let carried = format!("{PIBAR}({},{})*{}", full(3), inserted(0), line(&[1, 1]));
        refused("a momentum in PiBar", &carried, "Slot");
        refused("a momentum without a tensor", &format!("{}*{}", inserted(0), line(&[1, 1])), "Slot");
    }

    /// The clash of dummies: the new dummy has the number [`MAX_LABEL`]. A text that writes this number is refused, and
    /// a dummy just below it stays another one.
    #[test]
    fn e7_a_written_dummy_is_never_the_new_one() {
        let slots = |a: u32| [inserted(0), bar(a), bar(2), bar(3)];
        let clash = |a: u32| format!("{}*{}", epsilon(slots(a)), line(&[a, 2, 3]));
        refused("the number of the new dummy", &clash(MAX_LABEL), "Label");
        let below = clash(MAX_LABEL - 1);
        zero("the number below it", &format!("{below}+-1*{}", clash(1)));
        non_zero("the number below it, alone", &below);
    }

    // -----------------------------------------------------------------------------------------------------------
    // E8: the constant `3^(1/2)*HI(1,0,om1)` of massive integrals.
    // -----------------------------------------------------------------------------------------------------------

    #[test]
    fn e8_the_root_of_three_and_the_polylogarithm_are_formal_variables() {
        let (g, c) = (COUPLINGS[0], format!("{ROOT3}*{POLYLOG}"));
        let one = format!("{g}*{c}*{}", x(0));
        zero("c X - c X'", &format!("{one}+-1*{g}*{POLYLOG}*{ROOT3}*{}", x(5)));
        let w = non_zero("c X", &one);
        assert!(w.monomial.contains(ROOT3) && w.monomial.contains(POLYLOG), "{w}");
        // what is known of the numbers is not enough to call a sum with them not zero
        assert!(!w.admitted, "{w}");
        // each is a variable of its own: with, without and squared never cancel, nor does the square of the root give 3
        for (what, other) in [
            ("nothing", String::new()),
            ("the root alone", format!("{ROOT3}*")),
            ("the polylogarithm alone", format!("{POLYLOG}*")),
            ("the polylogarithm squared", format!("{ROOT3}*{POLYLOG}^2*")),
            ("zeta(3)", format!("{ZETA3}*")),
        ] {
            let w = non_zero(what, &format!("{one}+-1*{g}*{other}{}", x(5)));
            assert!(!w.admitted, "{what}: {w}");
        }
        let square = format!("{g}*({ROOT3})^2*{}", x(0));
        zero("the square of the root less itself", &format!("{square}+-1*{square}"));
        non_zero("the square of the root less 3", &format!("{square}+-3*{g}*{}", x(5)));
        // a free part without them beside it is admitted as before
        let w = non_zero("c X + g_s X", &format!("{one}+{}*{}", COUPLINGS[2], x(0)));
        assert!(w.admitted && w.monomial == COUPLINGS[2], "{w}");
    }

    #[test]
    fn e8_no_other_root_and_no_other_word_is_a_scalar() {
        let x0 = x(0);
        for root in [
            "2^(1/2)",
            "5^(1/2)",
            "12^(1/2)",
            "3^(1/3)",
            "3^(3/2)",
            "3^(-1/2)",
            "(3)^(1/2)",
            "3^(1/2)^2",
            "(3^(1/2))^(-1)",
            "(3^(1/2))^0",
        ] {
            refused(root, &format!("{root}*{POLYLOG}*{x0}"), "Scalar");
        }
        let hi = |word: &str| format!("vakint::{{}}::HI({word})");
        for word in [
            hi("0,1,vakint::{}::om1"),
            hi("-1,0,vakint::{}::om1"),
            hi("1,0,0,vakint::{}::om1"),
            hi("1,0,om1"),
            hi("1,0,1"),
            POLYLOG.replace("HI", "HR"),
            POLYLOG.replacen("vakint::{}::", "", 1),
            "vakint::{}::om1".into(),
            "vakint::{}::cl2".into(),
            "symbolica::{}::euler_gamma".into(),
        ] {
            refused(&word, &format!("{ROOT3}*{word}*{x0}"), "Head");
        }
        for power in ["0", "(-1)", "(1/2)", "65"] {
            refused(power, &format!("{POLYLOG}^{power}*{x0}"), "Scalar");
        }
    }

    // -----------------------------------------------------------------------------------------------------------
    // E9: the number of generations and the row labels.
    // -----------------------------------------------------------------------------------------------------------

    /// `lab(a,b)`.
    fn lab(a: u32, b: u32) -> String {
        format!("{ROW_LABEL}({a},{b})")
    }

    /// Three terms whose sum is zero without scalars: `X - 3 X' + 2 X''`, each times one of `scalars`.
    fn three(scalars: [&str; 3]) -> String {
        format!("{}*{}+-3*{}*{}+2*{}*{}", scalars[0], x(0), scalars[1], x(5), scalars[2], x(7))
    }

    #[test]
    fn e9_the_number_of_generations_is_a_formal_variable() {
        let n = GENERATIONS;
        zero("N_g (X - 3 X' + 2 X'')", &three([n; 3]));
        let squared = format!("{n}^2");
        zero("N_g^2 (X - 3 X' + 2 X'')", &three([&squared; 3]));
        zero("N_g N_g X - N_g^2 X'", &format!("{n}*{n}*{}+-1*{squared}*{}", x(0), x(5)));
        // different powers never cancel, and N_g is never a number: zero only at N_g = 3, at 1, at 0
        for (what, text) in [
            ("(N_g - 3) X", format!("{n}*{}+-3*{}", x(0), x(5))),
            ("(N_g^2 - 3 N_g) X", format!("{squared}*{}+-3*{n}*{}", x(0), x(5))),
            ("(N_g^2 - 9) X", format!("{squared}*{}+-9*{}", x(0), x(5))),
            ("(N_g - 1) X", format!("{n}*{}+-1*{}", x(0), x(5))),
        ] {
            let w = non_zero(what, &text);
            assert!(!w.admitted, "{what}: {w}");
        }
        // one power only: not zero for every positive N_g, a proof
        let w = non_zero("N_g X", &format!("{n}*{}", x(0)));
        assert!(w.admitted && w.monomial == n, "{w}");
        let w = non_zero("N_g X + 2 N_g X'", &format!("{n}*{}+2*{n}*{}", x(0), x(5)));
        assert!(w.admitted, "{w}");
        // another coupling is another free part
        let g = COUPLINGS[0];
        let w = non_zero("(N_g - 3) X + g X'", &format!("{n}*{}+-3*{}+{g}*{}", x(0), x(5), x(7)));
        assert!(w.admitted && w.monomial == g, "{w}");
    }

    #[test]
    fn e9_the_generations_grammar_is_exact() {
        let with = |factor: &str| format!("{factor}*{}", x(0));
        refused("N_g^0", &with(&format!("{GENERATIONS}^0")), "Scalar");
        refused("N_g^(-1)", &with(&format!("{GENERATIONS}^(-1)")), "Scalar");
        refused("N_g^(1/2)", &with(&format!("{GENERATIONS}^(1/2)")), "Scalar");
        refused("N_g^65", &with(&format!("{GENERATIONS}^65")), "Scalar");
        refused("N_g^40 N_g^40", &with(&format!("{GENERATIONS}^40*{GENERATIONS}^40")), "Scalar");
        refused("N_g(1)", &with(&format!("{GENERATIONS}(1)")), "Head");
        for other in ["N_g", "UFO::{}::N_c", "UFO::{}::N_gg", "UFO::{}::n_g", "gammalooprs::{}::N_g", "UFO::N_g"] {
            refused(other, &with(other), "Head");
        }
    }

    #[test]
    fn e9_each_row_label_is_a_formal_variable() {
        let (a, b, c) = (lab(18, 3), lab(19, 3), lab(18, 5));
        zero("lab (X - 3 X' + 2 X'')", &three([&a; 3]));
        zero("two rows, each zero", &format!("{}+{}", three([&a; 3]), three([&b; 3])));
        // zero only if two labels are taken as equal, or a label as 1
        for (what, text) in [
            ("another structure", three([&a, &a, &b])),
            ("another vertex", three([&a, &a, &c])),
            ("a and b exchanged", three([&lab(3, 5), &lab(3, 5), &lab(5, 3)])),
            ("lab X - X'", format!("{a}*{}+-1*{}", x(0), x(5))),
            ("lab lab' X - lab X'", format!("{a}*{c}*{}+-1*{a}*{}", x(0), x(5))),
        ] {
            let w = non_zero(what, &text);
            assert!(!w.admitted, "{what}: {w}");
        }
        // two labels in one term: a product of two variables, in any order
        zero("lab lab' X - lab' lab X'", &format!("{a}*{c}*{}+-1*{c}*{a}*{}", x(0), x(5)));
        let w = non_zero("lab lab' X", &format!("{c}*{a}*{}", x(0)));
        assert!(!w.admitted && w.monomial == format!("{a}*{c}"), "{w}");
        zero("N_g lab (X - 3 X' + 2 X'')", &three([&format!("{GENERATIONS}*{a}"); 3]));
        // a coefficient without a label is a proof only where no term with a label could cancel it
        let g = COUPLINGS[0];
        let w = non_zero("lab X + g X'", &format!("{a}*{}+{g}*{}", x(0), x(5)));
        assert!(w.admitted && w.monomial == g, "{w}");
    }

    #[test]
    fn e9_the_row_label_grammar_is_exact() {
        let with = |factor: &str| format!("{factor}*{}", x(0));
        let lab_of = |args: &str| with(&format!("{ROW_LABEL}({args})"));
        for args in ["1", "1,2,3", "", "1,", "(1,2)"] {
            refused(&format!("lab({args})"), &lab_of(args), "Scalar");
        }
        for args in ["01,2", "1,02", "-1,2", "1,n", "1/2,3", "1+1,2", "1.0,2"] {
            refused(&format!("lab({args})"), &lab_of(args), "Number");
        }
        refused("a label out of range", &lab_of(&format!("{MAX_LABEL},1")), "Label");
        refused("a label out of range", &lab_of(&format!("1,{MAX_LABEL}")), "Label");
        let one = lab(1, 2);
        for power in ["^2", "^1", "^0", "^(-1)", "^(1/2)"] {
            refused(power, &with(&format!("{one}{power}")), "Scalar");
        }
        refused("(lab)^2", &with(&format!("({one})^2")), "Scalar");
        refused("the same label twice", &with(&format!("{one}*{one}")), "Scalar");
        refused("three labels", &with(&format!("{one}*{}*{}", lab(1, 3), lab(1, 4))), "Limit");
        for other in ["UFO::{}::lab", "lab(1,2)", "UFO::{}::label(1,2)", "UFO::{}::Lab(1,2)", "UFO::{x}::lab(1,2)"] {
            refused(other, &with(other), "Head");
        }
    }
}
