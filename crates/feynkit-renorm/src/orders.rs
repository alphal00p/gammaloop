//! Matching at order `l >= 2` on the all-order basis (port of the order-`l`
//! part of the oracle's `matching` module; report 02_method sec:m-algorithm
//! steps 5-8).
//!
//! # Units
//!
//! Class data are amplitudes in `(i/(16 pi^2))^l` (graphs with `L < l` loops
//! after [`Laurent::in_order`]); every fitted functional, `C_j`, `S_j` and the
//! trees are vertex functions in `(1/(16 pi^2))^l`. Every readout `R` is
//! multiplied by `i^(l-1)` ([`vertex_phase`]) before it is compared with a
//! local functional, and nowhere else.
//!
//! # Fits (binding rules of the port, as at order 1)
//!
//! * Every fit is made on elements of the all-order basis (any list of
//!   [`Element`]s with their classes) over the classes of [`fit_classes`]
//!   (the leg classes with full Dirac legs and the classes of the all-order
//!   enumeration, which also has the classes with hatted structures only).
//! * The rows are the oracle's layout ([`crate::matching::counts`]) in every
//!   fit dimension; the system is solved per connected component
//!   ([`crate::matching::components`]) and must be unique.
//! * **The channel loop**: the rational part and every declared constant
//!   admitted at order `l` ([`crate::constants::admitted`]: `zeta3` at three
//!   loops) are fitted as channels of their own ([`channels`]); a monomial the
//!   class rule ([`crate::constants::ClassAdmission`]) does not admit at a key a
//!   readout sums is refused naming the classes and the key
//!   ([`MatchingError::Readout`]).
//! * **The dimension set is derived, never the caller's** ([`DimensionSet`]):
//!   from the largest number `h` of hatted (or full) gamma matrices and `t` of
//!   further hatted contractions, metric traces and explicit `d` of the basis
//!   elements and of the data ([`TermBound`]; over several keys the set of
//!   maximal bounds, [`BoundSet`]), the set of dimensions that decides every
//!   such term; the fit is made in [`FIT_DIMENSIONS`] and verified on
//!   independent samples in every dimension of the set (at least one that is
//!   not a fit dimension, rule 2). Terms that no set within [`MAX_DIMENSION`]
//!   decides are refused by name ([`OrderError::DimensionBound`]). The set is
//!   recorded ([`DimensionRecord`]) for the store header.
//!
//! # Outputs
//!
//! * [`match_poles`]: `C_j`, `j = 1..l`, of `deltaS^(l) = (1/(16 pi^2))^l sum_j
//!   C_j eps^-j` on the ghost-number-0 all-order basis, per channel; from the
//!   simple pole the diagnostics of `P C_1` (four-dimensional part
//!   `b`-closed, spanned by the field and parameter directions) and the
//!   renormalisation constants when they are determined.
//! * [`pole_identity`]: C2, `i^(l-1) pole(j) + V_{b_d C_j} + V_{S_j} = 0` on
//!   every ghost-number-1 fit class, unprojected, per channel, the failing
//!   classes named.
//! * [`match_local`]: any readout (or sum of readouts) of the class data as a
//!   vertex function on basis elements, per channel (the remainders and the
//!   auxiliary per-key data of bookkeeping B\*, C5).
//! * [`c7`]: the relations of the higher poles on abstract data and the
//!   higher-pole form of the pole identity (`pole_identity_higher`).

pub mod c7;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use symbolica::atom::{Atom, AtomView, Symbol};
use thiserror::Error;

use crate::{
    bases::{AllOrderBasis, AllOrderElement},
    classes::{all_order_classes, canonical, leg_classes},
    exact::{PrimeField, PrimeSequence},
    fingerprint::{Fingerprinter, ISign, Samples},
    functional::{Density, LocalFunctional, heads},
    matching::{
        ClassData, Direction, Element, Evaluator, MatchingError, OrderContext, SingularResult,
        combine, components, counts, ghost_number, linalg, poly_at, solve_components, verify,
        vertex_phase,
    },
    params::{ParameterSpace, ParametricMatrix, Polynomial, parametric_rows},
    readout::{Key, Laurent, RATIONAL, Readout, ReadoutError},
};

// ============================================================================================ errors

/// Errors of the order-`l` matching.
#[derive(Debug, Error)]
pub enum OrderError {
    /// From the order-1 layer (fits, verification, readouts, the layers below).
    #[error(transparent)]
    Matching(#[from] MatchingError),
    /// The terms of the basis and the data need dimensions above the stated bound: refused, never
    /// decided in too few dimensions.
    #[error(
        "{what}: terms with h = {h} hatted gamma matrices and t = {t} further hatted contractions are decided only by dimensions up to D = {needed}, above the stated bound D <= {bound}{carrier}"
    )]
    DimensionBound {
        /// The step.
        what: String,
        /// Hatted gamma matrices.
        h: usize,
        /// Further hatted contractions, traces, explicit `d`.
        t: usize,
        /// Some term holds a hatted object (`D = 4` does not count).
        hatted: bool,
        /// The largest dimension of the smallest set (of consecutive even
        /// dimensions, with the fit dimensions) that rule 1 needs.
        needed: usize,
        /// The bound.
        bound: usize,
        /// The item that carries the undecided element of a set of bounds
        /// ([`BoundSet`]): `""`, or `" (an element of the maximal bounds
        /// {..}, carried by ..)"`.
        carrier: String,
    },
    /// A tree of the pole identity contains the dimension `d` explicitly: the
    /// expansion of `[V_T]_{eps^-j}` in `d = 4 - 2 eps` across the pole orders is
    /// not implemented (the oracle refuses the same).
    #[error(
        "pole identity of the pole order {j}: {pieces:?} contain the dimension d explicitly; [V_T]_eps^-{j} needs d = 4 - 2 eps expanded across the pole orders, which is not implemented"
    )]
    ExplicitD {
        /// The pole order.
        j: u32,
        /// The pieces (`S_j[channel]`, `b_d <element>`).
        pieces: Vec<String>,
    },
    /// A quadratic piece that still carries `pi` (the loop factor was not stripped).
    #[error("{0}")]
    LoopFactor(String),
    /// The renormalisation constants of the result are not determined.
    #[error("renormalisation constants of order {order} not determined: {reason}")]
    Constants {
        /// The order.
        order: u32,
        /// The reason.
        reason: String,
    },
    /// The bound of the data is missing, below the data, or not attributed.
    #[error("{what}: {why}")]
    Bound {
        /// The step.
        what: String,
        /// The reason.
        why: String,
    },
    /// An invalid request (a pole order outside `1..=l`, an empty basis, an
    /// unknown channel, a check with nothing to evaluate, ...).
    #[error("{0}")]
    Invalid(String),
    /// The fields of a zero decision are refused ([`crate::exact::ZeroFields`]).
    #[error(transparent)]
    ZeroFields(#[from] crate::exact::ZeroFieldsError),
    /// A fit on hermitian columns (ghost number 0) of a model with complex
    /// parameters reconstructed a coefficient with a non-zero imaginary part
    /// (the two embeddings of `i` disagree): the data are not hermitian (over
    /// `GF(p)` alone, where `i` is a number, a missing adjoint half would be
    /// solvable).
    #[error("NonHermitianFit: {0}")]
    NonHermitianFit(Box<NonHermitianColumn>),
    /// A fit of a model with a symbolic multiplicity: the data are not a
    /// polynomial on the support of the coefficients (the `N_g` exponent of an
    /// element bounded by `l - #traces` of its structure, with the grading of
    /// the order): `N_g^k` beyond the bound, or another monomial outside it.
    #[error(
        "OutOfSupport: {what}: the coefficients of {elements:?} are not polynomials on their supports (N_g^k with k <= {order} - #traces of the element's structure; the grading of order {order}) (refused)"
    )]
    OutOfSupport {
        /// The fit.
        what: String,
        /// The loop order.
        order: u32,
        /// The elements (and the channel) whose reconstruction failed.
        elements: Vec<String>,
    },
    /// The fields of a zero decision ([`crate::exact::decision_fields`]) do not
    /// agree: refused by the refusal's name (`FieldsDisagree`: the standard
    /// pair and the independent pair disagree, the signature of a wrong
    /// reconstruction; `StandardPairDisagree`, `IndependentPairDisagree`).
    #[error("{what}: {refusal}")]
    Fields {
        /// The decision.
        what: String,
        /// The refusal of [`crate::exact::fields_verdict`].
        refusal: crate::exact::FieldsRefusal,
    },
    /// A decision at a boundary of the `sm_ng` path refused before its fields were evaluated
    /// (`FieldsOverlap`, `ProducerFieldsMissing`; [`crate::ng_cert`]).
    #[error("{what}: {refusal}")]
    Cert {
        /// The decision.
        what: String,
        /// The refusal.
        refusal: crate::ng_cert::CertError,
    },
}

/// A refusal of [`crate::ng_cert`] at the zero decision as an [`OrderError`]: the fields disagreeing is
/// [`OrderError::Fields`] (recorded in [`fields_refusals`]), the other refusals [`OrderError::Cert`].
fn fields_refused(what: String, e: crate::ng_cert::CertError) -> OrderError {
    let e = match e {
        crate::ng_cert::CertError::Fields { refusal, .. } => OrderError::Fields { what, refusal },
        refusal => OrderError::Cert { what, refusal },
    };
    if let Ok(mut v) = FIELDS_REFUSALS.lock() {
        v.push(e.to_string());
    }
    e
}

/// The first column of a fit on hermitian columns whose coefficient has an
/// imaginary part ([`OrderError::NonHermitianFit`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NonHermitianColumn {
    /// The fit.
    pub what: String,
    /// The element (column).
    pub element: String,
    /// Its class.
    pub class: String,
    /// Its flavour structure (`-` without flavour).
    pub word: String,
    /// The power of the symbolic multiplicity in the monomial (`-` without one).
    pub ng_power: String,
    /// The exponents of the parameter monomial.
    pub monomial: Vec<i64>,
    /// The imaginary part of the coefficient.
    pub imaginary: String,
}

impl std::fmt::Display for NonHermitianColumn {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}: the coefficient of {} (class {}, flavour {}, N_g power {}, monomial {:?}) has the imaginary part {} on a hermitian column (refused)",
            self.what, self.element, self.class, self.word, self.ng_power, self.monomial, self.imaginary
        )
    }
}

macro_rules! layer {
    ($e:expr) => {
        $e.map_err(|e| OrderError::Matching(MatchingError::Layer(e.to_string())))
    };
}

// ============================================================================================ dimensions

/// The fingerprint dimensions of the fits of order `l >= 2`, used jointly: the
/// default "fits in 6, 8, verification in 10"; the verification adds `12` and
/// `14` where rule 1 asks for them ([`DimensionSet::derive`],
/// [`MAX_DIMENSION`]).
pub const FIT_DIMENSIONS: [usize; 2] = [6, 8];

/// The stated bound of the dimension sets: the fingerprint engine evaluates
/// `D = 4, 6, ..., 14` (spinors of `2^(D/2)` components). Terms that only a
/// dimension above it would decide are refused ([`OrderError::DimensionBound`]).
/// One definition: the evaluator's ([`crate::fingerprint::MAX_DIMENSION`]),
/// so that raising it raises the bound of the order-l fits with it.
pub use crate::fingerprint::MAX_DIMENSION;

/// The largest number `h` of hatted (or full) gamma matrices and `t` of further
/// hatted index contractions, metric traces and explicit factors `d` in a term,
/// counted as an upper bound ([`TermBound::of_functional`]): every `gamma`,
/// `gammahat` counts in `h`; every power of `d` counts in `t`, and so does
/// every full or hatted metric (`g`, `ghat`) whose two indices are both
/// contracted inside the coefficient (neither on a field slot nor on a
/// derivative: such a metric closes a chain or a trace of hatted indices).
/// A functional's labels count as well ([`TermBound::of_functional`]):
/// two derivatives on one label are a full scalar product (`t`), a derivative
/// or a field slot on the label of another field slot a full object with an
/// open index (`h`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TermBound {
    /// Hatted gamma matrices.
    pub h: usize,
    /// Further hatted contractions, traces, explicit `d`.
    pub t: usize,
    /// Some term holds a hatted (or full) object: a hatted or full gamma
    /// matrix, a hatted or full metric (open indices included), a hatted or full
    /// scalar product. Such a term vanishes identically at `D = 4`, so `D = 4`
    /// never counts towards deciding it ([`decides`]). Conservative: one hatted
    /// term marks the whole bound.
    pub hatted: bool,
}

impl TermBound {
    /// The componentwise maximum.
    pub fn max(self, other: TermBound) -> TermBound {
        TermBound {
            h: self.h.max(other.h),
            t: self.t.max(other.t),
            hatted: self.hatted || other.hatted,
        }
    }

    /// The bound of a coefficient (the maximum over the terms of a sum);
    /// `external`: the index labels on field slots (open indices of the term).
    ///
    /// A head that carries a Lorentz label is counted by its rule in the one
    /// list [`crate::functional::lorentz_heads`] (a Lorentz `delta` like the
    /// full metric `g`, its trace as `d`); a head outside the list that carries
    /// one is refused by name, never an uncounted factor (fail closed).
    ///
    /// # Errors
    ///
    /// [`OrderError::Bound`] naming the head that has no counting rule.
    pub fn of_atom(view: AtomView, external: &BTreeSet<String>) -> Result<TermBound, OrderError> {
        TermBound::count(view, external, &BTreeSet::new())
    }

    /// [`TermBound::of_atom`] with the labels on field slots (`slots`) and on
    /// derivatives (`derivatives`) apart: a full momentum or a full metric
    /// contracted with derivatives only is a full scalar product (`t`), with a
    /// field slot a full object with an open index (`h`).
    ///
    /// # Errors
    ///
    /// As [`TermBound::of_atom`].
    pub fn count(
        view: AtomView,
        slots: &BTreeSet<String>,
        derivatives: &BTreeSet<String>,
    ) -> Result<TermBound, OrderError> {
        use crate::functional::{
            LabelKind, LorentzCount, carries_lorentz_label, label_kind, lorentz_count,
        };
        let hd = heads();
        let open = |a: &AtomView| {
            let a = format!("{a}");
            slots.contains(&a) || derivatives.contains(&a)
        };
        let on_derivative = |a: &AtomView| derivatives.contains(&format!("{a}"));
        let one = |h: usize, t: usize| TermBound { h, t, hatted: true };
        Ok(match view {
            AtomView::Fun(f) => {
                let s = f.get_symbol();
                if let Some(kind) = label_kind(view) {
                    if kind == LabelKind::Lorentz {
                        return Err(uncounted(view, "a Lorentz label standing as a factor"));
                    }
                    return Ok(TermBound::default());
                }
                if s == hd.sp || s == hd.sphat {
                    // a hatted (or full) scalar product counts in t
                    return Ok(one(0, 1));
                }
                let args: Vec<AtomView> = f.iter().collect();
                let lorentz = args.iter().any(|a| carries_lorentz_label(*a));
                match lorentz_count(s) {
                    Some(LorentzCount::Gamma) => one(1, 0),
                    Some(LorentzCount::Metric) if s == hd.delta && !lorentz => {
                        // a Kronecker delta of another space
                        TermBound::default()
                    }
                    Some(LorentzCount::Metric) => {
                        // a hatted (or full) metric with an open index counts like a hatted
                        // gamma in h; one contracted inside the term (a chain or a trace) counts in
                        // t; one whose indices sit on derivatives only is a full scalar
                        // product of two momenta (t). A Lorentz `delta` is the full metric.
                        if args.iter().all(on_derivative) {
                            one(0, 1)
                        } else if args.iter().any(open) {
                            one(1, 0)
                        } else {
                            one(0, 1)
                        }
                    }
                    Some(LorentzCount::Momentum) => match args.get(1) {
                        // a full momentum contracted with a derivative is a full
                        // scalar product (t)
                        Some(i) if on_derivative(i) => one(0, 1),
                        // a full momentum with an open index is a full bosonic object
                        // with an open index: it counts like a hatted gamma in h (its index
                        // contracted inside the term: with a barred metric it is barred, with a
                        // gamma or a metric that object counts, with another momentum see Mul)
                        Some(i) if open(i) => one(1, 0),
                        _ => TermBound::default(),
                    },
                    Some(LorentzCount::FourDimensional) => TermBound::default(),
                    None if lorentz => {
                        return Err(uncounted(
                            view,
                            &format!(
                                "the head {} carries a Lorentz label and has no counting rule (functional::lorentz_heads)",
                                s.get_stripped_name()
                            ),
                        ));
                    }
                    None => TermBound::default(),
                }
            }
            AtomView::Var(v) => {
                if v.get_symbol() == hd.d {
                    TermBound {
                        h: 0,
                        t: 1,
                        hatted: false,
                    }
                } else {
                    TermBound::default()
                }
            }
            AtomView::Pow(p) => {
                let (base, exp) = p.get_base_exp();
                if carries_lorentz_label(exp) {
                    return Err(uncounted(view, "a Lorentz label in an exponent"));
                }
                let b = TermBound::count(base, slots, derivatives)?;
                if let AtomView::Fun(f) = base
                    && f.get_symbol() == hd.p
                    && b == TermBound::default()
                {
                    // p(k, mu)^n with mu inside the term: n / 2 full scalar products (t)
                    let n = match exp {
                        AtomView::Num(_) => format!("{exp}").parse::<usize>().unwrap_or(2),
                        _ => 2,
                    };
                    return Ok(one(0, (n / 2).max(1)));
                }
                let n = match exp {
                    AtomView::Num(_) => format!("{exp}").parse::<i64>().unwrap_or(1).max(1),
                    _ => 1,
                };
                let n = usize::try_from(n).unwrap_or(1);
                TermBound {
                    h: b.h * n,
                    t: b.t * n,
                    hatted: b.hatted,
                }
            }
            AtomView::Mul(m) => {
                let mut b = TermBound::default();
                for a in m.iter() {
                    b = b.sum(TermBound::count(a, slots, derivatives)?);
                }
                // two full momenta contracted with each other inside the term: a full
                // scalar product (t)
                let mut seen: BTreeMap<String, usize> = BTreeMap::new();
                for a in m.iter() {
                    if let AtomView::Fun(f) = a
                        && f.get_symbol() == hd.p
                        && let Some(i) = f.iter().nth(1)
                        && !open(&i)
                    {
                        *seen.entry(format!("{i}")).or_insert(0) += 1;
                    }
                }
                let pairs = seen.values().filter(|n| **n == 2).count();
                TermBound::sum(
                    b,
                    TermBound {
                        h: 0,
                        t: pairs,
                        hatted: pairs > 0,
                    },
                )
            }
            AtomView::Add(a) => {
                let mut b = TermBound::default();
                for x in a.iter() {
                    b = b.max(TermBound::count(x, slots, derivatives)?);
                }
                b
            }
            AtomView::Num(_) => TermBound::default(),
        })
    }

    /// The sum of two counts (the objects of one term).
    pub fn sum(self, other: TermBound) -> TermBound {
        TermBound {
            h: self.h + other.h,
            t: self.t + other.t,
            hatted: self.hatted || other.hatted,
        }
    }

    /// The bound of a functional (the maximum over its monomials).
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn of_functional(f: &LocalFunctional) -> Result<TermBound, OrderError> {
        let mut out = TermBound::default();
        for m in layer!(f.density().monomials())? {
            let slots: BTreeSet<String> = m
                .occurrences
                .iter()
                .flat_map(|o| o.slots.iter())
                .map(|a| format!("{a}"))
                .collect();
            let derivatives: BTreeSet<String> = m
                .occurrences
                .iter()
                .flat_map(|o| o.derivatives.iter())
                .map(|a| format!("{a}"))
                .filter(|a| !slots.contains(a))
                .collect();
            let inner = TermBound::count(m.coefficient.as_view(), &slots, &derivatives)?;
            out = out.max(inner.sum(implicit_contractions(&m)));
        }
        Ok(out)
    }

    /// The bound of the parts of several functionals on the given classes
    /// (classes compared as sorted field lists).
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn on_classes(
        fs: &[LocalFunctional],
        classes: &[Vec<String>],
    ) -> Result<TermBound, OrderError> {
        let wanted: BTreeSet<Vec<String>> = classes
            .iter()
            .map(|c| {
                let mut c = c.clone();
                c.sort();
                c
            })
            .collect();
        let mut out = TermBound::default();
        for f in fs {
            for (c, part) in layer!(f.by_class())? {
                let mut c = c.clone();
                c.sort();
                if wanted.contains(&c) {
                    out = out.max(TermBound::of_functional(&part)?);
                }
            }
        }
        Ok(out)
    }

    /// The bound of several functionals.
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn of_functionals<'a>(
        fs: impl IntoIterator<Item = &'a LocalFunctional>,
    ) -> Result<TermBound, OrderError> {
        let mut out = TermBound::default();
        for f in fs {
            out = out.max(TermBound::of_functional(f)?);
        }
        Ok(out)
    }

    /// The partial order of rule 1: every term of bound `self` is a term of
    /// bound `other` (`h <= h'`, `t <= t'`, and a hatted bound only below a
    /// hatted one). [`decides`] is monotone in it.
    pub fn within(self, other: TermBound) -> bool {
        self.h <= other.h && self.t <= other.t && (!self.hatted || other.hatted)
    }
}

/// The full objects a monomial of a functional writes through its labels alone
/// (counted in every kind): a Lorentz label on two derivatives is a full
/// scalar product of two momenta (`t`); on a derivative and a field slot, a
/// full momentum with an open index (`h`); on two field slots, a full metric
/// with open indices (`h`). Labels that also occur in the coefficient are
/// counted there ([`TermBound::of_atom`]: a barred metric projects the hatted
/// part away, a full one counts).
fn implicit_contractions(m: &crate::functional::Monomial) -> TermBound {
    use crate::functional::{LabelKind, label_kind};
    let mut coef_labels: BTreeSet<String> = BTreeSet::new();
    collect_labels(m.coefficient.as_view(), &mut coef_labels);
    // label -> (on slots, on derivatives)
    let mut on: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for o in &m.occurrences {
        for a in &o.slots {
            if label_kind(a.as_view()) == Some(LabelKind::Lorentz) {
                on.entry(format!("{a}")).or_default().0 += 1;
            }
        }
        for a in &o.derivatives {
            on.entry(format!("{a}")).or_default().1 += 1;
        }
    }
    let mut b = TermBound::default();
    for (l, (slots, ders)) in on {
        if slots + ders != 2 || coef_labels.contains(&l) {
            continue;
        }
        if ders == 2 {
            b.t += 1;
        } else {
            b.h += 1;
        }
        b.hatted = true;
    }
    b
}

/// The refusal of a count (fail closed): an object that carries a Lorentz label rule 1 has no rule
/// for.
fn uncounted(view: AtomView, why: &str) -> OrderError {
    OrderError::Bound {
        what: "rule 1 count".into(),
        why: format!("{view}: {why}: refused, never an uncounted factor"),
    }
}

/// Every index label (`lor`, `spin`, ...) that occurs in `view`.
fn collect_labels(view: AtomView, out: &mut BTreeSet<String>) {
    if crate::functional::label_kind(view).is_some() {
        out.insert(format!("{view}"));
        return;
    }
    match view {
        AtomView::Fun(f) => f.iter().for_each(|a| collect_labels(a, out)),
        AtomView::Mul(m) => m.iter().for_each(|a| collect_labels(a, out)),
        AtomView::Add(a) => a.iter().for_each(|x| collect_labels(x, out)),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            collect_labels(b, out);
            collect_labels(e, out);
        }
        _ => {}
    }
}

/// The bound of several keys, classes or a fit ("the largest" read as the set of maximal bounds):
/// the SET of maximal bounds under the partial order [`TermBound::within`] (an antichain), never
/// the componentwise maximum (keys at `(1, 2)` and `(2, 1)` have the maximal bounds `{(1, 2), (2,
/// 1)}`, not `(2, 2)`, which no key has). A set of dimensions decides it when it decides every
/// element. Each element keeps the first item that carries it (e.g. `class X X, record 3, key (1,
/// 1)`), which a refusal names.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BoundSet {
    /// The maximal bounds, each with the first item that carries it.
    pub maximal: BTreeMap<TermBound, Option<String>>,
}

impl From<TermBound> for BoundSet {
    fn from(b: TermBound) -> Self {
        BoundSet::single(b)
    }
}

impl BoundSet {
    /// One bound.
    pub fn single(b: TermBound) -> Self {
        BoundSet {
            maximal: [(b, None)].into(),
        }
    }

    /// Adds `b` (carried by `carrier`): dropped if some element is above it,
    /// else it replaces the elements below it. True if the set changed.
    pub fn insert(&mut self, b: TermBound, carrier: Option<String>) -> bool {
        if self.maximal.keys().any(|e| b.within(*e)) {
            return false;
        }
        self.maximal.retain(|e, _| !e.within(b));
        self.maximal.insert(b, carrier);
        true
    }

    /// Adds every element of `other` (with its carrier).
    pub fn extend(&mut self, other: &BoundSet) {
        for (b, c) in &other.maximal {
            self.insert(*b, c.clone());
        }
    }

    /// The elements (sorted).
    pub fn elements(&self) -> Vec<TermBound> {
        self.maximal.keys().copied().collect()
    }

    /// The bound when the set has exactly one element.
    pub fn as_single(&self) -> Option<TermBound> {
        (self.maximal.len() == 1).then(|| *self.maximal.keys().next().expect("one"))
    }

    /// The first element `dimensions` do not decide, with its carrier (an
    /// empty set stands for the zero bound).
    pub fn undecided(&self, dimensions: &[usize]) -> Option<(TermBound, Option<&str>)> {
        if self.maximal.is_empty() {
            let z = TermBound::default();
            return (!decides(dimensions, z)).then_some((z, None));
        }
        self.maximal
            .iter()
            .find(|(b, _)| !decides(dimensions, **b))
            .map(|(b, c)| (*b, c.as_deref()))
    }

    /// True if `dimensions` decide every element ([`decides`]).
    pub fn decided_by(&self, dimensions: &[usize]) -> bool {
        self.undecided(dimensions).is_none()
    }

    /// The first element not below `b` in `(h, t)` (a declaration `b` that
    /// does not cover it is below the set).
    pub fn above(&self, b: TermBound) -> Option<TermBound> {
        self.maximal.keys().copied().find(|e| below(b, *e))
    }

    /// The maximal bounds of the TERMS of a functional (counted on the literal text): every term of every
    /// monomial's expanded coefficient counted apart ([`TermBound::count`] with the monomial's field-slot and
    /// derivative labels, plus the full objects its labels write alone), so that terms of incomparable bounds stay
    /// separate elements (never their componentwise maximum, which no term has). M13-ng derives its dimensions from
    /// it (`m13_ng::values`).
    ///
    /// # Errors
    ///
    /// From the functionals; [`OrderError::Bound`] for a head without a counting rule.
    pub fn of_functional_terms(f: &LocalFunctional) -> Result<BoundSet, OrderError> {
        use symbolica::atom::AtomCore;
        let mut out = BoundSet::default();
        for m in layer!(f.density().monomials())? {
            let slots: BTreeSet<String> = m
                .occurrences
                .iter()
                .flat_map(|o| o.slots.iter())
                .map(|a| format!("{a}"))
                .collect();
            let derivatives: BTreeSet<String> = m
                .occurrences
                .iter()
                .flat_map(|o| o.derivatives.iter())
                .map(|a| format!("{a}"))
                .filter(|a| !slots.contains(a))
                .collect();
            let implicit = implicit_contractions(&m);
            let expanded = m.coefficient.expand();
            let terms: Vec<AtomView> = match expanded.as_view() {
                AtomView::Add(a) => a.iter().collect(),
                v => vec![v],
            };
            for t in terms {
                out.insert(TermBound::count(t, &slots, &derivatives)?.sum(implicit), None);
            }
        }
        Ok(out)
    }

    /// `h = 2, t = 1` for one element, `h = 1, t = 2; h = 2, t = 1` for several.
    pub fn describe(&self) -> String {
        if self.maximal.is_empty() {
            return "h = 0, t = 0".to_owned();
        }
        self.maximal
            .keys()
            .map(|b| format!("h = {}, t = {}", b.h, b.t))
            .collect::<Vec<_>>()
            .join("; ")
    }
}

/// True if the set of dimensions decides every term of bound `b`: for every antisymmetric rank `k <= h`, `k = h mod 2`,
/// the number of its dimensions with `D >= 4 + k` exceeds `(h - k)/2 + t`. `D = 4` decides only terms without any
/// hatted (or full) object ([`TermBound::hatted`]): for a term with one it vanishes identically, so its count starts at
/// `D = 6` for every rank (`D >= 4 + max(k, 1)`); for a purely four-dimensional term `D = 4` counts at `k = 0`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::orders::{TermBound, decides};
/// // the table of 2.9: (6, 8, 10) decides h <= 5 at t = 0, h <= 3 at t = 1, h <= 1 at t = 2
/// assert!(decides(&[6, 8, 10], TermBound { h: 5, t: 0, hatted: true }));
/// assert!(!decides(&[6, 8, 10], TermBound { h: 6, t: 0, hatted: true }));
/// assert!(decides(&[6, 8, 10], TermBound { h: 3, t: 1, hatted: true }) && !decides(&[6, 8, 10], TermBound { h: 4, t: 1, hatted: true }));
/// assert!(decides(&[6, 8, 10], TermBound { h: 1, t: 2, hatted: true }) && !decides(&[6, 8, 10], TermBound { h: 2, t: 2, hatted: true }));
/// // (4, 6, 8): h <= 4 at t = 0, h <= 2 at t = 1, h = 0 at t = 2
/// // a term without a hatted object: D = 4 counts, (4, 6, 8) decides h <= 4 at t = 0, t <= 2 at h = 0
/// assert!(decides(&[4, 6, 8], TermBound { h: 4, t: 0, hatted: false }) && !decides(&[4, 6, 8], TermBound { h: 5, t: 0, hatted: false }));
/// assert!(decides(&[4, 6, 8], TermBound { h: 0, t: 2, hatted: false }) && !decides(&[4, 6, 8], TermBound { h: 1, t: 2, hatted: false }));
/// // a term with one: D = 4 never counts; (d-6)(d-8)(d-10) on a hatted element is not decided by (4, 6, 8, 10)
/// assert!(!decides(&[4, 6, 8], TermBound { h: 0, t: 2, hatted: true }));
/// assert!(!decides(&[4, 6, 8, 10], TermBound { h: 0, t: 3, hatted: true }));
/// assert!(decides(&[4, 6, 8, 10], TermBound { h: 0, t: 3, hatted: false }));
/// // a coefficient (D - 6)(D - 8)(D - 10) (t = 3) is not decided by (6, 8, 10)
/// assert!(!decides(&[6, 8, 10], TermBound { h: 0, t: 3, hatted: true }));
/// assert!(decides(&[6, 8, 10, 12], TermBound { h: 0, t: 3, hatted: true }));
/// ```
pub fn decides(dimensions: &[usize], b: TermBound) -> bool {
    // for a term with a hatted object k runs over every value <= h (hatted bosonic objects carry rank
    // of either parity) and D = 4 never counts; without one, the ranks of the gamma matrices (k = h mod 2)
    let (mut k, step) = if b.hatted { (0, 1) } else { (b.h % 2, 2) };
    while k <= b.h {
        let degree = (b.h - k) / 2 + b.t;
        let low = if b.hatted { k.max(1) } else { k };
        let n = dimensions.iter().filter(|&&d| d >= 4 + low).count();
        if n <= degree {
            return false;
        }
        k += step;
    }
    true
}

/// The bound bare numbers of a class must declare at least: `h <= I + omega`,
/// `t <= omega / 2`, with `I` the Lorentz indices of the legs (sources
/// included) and `omega` the superficial degree (the dimension bound of the
/// ghost number minus the dimensions of the legs).
///
/// # Errors
///
/// [`OrderError::Invalid`] for an unknown field; from the classes.
pub fn number_bound(model: &crate::spec::Model, class: &[String]) -> Result<TermBound, OrderError> {
    let fields = model.fields();
    let (mut lorentz, mut dim) = (0usize, crate::classes::Q::int(0));
    let mut ghost = 0;
    for n in class {
        let fi = fields
            .field(n)
            .map_err(|e| OrderError::Invalid(format!("class {class:?}: {e}")))?;
        lorentz += fi
            .slots
            .iter()
            .filter(|s| matches!(s.space, crate::fields::Space::Lorentz))
            .count();
        dim = dim + crate::classes::Q::from_rational(&fi.dimension);
        ghost += fi.ghost_number;
    }
    let bound = layer!(crate::classes::dimension_bound(model, ghost))?;
    let omega = (bound - dim).floor();
    let omega = usize::try_from(omega.max(0)).unwrap_or(0);
    Ok(TermBound {
        h: lorentz + omega,
        t: omega / 2,
        hatted: true,
    })
}

/// The dimensions of a fit and of its verification, derived from the terms
/// that can occur ([`DimensionSet::derive`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DimensionSet {
    /// The fit dimensions (jointly).
    pub fit: Vec<usize>,
    /// The verification dimensions that are not fit dimensions (rule 2: at least one).
    pub check: Vec<usize>,
    /// The bounds the set was derived from (data and basis): the maximal
    /// bounds ([`BoundSet`]), every one decided.
    pub bounds: BoundSet,
    /// Where the data's part of the bound came from (set by the fit).
    pub data_bound: Option<BoundRecord>,
    /// Whether the fit was verified (set by the fit).
    pub verification: Verification,
}

/// The verification of a fit as its result records it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verification {
    /// Not (yet) run: a derived set before its fit.
    NotRun,
    /// Verified on independent samples (samples per class).
    Verified(usize),
    /// Switched off, for the reason given.
    Skipped(String),
}

/// The largest dimension of the smallest set of consecutive even dimensions
/// (from `D = 4`, with the fit dimensions) that decides the bound, without an
/// upper limit: what a refusal names.
pub fn needed_dimension(fit: &[usize], bound: TermBound) -> usize {
    let mut all: Vec<usize> = fit.to_vec();
    let top = fit.iter().copied().max().unwrap_or(4);
    all.extend((4..top).step_by(2).filter(|d| !fit.contains(d)));
    let mut next = top + 2;
    all.push(next);
    while !decides(&all, bound) {
        next += 2;
        all.push(next);
    }
    next
}

impl DimensionSet {
    /// The set for `fit` dimensions and terms of bound `bound`: the
    /// verification dimensions are the even dimensions above `max(fit)` up to
    /// `max_dimension` (rule 2: at least one that is not a fit dimension), then
    /// those below the fit dimensions from `D = 4` (which decides rank-0
    /// structures only), each added only while the union does not yet decide
    /// every term of the bound (rule 1).
    ///
    /// # Errors
    ///
    /// [`OrderError::DimensionBound`] if no set within `max_dimension` decides
    /// the bound (or none leaves a verification dimension); [`OrderError::Invalid`]
    /// for an empty or odd fit set.
    pub fn derive(
        fit: &[usize],
        bounds: impl Into<BoundSet>,
        max_dimension: usize,
        what: &str,
    ) -> Result<Self, OrderError> {
        let bounds: BoundSet = bounds.into();
        if fit.is_empty() || fit.iter().any(|d| d % 2 == 1 || *d < 4) {
            return Err(OrderError::Invalid(format!(
                "{what}: fit dimensions are even and >= 4, not {fit:?}"
            )));
        }
        let mut all: Vec<usize> = fit.to_vec();
        all.sort_unstable();
        all.dedup();
        let top = *all.last().expect("non-empty");
        let mut candidates: Vec<usize> = (top + 2..=max_dimension).step_by(2).collect();
        candidates.extend((4..top).step_by(2).filter(|d| !all.contains(d)));
        let mut check = Vec::new();
        for d in candidates {
            if !check.is_empty() && bounds.decided_by(&all) {
                break;
            }
            check.push(d);
            all.push(d);
        }
        if check.is_empty() || !bounds.decided_by(&all) {
            // the element named: the first one the dimensions do not decide (with no verification
            // dimension left, the first element)
            let (b, c) = bounds.undecided(&all).unwrap_or_else(|| {
                bounds
                    .maximal
                    .iter()
                    .next()
                    .map_or((TermBound::default(), None), |(b, c)| (*b, c.as_deref()))
            });
            let carrier = if bounds.maximal.len() > 1 || c.is_some() {
                format!(
                    " (an element of the maximal bounds {{{}}}, carried by {})",
                    bounds.describe(),
                    c.unwrap_or("no named item")
                )
            } else {
                String::new()
            };
            return Err(OrderError::DimensionBound {
                what: what.into(),
                h: b.h,
                t: b.t,
                hatted: b.hatted,
                needed: needed_dimension(fit, b),
                bound: max_dimension,
                carrier,
            });
        }
        Ok(DimensionSet {
            fit: fit.to_vec(),
            check,
            bounds,
            data_bound: None,
            verification: Verification::NotRun,
        })
    }

    /// Every dimension (fit, then verification).
    pub fn all(&self) -> Vec<usize> {
        let mut v = self.fit.clone();
        v.extend(self.check.iter().filter(|d| !self.fit.contains(d)));
        v
    }

    /// The record for the store header.
    pub fn record(&self, what: &str) -> DimensionRecord {
        let (status, samples, skip_reason) = match &self.verification {
            Verification::Verified(n) => ("verified", *n, None),
            Verification::Skipped(r) => ("fitted, not verified", 0, Some(r.clone())),
            Verification::NotRun => (
                "fitted, not verified",
                0,
                Some("no verification run".to_owned()),
            ),
        };
        DimensionRecord {
            what: what.into(),
            fit: self.fit.clone(),
            verification: self.all(),
            bounds: self.bounds.elements(),
            decided: self.bounds.decided_by(&self.all()),
            status: status.to_owned(),
            skip_reason,
            check_samples: samples,
            bound_origin: self
                .data_bound
                .as_ref()
                .map_or_else(|| "not recorded".to_owned(), BoundRecord::origin),
            decision: self
                .data_bound
                .as_ref()
                .and_then(BoundRecord::decision)
                .map(str::to_owned),
        }
    }
}

/// The dimensions of a fit as the store header records them ("a store fitted in reduced dimensions
/// records them in its header").
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DimensionRecord {
    /// The step.
    pub what: String,
    /// The fit dimensions.
    pub fit: Vec<usize>,
    /// The dimensions of the verification (fit dimensions included).
    pub verification: Vec<usize>,
    /// The maximal bounds ([`BoundSet`]; one element for a single bound).
    pub bounds: Vec<TermBound>,
    /// True if the verification dimensions decide every element of the bounds.
    pub decided: bool,
    /// `verified` or `fitted, not verified` (the store's per-class status).
    pub status: String,
    /// Why the verification was not run (`None` when verified).
    pub skip_reason: Option<String>,
    /// Samples per class of the verification (0 if none).
    pub check_samples: usize,
    /// Where the data's bound came from ([`BoundRecord::origin`]).
    pub bound_origin: String,
    /// The rule that decided per key ([`BoundRecord::decision`]: data with
    /// key text are decided by dimensions, the exact reduction not run on
    /// keys); `None` for data without key text.
    pub decision: Option<String>,
}

impl DimensionRecord {
    /// As JSON (`{"what", "fit", "verification", "bounds", "decided", "status",
    /// "skip_reason", "check_samples", "bound_origin"}`, with `"h"`, `"t"` as
    /// before when the set has one element): the `rule1` value of
    /// the store's per-class record (`driver_record.fits[entry][class]`, whose
    /// `fit_dimensions` = `fit`, `verification_dimension` =
    /// [`DimensionRecord::verification_dimension`], `status` = `status`).
    pub fn verification_dimension(&self) -> Option<usize> {
        self.verification
            .iter()
            .copied()
            .filter(|d| !self.fit.contains(d))
            .max()
            .filter(|_| self.status == "verified")
    }

    /// As JSON (see [`DimensionRecord::verification_dimension`]).
    pub fn to_json(&self) -> crate::store::json::Json {
        let bounds: Vec<serde_json::Value> = self
            .bounds
            .iter()
            .map(|b| serde_json::json!({"h": b.h, "t": b.t, "hatted": b.hatted}))
            .collect();
        let mut v = serde_json::json!({
            "what": self.what,
            "fit": self.fit,
            "verification": self.verification,
            "bounds": bounds,
            "decided": self.decided,
            "status": self.status,
            "skip_reason": self.skip_reason,
            "check_samples": self.check_samples,
            "bound_origin": self.bound_origin,
            "decision": self.decision,
        });
        // a single bound is written as it was (an old reader reads "h", "t")
        if let [b] = self.bounds.as_slice() {
            v["h"] = b.h.into();
            v["t"] = b.t.into();
        }
        crate::store::json::Json::from_serde(&v)
    }

    /// The bounds a `rule1` record names: `"bounds"` (a list of `{"h", "t",
    /// "hatted"}`, this version), or the single `"h"`, `"t"` of a record
    /// written before (read as one hatted bound: the conservative reading).
    /// `None` when the record names no bound (an exact record).
    ///
    /// # Errors
    ///
    /// A `"bounds"` or `"h"`/`"t"` that does not read.
    pub fn bounds_of(rule1: &serde_json::Value) -> Option<Result<Vec<TermBound>, String>> {
        let num = |v: &serde_json::Value, k: &str| -> Result<usize, String> {
            v.get(k)
                .and_then(serde_json::Value::as_u64)
                .and_then(|x| usize::try_from(x).ok())
                .ok_or_else(|| format!("rule 1: bound field {k:?} does not read in {v}"))
        };
        if let Some(list) = rule1.get("bounds") {
            let Some(list) = list.as_array() else {
                return Some(Err(format!("rule 1: \"bounds\" is not a list: {list}")));
            };
            return Some(
                list.iter()
                    .map(|b| {
                        Ok(TermBound {
                            h: num(b, "h")?,
                            t: num(b, "t")?,
                            hatted: b
                                .get("hatted")
                                .and_then(serde_json::Value::as_bool)
                                .ok_or_else(|| format!("rule 1: bound without \"hatted\": {b}"))?,
                        })
                    })
                    .collect(),
            );
        }
        if rule1.get("h").is_none() && rule1.get("t").is_none() {
            return None;
        }
        Some((|| {
            Ok(vec![TermBound {
                h: num(rule1, "h")?,
                t: num(rule1, "t")?,
                hatted: true,
            }])
        })())
    }
}

/// The dimensions in which a zero of `f` is decided (rule 1 from `D = 4` up,
/// at least `4, 6, 8`; the four-dimensional statement is included): whatever
/// rule 1 asks for the bound of `f`, up to the configured maximum
/// [`MAX_DIMENSION`] (`D = 14`).
///
/// # Errors
///
/// [`OrderError::DimensionBound`] if [`MAX_DIMENSION`] does not suffice (it
/// names the bound and the dimension rule 1 would need); from the functionals.
/// [`certified_zero`] still evaluates such an `f` up to [`MAX_DIMENSION`]: a
/// non-zero value decides it non-zero, an all-zero result is this refusal.
pub fn zero_dimensions(f: &LocalFunctional) -> Result<Vec<usize>, OrderError> {
    let b = TermBound::of_functional(f)?;
    let mut dims = vec![4, 6, 8];
    while !decides(&dims, b) {
        let next = dims.last().copied().unwrap_or(8) + 2;
        if next > MAX_DIMENSION {
            return Err(OrderError::DimensionBound {
                what: "zero test".into(),
                h: b.h,
                t: b.t,
                hatted: b.hatted,
                needed: needed_dimension(&[4, 6, 8], b),
                bound: MAX_DIMENSION,
                carrier: String::new(),
            });
        }
        dims.push(next);
    }
    Ok(dims)
}

/// The dimensions a zero decision of `f` evaluates: those of [`zero_dimensions`]
/// (`(dims, None)`); for a bound rule 1 does not decide within [`MAX_DIMENSION`],
/// every even dimension `4..=MAX_DIMENSION` with the refusal kept
/// (`(dims, Some(refusal))`): rule 1 decides a ZERO, while a non-zero value at a
/// sample is a proof of non-vanishing whatever the count ([`zero_decision_outcome`]).
///
/// # Errors
///
/// From the functionals.
pub fn zero_decision_dimensions(
    f: &LocalFunctional,
) -> Result<(Vec<usize>, Option<OrderError>), OrderError> {
    match zero_dimensions(f) {
        Ok(d) => Ok((d, None)),
        Err(e @ OrderError::DimensionBound { .. }) => {
            Ok(((4..=MAX_DIMENSION).step_by(2).collect(), Some(e)))
        }
        Err(e) => Err(e),
    }
}

/// The record of a zero decision in `dims` ([`zero_decision_dimensions`]):
/// `D = [..]`; beyond rule 1's reach, a non-zero result is a witness
/// (recorded with the bound and the dimension rule 1 would need for a zero)
/// and a zero result is the refusal.
///
/// # Errors
///
/// [`OrderError::DimensionBound`]: zero in every dimension up to [`MAX_DIMENSION`]
/// for a bound that needs more (never decided zero).
pub fn zero_decision_outcome(
    dims: &[usize],
    beyond: Option<OrderError>,
    zero: bool,
) -> Result<String, OrderError> {
    match beyond {
        Some(e) if zero => Err(e),
        Some(OrderError::DimensionBound { h, t, needed, .. }) => Ok(format!(
            "D = {dims:?} (non-zero witnessed; the bound h = {h}, t = {t} would need D up to {needed} to decide a zero)"
        )),
        _ => Ok(format!("D = {dims:?}")),
    }
}

/// A zero decided in [`zero_dimensions`] in every field of [`crate::exact::decision_fields`] (the
/// standard pair and the independent pair, other samples in each), and decided exactly by the
/// reduction onto the antisymmetrised basis ([`crate::dirac_basis::decide_zero`]): the exact
/// decision is the result, a disagreement is refused naming both. The outcome names the rule that
/// decided (a refusal of the exact decision by size leaves the dimensions' decision, recorded with
/// its reason).
///
/// # Errors
///
/// A disagreement of the fields ([`OrderError::Fields`]); as [`zero_dimensions`].
pub fn certified_zero(
    model: &crate::spec::Model,
    f: &LocalFunctional,
) -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
    certified_zero_under(model, f, &crate::dirac_basis::DecisionRule::interim(), None)
}

/// The primes of [`PrimeSequence::standard`] that the reconstructions of an
/// order step of a model with a SYMBOLIC multiplicity may take: positions
/// `0 .. 8` (the fits and the restoring solve with their `max_primes` from the
/// context's `prime_offset`, and their verification primes;
/// [`crate::matching::OrderContext::reconstruct_with`] refuses a reconstruction
/// of such a model beyond it). The step's zero decisions of such a model take
/// the two fields after them ([`step_zero_fields`]).
pub const SYMBOLIC_STEP_PRIMES: usize = 8;

/// The two prime fields of the zero decisions of an order step of `model` (through
/// [`crate::exact::ZeroFields`]): a NUMERIC model keeps the standard pair (its decisions, records
/// and pins unchanged); a model with a SYMBOLIC multiplicity takes
/// [`crate::exact::ZeroFields::after_reconstruction`]`(`[`SYMBOLIC_STEP_PRIMES`]`)`, after every
/// producer's window of the step, and every decision on them names them in its record
/// ([`recorded_zero_decision`]).
pub fn step_zero_fields(model: &crate::spec::Model) -> crate::exact::ZeroFields {
    if model.is_symbolic() {
        crate::exact::ZeroFields::after_reconstruction(SYMBOLIC_STEP_PRIMES)
    } else {
        crate::exact::ZeroFields::standard()
    }
}

/// [`certified_zero_under`] on the given fields ([`recorded_zero_decision`]
/// with no extra dimension): the zero decisions of the order step pass
/// [`step_zero_fields`].
///
/// # Errors
///
/// As [`recorded_zero_decision`].
pub fn certified_zero_in(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    rule: &crate::dirac_basis::DecisionRule,
    order: Option<u32>,
    fields: &crate::exact::ZeroFields,
) -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
    recorded_zero_decision(model, f, &[], rule, order, fields)
}

/// [`certified_zero`] under `rule` at `order` (which of the two decisions
/// decides: [`crate::dirac_basis::decide_zero`]).
///
/// # Errors
///
/// As [`certified_zero`].
pub fn certified_zero_under(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    rule: &crate::dirac_basis::DecisionRule,
    order: Option<u32>,
) -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
    recorded_zero_decision(
        model,
        f,
        &[],
        rule,
        order,
        &crate::exact::ZeroFields::standard(),
    )
}

/// THE zero decision of the crate: the only function that evaluates a functional to decide that it
/// is zero. The dimensions are rule 1's for the object as delivered ([`zero_decision_dimensions`])
/// together with `extra` (a caller's own dimensions, never fewer than rule 1's); the evaluation
/// runs in every field of [`crate::exact::decision_fields`] (the standard pair and two fields the
/// engine's reconstruction cannot have used; other samples in each, rule 3) and is combined by
/// [`crate::exact::fields_verdict`]; the exact reduction ([`crate::dirac_basis::decide_zero`]) is
/// taken on the same object and both must agree; the outcome is the record
/// ([`crate::dirac_basis::ZeroDecision`]). Every other route calls this one: [`zero_in_check`] (a
/// check: a decision the dimensions took alone is refused), [`zero_in_construction`] (pruning: a
/// refusal keeps the object and is recorded), [`certified_zero`], `baction::certified_zero`,
/// `brst::vanishes`. A test of the crate greps the sources for a second one.
///
/// The two prime fields are an ARGUMENT: the numeric route passes
/// [`crate::exact::ZeroFields::standard`] (its decisions and pins are unchanged); a model with a
/// SYMBOLIC multiplicity must pass fields after those of the producing reconstructions
/// ([`crate::exact::ZeroFields::after_reconstruction`]) and refuses a producing field before any
/// evaluation; its dimension rule runs at the sampling size (random matrices of size `M` and a
/// random `N_g`, drawn once per seed and prime by `Fingerprinter::parameter_values`) and its exact
/// reduction per flavour piece ([`crate::dirac_basis::decide_zero`]).
///
/// # Errors
///
/// A disagreement of the fields ([`OrderError::Fields`], by its name:
/// `FieldsDisagree` when the standard pair and the independent pair disagree)
/// or of the two rules; the refusal of a bound
/// rule 1 does not decide whose value is zero up to [`MAX_DIMENSION`]; the count
/// (a head without a counting rule) and the evaluator; [`OrderError::ZeroFields`].
pub fn recorded_zero_decision(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    extra: &[usize],
    rule: &crate::dirac_basis::DecisionRule,
    order: Option<u32>,
    fields: &crate::exact::ZeroFields,
) -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
    recorded_zero_decision_evidence(model, f, extra, rule, order, fields).0
}

/// The evidence of [`recorded_zero_decision`]: the outcome in every field the decision
/// evaluated (true: zero there; on the numeric route every field of
/// [`crate::exact::decision_fields`], on the symbolic route the fields
/// [`crate::ng_cert::decide`] evaluated, in its order) and the dimensions of the
/// dimension rule; empty when the decision refused before evaluating.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ZeroEvidence {
    /// Per field evaluated, in its order.
    pub zero: Vec<bool>,
    /// The dimensions `D` evaluated.
    pub dims: Vec<usize>,
}

/// [`recorded_zero_decision`] with its evidence (for the certificate at the
/// boundary where the decision takes effect, `crate::certificate`).
pub fn recorded_zero_decision_evidence(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    extra: &[usize],
    rule: &crate::dirac_basis::DecisionRule,
    order: Option<u32>,
    fields: &crate::exact::ZeroFields,
) -> (
    Result<crate::dirac_basis::ZeroDecision, OrderError>,
    ZeroEvidence,
) {
    let mut evidence = ZeroEvidence::default();
    let d = recorded_zero_decision_with(model, f, extra, rule, order, fields, &mut evidence);
    (d, evidence)
}

/// THE implementation of the crate's one zero decision (the evaluator's zero
/// test is called here only). A declared exact constant ([`crate::constants`])
/// is never a number: a functional that carries one is decided channel by
/// channel (each by both rules, every channel, no early stop); a refusal of any
/// channel persists; zero iff every channel is zero; non-zero only where the
/// non-zero channels are proven independent ([`channel_verdict`]). The evidence
/// of a split functional is its channels' in turn (the dimensions merged).
fn recorded_zero_decision_with(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    extra: &[usize],
    rule: &crate::dirac_basis::DecisionRule,
    order: Option<u32>,
    fields: &crate::exact::ZeroFields,
    evidence: &mut ZeroEvidence,
) -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
    // the decision of ONE channel (a functional without a declared constant): the dimension rule in every field and
    // the exact reduction; a closure of THIS function, so that the evaluator's zero test and the exact reduction are
    // called in the crate's one zero decision only (tests/zero_decision_routes.rs, `second_zero_decisions`)
    let decide_one = |f: &LocalFunctional,
                      evidence: &mut ZeroEvidence|
     -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
        // no caller fields: only the step's are admitted, the standard pair for a numeric model
        // (`ZeroFieldsNotTheStep` otherwise)
        crate::ng_cert::admit_fields(model, fields)?;
        let (mut dims, beyond) = zero_decision_dimensions(f)?;
        dims.extend_from_slice(extra);
        dims.sort_unstable();
        dims.dedup();
        // the primes the dimension rule is evaluated in, carried by the decision
        let mut evaluated: Vec<u64> = Vec::new();
        evidence.dims = dims.clone();
        let a = if model.is_symbolic() {
            // a SYMBOLIC model: the dimension rule in every field of the one function, the standard pair AND the
            // independent pair (crate::ng_cert::decide); the fields come from ng_cert, never from the caller (checked
            // first, before the numeric route); its producers are the step's window. The evidence holds the outcome of
            // each field decide evaluates.
            crate::ng_cert::decide(
                crate::ng_cert::Boundary::ZeroDecision,
                &crate::ng_cert::Producer::Window(SYMBOLIC_STEP_PRIMES),
                |_, field| {
                    evaluated.push(field.p());
                    layer!(crate::fingerprint::is_zero(model, f, field.clone(), &dims, 3)).map(|z| {
                        evidence.zero.push(z);
                        z
                    })
                },
                |e| fields_refused(format!("zero test in D = {dims:?}"), e),
            )?
        } else {
            // the numeric route (the fields are the standard pair: admit_fields refused any other above): every field
            // of the one function, the standard pair and the independent pair; zero needs zero in all of them
            let mut zero = Vec::new();
            for df in crate::exact::decision_fields() {
                evaluated.push(df.field.p());
                zero.push(layer!(crate::fingerprint::is_zero(
                    model,
                    f,
                    df.field.clone(),
                    &dims,
                    3
                ))?);
            }
            evidence.zero = zero.clone();
            crate::exact::fields_verdict(&zero).map_err(|refusal| {
                let e = OrderError::Fields {
                    what: format!("zero test in D = {dims:?}"),
                    refusal,
                };
                if let Ok(mut v) = FIELDS_REFUSALS.lock() {
                    v.push(e.to_string());
                }
                e
            })?
        };
        let mut what = zero_decision_outcome(&dims, beyond, a)?;
        // the record names fields other than the standard pair (the numeric route's records are unchanged)
        if model.is_symbolic() {
            what.push_str(&format!(" on the fields {}", crate::exact::decision_fields_text()));
        }
        // a functional is text: both decisions are taken, `rule` says which decides
        crate::dirac_basis::decide_zero(Some(f), model, a, &what, rule, order, fields)
            .map(|d| d.with_fields(evaluated))
            .map_err(|e| match e {
            crate::dirac_basis::ReduceError::Fields(refusal) => {
                let e = OrderError::Fields {
                    what: "the group step of the exact reduction".to_owned(),
                    refusal,
                };
                if let Ok(mut v) = FIELDS_REFUSALS.lock() {
                    v.push(e.to_string());
                }
                e
            }
            e => OrderError::Matching(MatchingError::Layer(e.to_string())),
        })
    };
    let Some(channels) = constant_channels(model, f, order)? else {
        return decide_one(f, evidence);
    };
    let mut decisions: Vec<(&str, crate::dirac_basis::ZeroDecision)> = Vec::new();
    for (name, g) in &channels {
        let mut one = ZeroEvidence::default();
        let d = decide_one(g, &mut one).map_err(|e| match e {
            OrderError::Matching(MatchingError::Layer(t)) => {
                OrderError::Matching(MatchingError::Layer(format!("channel {name}: {t}")))
            }
            e => e,
        })?;
        evidence.zero.extend(one.zero);
        evidence.dims.extend(one.dims);
        decisions.push((name.as_str(), d));
    }
    evidence.dims.sort_unstable();
    evidence.dims.dedup();
    channel_verdict(decisions)
}

/// The one decision of a value from the decisions of ALL its channels (each by both rules): a refusal of any channel
/// (the dimension rule deciding alone, [`crate::dirac_basis::ZeroDecision::DimensionsAfterRefusal`]) persists, never
/// overwritten by another channel's decision; otherwise zero iff every channel is zero, non-zero only where the
/// non-zero channels are proven independent ([`crate::constants::verdict`]), else refused by name.
///
/// # Errors
///
/// [`OrderError::Invalid`]: no channel; non-zero channels whose independence is not proven.
pub fn channel_verdict(
    decisions: Vec<(&str, crate::dirac_basis::ZeroDecision)>,
) -> Result<crate::dirac_basis::ZeroDecision, OrderError> {
    if let Some((_, d)) = decisions
        .iter()
        .find(|(_, d)| matches!(d, crate::dirac_basis::ZeroDecision::DimensionsAfterRefusal { .. }))
    {
        return Ok(d.clone());
    }
    let zero = crate::constants::verdict(decisions.iter().map(|(n, d)| (*n, d.zero())))
        .map_err(|e| OrderError::Invalid(format!("a zero decision: {e}")))?;
    // the record of the verdict: a non-zero channel's decision (proven non-zero), else a zero channel's (all zero)
    decisions
        .into_iter()
        .map(|(_, d)| d)
        .find(|d| d.zero() == zero)
        .ok_or_else(|| OrderError::Invalid("a zero decision without a channel".into()))
}

/// The channels of a functional that carries a declared exact constant ([`crate::constants::split_linear`]), each
/// as a functional (the part without a constant first, then one per constant, its coefficient); `None` for a
/// functional without one (it is decided as it is). A functional without any non-zero channel is one channel, zero.
///
/// # Errors
///
/// A constant that is not linear, or in the key spelling, by name.
fn constant_channels(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    order: Option<u32>,
) -> Result<Option<Vec<(String, LocalFunctional)>>, OrderError> {
    let expr = f.density().expression();
    if crate::constants::in_store(expr).is_empty() {
        return Ok(None);
    }
    // with an order: each constant admitted at it (refused by name otherwise)
    let chans = match order {
        Some(l) => crate::constants::channels_at(expr, l),
        None => crate::constants::split_linear(expr),
    }
    .map_err(|e| OrderError::Invalid(format!("a zero decision: {e}")))?;
    let mut out = Vec::new();
    for (name, part) in &chans {
        let d = Density::from_expression(model.fields(), part)
            .map_err(|e| OrderError::Invalid(format!("a zero decision: {e}")))?;
        out.push((
            name.clone(),
            LocalFunctional::integrate(d).map_err(|e| OrderError::Invalid(format!("a zero decision: {e}")))?,
        ));
    }
    if out.is_empty() {
        out.push((crate::constants::RATIONAL.to_owned(), LocalFunctional::default()));
    }
    Ok(Some(out))
}

/// [`recorded_zero_decision`] for a CHECK (interim rule): `true` = zero. A
/// decision the dimensions took alone (the exact reduction refused by size,
/// [`crate::dirac_basis::ZeroDecision::DimensionsAfterRefusal`]) is refused by
/// name, as is every refusal of the decision; `what` names the check.
///
/// # Errors
///
/// [`OrderError::Invalid`] naming `what` and the refusal.
pub fn zero_in_check(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    extra: &[usize],
    what: &str,
) -> Result<bool, OrderError> {
    zero_in_check_in(model, f, extra, what, &crate::exact::ZeroFields::standard())
}

/// The written-zero short cut of a zero decision, behind the field check: every zero decision of the crate that answers
/// "zero" for an object that is zero AS WRITTEN without evaluating it takes this short cut, so that a model with a
/// symbolic multiplicity on a producing field is refused before it (`ZeroFieldsNotIndependent`), also for a written
/// zero, and on fields other than its step's (`ZeroFieldsNotTheStep`: [`crate::ng_cert::admit_fields`]). `Ok(true)`:
/// zero as written; `Ok(false)`: not, the decision follows.
///
/// # Errors
///
/// [`crate::exact::ZeroFieldsError::NotIndependent`],
/// [`crate::exact::ZeroFieldsError::NotTheStep`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::ZeroFields, functional::LocalFunctional, orders::written_zero, spec::{Model, SamplingSize}};
///
/// let zero = LocalFunctional::default();
/// let one = Model::builtin("sm_one_family")?;
/// assert_eq!(written_zero(&one, &zero, &ZeroFields::standard()), Ok(true));
/// let ng = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 4, margin: 0 })?;
/// assert!(written_zero(&ng, &zero, &ZeroFields::standard()).is_err());
/// assert!(written_zero(&ng, &zero, &ZeroFields::after_reconstruction(4)).is_err());
/// assert_eq!(written_zero(&ng, &zero, &feynkit_renorm::orders::step_zero_fields(&ng)), Ok(true));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn written_zero(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    fields: &crate::exact::ZeroFields,
) -> Result<bool, crate::exact::ZeroFieldsError> {
    crate::ng_cert::admit_fields(model, fields)?;
    Ok(f.is_zero())
}

/// [`zero_in_check`] on the fields `fields` (see [`recorded_zero_decision`]).
///
/// # Errors
///
/// As [`zero_in_check`].
pub fn zero_in_check_in(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    extra: &[usize],
    what: &str,
    fields: &crate::exact::ZeroFields,
) -> Result<bool, OrderError> {
    use crate::dirac_basis::ZeroDecision;
    // The recorded decision for EVERY decision of a symbolic model, also for an object that is zero
    // as written
    if written_zero(model, f, fields)? {
        return Ok(true);
    }
    let d = recorded_zero_decision(
        model,
        f,
        extra,
        &crate::dirac_basis::DecisionRule::interim(),
        None,
        fields,
    )
    .map_err(|e| {
        OrderError::Invalid(format!(
            "{what}: zero test refused (the one zero decision: rule 1 in the decision fields, the exact reduction cross-checking): {e}"
        ))
    })?;
    match d {
        ZeroDecision::Exact { zero, .. }
        | ZeroDecision::Dimensions { zero, .. }
        | ZeroDecision::Numbers { zero, .. } => Ok(zero),
        d @ ZeroDecision::DimensionsAfterRefusal { .. } => Err(OrderError::Invalid(format!(
            "{what}: zero test: refused ({})",
            d.record()
        ))),
    }
}

/// [`zero_in_check`] AT ITS BOUNDARY (`crate::certificate`): the same decision and result,
/// recorded by the one writer under the caller's `identity` (an exact witness for the zero
/// functional; the outcome of every field otherwise; a refusal by its name), so that the
/// consumer that computed the check's obligations can verify them before it releases.
///
/// # Errors
///
/// As [`zero_in_check`].
pub fn zero_in_check_certified(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    extra: &[usize],
    identity: crate::certificate::Identity,
    what: &str,
) -> Result<bool, OrderError> {
    use crate::certificate::{Disposition, Verdict};
    use crate::dirac_basis::ZeroDecision;
    use symbolica::atom::AtomCore;
    let proposition = format!("{what}: the functional vanishes");
    if f.is_zero() {
        // The exact witness carries its operand (the canonical text of the functional, the zero form), which the
        // consumer replays from the functional it bound
        crate::certificate::certify_exact(
            identity,
            &proposition,
            Disposition::Admitted,
            Verdict::Holds,
            crate::certificate::recording().then(|| {
                crate::certificate::Operand::of_text(
                    &f.density().expression().to_canonical_string(),
                    &[],
                )
            }),
            "the zero functional in canonical form",
        );
        return Ok(true);
    }
    let operand = crate::certificate::recording().then(|| {
        crate::certificate::Operand::of_text(&f.density().expression().to_canonical_string(), &[])
    });
    let (d, evidence) = recorded_zero_decision_evidence(
        model,
        f,
        extra,
        &crate::dirac_basis::DecisionRule::interim(),
        None,
        &step_zero_fields(model),
    );
    let refused = |identity: crate::certificate::Identity,
                   name: crate::certificate::RefusalName,
                   detail: String,
                   operand: Option<crate::certificate::Operand>| {
        crate::certificate::certify_outcomes(
            identity,
            &proposition,
            Disposition::Published,
            Verdict::Refused {
                name,
                detail: detail.clone(),
            },
            operand,
            &evidence.zero,
            &evidence.dims,
            "rule 1, 3 samples per class",
        );
        OrderError::Invalid(format!("{what}: zero test refused: {detail}"))
    };
    match d {
        Ok(ZeroDecision::Exact { zero, .. })
        | Ok(ZeroDecision::Dimensions { zero, .. })
        | Ok(ZeroDecision::Numbers { zero, .. }) => {
            crate::certificate::certify_outcomes(
                identity,
                &proposition,
                if zero {
                    Disposition::Admitted
                } else {
                    Disposition::Published
                },
                if zero { Verdict::Holds } else { Verdict::Fails },
                operand,
                &evidence.zero,
                &evidence.dims,
                "rule 1, 3 samples per class",
            );
            Ok(zero)
        }
        Ok(d @ ZeroDecision::DimensionsAfterRefusal { .. }) => Err(refused(
            identity,
            crate::certificate::RefusalName::Undecided,
            d.record(),
            operand,
        )),
        Err(e) => {
            let text = e.to_string();
            Err(refused(
                identity,
                crate::certificate::refusal_name_of(&text),
                text,
                operand,
            ))
        }
    }
}

/// The outcome of [`zero_in_construction`].
#[derive(Clone, Debug)]
pub enum ConstructionZero {
    /// Decided zero by [`recorded_zero_decision`] (both rules agreed).
    Zero(crate::dirac_basis::ZeroDecision),
    /// Decided non-zero.
    NonZero(crate::dirac_basis::ZeroDecision),
    /// The decision refused (a disagreement, a refusal by size, a bound rule 1
    /// does not decide, a head without a counting rule, ...): the object is
    /// KEPT (it is not zero) and the refusal recorded ([`kept_by_refusal`]).
    Kept(String),
    /// The fields of [`crate::exact::decision_fields`] disagree
    /// ([`OrderError::Fields`]; `FieldsDisagree` among them, the signature of a
    /// wrong reconstruction), or the decision was handed fields it does not
    /// admit ([`OrderError::ZeroFields`]: `ZeroFieldsNotTheStep`,
    /// `ZeroFieldsNotIndependent`): NOT kept as if not zero; the caller
    /// refuses. Recorded in [`fields_refusals`] by the decision.
    FieldsRefused(String),
}

impl ConstructionZero {
    /// True only for a decided zero.
    pub fn is_zero(&self) -> bool {
        matches!(self, ConstructionZero::Zero(_))
    }
}

static KEPT_BY_REFUSAL: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

static FIELDS_REFUSALS: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// Every refusal of [`recorded_zero_decision`] because its fields disagreed
/// ([`OrderError::Fields`]; `FieldsDisagree` among them) in this process,
/// oldest first, whatever the caller did with it (a construction keeps the
/// object, [`zero_in_construction`]): a run report states them.
pub fn fields_refusals() -> Vec<String> {
    FIELDS_REFUSALS
        .lock()
        .map(|v| v.clone())
        .unwrap_or_default()
}

/// The records of every object a construction kept because its zero decision
/// refused ([`zero_in_construction`]), in this process, oldest first.
pub fn kept_by_refusal() -> Vec<String> {
    KEPT_BY_REFUSAL
        .lock()
        .map(|v| v.clone())
        .unwrap_or_default()
}

/// [`recorded_zero_decision`] inside a CONSTRUCTION (pruning the classes of a
/// functional, interim rule): only a decision of both rules that agree drops
/// the object; a disagreement of the rules or any other refusal (also a
/// decision the dimensions took alone after the exact reduction refused by
/// size) KEEPS it and records `what` with the reason ([`kept_by_refusal`]); a
/// disagreement of the FIELDS is [`ConstructionZero::FieldsRefused`], which the
/// callers refuse (never swallowed).
pub fn zero_in_construction(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    what: &str,
) -> ConstructionZero {
    zero_in_construction_evidence(model, f, what).0
}

/// [`zero_in_construction`] with the evidence of its decision ([`ZeroEvidence`]).
pub fn zero_in_construction_evidence(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    what: &str,
) -> (ConstructionZero, ZeroEvidence) {
    zero_in_construction_evidence_in(model, f, what, &crate::exact::ZeroFields::standard())
}

/// [`zero_in_construction`] on the fields `fields` (see [`recorded_zero_decision`]).
pub fn zero_in_construction_in(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    what: &str,
    fields: &crate::exact::ZeroFields,
) -> ConstructionZero {
    zero_in_construction_evidence_in(model, f, what, fields).0
}

/// [`zero_in_construction_in`] with the evidence of its decision ([`ZeroEvidence`]): the one body of the
/// four.
pub fn zero_in_construction_evidence_in(
    model: &crate::spec::Model,
    f: &LocalFunctional,
    what: &str,
    fields: &crate::exact::ZeroFields,
) -> (ConstructionZero, ZeroEvidence) {
    use crate::dirac_basis::ZeroDecision;
    let keep = |why: String| {
        let record = format!("{what}: kept (the zero decision refused: {why})");
        if let Ok(mut v) = KEPT_BY_REFUSAL.lock() {
            v.push(record.clone());
        }
        ConstructionZero::Kept(record)
    };
    let (d, evidence) = recorded_zero_decision_evidence(
        model,
        f,
        &[],
        &crate::dirac_basis::DecisionRule::interim(),
        None,
        fields,
    );
    let c = match d {
        Ok(d @ ZeroDecision::DimensionsAfterRefusal { .. }) => keep(d.record()),
        Ok(d) if d.zero() => ConstructionZero::Zero(d),
        Ok(d) => ConstructionZero::NonZero(d),
        Err(e @ (OrderError::Fields { .. } | OrderError::Cert { .. } | OrderError::ZeroFields(_))) => {
            ConstructionZero::FieldsRefused(format!("{what}: {e}"))
        }
        Err(e) => keep(e.to_string()),
    };
    (c, evidence)
}

// ============================================================================================ context helpers

/// The channels a readout of order `l` is fitted in: the rational part and
/// every declared constant admitted at `l` ([`crate::constants::admitted`];
/// whether a constant is admitted at a key of a class is the class rule's,
/// [`crate::constants::ClassAdmission`], checked by every readout).
///
/// At order 4 the class rule refuses every non-zero constant by name
/// ([`crate::constants::ConstantError::NotStated`]: four loops need their own
/// rule); rational data are read.
///
/// # Errors
///
/// [`OrderError::Invalid`] for order 0 and above order 4.
pub fn channels(order: u32) -> Result<Vec<String>, OrderError> {
    if order == 0 {
        return Err(OrderError::Invalid(format!(
            "order {order}: readouts exist from order 1"
        )));
    }
    if order > 4 {
        return Err(OrderError::Invalid(format!(
            "order {order}: {}",
            crate::readout::ReadoutError::NotStated(order)
        )));
    }
    let mut out = vec![RATIONAL.to_owned()];
    out.extend(crate::constants::admitted(order));
    Ok(out)
}

/// Refuses a channel name the order does not admit (a misspelt monomial is
/// never read as a zero part), and a constant's channel the order may not READ:
/// [`channels`] enumerates a constant from its first order on, the permission
/// to consume it is [`crate::constants::Declared::admit`] (`NotStated` at order
/// 4 and above).
///
/// # Errors
///
/// [`OrderError::Invalid`] naming the channel and the admitted ones, or the
/// constant's `NotStated`.
pub fn known_channel(order: u32, channel: &str) -> Result<(), OrderError> {
    let chans = channels(order)?;
    if !chans.iter().any(|c| c == channel) {
        return Err(OrderError::Invalid(format!(
            "the channel {channel:?} is not admitted at order {order} (channels {chans:?})"
        )));
    }
    if channel != RATIONAL
        && let Some(d) = crate::constants::by_name(channel)
    {
        d.admit(order)
            .map_err(|e| OrderError::Invalid(format!("the channel {channel:?} at order {order}: {e}")))?;
    }
    Ok(())
}

/// The classes of an order-`l` fit and check of a ghost number: the union of
/// the leg classes with full Dirac legs (`physical = false`) and the classes
/// of the all-order enumeration (which has the classes with hatted structures
/// only), by number of legs, then canonical field order.
///
/// # Errors
///
/// From the classes.
pub fn fit_classes(ctx: &OrderContext, ghost: i32) -> Result<Vec<Vec<String>>, OrderError> {
    model_fit_classes(ctx.model, ghost)
}

/// [`fit_classes`] from the model alone (the classes do not depend on the
/// order): the model's enumeration of the fit classes of a ghost number.
///
/// # Errors
///
/// From the classes.
pub fn model_fit_classes(
    model: &crate::spec::Model,
    ghost: i32,
) -> Result<Vec<Vec<String>>, OrderError> {
    let mut found: BTreeSet<Vec<String>> = layer!(leg_classes(model, ghost, None, false, None))?
        .into_iter()
        .map(|c| canonical(model, &c.fields))
        .collect();
    for (c, _) in layer!(all_order_classes(model, ghost))? {
        found.insert(canonical(model, &c));
    }
    let mut out: Vec<Vec<String>> = found.into_iter().collect();
    out.sort_by_key(|c| {
        (
            c.len(),
            c.iter()
                .map(|n| model.fields().order(n).unwrap_or(usize::MAX))
                .collect::<Vec<_>>(),
        )
    });
    Ok(out)
}

/// Which classes a fit reads (the class list): ALL classes of the model's
/// enumeration ([`fit_classes`]), or a NAMED subset with its reason. A result
/// made from a subset says so in its record ([`LocalMatch::subset`],
/// [`PoleIdentity::subset`]) and never closes an order
/// ([`crate::tree_side::form_order`] refuses it). A run entry point that is
/// handed a class list compares it with the enumeration ([`run_classes`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ClassSelection {
    /// Every class of the model's enumeration of the ghost number.
    Enumeration,
    /// A named subset (the reason is required).
    Subset {
        /// The classes.
        classes: Vec<Vec<String>>,
        /// Why only these.
        reason: String,
    },
}

impl ClassSelection {
    /// A named subset.
    pub fn subset(classes: &[Vec<String>], reason: &str) -> Self {
        ClassSelection::Subset {
            classes: classes.to_vec(),
            reason: reason.to_owned(),
        }
    }

    /// The classes of ghost number `ghost` this selection reads.
    ///
    /// # Errors
    ///
    /// [`OrderError::Invalid`] for a subset without its reason; from [`fit_classes`].
    pub fn classes(&self, ctx: &OrderContext, ghost: i32) -> Result<Vec<Vec<String>>, OrderError> {
        match self {
            ClassSelection::Enumeration => fit_classes(ctx, ghost),
            ClassSelection::Subset { classes, reason } => {
                if reason.trim().is_empty() {
                    return Err(OrderError::Invalid(
                        "a subset of the classes needs its reason (refused)".into(),
                    ));
                }
                Ok(classes.clone())
            }
        }
    }

    /// The record of a result: `None` for the enumeration, else `subset of
    /// <n> classes: <reason>`.
    pub fn record(&self) -> Option<String> {
        match self {
            ClassSelection::Enumeration => None,
            ClassSelection::Subset { classes, reason } => {
                Some(format!("subset of {} classes: {reason}", classes.len()))
            }
        }
    }
}

/// The class-list guard of a run entry point: no list (`None`) is the model's enumeration; a handed-in
/// list must equal it as a set of canonical classes, else it is refused naming the missing and the extra
/// classes; a class listed twice is refused (m4). A run never reads a subset.
///
/// # Errors
///
/// [`OrderError::Invalid`] naming the missing, the extra and the repeated classes; from [`fit_classes`].
pub fn run_classes(
    ctx: &OrderContext,
    ghost: i32,
    given: Option<&[Vec<String>]>,
) -> Result<ClassSelection, OrderError> {
    run_classes_of_model(ctx.model, ghost, given)
}

/// [`run_classes`] from the model alone (the classes do not depend on the
/// order: [`model_fit_classes`]); the guard the order step runs at its entry
/// (`order_loop::order_step::check_selection`).
///
/// # Errors
///
/// As [`run_classes`].
pub fn run_classes_of_model(
    model: &crate::spec::Model,
    ghost: i32,
    given: Option<&[Vec<String>]>,
) -> Result<ClassSelection, OrderError> {
    let Some(given) = given else {
        return Ok(ClassSelection::Enumeration);
    };
    let want: BTreeSet<Vec<String>> = model_fit_classes(model, ghost)?.into_iter().collect();
    let mut have: BTreeSet<Vec<String>> = BTreeSet::new();
    let mut twice: Vec<String> = Vec::new();
    for c in given {
        let k = canonical(model, c);
        if !have.insert(k) {
            twice.push(c.join(" "));
        }
    }
    let name = |c: &Vec<String>| c.join(" ");
    let missing: Vec<String> = want.difference(&have).map(name).collect();
    let extra: Vec<String> = have.difference(&want).map(name).collect();
    if !missing.is_empty() || !extra.is_empty() || !twice.is_empty() {
        return Err(OrderError::Invalid(format!(
            "ghost number {ghost}: the class list handed to the run differs from the model's enumeration ({} classes): missing [{}], extra [{}], listed twice [{}] (refused)",
            want.len(),
            missing.join("; "),
            extra.join("; "),
            twice.join("; ")
        )));
    }
    Ok(ClassSelection::Enumeration)
}

/// The elements of an all-order basis as the matching uses them (hatted
/// elements evanescent).
pub fn elements(basis: &AllOrderBasis) -> Vec<Element> {
    basis.elements.iter().map(element).collect()
}

/// One all-order element as a matching element.
pub fn element(e: &AllOrderElement) -> Element {
    Element {
        name: e.name.clone(),
        functional: e.functional.clone(),
        classes: e.classes.clone(),
        degree: Some(e.degree),
        evanescent: e.form == 'e',
        flavour: e.flavour.clone(),
    }
}

/// The all-order basis of the context's model at the context's order: the
/// one-generation basis of a one-generation model
/// ([`crate::bases::all_order_basis`]); for a model with a SYMBOLIC
/// multiplicity (`sm_ng`) the native flavoured basis of the order
/// ([`crate::bases::all_order_basis_at`]: the joint fits), built once per
/// context, ghost number and forms.
///
/// # Errors
///
/// [`MatchingError::NotPorted`] for a model with a NUMERIC multiplicity above
/// one (`sm`: the flavour structures of `N_f = 3` are reduced by the
/// Cayley-Hamilton relations of `3 x 3` matrices, which the all-order basis
/// does not carry; the oracle refuses the same); from the bases.
pub fn all_order(ctx: &OrderContext, ghost: i32) -> Result<AllOrderBasis, OrderError> {
    all_order_forms(ctx, ghost, crate::bases::BasisForms::All)
}

/// [`all_order`] with the forms to build ([`crate::bases::BasisForms`]). Only a caller that uses no hatted element
/// may leave that form out, and it has to say so in its record.
///
/// # Errors
///
/// As [`all_order`].
pub fn all_order_forms(
    ctx: &OrderContext,
    ghost: i32,
    forms: crate::bases::BasisForms,
) -> Result<AllOrderBasis, OrderError> {
    if ctx.model.is_symbolic() {
        return ctx.all_order_cached(ghost, forms, || {
            layer!(crate::bases::all_order_basis_forms(
                ctx.model, ghost, ctx.order, None, forms
            ))
        });
    }
    if ctx.model.generations() != 1 {
        return Err(OrderError::Matching(MatchingError::NotPorted(format!(
            "order-l fits on the all-order basis need a one-generation model or a symbolic multiplicity ({} has the numeric multiplicity {}: its flavour structures obey the Cayley-Hamilton relations of {}x{} matrices, which the all-order basis does not carry)",
            ctx.model.name(),
            ctx.model.generations(),
            ctx.model.generations(),
            ctx.model.generations()
        ))));
    }
    layer!(crate::bases::all_order_basis_forms(
        ctx.model, ghost, ctx.order, None, forms
    ))
}

// ============================================================================================ class data

/// Class data given by local functionals per key (the oracle's `KeyData`):
/// `c[r, k] = V_{F[r, k]}` on every class, per transcendental monomial `t` the
/// part `V_{F_t[r, k]}`, in the units `(i/(16 pi^2))^order` (amplitudes);
/// `lower[L]` (`1 <= L < order`): rational per-key data of graphs with `L`
/// loops in their own units, added after [`Laurent::in_order`] as a class sum
/// adds the graphs of a class.
///
/// [`ClassData`] is implemented **only** through [`Readout::apply`] on the
/// [`Laurent`] data under the class rule of the class
/// ([`crate::readout::class_admission`]), never by a direct read of a key: a
/// monomial the rule does not admit at a key the readout sums is refused by
/// name, never dropped; a readout that needs exact data on inexact data is
/// refused.
pub struct KeyData {
    order: u32,
    keys: BTreeMap<Key, LocalFunctional>,
    transcendental: BTreeMap<String, BTreeMap<Key, LocalFunctional>>,
    exact: bool,
    lower: BTreeMap<u32, BTreeMap<Key, LocalFunctional>>,
    /// The form of the data ([`crate::direct`]): tagged unless stamped by [`KeyData::with_form`].
    form: crate::direct::DataForm,
    /// the summed functionals of a readout's keys, per (monomial, group, keys): built once for every class and
    /// fingerprinter (symbolic work that no field or dimension changes)
    totals: std::sync::Mutex<KeyTotals>,
}

/// (readout monomial, group, keys) -> the summed functional of those keys ([`KeyData`]'s cache).
type KeyTotals = HashMap<(String, usize, Vec<Key>), LocalFunctional>;

impl KeyData {
    /// Per-key data of order `order`.
    ///
    /// # Errors
    ///
    /// [`OrderError::Invalid`] for order 0, a channel named `"1"`, a lower loop
    /// number outside `1..order`.
    pub fn new(
        order: u32,
        keys: BTreeMap<Key, LocalFunctional>,
        transcendental: BTreeMap<String, BTreeMap<Key, LocalFunctional>>,
        exact: bool,
        lower: BTreeMap<u32, BTreeMap<Key, LocalFunctional>>,
    ) -> Result<Self, OrderError> {
        if order < 1 {
            return Err(OrderError::Invalid("order >= 1".into()));
        }
        if transcendental.contains_key(RATIONAL) {
            return Err(OrderError::Invalid(format!(
                "{RATIONAL:?} names the rational part, not a transcendental monomial"
            )));
        }
        if lower.keys().any(|l| *l < 1 || *l >= order) {
            return Err(OrderError::Invalid(format!(
                "graphs of lower loop number have 1 <= L < {order}, not {:?}",
                lower.keys().collect::<Vec<_>>()
            )));
        }
        Ok(KeyData {
            order,
            keys,
            transcendental,
            exact,
            lower,
            form: crate::direct::DataForm::Tagged,
            totals: std::sync::Mutex::new(HashMap::new()),
        })
    }

    /// NEW per-key data stamped ONCE at construction (the synthetic door's direct data): the one public stamp; data
    /// already built are never restamped from outside the crate ([`KeyData::with_form`] is crate-private).
    ///
    /// # Errors
    ///
    /// As [`KeyData::new`]; the direct form's refusal of a key ([`OrderError::Invalid`]).
    pub fn new_stamped(
        order: u32,
        keys: BTreeMap<Key, LocalFunctional>,
        transcendental: BTreeMap<String, BTreeMap<Key, LocalFunctional>>,
        exact: bool,
        lower: BTreeMap<u32, BTreeMap<Key, LocalFunctional>>,
        form: crate::direct::DataForm,
    ) -> Result<Self, OrderError> {
        Self::new(order, keys, transcendental, exact, lower)?.with_form(form)
    }

    /// The same data stamped with `form` (the synthetic door's direct data): every key admitted under it
    /// ([`crate::direct::admit_key`] with the pole window of the order); the Laurent data the readouts see carry it.
    /// CRATE-PRIVATE (no public restamping; the public stamp is [`KeyData::new_stamped`]), and inside the crate the
    /// initial stamp only.
    ///
    /// # Errors
    ///
    /// `Restamp`; [`OrderError::Invalid`] naming the direct form's refusal.
    pub(crate) fn with_form(mut self, form: crate::direct::DataForm) -> Result<Self, OrderError> {
        // the INITIAL stamp only: data stamped direct are never restamped
        if self.form.is_direct() && self.form != form {
            return Err(OrderError::Invalid(format!(
                "Restamp: data stamped {} are not restamped {} (refused)",
                self.form.describe(),
                form.describe()
            )));
        }
        let keys = self
            .keys
            .keys()
            .chain(self.transcendental.values().flat_map(BTreeMap::keys))
            .chain(self.lower.values().flat_map(BTreeMap::keys));
        for &(r, k) in keys {
            crate::direct::admit_key(form, r, k, self.order)
                .map_err(|e| OrderError::Invalid(e.to_string()))?;
        }
        self.form = form;
        Ok(self)
    }

    fn values_of(
        fp: &Fingerprinter,
        samples: &Samples,
        per: &BTreeMap<Key, LocalFunctional>,
    ) -> Result<BTreeMap<Key, Vec<u64>>, MatchingError> {
        per.iter()
            .map(|(k, f)| {
                Ok((
                    *k,
                    fp.functional(f, samples)
                        .map_err(|e| MatchingError::Layer(e.to_string()))?,
                ))
            })
            .collect()
    }

    /// The data of one class on the samples (values at the parameter point of
    /// `fp`): the order-`l` keys plus every lower loop number after
    /// [`Laurent::in_order`].
    ///
    /// # Errors
    ///
    /// From the fingerprints and the Laurent data.
    pub fn laurent(&self, fp: &Fingerprinter, samples: &Samples) -> Result<Laurent, MatchingError> {
        let f = fp.field().clone();
        let n = samples.n();
        let trans = self
            .transcendental
            .iter()
            .map(|(t, per)| Ok((t.clone(), Self::values_of(fp, samples, per)?)))
            .collect::<Result<BTreeMap<_, _>, MatchingError>>()?;
        let mut total = Laurent::with_transcendental(
            self.order,
            f.clone(),
            n,
            Self::values_of(fp, samples, &self.keys)?,
            trans,
            self.exact,
        )
        .map_err(|e| MatchingError::Layer(e.to_string()))?
        .with_form(self.form)
        .map_err(|e| MatchingError::Layer(e.to_string()))?;
        let i = fp.representation().i();
        for (l, per) in &self.lower {
            let part = Laurent::new(
                *l,
                f.clone(),
                n,
                Self::values_of(fp, samples, per)?,
                self.exact,
            )
            .and_then(|x| x.in_order(self.order, i))
            .and_then(|x| x.with_form(self.form))
            .map_err(|e| MatchingError::Layer(e.to_string()))?;
            total = total
                .add(&part)
                .map_err(|e| MatchingError::Layer(e.to_string()))?;
        }
        Ok(total)
    }

    /// The factor by which [`Laurent::in_order`] takes data of `loops` loops
    /// to the order (read off a unit datum: one definition of the units).
    fn in_order_factor(&self, loops: u32, fp: &Fingerprinter) -> Result<u64, MatchingError> {
        let unit = Laurent::new(
            loops,
            fp.field().clone(),
            1,
            BTreeMap::from([((0, 0), vec![1])]),
            true,
        )
        .and_then(|x| x.in_order(self.order, fp.representation().i()))
        .map_err(|e| MatchingError::Layer(e.to_string()))?;
        Ok(unit.raw_coefficient(0, 0)[0])
    }

    fn refuse(readout: &Readout, class: &[String], e: ReadoutError) -> MatchingError {
        MatchingError::Readout {
            what: format!("class data, {readout}"),
            source: e,
            classes: vec![class.to_vec()],
        }
    }

    /// The class rule of `class` on the data `lau` ([`crate::readout::class_admission`]): this order, the form of
    /// the data, the ghost number of the class on the model of `fp` ([`ghost_number`]).
    fn admission(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        lau: &Laurent,
    ) -> Result<crate::constants::ClassAdmission, MatchingError> {
        let n = ghost_number(fp.model(), class)?;
        crate::readout::class_admission(lau, self.order, i64::from(n))
            .map_err(|e| Self::refuse(readout, class, e))
    }
}

impl ClassData for KeyData {
    /// Data of the port's own functionals: no key text of a forest run (m2: stated).
    fn has_key_text(&self) -> bool {
        false
    }

    fn form(&self) -> Result<crate::direct::DataForm, MatchingError> {
        Ok(self.form)
    }

    fn order(&self) -> Option<u32> {
        Some(self.order)
    }

    fn term_bound(&self, classes: &[Vec<String>]) -> Result<Option<DataBound>, MatchingError> {
        let all: Vec<LocalFunctional> = self
            .keys
            .values()
            .chain(self.transcendental.values().flat_map(|m| m.values()))
            .chain(self.lower.values().flat_map(|m| m.values()))
            .cloned()
            .collect();
        TermBound::on_classes(&all, classes)
            .map(|b| Some(DataBound::Derived(b)))
            .map_err(|e| MatchingError::Layer(e.to_string()))
    }

    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        // the checks of Readout::apply (exact data, admitted monomials per key) on the values at the point of fp
        let lau = self.laurent(fp, samples)?;
        let adm = self.admission(readout, class, fp, &lau)?;
        readout
            .apply(&lau, &adm)
            .map_err(|e| Self::refuse(readout, class, e))?;
        let f = fp.field();
        let empty = BTreeMap::new();
        let mut groups: Vec<(&BTreeMap<Key, LocalFunctional>, u64)> = vec![(
            if readout.monomial == RATIONAL {
                &self.keys
            } else {
                self.transcendental.get(&readout.monomial).unwrap_or(&empty)
            },
            1,
        )];
        if readout.monomial == RATIONAL {
            for (l, per) in &self.lower {
                groups.push((per, self.in_order_factor(*l, fp)?));
            }
        }
        let mut parts = Vec::new();
        for (g, (per, factor)) in groups.into_iter().enumerate() {
            let keys = readout.keys(per.keys());
            if keys.is_empty() {
                continue;
            }
            let cache_key = (readout.monomial.clone(), g, keys.clone());
            let cached = self
                .totals
                .lock()
                .expect("totals")
                .get(&cache_key)
                .cloned();
            let total = match cached {
                Some(t) => t,
                None => {
                    let mut d = Density::zero();
                    for k in keys {
                        d = &d + per[&k].density();
                    }
                    let t = LocalFunctional::integrate(d)
                        .map_err(|e| MatchingError::Layer(e.to_string()))?;
                    self.totals
                        .lock()
                        .expect("totals")
                        .insert(cache_key, t.clone());
                    t
                }
            };
            let rows = parametric_rows(fp, space, &[total], std::slice::from_ref(samples))
                .map_err(|e| MatchingError::Layer(e.to_string()))?
                .padded(space.len());
            parts.push(if factor == 1 {
                rows
            } else {
                rows.scale(factor)
            });
        }
        Ok(if parts.is_empty() {
            ParametricMatrix::new(f.clone(), (samples.n(), 1), BTreeMap::new())
        } else {
            matrix_sum(f, &parts)
        })
    }

    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        let lau = self.laurent(fp, samples)?;
        let adm = self.admission(readout, class, fp, &lau)?;
        readout
            .value(&lau, &adm)
            .map_err(|e| Self::refuse(readout, class, e))
    }
}

/// The sum of parametric matrices of one shape.
pub fn matrix_sum(f: &PrimeField, parts: &[ParametricMatrix]) -> ParametricMatrix {
    let first = &parts[0];
    let mut terms: BTreeMap<Vec<i64>, Vec<u64>> = first.terms().clone();
    for m in &parts[1..] {
        for (e, a) in m.terms() {
            match terms.get_mut(e) {
                Some(t) => {
                    for (x, y) in t.iter_mut().zip(a) {
                        *x = f.add(*x, *y);
                    }
                }
                None => {
                    terms.insert(e.clone(), a.clone());
                }
            }
        }
    }
    ParametricMatrix::new(f.clone(), first.shape(), terms)
}

/// The rows of a readout of the class data on blocks (one column), block by
/// block, as vertex functions of the order (`i^(l-1)` times the readout).
/// Blocks whose data carry a monomial the order does not admit are collected
/// and refused together, naming the classes.
///
/// # Errors
///
/// [`MatchingError::Readout`] naming the classes; from the provider.
pub fn channel_rows(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readout: &Readout,
    fp: &Fingerprinter,
    blocks: &[(Vec<String>, Samples)],
    what: &str,
) -> Result<ParametricMatrix, MatchingError> {
    if let Some(o) = data.order()
        && o != ctx.order
    {
        return Err(MatchingError::Units {
            data: o,
            step: ctx.order,
        });
    }
    let mut parts = Vec::new();
    let mut bad: Vec<Vec<String>> = Vec::new();
    let mut source = None;
    for (c, s) in blocks {
        match data.parametric(readout, c, fp, &ctx.space, s) {
            Ok(m) => parts.push(m.padded(ctx.space.len())),
            Err(MatchingError::Readout { source: e, .. }) => {
                bad.push(c.clone());
                source = Some(e);
            }
            Err(e) => return Err(e),
        }
    }
    if let Some(source) = source {
        return Err(MatchingError::Readout {
            what: format!("{what}: non-local data"),
            source,
            classes: bad,
        });
    }
    if parts.is_empty() {
        return Ok(ParametricMatrix::new(
            fp.field().clone(),
            (0, 1),
            BTreeMap::new(),
        ));
    }
    let m = ParametricMatrix::vstack(&parts);
    Ok(m.scale(vertex_phase(fp.field(), fp.representation().i(), ctx.order)))
}

// ============================================================================================ fits

/// A bound `(h, t)` declared for data that are only numbers (class sums of
/// a loop back-end): who declares it and from what (the graphs' own count).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Declaration {
    /// The bound.
    pub bound: TermBound,
    /// Who declares it (the provider of the data).
    pub by: String,
    /// From what (e.g. "the gamma matrices and traces of every graph of the class").
    pub from: String,
}

/// The bound of the terms of class data as the provider gives it
/// ([`ClassData::term_bound`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DataBound {
    /// Counted on the data's own functionals (exact).
    Derived(TermBound),
    /// Declared by the provider of numbers.
    Declared(Declaration),
    /// Computed by the provider from the TEXT of the keys it delivers
    /// (an object delivered with its key text is counted on that text), per
    /// class. Rule 1 (iii) (the legs-and-degree bound of bare numbers) does not
    /// apply to such data; a class whose bound the dimensions up to the
    /// fingerprinter's limit do not decide is refused by name
    /// ([`resolve_bound`]).
    KeyText(KeyTextBound),
}

/// The bound of one class of data delivered with key text.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassKeyBound {
    /// The maximal bounds of rule 1 over the class's keys ([`BoundSet`]), each
    /// with the first key that carries it (e.g. `record 3, key (1, 1)`); a
    /// class without keys delivers zero (the empty set).
    pub bounds: BoundSet,
    /// The number of keys counted.
    pub keys: usize,
}

impl ClassKeyBound {
    /// One bound over `keys` keys, carried by `worst`.
    pub fn single(bound: TermBound, keys: usize, worst: Option<String>) -> Self {
        let mut bounds = BoundSet::default();
        bounds.insert(bound, worst);
        ClassKeyBound { bounds, keys }
    }
}

/// A bound computed from the key text of class data (rule 1 (ii)): per class
/// (fields sorted), the maximal bounds of rule 1 over the keys delivered for it
/// ([`BoundSet`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KeyTextBound {
    /// Per class (fields sorted by name).
    pub classes: BTreeMap<Vec<String>, ClassKeyBound>,
    /// Who computed it and from what.
    pub by: String,
}

impl KeyTextBound {
    /// The bounds of `classes` (every class must have a recorded
    /// bound: a class without one is refused by name, never taken as zero).
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] naming the classes without a key-text bound.
    pub fn on(&self, classes: &[Vec<String>]) -> Result<KeyTextBound, MatchingError> {
        let mut out = BTreeMap::new();
        let mut missing = Vec::new();
        for c in classes {
            let mut k = c.clone();
            k.sort();
            match self.classes.get(&k) {
                Some(b) => {
                    out.insert(k, b.clone());
                }
                None => missing.push(c.join(" ")),
            }
        }
        if !missing.is_empty() {
            return Err(MatchingError::Layer(format!(
                "no key-text bound recorded by {} for the classes [{}]: refused (never zero)",
                self.by,
                missing.join("; ")
            )));
        }
        Ok(KeyTextBound {
            classes: out,
            by: self.by.clone(),
        })
    }

    /// The maximal bounds of its classes ([`BoundSet`]; never the
    /// componentwise maximum), each carried by `class <fields>, <key>`.
    pub fn bounds(&self) -> BoundSet {
        let mut out = BoundSet::default();
        for (c, b) in &self.classes {
            for (e, k) in &b.bounds.maximal {
                out.insert(
                    *e,
                    Some(format!(
                        "class {}, {}",
                        c.join(" "),
                        k.as_deref().unwrap_or("no key")
                    )),
                );
            }
        }
        out
    }

    /// The classes with an element of their bounds that the even dimensions
    /// `4..=max_dimension` do not decide ([`decides`]), with that element and
    /// the key that carries it.
    pub fn undecided(&self, max_dimension: usize) -> Vec<String> {
        let dims: Vec<usize> = (4..=max_dimension).step_by(2).collect();
        self.classes
            .iter()
            .filter_map(|(c, b)| {
                b.bounds.undecided(&dims).map(|(e, k)| {
                    format!(
                        "{} (h = {}, t = {}, {}; rule 1 needs D up to {})",
                        c.join(" "),
                        e.h,
                        e.t,
                        k.unwrap_or("no key"),
                        needed_dimension(&[4, 6, 8], e)
                    )
                })
            })
            .collect()
    }
}

/// Where the data's bound of a fit came from ([`BoundRecord::source`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundSource {
    /// Counted on the data's own functionals.
    Functionals,
    /// Computed from the key text the data were delivered with (rule 1 (ii)).
    KeyText,
    /// Declared for bare numbers (rule 1 (iii), at least the legs-and-degree bound).
    Declaration,
}

impl std::fmt::Display for BoundSource {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            BoundSource::Functionals => "functionals",
            BoundSource::KeyText => "key text",
            BoundSource::Declaration => "declaration",
        })
    }
}

/// The bound a fit used and where it came from (recorded in the result and in
/// the store header).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoundRecord {
    /// The bounds used for the data (the basis is added by the fit): the
    /// maximal bounds ([`BoundSet`]).
    pub data: BoundSet,
    /// The bound counted on the data's functionals, if the data are functionals.
    pub derived: Option<TermBound>,
    /// The declaration (by the provider or the caller), if any.
    pub declared: Option<Declaration>,
    /// The bound computed from the key text of the data (on the fit's
    /// classes), if the data were delivered with it.
    pub key_text: Option<KeyTextBound>,
}

/// The record of a per-key decision: data delivered with their key text are decided by the
/// dimension rule on that text's bound; the exact reduction is not run on the keys.
pub const KEYS_BY_DIMENSIONS: &str = "dimensions; exact not run: keys";

impl BoundRecord {
    /// The rule that decides the fits on these data when they were delivered
    /// with key text ([`KEYS_BY_DIMENSIONS`]); `None` otherwise.
    pub fn decision(&self) -> Option<&'static str> {
        self.key_text.as_ref().map(|_| KEYS_BY_DIMENSIONS)
    }

    /// One line: `derived (h, t)` / `computed from the key text` / `declared by X from Y (h, t)`,
    /// then `source: <functionals | key text | declaration>`.
    pub fn origin(&self) -> String {
        let mut parts = Vec::new();
        if let Some(k) = &self.key_text {
            parts.push(format!(
                "computed by {} from the key text of {} classes ({})",
                k.by,
                k.classes.len(),
                k.bounds().describe()
            ));
        }
        if let Some(d) = &self.derived {
            parts.push(format!(
                "derived from the data's functionals (h = {}, t = {})",
                d.h, d.t
            ));
        }
        if let Some(d) = &self.declared {
            parts.push(format!(
                "declared by {} from {} (h = {}, t = {})",
                d.by, d.from, d.bound.h, d.bound.t
            ));
        }
        parts.push(format!("source: {}", self.source()));
        parts.join("; ")
    }

    /// The source of the bound: functionals before key text before a
    /// declaration (the first one the data carry).
    pub fn source(&self) -> BoundSource {
        if self.derived.is_some() {
            BoundSource::Functionals
        } else if self.key_text.is_some() {
            BoundSource::KeyText
        } else {
            BoundSource::Declaration
        }
    }
}

/// Whether a fit is verified on independent samples.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verify {
    /// Verified (the default).
    Yes,
    /// Not verified, for the reason given; the result and its record say so. A model with a SYMBOLIC multiplicity
    /// refuses it at the fit (`EvidenceMissing`: its verification is the boundary where the fit takes effect).
    Skip(String),
    /// The measurement path only ([`crate::fit_cost::record_fits`], which times fits and returns their outcomes and
    /// digests, never a fit a step consumes, and writes no store): the fit runs without its verification, for the
    /// reason given; the one skip a symbolic model admits. Made only inside the crate ([`Measurement`]).
    Measurement(Measurement),
}

/// The reason of a fit of the measurement path run without its verification ([`Verify::Measurement`]); made only
/// inside the crate, by [`crate::fit_cost::record_fits`], so that no fit of the step path can be one.
///
/// ```compile_fail
/// let m = feynkit_renorm::orders::Measurement("a step's fit".to_owned());
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Measurement(String);

impl Measurement {
    /// The reason given.
    pub fn reason(&self) -> &str {
        &self.0
    }
}

/// Options of an order-`l` fit.
#[derive(Clone, Debug)]
pub struct FitOptions {
    /// A declaration of the bound of the DATA. Data that are functionals give
    /// their bound themselves ([`ClassData::term_bound`]); a declaration below
    /// it is refused. Data that are only numbers need a declaration (of the
    /// provider, [`DeclaredData`], or here); without one the fit is refused.
    pub declared: Option<Declaration>,
    /// The fit dimensions (default [`FIT_DIMENSIONS`]).
    pub fit_dimensions: Vec<usize>,
    /// Verify on independent samples (default [`Verify::Yes`]; a skip carries
    /// its reason into the result).
    pub verify: Verify,
    /// Samples per class of the verification (at least 1).
    pub check_samples: usize,
    /// Primes of the reconstruction.
    pub max_primes: usize,
    /// The stated bound of the dimensions.
    pub max_dimension: usize,
}

impl Default for FitOptions {
    fn default() -> Self {
        FitOptions {
            declared: None,
            fit_dimensions: FIT_DIMENSIONS.to_vec(),
            verify: Verify::Yes,
            check_samples: 2,
            max_primes: 6,
            max_dimension: MAX_DIMENSION,
        }
    }
}

impl FitOptions {
    /// The default options with a declaration of the data's bound.
    pub fn declared(bound: TermBound, by: &str, from: &str) -> Self {
        FitOptions {
            declared: Some(Declaration {
                bound,
                by: by.into(),
                from: from.into(),
            }),
            ..FitOptions::default()
        }
    }

    /// The default options without the verification, for the reason given (refused at the fit of a symbolic
    /// model: [`Verify::Skip`]).
    pub fn unverified(reason: &str) -> Self {
        FitOptions {
            verify: Verify::Skip(reason.into()),
            ..FitOptions::default()
        }
    }

    /// These options on the measurement path (crate only: [`crate::fit_cost::record_fits`]): a verification
    /// switched off becomes [`Verify::Measurement`].
    pub(crate) fn measurement(&self) -> FitOptions {
        let mut o = self.clone();
        if let Verify::Skip(r) = &self.verify {
            o.verify = Verify::Measurement(Measurement(r.clone()));
        }
        o
    }
}

fn below(a: TermBound, b: TermBound) -> bool {
    a.h < b.h || a.t < b.t
}

/// The bound of the data for a step: the provider's (derived from its
/// functionals, or declared) and the caller's declaration, the larger of them;
/// refused when there is none, when a declaration is below the bound derived
/// from the data (or below the provider's declaration), or when a declaration
/// does not say who made it and from what.
///
/// # Errors
///
/// [`OrderError::Bound`].
pub fn resolve_bound(
    data: &dyn ClassData,
    model: Option<&crate::spec::Model>,
    classes: &[Vec<String>],
    opts: &FitOptions,
    what: &str,
) -> Result<BoundRecord, OrderError> {
    let refuse = |why: String| OrderError::Bound {
        what: what.into(),
        why,
    };
    for d in opts.declared.iter() {
        if d.by.trim().is_empty() || d.from.trim().is_empty() {
            return Err(refuse(
                "a declaration must say who declares it and from what".into(),
            ));
        }
    }
    let mut key_text = None;
    let delivered = data.term_bound(classes)?;
    // data whose key text the run produced are counted on that text (rule 1 (ii)); delivered
    // without it (bare, or under a declaration) they are refused by name
    if data.has_key_text() && !matches!(delivered, Some(DataBound::KeyText(_))) {
        return Err(refuse(format!(
            "the run produced the key text of these data, but they are delivered without it ({}): refused (GENERAL_BOOKKEEPING 2.9 rule 1 (ii); deliver them as KeyTextData with tree_side::forest_key_text_bound)",
            match &delivered {
                // the caller's declaration (rule 1 (iii)) is named as well: it never replaces the text
                None => match &opts.declared {
                    Some(d) => format!("no bound of the data; a declaration by {}", d.by),
                    None => "no bound".to_owned(),
                },
                Some(DataBound::Derived(_)) => "a bound derived from functionals".to_owned(),
                Some(DataBound::Declared(d)) => format!("a declaration by {}", d.by),
                Some(DataBound::KeyText(_)) => unreachable!("matched above"),
            }
        )));
    }
    let (derived, provider) = match delivered {
        Some(DataBound::Derived(b)) => (Some(BoundSet::single(b)), None),
        Some(DataBound::Declared(d)) => {
            if d.by.trim().is_empty() || d.from.trim().is_empty() {
                return Err(refuse(
                    "the provider's declaration does not say who declares it and from what".into(),
                ));
            }
            (None, Some(d))
        }
        Some(DataBound::KeyText(k)) => {
            // rule 1 (ii): the bound of data delivered with key text is the text's; a class it
            // does not decide in the dimensions the fingerprinter has is refused by name
            let k = k.on(classes).map_err(|e| refuse(e.to_string()))?;
            if k.by.trim().is_empty() {
                return Err(refuse("a key-text bound must say who computed it".into()));
            }
            let bad = k.undecided(opts.max_dimension);
            if !bad.is_empty() {
                return Err(refuse(format!(
                    "the key-text bound of {} classes is not decided by the even dimensions up to {} (GENERAL_BOOKKEEPING 2.9 rule 1 (ii)): {}",
                    bad.len(),
                    opts.max_dimension,
                    bad.join("; ")
                )));
            }
            let b = k.bounds();
            key_text = Some(k);
            (Some(b), None)
        }
        None => (None, None),
    };
    let caller = opts.declared.clone();
    if let Some(c) = &caller
        && let Some(b) = derived.as_ref().and_then(|d| d.above(c.bound))
    {
        return Err(refuse(format!(
            "the declared bound (h = {}, t = {}) is below the bound {} (h = {}, t = {})",
            c.bound.h,
            c.bound.t,
            if key_text.is_some() {
                "computed from the data's key text"
            } else {
                "derived from the data"
            },
            b.h,
            b.t
        )));
    }
    if let (Some(c), Some(p)) = (&caller, &provider)
        && below(c.bound, p.bound)
    {
        return Err(refuse(format!(
            "the declared bound (h = {}, t = {}) is below the provider's (h = {}, t = {})",
            c.bound.h, c.bound.t, p.bound.h, p.bound.t
        )));
    }
    let declared = caller.or(provider);
    // a declaration for numbers is at least the bound of the classes' legs and superficial degree
    if derived.is_none()
        && let (Some(d), Some(model)) = (&declared, model)
    {
        let mut need = TermBound::default();
        for c in classes {
            need = need.max(number_bound(model, c)?);
        }
        if below(d.bound, need) {
            return Err(refuse(format!(
                "the declared bound (h = {}, t = {}) is below the bound of the classes' legs and superficial degree (h = {}, t = {}; GENERAL_BOOKKEEPING 2.9 rule 1 (iii))",
                d.bound.h, d.bound.t, need.h, need.t
            )));
        }
    }
    let data_bound = match (derived.clone(), &declared) {
        (Some(mut b), Some(d)) => {
            b.insert(d.bound, Some(format!("the declaration by {}", d.by)));
            b
        }
        (Some(b), None) => b,
        (None, Some(d)) => BoundSet::single(d.bound),
        (None, None) => {
            return Err(refuse(
                "the data have no bound (h, t): numbers need a declaration of their provider (GENERAL_BOOKKEEPING 2.9 rule 1)"
                    .into(),
            ));
        }
    };
    // the key-text bound stands in the derived slot of the comparisons above; recorded apart
    let derived = if key_text.is_some() {
        None
    } else {
        derived.and_then(|d| d.as_single())
    };
    Ok(BoundRecord {
        data: data_bound,
        derived,
        declared,
        key_text,
    })
}

/// Class data of numbers with the bound their provider declares (who and
/// from what), recorded by every fit that reads them.
pub struct DeclaredData<'a> {
    /// The data.
    pub data: &'a dyn ClassData,
    /// The declaration.
    pub declaration: Declaration,
}

impl ClassData for DeclaredData<'_> {
    fn order(&self) -> Option<u32> {
        self.data.order()
    }

    fn has_key_text(&self) -> bool {
        self.data.has_key_text()
    }

    /// The wrapped data's form.
    fn form(&self) -> Result<crate::direct::DataForm, MatchingError> {
        self.data.form()
    }

    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        self.data.parametric(readout, class, fp, space, samples)
    }

    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.data.values(readout, class, fp, samples)
    }

    /// The declaration, checked against the wrapped data's own bound: data
    /// that have functionals (or a declaration of their own) keep it, and a
    /// declaration below it is refused (it would drop the terms above it).
    fn term_bound(&self, classes: &[Vec<String>]) -> Result<Option<DataBound>, MatchingError> {
        let d = &self.declaration;
        let own = match self.data.term_bound(classes)? {
            Some(DataBound::Derived(b)) => Some(("derived from the wrapped data's functionals", b)),
            Some(DataBound::Declared(w)) => {
                Some(("declared by the wrapped data's provider", w.bound))
            }
            Some(DataBound::KeyText(k)) => k
                .on(classes)?
                .bounds()
                .above(d.bound)
                .map(|b| ("computed from the wrapped data's key text", b)),
            None => None,
        };
        if let Some((origin, b)) = own
            && below(d.bound, b)
        {
            return Err(MatchingError::Layer(format!(
                "the declared bound (h = {}, t = {}) by {:?} is below the bound {origin} (h = {}, t = {}): refused (a declaration never lowers the bound of data that carry one)",
                d.bound.h, d.bound.t, d.by, b.h, b.t
            )));
        }
        Ok(Some(DataBound::Declared(d.clone())))
    }
}

/// Class data of numbers delivered with their key text: the bound per class
/// computed from that text (rule 1 (ii)), recorded by every fit that reads
/// them ([`DataBound::KeyText`]).
pub struct KeyTextData<'a> {
    /// The data.
    pub data: &'a dyn ClassData,
    /// The bound computed from the key text, per class.
    pub bound: KeyTextBound,
}

impl ClassData for KeyTextData<'_> {
    fn order(&self) -> Option<u32> {
        self.data.order()
    }

    fn has_key_text(&self) -> bool {
        true
    }

    fn form(&self) -> Result<crate::direct::DataForm, MatchingError> {
        self.data.form()
    }

    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        self.data.parametric(readout, class, fp, space, samples)
    }

    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.data.values(readout, class, fp, samples)
    }

    /// The key-text bound (restricted to the fit's classes by [`resolve_bound`],
    /// which refuses a class without one by name); data that carry a bound of their
    /// own are refused (their bound is counted on the functionals).
    fn term_bound(&self, classes: &[Vec<String>]) -> Result<Option<DataBound>, MatchingError> {
        if let Some(own) = self.data.term_bound(classes)? {
            return Err(MatchingError::Layer(format!(
                "key-text bound by {:?} over data that carry a bound of their own ({own:?}): refused",
                self.bound.by
            )));
        }
        Ok(Some(DataBound::KeyText(self.bound.clone())))
    }
}

/// Coefficients per channel: `channel -> element name -> polynomial`.
pub type Channels = BTreeMap<String, BTreeMap<String, Polynomial>>;

/// `sign x (sum of the readouts)` of the class data as vertex functions, on
/// `elements`, per channel of [`channels`]: rows in every fit dimension on
/// every class of `classes` (elements per class plus the margin), solved per
/// component with a unique solution, reconstructed on the graded supports;
/// then verified on independent samples in every dimension of the derived set
/// ([`DimensionSet`]).
///
/// # Errors
///
/// [`MatchingError`] naming the classes (span, kernel, orphans, non-local data,
/// verification); [`OrderError::DimensionBound`].
#[allow(clippy::too_many_arguments)]
pub fn fit(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readouts: &[Readout],
    sign: i64,
    elements: &[Element],
    classes: &[Vec<String>],
    salt: u64,
    what: &str,
    complex: bool,
    opts: &FitOptions,
) -> Result<(Channels, DimensionSet), OrderError> {
    if let Some(o) = data.order()
        && o != ctx.order
    {
        return Err(MatchingError::Units {
            data: o,
            step: ctx.order,
        }
        .into());
    }
    let chans = channels(ctx.order)?;
    let known: BTreeSet<&Vec<String>> = classes.iter().collect();
    let orphans: Vec<String> = elements
        .iter()
        .filter(|e| !e.classes.iter().any(|c| known.contains(c)))
        .map(|e| e.name.clone())
        .collect();
    if !orphans.is_empty() {
        return Err(MatchingError::Unfixed {
            what: what.into(),
            elements: orphans,
        }
        .into());
    }
    if opts.verify == Verify::Yes && opts.check_samples == 0 {
        return Err(OrderError::Invalid(format!(
            "{what}: a verification with 0 samples per class decides nothing"
        )));
    }
    if let Verify::Skip(r) | Verify::Measurement(Measurement(r)) = &opts.verify
        && r.trim().is_empty()
    {
        return Err(OrderError::Invalid(format!(
            "{what}: a verification switched off needs its reason"
        )));
    }
    // The verification is the boundary where a symbolic model's fit takes effect (matching::verify in every field of
    // the one function); without it nothing of the fit is certified, so the step path refuses it here (no unverified
    // fit reaches a consumer)
    if let Verify::Skip(r) = &opts.verify
        && ctx.model.is_symbolic()
    {
        return Err(OrderError::Invalid(format!(
            "EvidenceMissing: {what}: a fit of the symbolic model {} without its verification is not certified (boundary sm_ng.fit_verification; the reason given: {r})",
            ctx.model.name()
        )));
    }
    // The measurement path (Verify::Measurement, crate::fit_cost::record_fits only): timed, never consumed; its
    // dimension record says "not verified" and the boundary's hook counts it `Unverified`
    if matches!(opts.verify, Verify::Measurement(_)) && ctx.model.is_symbolic() {
        crate::ng_cert::record_hook(
            crate::ng_cert::Boundary::FitVerification,
            crate::ng_cert::Outcome::Unverified,
        );
    }
    let record = resolve_bound(data, Some(ctx.model), classes, opts, what)?;
    // the maximal bounds of the basis and the data (a set: never their componentwise maximum)
    let mut bounds = record.data.clone();
    bounds.insert(
        TermBound::of_functionals(elements.iter().map(|e| &e.functional))?,
        Some("the basis".to_owned()),
    );
    let mut dims = DimensionSet::derive(&opts.fit_dimensions, bounds, opts.max_dimension, what)?;
    dims.data_bound = Some(record);
    let layout = counts(elements, classes, ctx.margin);
    let comps = components(elements, classes);
    let names: Vec<String> = elements.iter().map(|e| e.name.clone()).collect();
    let n = elements.len();
    // per connected component: its classes, its columns, its own functionals and names; each evaluator holds
    // the matrices of each component alone (the zeros between components are not stored), and every component
    // is solved on exactly the rows and columns `solve_components` takes from a global matrix
    let parts: Vec<ComponentPart> = comps
        .iter()
        .map(|(cls, cols)| ComponentPart {
            classes: cls.clone(),
            cols: cols.clone(),
            names: cols.iter().map(|k| names[*k].clone()).collect(),
        })
        .collect();
    // the functionals of each component, read while an evaluator is prepared (never kept by it)
    let functionals_of: Vec<Vec<LocalFunctional>> = comps
        .iter()
        .map(|(_, cols)| cols.iter().map(|k| elements[*k].functional.clone()).collect())
        .collect();
    let prepare = |field: &PrimeField, isign: ISign| -> Result<Evaluator, MatchingError> {
        // per component: the element rows (dimension by dimension, its classes in the layout's order), the data
        // rows per channel, the rows of each class
        let mut a_parts: Vec<Vec<ParametricMatrix>> = vec![Vec::new(); parts.len()];
        let mut r_parts: Vec<Vec<Vec<ParametricMatrix>>> =
            vec![vec![Vec::new(); chans.len()]; parts.len()];
        let mut rows_of: Vec<HashMap<Vec<String>, Vec<usize>>> = vec![HashMap::new(); parts.len()];
        let mut next_row: Vec<usize> = vec![0; parts.len()];
        for &d in &dims.fit {
            let fp = ctx.fingerprinter(field, d, isign)?;
            let blocks = ctx.blocks(&fp, &layout, salt, false)?;
            // the rows of each class in this dimension's data rows (the blocks in the layout's order)
            let mut range: HashMap<&Vec<String>, std::ops::Range<usize>> = HashMap::new();
            let mut row = 0;
            for (c, smp) in &blocks {
                range.insert(c, row..row + smp.n());
                row += smp.n();
            }
            // the data rows on every class at once (its refusals name every class, as before)
            let mut data_m: Vec<ParametricMatrix> = Vec::with_capacity(chans.len());
            for t in &chans {
                let mut per = Vec::new();
                for ro in readouts {
                    per.push(channel_rows(ctx, data, &ro.on(t), &fp, &blocks, what)?);
                }
                let m = matrix_sum(field, &per);
                data_m.push(if sign < 0 { m.scale(field.neg(1)) } else { m });
            }
            for (k, part) in parts.iter().enumerate() {
                let mine: Vec<(Vec<String>, Samples)> = blocks
                    .iter()
                    .filter(|(c, _)| part.classes.contains(c))
                    .cloned()
                    .collect();
                a_parts[k].push(ctx.rows(&fp, &functionals_of[k], &mine)?);
                let idx: Vec<usize> = mine.iter().flat_map(|(c, _)| range[c].clone()).collect();
                for (ci, m) in data_m.iter().enumerate() {
                    r_parts[k][ci].push(nonzero_terms(field, &m.rows(&idx)));
                }
                for (c, smp) in &mine {
                    rows_of[k]
                        .entry(c.clone())
                        .or_default()
                        .extend(next_row[k]..next_row[k] + smp.n());
                    next_row[k] += smp.n();
                }
            }
        }
        let a_m: Vec<ParametricMatrix> = a_parts.iter().map(|p| ParametricMatrix::vstack(p)).collect();
        let r_m: Vec<Vec<ParametricMatrix>> = r_parts
            .iter()
            .map(|per| per.iter().map(|p| ParametricMatrix::vstack(p)).collect())
            .collect();
        // Precompute each component's row ordering (`idx`) and factor every
        // parameter-independent component matrix ONCE per prime instead of
        // re-running full dense RREF on every `(point, channel)`.
        let comp_row_idx: Vec<Vec<usize>> = parts
            .iter()
            .enumerate()
            .map(|(k, part)| {
                part.classes
                    .iter()
                    .flat_map(|c| rows_of[k][c].iter().copied())
                    .collect()
            })
            .collect();
        let const_factors: Vec<Option<linalg::FactoredFullRank>> = parts
            .iter()
            .enumerate()
            .map(|(k, part)| {
                if part.cols.is_empty() || !a_m[k].is_constant() {
                    return None;
                }
                let nvars = a_m[k].terms().keys().next().map_or(0, Vec::len);
                let dummy_pt = vec![1u64; nvars];
                let a = a_m[k].at(&dummy_pt);
                let sub: Vec<Vec<u64>> = comp_row_idx[k].iter().map(|&r| a[r].clone()).collect();
                let fac = linalg::FactoredFullRank::new(field, &sub, part.cols.len());
                fac.is_full_rank().then_some(fac)
            })
            .collect();
        let field = field.clone();
        // the evaluator keeps the components' labels only (classes, columns, names), never their functionals
        let parts = parts.clone();
        let chans = chans.clone();
        let what = what.to_owned();
        Ok(Box::new(move |point: &[u64]| {
            let mut out = vec![0u64; n * chans.len()];
            // Lazily factor any parameter-dependent component at most ONCE per
            // point across all channels, preserving exact channel-by-channel
            // refusal order.
            let mut point_factors: Vec<Option<Option<linalg::FactoredFullRank>>> =
                vec![None; parts.len()];
            // channel by channel, component by component: the order in which `solve_components` refuses
            for (ci, t) in chans.iter().enumerate() {
                let label = format!("{what} [channel {t}]");
                for (k, part) in parts.iter().enumerate() {
                    let r_raw = r_m[k][ci].at_col0(point);
                    if part.cols.is_empty() {
                        let bad: Vec<Vec<String>> = part
                            .classes
                            .iter()
                            .filter(|c| rows_of[k][*c].iter().any(|&idx| r_raw[idx] != 0))
                            .cloned()
                            .collect();
                        if !bad.is_empty() {
                            return Err(MatchingError::Orphan {
                                what: label,
                                classes: bad,
                            });
                        }
                        continue;
                    }
                    let fac_opt: Option<&linalg::FactoredFullRank> =
                        if let Some(ref f_const) = const_factors[k] {
                            Some(f_const)
                        } else {
                            if point_factors[k].is_none() {
                                let a = a_m[k].at(point);
                                let sub: Vec<Vec<u64>> =
                                    comp_row_idx[k].iter().map(|&r| a[r].clone()).collect();
                                let fac =
                                    linalg::FactoredFullRank::new(&field, &sub, part.cols.len());
                                point_factors[k] = Some(fac.is_full_rank().then_some(fac));
                            }
                            point_factors[k].as_ref().and_then(|o| o.as_ref())
                        };
                    let x = if let Some(fac) = fac_opt {
                        let rhs: Vec<u64> = comp_row_idx[k].iter().map(|&idx| r_raw[idx]).collect();
                        match fac.solve_unique(&field, &rhs) {
                            Ok(sol) => sol,
                            Err(_) => {
                                // Cold error path: delegate to `solve_components` for identical diagnostics.
                                let a = a_m[k].at(point);
                                let local = [(
                                    part.classes.clone(),
                                    (0..part.cols.len()).collect::<Vec<_>>(),
                                )];
                                solve_components(
                                    &field,
                                    &a,
                                    &r_raw,
                                    &local,
                                    &rows_of[k],
                                    &part.names,
                                    &label,
                                )?
                            }
                        }
                    } else {
                        let a = a_m[k].at(point);
                        let local = [(
                            part.classes.clone(),
                            (0..part.cols.len()).collect::<Vec<_>>(),
                        )];
                        solve_components(
                            &field,
                            &a,
                            &r_raw,
                            &local,
                            &rows_of[k],
                            &part.names,
                            &label,
                        )?
                    };
                    for (j, col) in part.cols.iter().enumerate() {
                        out[ci * n + col] = x[j];
                    }
                }
            }
            Ok(out)
        }))
    };
    let mut supports = Vec::with_capacity(n * chans.len());
    for _ in &chans {
        for e in elements {
            // a symbolic multiplicity: N_g^k with k <= l - #traces of the element's structure
            supports.push(ctx.element_support(e)?);
        }
    }
    let polys = match ctx.reconstruct_with(prepare, &supports, opts.max_primes, complex) {
        Err(MatchingError::Grading {
            what: w, outputs, ..
        }) if ctx.model.is_symbolic() && w == "reconstruction" => {
            return Err(OrderError::OutOfSupport {
                what: what.to_owned(),
                order: ctx.order,
                elements: outputs
                    .iter()
                    .map(|o| format!("{} [channel {}]", names[o % n], chans[o / n]))
                    .collect(),
            });
        }
        other => other?,
    };
    let mut fitted: Channels = BTreeMap::new();
    for (ci, t) in chans.iter().enumerate() {
        let per: BTreeMap<String, Polynomial> = elements
            .iter()
            .enumerate()
            .map(|(k, e)| (e.name.clone(), polys[ci * n + k].clone()))
            .collect();
        fitted.insert(t.clone(), per);
    }
    if complex && ctx.complex_parameters() && hermitian_columns(ctx, elements)? {
        check_hermitian_fit(ctx, elements, &fitted, what)?;
    }
    if let Verify::Skip(r) | Verify::Measurement(Measurement(r)) = &opts.verify {
        dims.verification = Verification::Skipped(r.clone());
    } else {
        for (t, coeffs) in &fitted {
            let f = combine(ctx, elements, coeffs)?;
            let ros: Vec<Readout> = readouts.iter().map(|r| r.on(t)).collect();
            verify(
                ctx,
                data,
                &ros,
                sign,
                &f,
                classes,
                &dims.all(),
                opts.check_samples,
                salt,
                opts.max_primes,
                &format!("{what} [channel {t}]"),
            )?;
        }
        dims.verification = Verification::Verified(opts.check_samples);
    }
    Ok((fitted, dims))
}

/// One connected component of a joint fit ([`fit`]): its classes, its columns (element indices of the fit) and
/// their names (an evaluator keeps these labels, not the functionals).
#[derive(Clone)]
struct ComponentPart {
    classes: Vec<Vec<String>>,
    cols: Vec<usize>,
    names: Vec<String>,
}

/// The matrix without its all-zero exponent terms (the same values at every point).
fn nonzero_terms(field: &PrimeField, m: &ParametricMatrix) -> ParametricMatrix {
    let terms: BTreeMap<crate::params::Exponents, Vec<u64>> = m
        .terms()
        .iter()
        .filter(|(_, v)| v.iter().any(|x| *x != 0))
        .map(|(e, v)| (e.clone(), v.clone()))
        .collect();
    ParametricMatrix::new(field.clone(), m.shape(), terms)
}

/// True if every element is a column of a hermitian basis: ghost number 0
/// (the bases of ghost number 0 are hermitian with real coefficients: `Q`, the
/// singular basis and the all-order basis, whose elements are the hermitian
/// pieces of their candidates).
fn hermitian_columns(ctx: &OrderContext, elements: &[Element]) -> Result<bool, OrderError> {
    for e in elements {
        if ghost_number(ctx.model, &e.classes[0])? != 0 {
            return Ok(false);
        }
    }
    Ok(!elements.is_empty())
}

/// The reality of a fit on hermitian columns: every coefficient, reconstructed
/// with both embeddings of `i`, has a zero imaginary part, else
/// [`OrderError::NonHermitianFit`] names the first column (element, class,
/// flavour word, power of `N_g`, monomial, imaginary part).
///
/// # Errors
///
/// [`OrderError::NonHermitianFit`].
pub fn check_hermitian_fit(
    ctx: &OrderContext,
    elements: &[Element],
    fitted: &Channels,
    what: &str,
) -> Result<(), OrderError> {
    let axis = ctx.space.multiplicity_axis().map(|(m, _)| m);
    for (t, per) in fitted {
        for e in elements {
            let Some(p) = per.get(&e.name) else {
                continue;
            };
            if let Some((exps, c)) = p.iter().find(|(_, c)| !c.im.is_zero()) {
                return Err(OrderError::NonHermitianFit(Box::new(NonHermitianColumn {
                    what: format!("{what} [channel {t}]"),
                    element: e.name.clone(),
                    class: e.classes[0].join(" "),
                    word: e
                        .flavour
                        .as_ref()
                        .map_or_else(|| "-".to_owned(), ToString::to_string),
                    ng_power: axis.map_or_else(|| "-".to_owned(), |m| exps[m].to_string()),
                    monomial: exps.clone(),
                    imaginary: c.im.to_string(),
                })));
            }
        }
    }
    Ok(())
}

fn nonzero_channels(fitted: Channels) -> Channels {
    fitted
        .into_iter()
        .filter(|(t, c)| t == RATIONAL || c.values().any(|p| !p.is_empty()))
        .collect()
}

// ============================================================================================ poles

/// One pole order `j` of `deltaS^(l)`: `C_j = sum_alpha c_alpha E_alpha` per
/// channel (`"1"` always present; a transcendental monomial only where non-zero).
#[derive(Clone, Debug)]
pub struct PoleFit {
    /// The pole order `j`.
    pub j: u32,
    /// `channel -> name -> c_alpha`.
    pub channels: Channels,
}

impl PoleFit {
    /// The rational coefficients.
    pub fn coefficients(&self) -> &BTreeMap<String, Polynomial> {
        &self.channels[RATIONAL]
    }
}

/// The diagnostics of `P C_1` at `l >= 2` (the one-loop gates as statements).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Diagnostics {
    /// The four-dimensional part is `b`-closed (every channel).
    pub four_dimensional_b_closed: bool,
    /// It is spanned by the field and parameter directions (every channel).
    pub spanned_by_directions: bool,
}

/// `deltaS^(l) = (1/(16 pi^2))^l sum_j C_j eps^-j` on the ghost-number-0
/// all-order basis ([`match_poles`]).
#[derive(Clone, Debug)]
pub struct PoleResult {
    /// The rule under which the zero decisions were taken
    /// ([`crate::matching::OrderContext::decision_rule`]).
    pub decision_rule: crate::dirac_basis::DecisionRule,
    /// The order.
    pub order: u32,
    /// The elements of the fit.
    pub elements: Vec<Element>,
    /// The fitted pole orders.
    pub poles: BTreeMap<u32, PoleFit>,
    /// The dimension set of the fits.
    pub dimensions: DimensionSet,
    /// The diagnostics of `P C_1` (`None` without the simple pole).
    pub diagnostics: Option<Diagnostics>,
    /// The constants per channel (`channel -> direction -> coefficient`; `Z[..]`
    /// = `delta Z`, `d[p]` = `delta p`), when determined.
    pub constants: Option<Channels>,
    /// The coefficients of the named non-invariant elements per channel.
    pub noninvariant: Channels,
    /// The directions.
    pub directions: Vec<Direction>,
    /// Directions dependent on earlier ones.
    pub unmatched_directions: Vec<String>,
    /// The number of conditions `b` imposes on the four-dimensional coefficients.
    pub closure_rank: usize,
    /// `{name: (coefficient, b_d-closed)}` of the non-zero hatted coefficients
    /// of `C_1` (rational channel); `b_d-closed` is the zero decision of the
    /// element's image with the rule that took it ([`certified_zero`]).
    pub evanescent: BTreeMap<String, (Polynomial, crate::dirac_basis::ZeroDecision)>,
}

impl crate::dirac_basis::MatchDecisions for PoleResult {
    fn decision_order(&self) -> u32 {
        self.order
    }
    fn zero_decision_counts(&self) -> crate::dirac_basis::ZeroDecisionCounts {
        PoleResult::zero_decision_counts(self)
    }
}

impl PoleResult {
    /// The zero decisions of this result (the `b_d`-closedness of its
    /// evanescent elements) counted by the rule that took them
    /// ([`crate::dirac_basis::count_by_rule`]; the run report's count).
    #[must_use]
    pub fn zero_decisions(&self) -> BTreeMap<String, usize> {
        crate::dirac_basis::count_by_rule(self.evanescent.values().map(|(_, d)| d))
    }

    /// The zero decisions of this result as the run record writes them (by
    /// rule, by refusal reason, each refusal named by its element):
    /// [`crate::store::OrderStore::set_zero_decisions`].
    #[must_use]
    pub fn zero_decision_counts(&self) -> crate::dirac_basis::ZeroDecisionCounts {
        crate::dirac_basis::ZeroDecisionCounts::of(
            &self.decision_rule,
            self.evanescent.iter().map(|(n, (_, d))| (n.as_str(), d)),
        )
    }

    /// `C_j` (rational part, or the part of a monomial) as a local functional.
    ///
    /// # Errors
    ///
    /// [`OrderError::Invalid`] for a pole order not fitted; from the functionals.
    pub fn functional(
        &self,
        ctx: &OrderContext,
        j: u32,
        channel: &str,
    ) -> Result<LocalFunctional, OrderError> {
        let fit = self
            .poles
            .get(&j)
            .ok_or_else(|| OrderError::Invalid(format!("no fit of the pole order {j}")))?;
        known_channel(self.order, channel)?;
        let empty = BTreeMap::new();
        Ok(combine(
            ctx,
            &self.elements,
            fit.channels.get(channel).unwrap_or(&empty),
        )?)
    }

    /// The constants as a [`SingularResult`] of the rational channel (for
    /// [`crate::matching::beta_functions`], [`crate::matching::anomalous_dimensions`],
    /// [`SingularResult::matrices`]).
    ///
    /// # Errors
    ///
    /// [`OrderError::Constants`] with the reason when they are not determined:
    /// never read as zero.
    pub fn constants_result(&self) -> Result<SingularResult, OrderError> {
        self.constants_result_of(RATIONAL)
    }

    /// As [`PoleResult::constants_result`] for the part of a monomial.
    ///
    /// # Errors
    ///
    /// As [`PoleResult::constants_result`].
    pub fn constants_result_of(&self, channel: &str) -> Result<SingularResult, OrderError> {
        known_channel(self.order, channel)?;
        let reason = if !self.poles.contains_key(&1) {
            Some(format!(
                "the result holds the pole order(s) {:?}; the constants come from the simple pole",
                self.poles.keys().collect::<Vec<_>>()
            ))
        } else if self.constants.is_none() {
            Some(format!(
                "P C_1 is not spanned by the field and parameter directions (diagnostics {:?}): the split of its non-invariant part is a convention; name the four-dimensional elements that carry it",
                self.diagnostics
            ))
        } else {
            None
        };
        if let Some(reason) = reason {
            return Err(OrderError::Constants {
                order: self.order,
                reason,
            });
        }
        let constants = self
            .constants
            .as_ref()
            .and_then(|c| c.get(channel))
            .cloned()
            .unwrap_or_default();
        let c1 = self.poles[&1]
            .channels
            .get(channel)
            .cloned()
            .unwrap_or_default();
        let four = self
            .elements
            .iter()
            .filter(|e| !e.evanescent)
            .map(|e| (e.name.clone(), c1.get(&e.name).cloned().unwrap_or_default()))
            .collect();
        Ok(SingularResult {
            decision_rule: self.decision_rule.clone(),
            elements: self.elements.clone(),
            coefficients: c1,
            four_dimensional: four,
            constants,
            evanescent: self.evanescent.clone(),
            directions: self.directions.clone(),
            closure_rank: self.closure_rank,
            fit_rows: 0,
            unmatched_directions: self.unmatched_directions.clone(),
        })
    }
}

/// Match the ghost-number-0 poles of order `l >= 2` on `elements` (the
/// ghost-number-0 all-order basis): `C_j` = the fit of `-i^(l-1) pole(j)`
/// for every `j` of `pole_orders` (default `1..=l`), per channel, over
/// [`fit_classes`]`(0)`, unique, verified (module documentation). From the
/// simple pole: the diagnostics of `P C_1`, and the constants when `P C_1`
/// is spanned by the directions or the non-invariant part is carried by the
/// named four-dimensional elements `noninvariant` (unique split, else refused).
///
/// # Errors
///
/// [`OrderError::Invalid`] for a pole order outside `1..=l` or order 1 (use
/// [`crate::matching::match_singular`]); the fit's errors.
pub fn match_poles(
    ctx: &OrderContext,
    data: &dyn ClassData,
    elements: &[Element],
    pole_orders: Option<&[u32]>,
    noninvariant: &[String],
    opts: &FitOptions,
) -> Result<PoleResult, OrderError> {
    if ctx.order < 2 {
        return Err(OrderError::Invalid(
            "match_poles is the order-l matching (l >= 2); order 1 is matching::match_singular"
                .into(),
        ));
    }
    let orders: Vec<u32> = match pole_orders {
        Some(o) => o.to_vec(),
        None => (1..=ctx.order).collect(),
    };
    if orders.is_empty() || orders.iter().any(|j| *j < 1 || *j > ctx.order) {
        return Err(OrderError::Invalid(format!(
            "pole orders of order {} are 1..{}, not {orders:?}",
            ctx.order, ctx.order
        )));
    }
    if !noninvariant.is_empty() && !orders.contains(&1) {
        return Err(OrderError::Invalid(
            "noninvariant elements split the simple pole: fit pole order 1".into(),
        ));
    }
    let classes = fit_classes(ctx, 0)?;
    let mut poles = BTreeMap::new();
    let mut dims = None;
    for &j in &orders {
        let ro = Readout::pole(j as i32).map_err(|e| OrderError::Invalid(e.to_string()))?;
        let (fitted, d) = fit(
            ctx,
            data,
            &[ro],
            -1,
            elements,
            &classes,
            11,
            &format!("singular counterterm, pole eps^-{j}"),
            ctx.complex_parameters(),
            opts,
        )?;
        dims = Some(d);
        poles.insert(
            j,
            PoleFit {
                j,
                channels: nonzero_channels(fitted),
            },
        );
    }
    let mut result = PoleResult {
        decision_rule: ctx.decision_rule.clone(),
        order: ctx.order,
        elements: elements.to_vec(),
        poles,
        dimensions: dims.expect("at least one pole order"),
        diagnostics: None,
        constants: None,
        noninvariant: BTreeMap::new(),
        directions: Vec::new(),
        unmatched_directions: Vec::new(),
        closure_rank: 0,
        evanescent: BTreeMap::new(),
    };
    if result.poles.contains_key(&1) {
        invariant_part(ctx, &mut result, noninvariant, opts.max_primes)?;
        let c1 = result.poles[&1].coefficients().clone();
        for e in elements.iter().filter(|e| e.evanescent) {
            let c = &c1[&e.name];
            if !c.is_empty() {
                let image = ctx.image("b_d", &e.name, &e.functional)?;
                // A symbolic model decides on the two fields after the reconstruction's primes
                let closed = recorded_zero_decision(
                    ctx.model,
                    &image,
                    &[],
                    &ctx.decision_rule,
                    Some(ctx.order),
                    &ctx.zero_fields(),
                )?;
                result
                    .evanescent
                    .insert(e.name.clone(), (c.clone(), closed));
            }
        }
    }
    Ok(result)
}

/// The diagnostics of `P C_1` and its decomposition on the directions (the
/// oracle's `_invariant_part`).
fn invariant_part(
    ctx: &OrderContext,
    result: &mut PoleResult,
    noninvariant: &[String],
    max_primes: usize,
) -> Result<(), OrderError> {
    let four: Vec<Element> = result
        .elements
        .iter()
        .filter(|e| !e.evanescent)
        .cloned()
        .collect();
    let names4: Vec<String> = four.iter().map(|e| e.name.clone()).collect();
    let unknown: Vec<&String> = noninvariant
        .iter()
        .filter(|n| !names4.contains(n))
        .collect();
    if !unknown.is_empty() {
        return Err(OrderError::Invalid(format!(
            "noninvariant elements must be four-dimensional basis elements: {unknown:?}"
        )));
    }
    let comp: Vec<usize> = noninvariant
        .iter()
        .map(|n| names4.iter().position(|m| m == n).expect("checked"))
        .collect();
    let directions = ctx.directions()?;
    result.directions = directions.as_ref().clone();
    let chans: Vec<(String, BTreeMap<String, Polynomial>)> = result.poles[&1]
        .channels
        .iter()
        .map(|(t, c)| (t.clone(), c.clone()))
        .collect();
    let all_fit = fit_classes(ctx, 0)?;
    let mut cls4: Vec<Vec<String>> = four
        .iter()
        .flat_map(|e| e.classes.iter().cloned())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    cls4.sort_by_key(|c| all_fit.iter().position(|x| x == c).unwrap_or(usize::MAX));
    let layout4 = counts(&four, &cls4, ctx.margin);
    let counts1 = ctx.structure_counts(1)?;
    let f4: Vec<LocalFunctional> = four.iter().map(|e| e.functional.clone()).collect();
    let dfuncs: Vec<LocalFunctional> = directions.iter().map(|d| d.functional.clone()).collect();
    let bimages: Vec<LocalFunctional> = four
        .iter()
        .map(|e| ctx.image("b", &e.name, &e.functional))
        .collect::<Result<_, _>>()?;
    let nq = four.len();
    let ndir = directions.len();
    let rows = |field: &PrimeField, isign: ISign| -> Result<_, MatchingError> {
        let fp4 = ctx.fingerprinter(field, 4, isign)?;
        let qblocks = ctx.blocks(&fp4, &layout4, 17, false)?;
        let qm = ctx.rows(&fp4, &f4, &qblocks)?;
        let dm = ctx.rows(&fp4, &dfuncs, &qblocks)?;
        let bq = ctx.rows(&fp4, &bimages, &ctx.blocks(&fp4, &counts1, 13, false)?)?;
        Ok((qm, dm, bq, fp4.representation().i()))
    };
    // the analysis at one point
    let f0 = ctx.prime(0)?;
    let point0 = if ctx.space.is_empty() {
        Vec::new()
    } else {
        ctx.space.random_points(&f0, 1, ctx.seed + 404)[0].clone()
    };
    let (qm, dm, bq, i0) = rows(&f0, ISign::Plus)?;
    let dcols = linalg::transpose(&dm.at(&point0), ndir);
    let dirs = linalg::solve(&f0, &qm.at(&point0), &dcols, nq, false).map_err(|_| {
        MatchingError::Layer(
            "the directions are not in the span of the four-dimensional elements in D = 4".into(),
        )
    })?;
    let dirs_rows = linalg::transpose(&dirs, nq);
    let ind = linalg::independent_columns(&f0, &dirs_rows);
    let b0 = bq.at(&point0);
    result.closure_rank = linalg::rank(&f0, &b0);
    let sub0 = linalg::columns(&dirs_rows, &ind);
    let (mut closed, mut spanned) = (true, true);
    for (_, coeffs) in &chans {
        let cq = four_coords(&names4, coeffs, &point0, &f0, i0)?;
        closed &= linalg::mat_vec(&f0, &b0, &cq).iter().all(|x| *x == 0);
        spanned &= linalg::column_space_contains(&f0, &sub0, &cq, ind.len());
    }
    result.diagnostics = Some(Diagnostics {
        four_dimensional_b_closed: closed,
        spanned_by_directions: spanned,
    });
    result.unmatched_directions = directions
        .iter()
        .enumerate()
        .filter(|(k, _)| !ind.contains(k))
        .map(|(_, d)| d.name.clone())
        .collect();
    if !spanned && comp.is_empty() {
        return Ok(());
    }
    let with_unit = |sub: &[Vec<u64>]| -> Vec<Vec<u64>> {
        sub.iter()
            .enumerate()
            .map(|(r, row)| {
                let mut row = row.clone();
                row.extend(comp.iter().map(|c| u64::from(*c == r)));
                row
            })
            .collect()
    };
    let m0 = with_unit(&sub0);
    if linalg::rank(&f0, &m0) != ind.len() + comp.len() {
        return Err(OrderError::Invalid(format!(
            "the non-invariant elements {noninvariant:?} are not independent of the field and parameter directions: the split of P C_1 is not unique"
        )));
    }
    let nz = ind.len();
    let kinds: Vec<bool> = directions.iter().map(|d| d.kind == "field").collect();
    let width = ndir + comp.len();
    let prepare = |field: &PrimeField, isign: ISign| -> Result<Evaluator, MatchingError> {
        let (qm, dm, _bq, i) = rows(field, isign)?;
        let field = field.clone();
        let ind = ind.clone();
        let chans = chans.clone();
        let kinds = kinds.clone();
        let comp = comp.clone();
        let names4 = names4.clone();
        Ok(Box::new(move |point: &[u64]| {
            let f = &field;
            let dcols = linalg::transpose(&dm.at(point), ndir);
            let d = linalg::solve(f, &qm.at(point), &dcols, nq, false).map_err(|_| {
                MatchingError::Layer(
                    "the directions are not in the span of the four-dimensional elements in D = 4"
                        .into(),
                )
            })?;
            let drows = linalg::transpose(&d, nq);
            let sub = linalg::columns(&drows, &ind);
            let m: Vec<Vec<u64>> = sub
                .iter()
                .enumerate()
                .map(|(r, row)| {
                    let mut row = row.clone();
                    row.extend(comp.iter().map(|c| u64::from(*c == r)));
                    row
                })
                .collect();
            let ncols = nz + comp.len();
            let m_fac = linalg::FactoredFullRank::new(f, &m, ncols);
            let mut out = Vec::with_capacity(width * chans.len());
            for (_, coeffs) in &chans {
                let cq = four_coords(&names4, coeffs, point, f, i)?;
                let x = if m_fac.is_full_rank() {
                    m_fac.solve_unique(f, &cq).map_err(|_| MatchingError::NotSpanned)?
                } else {
                    linalg::solve(f, &m, &[cq], ncols, true)
                        .map_err(|_| MatchingError::NotSpanned)?
                        .into_iter()
                        .next()
                        .expect("one column")
                };
                let mut zz = vec![0u64; ndir];
                for (k, v) in ind.iter().zip(&x[..nz]) {
                    zz[*k] = if kinds[*k] { f.add(*v, *v) } else { *v };
                }
                out.extend(zz);
                out.extend(x[nz..].iter().copied());
            }
            Ok(out)
        }))
    };
    let mut per = Vec::new();
    for d in directions.iter() {
        per.push(ctx.support(&d.functional)?);
    }
    for k in &comp {
        per.push(ctx.support(&four[*k].functional)?);
    }
    let mut supports = Vec::new();
    for _ in &chans {
        supports.extend(per.iter().cloned());
    }
    let polys = ctx.reconstruct(prepare, &supports, max_primes)?;
    let mut constants: Channels = BTreeMap::new();
    for (c, (t, _)) in chans.iter().enumerate() {
        let chunk = &polys[c * width..(c + 1) * width];
        let cons: BTreeMap<String, Polynomial> = directions
            .iter()
            .enumerate()
            .map(|(k, d)| (d.name.clone(), chunk[k].clone()))
            .collect();
        let non: BTreeMap<String, Polynomial> = comp
            .iter()
            .enumerate()
            .map(|(j, k)| (four[*k].name.clone(), chunk[ndir + j].clone()))
            .collect();
        let nonzero = cons.values().any(|p| !p.is_empty()) || non.values().any(|p| !p.is_empty());
        if t == RATIONAL || nonzero {
            constants.insert(t.clone(), cons);
            result.noninvariant.insert(t.clone(), non);
        }
    }
    result.constants = Some(constants);
    Ok(())
}

fn four_coords(
    names: &[String],
    coeffs: &BTreeMap<String, Polynomial>,
    point: &[u64],
    f: &PrimeField,
    i: u64,
) -> Result<Vec<u64>, MatchingError> {
    names
        .iter()
        .map(|n| match coeffs.get(n) {
            Some(p) => poly_at(p, point, f, i),
            None => Ok(0),
        })
        .collect()
}

// ============================================================================================ pole identity

/// C2 for one pole order ([`pole_identity`]).
#[derive(Clone, Debug)]
pub struct PoleIdentity {
    /// `None`: every class of the enumeration; else the named subset
    /// ([`ClassSelection::record`]).
    pub subset: Option<String>,
    /// The classes checked.
    pub classes: Vec<Vec<String>>,
    /// The classes where it does not hold.
    pub failed: Vec<Vec<String>>,
    /// The dimensions.
    pub dimensions: Vec<usize>,
    /// The number of parameter points (per sample set).
    pub points: usize,
    /// Independent sample sets (prime and salt) on which it was evaluated.
    pub sample_sets: usize,
    /// The bound of the data and where it came from.
    pub bound: BoundRecord,
    /// The pole order.
    pub j: u32,
    /// Whether `S_j` was included.
    pub quadratic: bool,
    /// The channels checked.
    pub channels: Vec<String>,
}

impl PoleIdentity {
    /// True if it holds on every class.
    pub fn holds(&self) -> bool {
        self.failed.is_empty()
    }
}

/// `{j: S_j}` from quadratic pieces keyed by the `eps` exponent `e` and carrying
/// the loop factor `(1/(16 pi^2))^order` (the output of
/// [`crate::quadratic::quadratic_pieces`]): the poles `e = -j < 0`, each times
/// `(16 pi^2)^order`.
///
/// # Errors
///
/// [`OrderError::LoopFactor`] if `pi` remains.
pub fn quadratic_by_pole_order(
    ctx: &OrderContext,
    pieces: &BTreeMap<i32, LocalFunctional>,
) -> Result<BTreeMap<u32, LocalFunctional>, OrderError> {
    let mut out = BTreeMap::new();
    for (e, f) in pieces {
        if *e >= 0 {
            continue;
        }
        let g = crate::brst::without_loop_factor(ctx.model.fields(), f, ctx.order).map_err(|_| {
            OrderError::LoopFactor(format!(
                "the quadratic piece of eps^{e} does not carry the loop factor (1/(16 pi^2))^{}: pi remains",
                ctx.order
            ))
        })?;
        out.insert(e.unsigned_abs(), g);
    }
    Ok(out)
}

fn contains_symbol(view: AtomView, s: Symbol) -> bool {
    match view {
        AtomView::Var(v) => v.get_symbol() == s,
        AtomView::Fun(f) => f.get_symbol() == s || f.iter().any(|a| contains_symbol(a, s)),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            contains_symbol(b, s) || contains_symbol(e, s)
        }
        AtomView::Mul(m) => m.iter().any(|a| contains_symbol(a, s)),
        AtomView::Add(a) => a.iter().any(|x| contains_symbol(x, s)),
        AtomView::Num(_) => false,
    }
}

/// True if the functional contains the symbol.
pub fn contains(f: &LocalFunctional, s: Symbol) -> bool {
    contains_symbol(f.density().expression().as_view(), s)
}

/// The pole identity of order `l` for the pole order `j` (unprojected): `i^(l-1) pole(j) + V_{b_d
/// C_j}
/// + V_{S_j} = 0` per channel on every class of `classes` (default
/// [`fit_classes`]`(1)`), at `points` random parameter points, in the derived
/// decision set of the trees and the data (rule 1; the oracle used `D = 6, 8`).
/// `quadratic`: `S_j` per channel (absent: zero). The trees must not contain
/// `d` explicitly and `S_j` must be free of `pi`.
///
/// # Errors
///
/// [`OrderError::ExplicitD`], [`OrderError::LoopFactor`], [`OrderError::Invalid`]
/// (a pole order not fitted; a channel the order does not admit or may not read,
/// [`known_channel`], in the quadratic pieces; a channel of the supplied fit the
/// order does not admit, and one holding a non-empty coefficient the order may not
/// read: at order 4 a non-zero `zeta3` coefficient is refused `NotStated`, an
/// all-zero `zeta3` channel passes); from the data.
#[allow(clippy::too_many_arguments)]
pub fn pole_identity(
    ctx: &OrderContext,
    poles: &PoleResult,
    data: &dyn ClassData,
    j: u32,
    quadratic: Option<&BTreeMap<String, LocalFunctional>>,
    classes: &ClassSelection,
    points: usize,
    opts: &FitOptions,
) -> Result<PoleIdentity, OrderError> {
    if poles.order != ctx.order {
        return Err(OrderError::Invalid(format!(
            "a pole result of order {} in a step of order {}",
            poles.order, ctx.order
        )));
    }
    let fit = poles
        .poles
        .get(&j)
        .ok_or_else(|| OrderError::Invalid(format!("no fit of the pole order {j}")))?;
    let chans = channels(ctx.order)?;
    // Every channel of the supplied fit must be one of the order's (the name refusal, every key); the read permission
    // (known_channel) is asked only of a channel holding a non-empty coefficient, the only coefficients the body below
    // consumes
    for (t, coeffs) in &fit.channels {
        if !chans.contains(t) {
            return Err(OrderError::Invalid(format!(
                "the channel {t:?} of the supplied fit is not admitted at order {} (channels {chans:?})",
                ctx.order
            )));
        }
        if coeffs.values().any(|p| !p.is_empty()) {
            known_channel(ctx.order, t)?;
        }
    }
    let empty = BTreeMap::new();
    let s_by = quadratic.unwrap_or(&empty);
    let unknown: Vec<&String> = s_by.keys().filter(|t| !chans.contains(t)).collect();
    if !unknown.is_empty() {
        return Err(OrderError::Invalid(format!(
            "quadratic pieces in channels the order does not admit: {unknown:?}"
        )));
    }
    // A constant's quadratic piece is read only where its channel may be read
    for t in s_by.keys() {
        known_channel(ctx.order, t)?;
    }
    let hd = heads();
    let mut pieces: Vec<String> = s_by
        .iter()
        .filter(|(_, f)| contains(f, hd.d))
        .map(|(t, _)| format!("S_{j}[{t}]"))
        .collect();
    let mut images: BTreeMap<String, LocalFunctional> = BTreeMap::new();
    for coeffs in fit.channels.values() {
        for e in &poles.elements {
            if coeffs.get(&e.name).is_some_and(|p| !p.is_empty()) && !images.contains_key(&e.name) {
                let im = ctx.image("b_d", &e.name, &e.functional)?;
                if contains(&im, hd.d) {
                    pieces.push(format!("b_d {}", e.name));
                }
                images.insert(e.name.clone(), im);
            }
        }
    }
    if !pieces.is_empty() {
        pieces.sort();
        pieces.dedup();
        return Err(OrderError::ExplicitD { j, pieces });
    }
    let with_pi: Vec<&String> = s_by
        .iter()
        .filter(|(_, f)| contains(f, Symbol::PI))
        .map(|(t, _)| t)
        .collect();
    if !with_pi.is_empty() {
        return Err(OrderError::LoopFactor(format!(
            "S_{j} contains pi (channels {with_pi:?}): pass it without the loop factor (1/(16 pi^2))^l"
        )));
    }
    let cls: Vec<Vec<String>> = classes.classes(ctx, 1)?;
    if cls.is_empty() {
        return Err(OrderError::Invalid(format!(
            "pole identity of the pole order {j}: no class to evaluate"
        )));
    }
    // a class without fields evaluates nothing: refused, never a vacuous pass
    if let Some(i) = cls.iter().position(Vec::is_empty) {
        return Err(OrderError::Invalid(format!(
            "pole identity of the pole order {j}: class {i} of the list has no field"
        )));
    }
    if points == 0 && !ctx.space.is_empty() {
        return Err(OrderError::Invalid(format!(
            "pole identity of the pole order {j}: no parameter point to evaluate"
        )));
    }
    let record = resolve_bound(data, Some(ctx.model), &cls, opts, "pole identity")?;
    let mut bounds = record.data.clone();
    bounds.insert(
        TermBound::of_functionals(images.values().chain(s_by.values()))?,
        Some("the images and S_j".to_owned()),
    );
    let mut dims = DimensionSet::derive(&[6, 8], bounds, opts.max_dimension, "pole identity")?;
    dims.data_bound = Some(record);
    let readout = Readout::pole(j as i32).map_err(|e| OrderError::Invalid(e.to_string()))?;
    // per field of the one function: the classes where the identity does not hold in it
    let mut failed_in: Vec<BTreeSet<Vec<String>>> = Vec::new();
    let mut npts = 0;
    let mut sets = 0usize;
    // a zero is confirmed on independent sample sets: every field of crate::exact::decision_fields
    // (the sample streams hash the prime), each with its own salt
    const SALTS: [u64; 4] = [19, 23, 29, 31];
    for (df, &salt) in crate::exact::decision_fields().iter().zip(SALTS.iter()) {
        let field = df.field.clone();
        sets += 1;
        let mut failed: BTreeSet<Vec<String>> = BTreeSet::new();
        let pts: Vec<Vec<u64>> = if ctx.space.is_empty() {
            vec![Vec::new()]
        } else {
            ctx.space
                .random_points(&field, points, ctx.seed + 101 + salt)
        };
        npts = pts.len();
        for d in dims.all() {
            let fp = ctx.fingerprinter(&field, d, ISign::Plus)?;
            let layout: Vec<(Vec<String>, usize)> = cls.iter().map(|c| (c.clone(), 2)).collect();
            let blocks = ctx.blocks(&fp, &layout, salt, false)?;
            for t in &chans {
                let coeffs = fit.channels.get(t).cloned().unwrap_or_default();
                let els: Vec<&Element> = poles
                    .elements
                    .iter()
                    .filter(|e| coeffs.get(&e.name).is_some_and(|p| !p.is_empty()))
                    .collect();
                let r = channel_rows(ctx, data, &readout.on(t), &fp, &blocks, "pole identity")?;
                let ims: Vec<LocalFunctional> =
                    els.iter().map(|e| images[&e.name].clone()).collect();
                let v = if ims.is_empty() {
                    None
                } else {
                    Some(ctx.rows(&fp, &ims, &blocks)?)
                };
                let s = match s_by.get(t) {
                    Some(f) => Some(ctx.rows(&fp, std::slice::from_ref(f), &blocks)?),
                    None => None,
                };
                for pt in &pts {
                    let c: Vec<u64> = els
                        .iter()
                        .map(|e| poly_at(&coeffs[&e.name], pt, &field, fp.representation().i()))
                        .collect::<Result<_, _>>()?;
                    let mut total: Vec<u64> = r.at(pt).iter().map(|x| x[0]).collect();
                    if let Some(v) = &v {
                        let vc = linalg::mat_vec(&field, &v.at(pt), &c);
                        for (a, b) in total.iter_mut().zip(vc) {
                            *a = field.add(*a, b);
                        }
                    }
                    if let Some(s) = &s {
                        for (a, b) in total.iter_mut().zip(s.at(pt)) {
                            *a = field.add(*a, b[0]);
                        }
                    }
                    let mut start = 0;
                    for (c_, smp) in &blocks {
                        if total[start..start + smp.n()].iter().any(|x| *x != 0) {
                            failed.insert(c_.clone());
                        }
                        start += smp.n();
                    }
                }
            }
        }
        failed_in.push(failed);
    }
    // a class holds only if it holds in every field; the fields disagreeing is refused by name
    // (crate::exact::fields_verdict; a symbolic model's through crate::ng_cert, its producer the
    // fit's primes)
    let producer = crate::ng_cert::producer_in(ctx, opts.max_primes)?;
    let mut failed: BTreeSet<Vec<String>> = BTreeSet::new();
    for c in &cls {
        let zero: Vec<bool> = failed_in.iter().map(|f| !f.contains(c)).collect();
        if ctx.model.is_symbolic() {
            let holds = crate::ng_cert::verdict(crate::ng_cert::Boundary::FitVerification, &producer, &zero)
                .map_err(|e| fields_refused(format!("pole identity of the pole order {j}, class {c:?}"), e))?;
            if !holds {
                failed.insert(c.clone());
            }
            continue;
        }
        let holds = crate::exact::fields_verdict(&zero).map_err(|refusal| {
            let e = OrderError::Fields {
                what: format!("pole identity of the pole order {j}, class {c:?}"),
                refusal,
            };
            // recorded for the run report, as every refusal of the fields
            if let Ok(mut v) = FIELDS_REFUSALS.lock() {
                v.push(e.to_string());
            }
            e
        })?;
        if !holds {
            failed.insert(c.clone());
        }
    }
    dims.verification = Verification::Verified(2);
    Ok(PoleIdentity {
        subset: classes.record(),
        failed: cls
            .iter()
            .filter(|c| failed.contains(*c))
            .cloned()
            .collect(),
        classes: cls,
        dimensions: dims.all(),
        points: npts,
        sample_sets: sets,
        bound: dims.data_bound.clone().expect("set"),
        j,
        quadratic: !s_by.is_empty(),
        channels: chans,
    })
}

// ============================================================================================ local fits

/// A readout (or a sum of readouts) of the class data as a local functional
/// on basis elements ([`match_local`]): a vertex function in `(1/(16 pi^2))^l`.
#[derive(Clone, Debug)]
pub struct LocalMatch {
    /// The readouts summed.
    pub readouts: Vec<Readout>,
    /// The elements.
    pub elements: Vec<Element>,
    /// `channel -> name -> coefficient` (`"1"` always; a monomial only where non-zero).
    pub channels: Channels,
    /// The classes the data were read on.
    pub classes: Vec<Vec<String>>,
    /// The dimension set.
    pub dimensions: DimensionSet,
    /// `None`: every class of the enumeration; else the named subset
    /// ([`ClassSelection::record`]): such a result never closes an order.
    pub subset: Option<String>,
}

impl LocalMatch {
    /// The rational coefficients.
    pub fn coefficients(&self) -> &BTreeMap<String, Polynomial> {
        &self.channels[RATIONAL]
    }

    /// The transcendental monomials with a non-zero part.
    pub fn monomials(&self) -> Vec<String> {
        self.channels
            .keys()
            .filter(|t| *t != RATIONAL)
            .cloned()
            .collect()
    }

    /// The part of a channel as a local functional.
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn functional(
        &self,
        ctx: &OrderContext,
        channel: &str,
    ) -> Result<LocalFunctional, OrderError> {
        known_channel(ctx.order, channel)?;
        let empty = BTreeMap::new();
        Ok(combine(
            ctx,
            &self.elements,
            self.channels.get(channel).unwrap_or(&empty),
        )?)
    }

    /// The classes on which some channel has a non-zero coefficient.
    pub fn nonzero_classes(&self) -> Vec<Vec<String>> {
        let mut out: BTreeSet<Vec<String>> = BTreeSet::new();
        for coeffs in self.channels.values() {
            for e in &self.elements {
                if coeffs.get(&e.name).is_some_and(|p| !p.is_empty()) {
                    out.extend(e.classes.iter().cloned());
                }
            }
        }
        self.classes
            .iter()
            .filter(|c| out.contains(*c))
            .cloned()
            .collect()
    }
}

/// `elements` with every class they live in written in the leg order of the
/// fitted class of the same fields (`classes`): the data of a class are read
/// in its run's leg order (a record set states its own; a source refuses a
/// class asked in another order), the basis lists its classes in its own
/// order, and the fit's layout and blocks compare classes as lists. A class
/// of an element with no fitted class of its fields is kept as it is.
///
/// # Errors
///
/// [`OrderError::Invalid`]: two fitted classes of the same fields in
/// different orders (the relabelling would not be unique).
pub fn classes_in_fit_order(
    elements: &[Element],
    classes: &[Vec<String>],
) -> Result<Vec<Element>, OrderError> {
    let mut by_fields: BTreeMap<Vec<String>, &Vec<String>> = BTreeMap::new();
    for c in classes {
        let mut k = c.clone();
        k.sort();
        if let Some(o) = by_fields.insert(k, c)
            && o != c
        {
            return Err(OrderError::Invalid(format!(
                "the fitted classes {} and {} have the same fields in different leg orders",
                o.join(" "),
                c.join(" ")
            )));
        }
    }
    Ok(elements
        .iter()
        .map(|e| {
            let mut e = e.clone();
            for c in &mut e.classes {
                let mut k = c.clone();
                k.sort();
                if let Some(f) = by_fields.get(&k) {
                    c.clone_from(f);
                }
            }
            e
        })
        .collect())
}

/// The local functional `F = sum_alpha c_alpha B_alpha` with `V_F` = the
/// readout (summed over `readouts`) of the class data as a vertex function,
/// per channel, on `elements` (all of one ghost number), read on `classes`
/// (default [`fit_classes`] of that ghost number: data on a class the
/// elements do not cover are an error naming it, never ignored).
/// Complex coefficients at ghost number `!= 0` and for complex parameters.
///
/// # Errors
///
/// [`OrderError::Invalid`] (no readout, a readout on a transcendental channel,
/// no elements, several ghost numbers); the fit's errors (a non-admitted
/// monomial: [`MatchingError::Readout`] with the classes).
pub fn match_local(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readouts: &[Readout],
    elements: &[Element],
    classes: &ClassSelection,
    opts: &FitOptions,
) -> Result<LocalMatch, OrderError> {
    if readouts.is_empty() {
        return Err(OrderError::Invalid("match_local needs a readout".into()));
    }
    if readouts.iter().any(|r| r.monomial != RATIONAL) {
        return Err(OrderError::Invalid(
            "pass readouts on the rational channel: every channel of the order is fitted".into(),
        ));
    }
    if elements.is_empty() {
        return Err(OrderError::Invalid(
            "match_local needs basis elements".into(),
        ));
    }
    let mut ghosts = BTreeSet::new();
    for e in elements {
        ghosts.insert(ghost_number(ctx.model, &e.classes[0])?);
    }
    if ghosts.len() != 1 {
        return Err(OrderError::Invalid(format!(
            "basis elements of several ghost numbers {ghosts:?}"
        )));
    }
    let ghost = *ghosts.iter().next().expect("one");
    // the selection's classes (the enumeration, or the named subset, whose mark the result keeps), with
    // the basis elements' classes relabelled into the fitted leg order ([`classes_in_fit_order`])
    let cls: Vec<Vec<String>> = classes.classes(ctx, ghost)?;
    let relabelled = classes_in_fit_order(elements, &cls)?;
    let elements = &relabelled[..];
    let what = format!(
        "local fit of {}",
        readouts
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(" + ")
    );
    let (fitted, dims) = fit(
        ctx,
        data,
        readouts,
        1,
        elements,
        &cls,
        61,
        &what,
        ghost != 0 || ctx.complex_parameters(),
        opts,
    )?;
    Ok(LocalMatch {
        readouts: readouts.to_vec(),
        elements: elements.to_vec(),
        channels: nonzero_channels(fitted),
        classes: cls,
        dimensions: dims,
        subset: classes.record(),
    })
}

/// The verification prime of the order-`l` fits (the first prime after the
/// reconstruction's `max_primes`), for callers that verify elsewhere.
pub fn verification_prime(max_primes: usize) -> PrimeField {
    PrimeSequence::standard()
        .nth(max_primes)
        .expect("an infinite sequence")
}

/// `Atom` of a rational number (helper of the tests and of the C7 check).
pub fn rational_atom(num: i64, den: i64) -> Atom {
    Atom::num(num) / Atom::num(den)
}

#[cfg(test)]
mod restamp {
    use super::*;
    use crate::direct::{DirectCertificate, DataForm, DirectOptionLabel};

    /// Synthetic key data stamped direct are not restamped inside the crate either (another option, back to
    /// tagged); the same stamp again is accepted.
    #[test]
    fn key_data_stamped_direct_are_not_restamped() {
        let a = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::NotRequested, space: None };
        let d = || {
            let keys = BTreeMap::from([((0, 1), LocalFunctional::default())]);
            KeyData::new_stamped(1, keys, BTreeMap::new(), false, BTreeMap::new(), a).unwrap()
        };
        for other in [DataForm::Direct { option: DirectOptionLabel::C, constant: DirectCertificate::NotRequested, space: None }, DataForm::Tagged] {
            match d().with_form(other) {
                Ok(_) => panic!("{other:?}: restamped"),
                Err(e) => assert!(e.to_string().contains("Restamp"), "{other:?}: {e}"),
            }
        }
        assert!(d().with_form(a).is_ok());
    }
}
