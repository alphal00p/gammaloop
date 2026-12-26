//! Feynman rules of a local functional: vertex rules, rule sets, propagators,
//! and the split of every vertex rule into (group term) x (Lorentz-Dirac term).
//!
//! # Vertex rules ([`VertexRule`], [`vertex_rule`], [`tree_rules`])
//!
//! The vertex function `V(Phi_1(p_1), ..., Phi_n(p_n))` of a functional `Y` is the coefficient of
//! `theta_1 ... theta_n` in `Y[sum_k theta_k e_k exp(-i p_k.x)]` with the polarisations stripped:
//! leg `k` carries the free labels of [`standard_legs`] and the incoming momentum `p(k, mu)`; `d_mu
//! -> -i p_mu`; exchanging two odd legs flips the sign ([`VertexRule::reordered`]). The Feynman
//! rule is `i V`. A leg listed as outgoing has `p(k, mu)` = minus its incoming momentum (the
//! report's `p'`). Momentum conservation eliminates one leg's momentum (the last by default). The
//! canonical leg order of a rule set is the field order of the table.
//!
//! A leg class is a vertex if it has at least three legs or a BRST source
//! (sources never propagate); the other two-point classes form the quadratic
//! form. [`tree_rules`] keeps every vertex class whose functional does not
//! vanish (certified zero test [`crate::brst::vanishes`]: classes that cancel by
//! `[T^a, T^b] = i f^{abc} T^c` or integration by parts are dropped).
//!
//! # Propagators ([`Propagator`], [`propagators`])
//!
//! With `K_ij(k) = V(Phi_i(-k), Phi_j(k))` (`k = p(0, mu)`), the propagator is
//! `D = i K^{-1}`: for bosons `sum_j K_ij D_jl = i delta_il`; for an odd pair
//! `(X, Xbar)` `D_{X Xbar}(k) = i V(Xbar(-k), X(k))^{-1}`, first spinor index
//! that of `X` (with the antighost listed first this gives `+i/k^2` for
//! `w wbar`). The inversion is exact (rational functions of `k`); vector forms
//! must be covariant (`a g + b k k`, `c k` between a vector and a scalar),
//! spinor forms may contain `gammabar.k`, `gammahat.k`, `gamma5` and the
//! projectors (the algebra they generate is inverted exactly), internal
//! (group, flavour) structure must be a product of Kronecker deltas. Anything
//! else is refused by name ([`RuleError::NotCovered`]).
//!
//! Zeros are decided exactly: every `k^2 = sp(0, 0)` of a two-point form is
//! written `spbar(0, 0) + sphat(0, 0)` first (so a form such as `sp - spbar -
//! sphat`, zero in every dimension, is zero symbolically), and the entries are
//! then rational functions of algebraically independent quantities (`kbar^2`,
//! `khat^2`, the parameters, `d`), whose canonical rational form is zero iff the
//! function is. A singular form is refused by name: a gauge field without gauge
//! fixing ([`RuleError::NoGaugeFixing`]), any other form singular in every
//! dimension ([`RuleError::SingularForm`], e.g. two gauge fields with complete
//! kinetic mixing, or a kinetic term that vanishes), and a form that is
//! invertible in `d` dimensions but singular at `D = 4`, i.e. once every hatted
//! component vanishes (`khat^2 = 0`, `d = 4`; [`RuleError::SingularInFourDimensions`],
//! e.g. a kinetic term in the hatted directions only). The propagators are
//! written with `k^2 = spbar(0, 0) + sphat(0, 0)`.
//!
//! # The vertex-term split ([`VertexSplit`], [`split_rule`])
//!
//! Every rule is written as `V = sum_t G_t L_t` with `G_t` a **group term** and
//! `L_t` a **Lorentz-Dirac term** :
//!
//! * `G_t` is a product of couplings and parameters (with `conj` of complex
//!   ones), group tensors (`T`, `f`, `dsym`, `epsf`), Kronecker deltas of group
//!   and flavour labels and flavour matrices `y(i, j)`, without a number; its
//!   contracted labels are relabelled canonically. Group terms are pairwise
//!   different, `eps`- and `eta`-free and carry no Lorentz or spinor label
//!   (checked; a factor with mixed labels is refused).
//! * `L_t` collects everything else of the terms with that group term: numbers
//!   (`i`, rationals, U(1) charges), metrics, `eps`, momenta and scalar
//!   products, gammas, `gamma5`, projectors, spinor and Lorentz deltas, `d`.
//!   A U(1) charge therefore stays in the Lorentz-Dirac term of its own term,
//!   next to the projector of its chirality: a chirality-dependent charge is
//!   never read as a group factor.
//!
//! [`VertexSplit::recombine`] gives `sum_t G_t L_t` back; [`VertexSplit::labelled`]
//! gives `sum_t lambda_t L_t` with opaque scalar labels `lambda_t` (the input of
//! the forest of a skeleton).
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::{brst::Brst, rules::{split_rule, tree_rules}};
//!
//! let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
//! let brst = Brst::new(&model);
//! let rules = tree_rules(&model, brst.action()?)?;
//! let qqg = &rules[&vec!["G".to_owned(), "Q".to_owned(), "Qbar".to_owned()]];
//! let split = split_rule(qqg)?;
//! assert_eq!(split.terms.len(), 1); // g_s T^a delta_W  x  gammabar P_L
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::collections::{BTreeMap, BTreeSet};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
};
use thiserror::Error;

use crate::{
    action::ActionError,
    brst::vanishes,
    fields::{FieldError, FieldKind, FieldTable, Space},
    fingerprint::FingerprintError,
    functional::{
        COMPLEX_PARAMETER_NAMESPACE, FunctionalError, LabelKind, Leg, LocalFunctional,
        PARAMETER_NAMESPACE, canonical_relabel, factors, fresh, heads, label_kind, labels_in,
        standard_legs, terms,
    },
    groups::builders::{Simplifier, simplifier},
    spec::Model,
};

/// The momentum number of propagators: `k = p(0, mu)`.
///
/// # Examples
///
/// ```
/// assert_eq!(feynkit_renorm::rules::PROPAGATOR_MOMENTUM, 0);
/// ```
pub const PROPAGATOR_MOMENTUM: usize = 0;

/// Errors of the rules, the propagators and the split.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::rules::{Eliminate, RuleError, vertex_rule};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let wrong = vertex_rule(&model, brst.action()?, &["G", "Q", "Qbar"], &[7], Eliminate::Last);
/// assert!(matches!(wrong, Err(RuleError::Legs(_))));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Error)]
pub enum RuleError {
    /// The action, BRST structure or a zero test.
    #[error(transparent)]
    Action(#[from] ActionError),
    /// The functional algebra.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// The field table.
    #[error(transparent)]
    Field(#[from] FieldError),
    /// The fingerprint engine.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// Legs, leg numbers or orders that do not fit the rule.
    #[error("{0}")]
    Legs(String),
    /// The quadratic form of a gauge field has no longitudinal part: a gauge
    /// field without gauge fixing (the fields of the connected component).
    #[error("the quadratic form of {0:?} is singular: a gauge field without gauge fixing")]
    NoGaugeFixing(Vec<String>),
    /// A quadratic form singular in every dimension other than a missing gauge
    /// fixing: complete kinetic mixing, a vanishing kinetic term, ...
    #[error("the quadratic form of {fields:?} is singular in every dimension ({block})")]
    SingularForm {
        /// The fields of the connected component.
        fields: Vec<String>,
        /// The block that is singular.
        block: String,
    },
    /// A quadratic form invertible in `d` dimensions but singular at `D = 4`
    /// (every hatted component set to zero): its `d`-dimensional inverse is not
    /// a propagator of the regularised four-dimensional theory.
    #[error("the quadratic form of {fields:?} is singular at D = 4 ({block}): no propagator")]
    SingularInFourDimensions {
        /// The fields of the connected component.
        fields: Vec<String>,
        /// The block that is singular.
        block: String,
    },
    /// A quadratic form outside what the inversion covers (module documentation).
    #[error("not covered by the propagator inversion: {0}")]
    NotCovered(String),
    /// A factor that the vertex-term split cannot assign.
    #[error("vertex-term split: {0}")]
    Split(String),
}

// ---------------------------------------------------------------------------------------------- vertex rules

/// Which leg's momentum momentum conservation eliminates.
///
/// # Examples
///
/// ```
/// assert_ne!(feynkit_renorm::rules::Eliminate::Last, feynkit_renorm::rules::Eliminate::None);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Eliminate {
    /// The last leg.
    Last,
    /// Leg `k` (1-based).
    Leg(usize),
    /// No elimination.
    None,
}

/// The vertex function `value = V(legs)` of a functional; Feynman rule `i V`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::rules::{Eliminate, vertex_rule};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let rule = vertex_rule(&model, brst.action()?, &["Ebar", "E", "B"], &[], Eliminate::Last)?;
/// assert_eq!((rule.fields(), rule.parities.clone(), rule.eliminated), (vec!["Ebar", "E", "B"], vec![true, true, false], Some(3)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct VertexRule {
    /// The legs (fields, labels, momentum numbers), in the order of `V`.
    pub legs: Vec<Leg>,
    /// `V`.
    pub value: Atom,
    /// The Grassmann parity of every leg.
    pub parities: Vec<bool>,
    /// The legs (1-based) whose `p(k, mu)` is the outgoing momentum.
    pub outgoing: BTreeSet<usize>,
    /// The leg whose momentum was eliminated (`None`: none).
    pub eliminated: Option<usize>,
}

impl VertexRule {
    /// The fields of the legs, in order.
    ///
    /// # Examples
    ///
    /// See [`VertexRule`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let r = feynkit_renorm::rules::vertex_rule(&model, brst.action()?, &["H", "Hdag", "B"], &[], feynkit_renorm::rules::Eliminate::None)?;
    /// assert_eq!(r.fields(), vec!["H", "Hdag", "B"]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn fields(&self) -> Vec<&str> {
        self.legs.iter().map(|l| l.field.as_str()).collect()
    }

    /// The Feynman rule `i V`, expanded.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let r = feynkit_renorm::rules::vertex_rule(&model, brst.action()?, &["H", "Hdag", "B"], &[], feynkit_renorm::rules::Eliminate::None)?;
    /// assert_eq!(r.feynman_rule(), (Atom::i() * &r.value).expand());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn feynman_rule(&self) -> Atom {
        (Atom::i() * &self.value).expand()
    }

    /// The same vertex with the legs in the order `[legs[i] for i in order]`
    /// (0-based positions): labels and momenta stay with their legs, the value
    /// changes by the sign of the permutation of the odd legs.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let r = feynkit_renorm::rules::vertex_rule(&model, brst.action()?, &["Ebar", "E", "B"], &[], feynkit_renorm::rules::Eliminate::Last)?;
    /// // Ebar and E are odd: exchanging them flips the sign
    /// assert_eq!(r.reordered(&[1, 0, 2])?.value, -r.value.clone());
    /// assert!(r.reordered(&[0, 0, 2]).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn reordered(&self, order: &[usize]) -> Result<VertexRule, RuleError> {
        let mut sorted = order.to_vec();
        sorted.sort_unstable();
        if sorted != (0..self.legs.len()).collect::<Vec<_>>() {
            return Err(RuleError::Legs(
                "the order must be a permutation of the leg positions".into(),
            ));
        }
        let odd: Vec<usize> = order
            .iter()
            .copied()
            .filter(|&i| self.parities[i])
            .collect();
        Ok(VertexRule {
            legs: order.iter().map(|&i| self.legs[i].clone()).collect(),
            value: (&self.value * Atom::num(permutation_sign(&odd))).expand(),
            parities: order.iter().map(|&i| self.parities[i]).collect(),
            outgoing: self.outgoing.clone(),
            eliminated: self.eliminated,
        })
    }
}

/// The sign of a permutation given as a sequence of distinct numbers.
fn permutation_sign(seq: &[usize]) -> i64 {
    let mut inversions = 0;
    for i in 0..seq.len() {
        for j in i + 1..seq.len() {
            if seq[i] > seq[j] {
                inversions += 1;
            }
        }
    }
    if inversions % 2 == 1 { -1 } else { 1 }
}

/// Replace `p(k, x)` by `f(x)` for one momentum number `k`.
fn replace_momentum(expr: &Atom, k: usize, f: impl Fn(AtomView) -> Atom) -> Atom {
    let h = heads();
    expr.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else {
            return;
        };
        if fun.get_symbol() != h.p || fun.get_nargs() != 2 {
            return;
        }
        let args: Vec<AtomView> = fun.iter().collect();
        if crate::functional::small_integer(args[0]) == Some(k as i64) {
            **out = f(args[1]);
        }
    })
}

/// The vertex function of `functional` on the legs `fields` (in this order,
/// momenta `1..n`, labels of [`standard_legs`]); `outgoing` lists legs
/// (1-based) whose `p(k, mu)` is the outgoing momentum; `eliminate` the
/// momentum removed by momentum conservation. The value is absorbed and
/// simplified with the model's [`Simplifier`].
///
/// # Examples
///
/// See [`VertexRule`].
///
/// ```
/// use feynkit_renorm::rules::{Eliminate, vertex_rule};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let r = vertex_rule(&model, brst.action()?, &["agh_B", "gh_B"], &[], Eliminate::None)?;
/// assert!(!r.value.is_zero());
/// # use symbolica::atom::AtomCore;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn vertex_rule<S: AsRef<str>>(
    model: &Model,
    functional: &LocalFunctional,
    fields: &[S],
    outgoing: &[usize],
    eliminate: Eliminate,
) -> Result<VertexRule, RuleError> {
    let table = model.fields();
    let legs = standard_legs(table, fields)?;
    let n = legs.len();
    let out: BTreeSet<usize> = outgoing.iter().copied().collect();
    if out.iter().any(|&k| k == 0 || k > n) {
        return Err(RuleError::Legs(format!(
            "outgoing legs must be leg numbers 1..{n}, got {outgoing:?}"
        )));
    }
    let mut raw = functional.vertex_function(table, &legs, false)?;
    let h = heads();
    for &k in &out {
        raw = replace_momentum(&raw, k, |mu| -h.p.call((k as i64, mu)));
    }
    let elim = match eliminate {
        Eliminate::None => None,
        _ if n == 0 => None,
        Eliminate::Last => Some(n),
        Eliminate::Leg(k) if (1..=n).contains(&k) => Some(k),
        Eliminate::Leg(k) => {
            return Err(RuleError::Legs(format!(
                "eliminate must be a leg number, got {k}"
            )));
        }
    };
    if let Some(e) = elim {
        let sigma = |k: usize| if out.contains(&k) { -1i64 } else { 1 };
        raw = replace_momentum(&raw, e, |mu| {
            let mut rest = Atom::Zero;
            for k in (1..=n).filter(|&k| k != e) {
                rest += Atom::num(sigma(k)) * h.p.call((k as i64, mu));
            }
            Atom::num(-sigma(e)) * rest
        });
    }
    let value = simplifier(model).simplify(&raw);
    Ok(VertexRule {
        parities: legs
            .iter()
            .map(|l| table.field(&l.field).map(|i| i.odd))
            .collect::<Result<_, _>>()?,
        legs,
        value,
        outgoing: out,
        eliminated: elim,
    })
}

/// A leg class is a vertex if it has at least three legs or contains a BRST source.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::rules::is_vertex_class;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert!(is_vertex_class(model.fields(), &["gh_B", "src_gh_B"]) && !is_vertex_class(model.fields(), &["B", "B"]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn is_vertex_class<S: AsRef<str>>(fields: &FieldTable, class: &[S]) -> bool {
    class.len() >= 3
        || class
            .iter()
            .any(|f| fields.get(f.as_ref()).is_some_and(|i| i.is_source()))
}

/// The two-point classes without sources: the quadratic form that is
/// inverted into propagators.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let q = feynkit_renorm::rules::quadratic_classes(model.fields(), brst.action()?)?;
/// assert!(q.contains(&vec!["G".to_owned(), "b_G".to_owned()]) && q.iter().all(|c| c.len() == 2));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn quadratic_classes(
    fields: &FieldTable,
    functional: &LocalFunctional,
) -> Result<Vec<Vec<String>>, RuleError> {
    Ok(functional
        .leg_classes(fields)?
        .into_iter()
        .filter(|c| !is_vertex_class(fields, c))
        .collect())
}

/// Every non-vanishing vertex rule of `functional`, one per vertex class, legs
/// in canonical field order, last momentum eliminated (module documentation).
///
/// # Examples
///
/// See the module documentation.
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let delta = feynkit_renorm::rules::tree_rules(&model, brst.breaking()?)?;
/// assert_eq!(delta.len(), 10);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn tree_rules(
    model: &Model,
    functional: &LocalFunctional,
) -> Result<BTreeMap<Vec<String>, VertexRule>, RuleError> {
    let fields = model.fields();
    let mut out = BTreeMap::new();
    for class in functional.leg_classes(fields)? {
        if !is_vertex_class(fields, &class) {
            continue;
        }
        let piece = LocalFunctional::integrate(functional.density().restricted(&class)?)?;
        if vanishes(model, &piece)? {
            continue;
        }
        let rule = vertex_rule(model, &piece, &class, &[], Eliminate::Last)?;
        out.insert(class, rule);
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------- exact inversion

fn together(x: &Atom) -> Atom {
    x.together()
}

/// Where a quadratic form is singular.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Singularity {
    /// In every dimension.
    Everywhere,
    /// Only at `D = 4` (every hatted component zero).
    FourDimensions,
}

/// An expression at `D = 4`: every hatted scalar product `sphat` zero, `d = 4`.
fn at_four_dimensions(x: &Atom) -> Atom {
    let h = heads();
    x.replace_map(|view, _, out| match view {
        AtomView::Fun(f) if f.get_symbol() == h.sphat => **out = Atom::Zero,
        AtomView::Var(v) if v.get_symbol() == h.d => **out = Atom::num(4),
        _ => {}
    })
}

/// `k^2` written in barred and hatted components: every `sp(a, b)` replaced by
/// `spbar(a, b) + sphat(a, b)` (module documentation).
fn split_scalar_products(x: &Atom) -> Atom {
    let h = heads();
    x.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == h.sp
            && f.get_nargs() == 2
        {
            let args: Vec<AtomView> = f.iter().collect();
            **out = h.spbar.call((args[0], args[1])) + h.sphat.call((args[0], args[1]));
        }
    })
    .expand()
}

/// The exact inverse of a square matrix whose entries are rational functions
/// of `kbar^2`, `khat^2`, parameters and `d`, refused where it is singular
/// (in every dimension, or at `D = 4` only).
fn checked_inverse(matrix: &[Vec<Atom>]) -> Result<Vec<Vec<Atom>>, Singularity> {
    let inverse = invert(matrix).ok_or(Singularity::Everywhere)?;
    let four: Vec<Vec<Atom>> = matrix
        .iter()
        .map(|row| row.iter().map(at_four_dimensions).collect())
        .collect();
    invert(&four).ok_or(Singularity::FourDimensions)?;
    Ok(inverse)
}

/// The exact inverse of a square matrix of rational functions (Gauss-Jordan);
/// `None` if it is singular (the zero test of the canonical rational form).
fn invert(matrix: &[Vec<Atom>]) -> Option<Vec<Vec<Atom>>> {
    let n = matrix.len();
    let mut a: Vec<Vec<Atom>> = matrix
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut r: Vec<Atom> = row.iter().map(together).collect();
            r.extend((0..n).map(|j| Atom::num(i64::from(i == j))));
            r
        })
        .collect();
    for c in 0..n {
        let piv = (c..n).find(|&r| !a[r][c].is_zero())?;
        a.swap(c, piv);
        let inv = together(&(Atom::num(1) / &a[c][c]));
        a[c] = a[c].iter().map(|x| together(&(x * &inv))).collect();
        for r in 0..n {
            if r != c && !a[r][c].is_zero() {
                let f = a[r][c].clone();
                let pivot_row = a[c].clone();
                a[r] = a[r]
                    .iter()
                    .zip(&pivot_row)
                    .map(|(x, y)| together(&(x - &(&f * y))))
                    .collect();
            }
        }
    }
    Some(a.into_iter().map(|row| row[n..].to_vec()).collect())
}

// ---------------------------------------------------------------------------------------------- spinor algebra

/// A word `bbar^x bhat^y gamma5^z` (`x, y, z` in `{0, 1}`) of the algebra
/// generated by `bbar = gammabar.k`, `bhat = gammahat.k` and `gamma5`:
/// `bbar^2 = kbar^2`, `bhat^2 = khat^2`, `bhat bbar = -bbar bhat`,
/// `gamma5 bbar = -bbar gamma5`, `gamma5 bhat = bhat gamma5`.
type Word = (u8, u8, u8);

const WORDS: [Word; 8] = [
    (0, 0, 0),
    (0, 0, 1),
    (0, 1, 0),
    (0, 1, 1),
    (1, 0, 0),
    (1, 0, 1),
    (1, 1, 0),
    (1, 1, 1),
];

struct SpinorAlgebra {
    kbar2: Atom,
    khat2: Atom,
}

impl SpinorAlgebra {
    fn new(k: usize) -> Self {
        let h = heads();
        Self {
            kbar2: h.spbar.call((k as i64, k as i64)),
            khat2: h.sphat.call((k as i64, k as i64)),
        }
    }

    fn mul_words(&self, u: Word, v: Word) -> (Atom, Word) {
        let (x1, y1, z1) = u;
        let (x2, y2, z2) = v;
        let sign = if (z1 * x2 + y1 * x2) % 2 == 1 { -1 } else { 1 };
        let mut c = Atom::num(sign);
        if x1 == 1 && x2 == 1 {
            c *= &self.kbar2;
        }
        if y1 == 1 && y2 == 1 {
            c *= &self.khat2;
        }
        (c, ((x1 + x2) % 2, (y1 + y2) % 2, (z1 + z2) % 2))
    }

    fn mul(&self, a: &BTreeMap<Word, Atom>, b: &BTreeMap<Word, Atom>) -> BTreeMap<Word, Atom> {
        let mut out: BTreeMap<Word, Atom> = BTreeMap::new();
        for (u, cu) in a {
            for (v, cv) in b {
                let (c, w) = self.mul_words(*u, *v);
                let entry = out.entry(w).or_default();
                *entry = &*entry + &(cu * cv * c);
            }
        }
        out.into_iter()
            .map(|(w, c)| (w, c.expand()))
            .filter(|(_, c)| !c.is_zero())
            .collect()
    }

    /// `a^{-1}`: right multiplication by `a` as an 8x8 matrix, inverted exactly.
    fn inverse(&self, a: &BTreeMap<Word, Atom>) -> Result<BTreeMap<Word, Atom>, Singularity> {
        let mut columns = Vec::with_capacity(8);
        for u in WORDS {
            let image = self.mul(&BTreeMap::from([(u, Atom::num(1))]), a);
            columns.push(
                WORDS
                    .iter()
                    .map(|w| image.get(w).cloned().unwrap_or_default())
                    .collect::<Vec<_>>(),
            );
        }
        let matrix: Vec<Vec<Atom>> = (0..8)
            .map(|i| (0..8).map(|j| columns[j][i].clone()).collect())
            .collect();
        let inv = checked_inverse(&matrix)?;
        Ok(WORDS
            .iter()
            .enumerate()
            .map(|(i, w)| (*w, inv[i][0].clone()))
            .filter(|(_, c)| !c.is_zero())
            .collect())
    }
}

fn is_spinor(view: AtomView) -> bool {
    label_kind(view) == Some(LabelKind::Spinor)
}

/// (row label, column label, element) of one matrix factor of a spinor chain.
type ChainLink = (Atom, Atom, BTreeMap<Word, Atom>);

/// A spinor matrix `M_{row col}` (momentum `p(k)`) as an element of the
/// algebra; scalar factors are kept as coefficients.
fn spinor_element(
    expr: &Atom,
    row: &Atom,
    col: &Atom,
    k: usize,
) -> Result<BTreeMap<Word, Atom>, RuleError> {
    let h = heads();
    let algebra = SpinorAlgebra::new(k);
    let half = Atom::num(Rational::new(1, 2));
    let expanded = expr.expand();
    let mut total: BTreeMap<Word, Atom> = BTreeMap::new();
    for term in terms(&expanded) {
        let mut scalar = Atom::num(1);
        // (row, column, element) of each matrix factor; momentum labels and whether they are used
        let mut chain: Vec<(Atom, Atom, BTreeMap<Word, Atom>)> = Vec::new();
        let mut momenta: Vec<(Atom, bool)> = Vec::new();
        let mut gammas: Vec<(Symbol, Atom, Atom, Atom)> = Vec::new();
        for fa in factors(term) {
            let AtomView::Fun(fun) = fa else {
                scalar *= fa.to_owned();
                continue;
            };
            let s = fun.get_symbol();
            let args: Vec<AtomView> = fun.iter().collect();
            if s == h.p
                && args.len() == 2
                && crate::functional::small_integer(args[0]) == Some(k as i64)
            {
                momenta.push((args[1].to_owned(), false));
            } else if (s == h.gamma || s == h.gammabar || s == h.gammahat)
                && args.len() == 3
                && is_spinor(args[1])
            {
                gammas.push((
                    s,
                    args[0].to_owned(),
                    args[1].to_owned(),
                    args[2].to_owned(),
                ));
            } else if args.len() == 2 && is_spinor(args[0]) && is_spinor(args[1]) {
                let element = if s == h.delta {
                    BTreeMap::from([((0, 0, 0), Atom::num(1))])
                } else if s == h.gamma5 {
                    BTreeMap::from([((0, 0, 1), Atom::num(1))])
                } else if s == h.pl {
                    BTreeMap::from([((0, 0, 0), half.clone()), ((0, 0, 1), -&half)])
                } else if s == h.pr {
                    BTreeMap::from([((0, 0, 0), half.clone()), ((0, 0, 1), half.clone())])
                } else {
                    return Err(RuleError::NotCovered(format!("spinor factor {fa}")));
                };
                chain.push((args[0].to_owned(), args[1].to_owned(), element));
            } else {
                scalar *= fa.to_owned();
            }
        }
        for (s, mu, r, c) in gammas {
            let m = momenta
                .iter_mut()
                .find(|(l, used)| *l == mu && !*used)
                .ok_or_else(|| {
                    RuleError::NotCovered(format!(
                        "a gamma matrix not contracted with the momentum in {term}"
                    ))
                })?;
            m.1 = true;
            let element = if s == h.gamma {
                BTreeMap::from([((1, 0, 0), Atom::num(1)), ((0, 1, 0), Atom::num(1))])
            } else if s == h.gammabar {
                BTreeMap::from([((1, 0, 0), Atom::num(1))])
            } else {
                BTreeMap::from([((0, 1, 0), Atom::num(1))])
            };
            chain.push((r, c, element));
        }
        if momenta.iter().any(|(_, used)| !used) {
            return Err(RuleError::NotCovered(format!(
                "a momentum not contracted with a gamma matrix in {term}"
            )));
        }
        let mut element = BTreeMap::from([((0, 0, 0), Atom::num(1))]);
        let mut current = row.clone();
        let mut left: Vec<Option<ChainLink>> = chain.into_iter().map(Some).collect();
        for _ in 0..left.len() {
            let next = left.iter().position(|x| {
                x.as_ref().is_some_and(|(r, c, el)| {
                    *r == current || (el.len() == 1 && el.contains_key(&(0, 0, 0)) && *c == current)
                })
            });
            let Some(j) = next else {
                return Err(RuleError::NotCovered(format!(
                    "a broken spinor chain in {term}"
                )));
            };
            let (r, c, el) = left[j].take().expect("present");
            element = algebra.mul(&element, &el);
            current = if r == current { c } else { r };
        }
        if current != *col {
            return Err(RuleError::NotCovered(format!(
                "a spinor chain that does not run from the barred to the unbarred leg in {term}"
            )));
        }
        for (w, cw) in element {
            let entry = total.entry(w).or_default();
            *entry = (&*entry + &(&scalar * &cw)).expand();
        }
    }
    Ok(total.into_iter().filter(|(_, c)| !c.is_zero()).collect())
}

/// One factor of a spinor chain as a function of its (row, column) labels.
type SpinorFactor = Box<dyn Fn(&Atom, &Atom) -> Atom>;

/// The matrix `sum_w c_w w` with the labels `(row, col)`.
fn spinor_expression(element: &BTreeMap<Word, Atom>, row: &Atom, col: &Atom, k: usize) -> Atom {
    let h = heads();
    let mut out = Atom::Zero;
    for (&(x, y, z), c) in element {
        let mut parts: Vec<SpinorFactor> = Vec::new();
        if x == 1 {
            let mu = fresh(&Space::Lorentz);
            parts.push(Box::new(move |s, t| {
                h.gammabar.call((&mu, s, t)) * h.p.call((k as i64, &mu))
            }));
        }
        if y == 1 {
            let mu = fresh(&Space::Lorentz);
            parts.push(Box::new(move |s, t| {
                h.gammahat.call((&mu, s, t)) * h.p.call((k as i64, &mu))
            }));
        }
        if z == 1 {
            parts.push(Box::new(|s, t| h.gamma5.call((s, t))));
        }
        if parts.is_empty() {
            out += c * h.delta.call((row, col));
            continue;
        }
        let mut labels = vec![row.clone()];
        for _ in 1..parts.len() {
            labels.push(fresh(&Space::Spinor));
        }
        labels.push(col.clone());
        let mut term = c.clone();
        for (j, part) in parts.iter().enumerate() {
            term *= part(&labels[j], &labels[j + 1]);
        }
        out += term;
    }
    out
}

// ---------------------------------------------------------------------------------------------- propagators

/// `value = D_{XY}(k)` for `fields = (X, Y)`; `labels` are the free labels of
/// the two ends (`X` first) and `k = p(PROPAGATOR_MOMENTUM, mu)`.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let props = feynkit_renorm::rules::propagators(&model, brst.action()?)?;
/// let e = props.iter().find(|p| p.fields == ("E".to_owned(), "Ebar".to_owned())).unwrap();
/// assert_eq!((e.labels.0.len(), e.labels.1.len()), (1, 1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Propagator {
    /// The two fields (`X` first).
    pub fields: (String, String),
    /// The free labels of the two ends.
    pub labels: (Vec<Atom>, Vec<Atom>),
    /// `D_{XY}(k)`.
    pub value: Atom,
}

/// `K_ab(k) = V(a(-k), b(k))`, `k = p(0, mu)`, simplified (contracted momenta
/// as scalar products, `k^2 = spbar(0, 0) + sphat(0, 0)`).
fn two_point(
    model: &Model,
    functional: &LocalFunctional,
    a: &str,
    b: &str,
    simp: &Simplifier,
) -> Result<(Vec<Leg>, Atom), RuleError> {
    let table = model.fields();
    let legs = standard_legs(table, &[a, b])?;
    let piece = LocalFunctional::integrate(functional.density().restricted(&[a, b])?)?;
    let raw = piece.vertex_function(table, &legs, false)?;
    let h = heads();
    let k = PROPAGATOR_MOMENTUM as i64;
    let raw = replace_momentum(&raw, 1, |mu| -h.p.call((k, mu)));
    let raw = replace_momentum(&raw, 2, |mu| h.p.call((k, mu)));
    Ok((legs, split_scalar_products(&simp.simplify(&raw))))
}

/// The positions of the internal (group, flavour) slots of a field.
fn internal(table: &FieldTable, name: &str) -> Result<Vec<usize>, RuleError> {
    Ok(table
        .field(name)?
        .slots
        .iter()
        .enumerate()
        .filter(|(_, s)| !matches!(s.space, Space::Lorentz | Space::Spinor))
        .map(|(i, _)| i)
        .collect())
}

/// `value = R * prod delta(internal labels of leg 1, of leg 2)`: `(R, prod delta)`.
fn strip_internal(
    table: &FieldTable,
    simp: &Simplifier,
    legs: &[Leg],
    value: &Atom,
) -> Result<(Atom, Atom), RuleError> {
    let h = heads();
    let (i1, i2) = (
        internal(table, &legs[0].field)?,
        internal(table, &legs[1].field)?,
    );
    let spaces = |name: &str, idx: &[usize]| -> Result<Vec<Space>, RuleError> {
        let info = table.field(name)?;
        Ok(idx.iter().map(|&i| info.slots[i].space.clone()).collect())
    };
    if spaces(&legs[0].field, &i1)? != spaces(&legs[1].field, &i2)? {
        return Err(RuleError::NotCovered(format!(
            "two-point form {} {}: different internal spaces",
            legs[0].field, legs[1].field
        )));
    }
    let mut deltas = Atom::num(1);
    let mut norm = 1i64;
    for (&j1, &j2) in i1.iter().zip(&i2) {
        deltas *= h.delta.call((&legs[0].labels[j1], &legs[1].labels[j2]));
        let space = &table.field(&legs[0].field)?.slots[j1].space;
        norm *= simp.dimension(space).unwrap_or(1) as i64;
    }
    let reduced = simp.simplify(&(value * &deltas / Atom::num(norm)));
    if !simp.simplify(&(&reduced * &deltas - value)).is_zero() {
        return Err(RuleError::NotCovered(format!(
            "two-point form {} {} is not diagonal in its internal indices",
            legs[0].field, legs[1].field
        )));
    }
    Ok((reduced, deltas))
}

/// The connected components of the graph of the quadratic form, each in field order.
fn components(
    table: &FieldTable,
    functional: &LocalFunctional,
) -> Result<Vec<Vec<String>>, RuleError> {
    let mut adjacency: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for c in quadratic_classes(table, functional)? {
        adjacency
            .entry(c[0].clone())
            .or_default()
            .insert(c[1].clone());
        adjacency
            .entry(c[1].clone())
            .or_default()
            .insert(c[0].clone());
    }
    let order = |x: &String| table.order(x).unwrap_or(usize::MAX);
    let mut starts: Vec<String> = adjacency.keys().cloned().collect();
    starts.sort_by_key(order);
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for start in starts {
        if seen.contains(&start) {
            continue;
        }
        let mut stack = vec![start];
        let mut comp = BTreeSet::new();
        while let Some(v) = stack.pop() {
            if comp.insert(v.clone()) {
                stack.extend(adjacency[&v].iter().filter(|x| !comp.contains(*x)).cloned());
            }
        }
        seen.extend(comp.iter().cloned());
        let mut comp: Vec<String> = comp.into_iter().collect();
        comp.sort_by_key(order);
        out.push(comp);
    }
    Ok(out)
}

/// The propagators `D = i K^{-1}` of the quadratic part of `functional`
/// (module documentation), every non-vanishing entry once.
///
/// # Examples
///
/// See [`Propagator`].
///
/// ```
/// use feynkit_renorm::{functional::heads, rules::propagators};
/// use symbolica::atom::{Atom, AtomCore};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let ghost = propagators(&model, brst.action()?)?.into_iter().find(|p| p.fields.0 == "gh_B").unwrap();
/// // +i/k^2 for w wbar, k^2 written spbar(0,0) + sphat(0,0)
/// let k2 = heads().spbar.call((0, 0)) + heads().sphat.call((0, 0));
/// assert_eq!((ghost.value - Atom::i() / k2).together().expand(), Atom::Zero);
/// // the classical action has no gauge fixing: refused by name
/// let err = propagators(&model, brst.classical()?).unwrap_err();
/// assert!(matches!(err, feynkit_renorm::rules::RuleError::NoGaugeFixing(_)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn propagators(
    model: &Model,
    functional: &LocalFunctional,
) -> Result<Vec<Propagator>, RuleError> {
    let table = model.fields();
    let simp = simplifier(model);
    let mut out = Vec::new();
    for comp in components(table, functional)? {
        let mut odd = false;
        for f in &comp {
            odd |= table.field(f)?.odd;
        }
        if odd {
            out.extend(odd_propagator(model, functional, &comp, &simp)?);
        } else {
            out.extend(boson_propagators(model, functional, &comp, &simp)?);
        }
    }
    Ok(out)
}

fn odd_propagator(
    model: &Model,
    functional: &LocalFunctional,
    comp: &[String],
    simp: &Simplifier,
) -> Result<Vec<Propagator>, RuleError> {
    let table = model.fields();
    let kinds: Vec<FieldKind> = comp
        .iter()
        .map(|f| table.field(f).map(|i| i.kind))
        .collect::<Result<_, _>>()?;
    let prim: Vec<&String> = comp
        .iter()
        .zip(&kinds)
        .filter(|(_, k)| matches!(k, FieldKind::Fermion | FieldKind::Ghost))
        .map(|(f, _)| f)
        .collect();
    let part: Vec<&String> = comp
        .iter()
        .zip(&kinds)
        .filter(|(_, k)| matches!(k, FieldKind::FermionBar | FieldKind::Antighost))
        .map(|(f, _)| f)
        .collect();
    if comp.len() != 2 || prim.len() != 1 || part.len() != 1 {
        return Err(RuleError::NotCovered(format!(
            "odd quadratic form among {comp:?}: only (field, conjugate) pairs"
        )));
    }
    let (x, xbar) = (prim[0], part[0]);
    let (legs, value) = two_point(model, functional, xbar, x, simp)?;
    let (reduced, deltas) = strip_internal(table, simp, &legs, &value)?;
    let k = PROPAGATOR_MOMENTUM;
    let spinor_label = |leg: &Leg| -> Result<Option<Atom>, RuleError> {
        let info = table.field(&leg.field)?;
        Ok(info
            .slots
            .iter()
            .zip(&leg.labels)
            .find(|(s, _)| s.space == Space::Spinor)
            .map(|(_, l)| l.clone()))
    };
    let (spin_bar, spin) = (spinor_label(&legs[0])?, spinor_label(&legs[1])?);
    let d = match (spin_bar, spin) {
        (Some(sb), Some(s)) => {
            let algebra = SpinorAlgebra::new(k);
            let element = spinor_element(&reduced, &sb, &s, k)?;
            let inverse = algebra
                .inverse(&element)
                .map_err(|e| singular(e, comp, "the spinor matrix"))?;
            Atom::i() * spinor_expression(&inverse, &s, &sb, k)
        }
        _ => {
            if !crate::functional::free_labels(reduced.as_view()).is_empty() {
                return Err(RuleError::NotCovered(format!(
                    "two-point form {xbar} {x} has free Lorentz labels"
                )));
            }
            let one = |x: &Atom| vec![vec![x.clone()]];
            checked_inverse(&one(&reduced)).map_err(|e| singular(e, comp, "the scalar form"))?;
            Atom::i() / &reduced
        }
    };
    Ok(vec![Propagator {
        fields: (x.clone(), xbar.clone()),
        labels: (legs[1].labels.clone(), legs[0].labels.clone()),
        value: simp.simplify(&(together(&d) * deltas)),
    }])
}

/// The named error of a singular block of the component `comp`.
fn singular(e: Singularity, comp: &[String], block: &str) -> RuleError {
    match e {
        Singularity::Everywhere => RuleError::SingularForm {
            fields: comp.to_vec(),
            block: block.to_owned(),
        },
        Singularity::FourDimensions => RuleError::SingularInFourDimensions {
            fields: comp.to_vec(),
            block: block.to_owned(),
        },
    }
}

/// The Lorentz label of a leg (at most one).
fn lorentz_label(table: &FieldTable, leg: &Leg) -> Result<Option<Atom>, RuleError> {
    let info = table.field(&leg.field)?;
    let labels: Vec<&Atom> = info
        .slots
        .iter()
        .zip(&leg.labels)
        .filter(|(s, _)| s.space == Space::Lorentz)
        .map(|(_, l)| l)
        .collect();
    if labels.len() > 1 {
        return Err(RuleError::NotCovered(format!(
            "{}: a bosonic field with more than one Lorentz index",
            leg.field
        )));
    }
    Ok(labels.first().map(|l| (*l).clone()))
}

/// `Prod delta(internal labels of leg 1, of leg 2)`.
fn internal_deltas(table: &FieldTable, legs: &[Leg]) -> Result<Atom, RuleError> {
    let h = heads();
    let mut out = Atom::num(1);
    for (j1, j2) in internal(table, &legs[0].field)?
        .into_iter()
        .zip(internal(table, &legs[1].field)?)
    {
        out *= h.delta.call((&legs[0].labels[j1], &legs[1].labels[j2]));
    }
    Ok(out)
}

/// Replace every occurrence of the atom `what` by `with`.
fn substitute(expr: &Atom, what: &Atom, with: &Atom) -> Atom {
    expr.replace_map(|view, _, out| {
        if view == what.as_view() {
            **out = with.clone();
        }
    })
}

fn boson_propagators(
    model: &Model,
    functional: &LocalFunctional,
    comp: &[String],
    simp: &Simplifier,
) -> Result<Vec<Propagator>, RuleError> {
    let table = model.fields();
    let h = heads();
    let k = PROPAGATOR_MOMENTUM as i64;
    let k2 = h.spbar.call((k, k)) + h.sphat.call((k, k));
    let mut vec_fields = Vec::new();
    let mut sca = Vec::new();
    for f in comp {
        if table
            .field(f)?
            .slots
            .iter()
            .any(|s| s.space == Space::Lorentz)
        {
            vec_fields.push(f.clone());
        } else {
            sca.push(f.clone());
        }
    }
    let n_v = vec_fields.len();
    let order: Vec<String> = vec_fields.into_iter().chain(sca).collect();
    let size = order.len();
    let mut a_t = vec![vec![Atom::Zero; n_v]; n_v];
    let mut long = vec![vec![Atom::Zero; size]; size];
    let present: BTreeSet<Vec<String>> =
        quadratic_classes(table, functional)?.into_iter().collect();
    let (gs, pm, pn) = (
        Atom::var(symbolica::symbol!("feynkit_renorm_rules::G")),
        Atom::var(symbolica::symbol!("feynkit_renorm_rules::Pm")),
        Atom::var(symbolica::symbol!("feynkit_renorm_rules::Pn")),
    );
    let sorted = |a: &str, b: &str| {
        let mut v = vec![a.to_owned(), b.to_owned()];
        v.sort_by_key(|x| table.order(x).unwrap_or(usize::MAX));
        v
    };
    for (i, fi) in order.iter().enumerate() {
        for (j, fj) in order.iter().enumerate() {
            if !present.contains(&sorted(fi, fj)) {
                continue;
            }
            let (legs, value) = two_point(model, functional, fi, fj, simp)?;
            let (reduced, _) = strip_internal(table, simp, &legs, &value)?;
            let (mu, nu) = (
                lorentz_label(table, &legs[0])?,
                lorentz_label(table, &legs[1])?,
            );
            let coefficient = |r: &Atom, mono: &Atom| -> Atom {
                r.coefficient_list::<u8>(&[gs.clone(), pm.clone(), pn.clone()])
                    .into_iter()
                    .filter(|(m, _)| m == mono)
                    .map(|(_, c)| c)
                    .sum::<Atom>()
            };
            let rest;
            match (&mu, &nu) {
                (Some(mu), Some(nu)) => {
                    let r = substitute(&reduced, &h.g.call((mu, nu)), &gs);
                    let r = substitute(&r, &h.p.call((k, mu)), &pm);
                    let r = substitute(&r, &h.p.call((k, nu)), &pn).expand();
                    let a = coefficient(&r, &gs);
                    let b = coefficient(&r, &(&pm * &pn));
                    rest = (&r - &(&a * &gs) - &(&b * &pm * &pn)).expand();
                    long[i][j] = (&a + &(&b * &k2)).expand();
                    a_t[i][j] = a;
                }
                (Some(lab), None) | (None, Some(lab)) => {
                    let r = substitute(&reduced, &h.p.call((k, lab)), &pm).expand();
                    let c = coefficient(&r, &pm);
                    rest = (&r - &(&c * &pm)).expand();
                    // K_vs = c k^mu enters M as c, K_sv = c' k^nu as c' k^2
                    long[i][j] = if mu.is_none() { (&c * &k2).expand() } else { c };
                }
                (None, None) => {
                    rest = Atom::Zero;
                    long[i][j] = reduced.clone();
                }
            }
            let free_scalar = mu.is_none()
                && nu.is_none()
                && !crate::functional::free_labels(reduced.as_view()).is_empty();
            if !rest.is_zero() || free_scalar {
                return Err(RuleError::NotCovered(format!(
                    "two-point form {fi} {fj} is not of the covariant form: {reduced}"
                )));
            }
        }
    }
    // sum_j K_ij D_jl = i delta_il with K = a T + (a + b k^2) L on vectors, D = x T + y L + z k^mu + z' k^nu + w:
    // x = i a^{-1}; the matrix M = [[a + b k^2, c], [c' k^2, e]] gives U = i M^{-1} = [[y, z], [z' k^2, w]].
    let x = if n_v > 0 {
        checked_inverse(&a_t).map_err(|e| singular(e, comp, "the transverse block"))?
    } else {
        Vec::new()
    };
    let gauge_fixed = comp
        .iter()
        .any(|f| table.field(f).is_ok_and(|i| i.kind == FieldKind::Auxiliary));
    let u = checked_inverse(&long).map_err(|e| {
        if e == Singularity::Everywhere && n_v > 0 && !gauge_fixed {
            RuleError::NoGaugeFixing(comp.to_vec())
        } else {
            singular(e, comp, "the longitudinal and scalar block")
        }
    })?;
    let mut out = Vec::new();
    for (j, fj) in order.iter().enumerate() {
        for (l, fl) in order.iter().enumerate() {
            let legs = standard_legs(table, &[fj, fl])?;
            let (mu, nu) = (
                lorentz_label(table, &legs[0])?,
                lorentz_label(table, &legs[1])?,
            );
            let ujl = &u[j][l];
            let d = match (&mu, &nu) {
                (Some(mu), Some(nu)) => {
                    let kk = h.p.call((k, mu)) * h.p.call((k, nu)) / &k2;
                    let transverse = h.g.call((mu, nu)) - &kk;
                    Atom::i() * (&x[j][l] * transverse + ujl * kk)
                }
                (Some(mu), None) => Atom::i() * ujl * h.p.call((k, mu)),
                (None, Some(nu)) => Atom::i() * ujl / &k2 * h.p.call((k, nu)),
                (None, None) => Atom::i() * ujl,
            };
            let d = together(&d.expand());
            if d.is_zero() {
                continue;
            }
            let deltas = internal_deltas(table, &legs)?;
            out.push(Propagator {
                fields: (fj.clone(), fl.clone()),
                labels: (legs[0].labels.clone(), legs[1].labels.clone()),
                value: simp.simplify(&(d * deltas)),
            });
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------- the vertex-term split

/// One term `G_t L_t` of a vertex rule (module documentation).
///
/// # Examples
///
/// See [`VertexSplit`].
///
/// ```
/// use symbolica::atom::Atom;
/// let t = feynkit_renorm::rules::VertexTerm { group: Atom::num(1), lorentz: Atom::num(2) };
/// assert_eq!(t.group * t.lorentz, Atom::num(2));
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct VertexTerm {
    /// The group term `G_t`: couplings, parameters, group and flavour tensors, no number.
    pub group: Atom,
    /// The Lorentz-Dirac term `L_t`: numbers, Lorentz and Dirac structures, momenta.
    pub lorentz: Atom,
}

/// A vertex rule as `sum_t G_t L_t` (module documentation).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::rules::{split_rule, tree_rules};
/// use symbolica::atom::{Atom, AtomCore};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let rules = tree_rules(&model, brst.action()?)?;
/// let gggg = &rules[&vec!["G".to_owned(); 4]];
/// let split = split_rule(gggg)?;
/// assert_eq!(split.terms.len(), 3); // three f f channels
/// assert!((split.recombine() - &gggg.value).expand().is_zero() || split.terms.len() == 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct VertexSplit {
    /// The legs of the rule.
    pub legs: Vec<Leg>,
    /// The terms, ordered by the canonical text of their group term.
    pub terms: Vec<VertexTerm>,
}

impl VertexSplit {
    /// `sum_t G_t L_t`: the rule's value.
    ///
    /// # Examples
    ///
    /// See [`VertexSplit`].
    ///
    /// ```
    /// use symbolica::atom::Atom;
    /// let s = feynkit_renorm::rules::VertexSplit { legs: vec![], terms: vec![] };
    /// assert_eq!(s.recombine(), Atom::Zero);
    /// ```
    pub fn recombine(&self) -> Atom {
        self.labelled(|t| self.terms[t].group.clone())
    }

    /// `sum_t label(t) L_t`: the rule with opaque labels for its group terms.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::{atom::{Atom, AtomCore}, symbol};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let rules = feynkit_renorm::rules::tree_rules(&model, brst.action()?)?;
    /// let split = feynkit_renorm::rules::split_rule(&rules[&vec!["B".to_owned(), "E".to_owned(), "Ebar".to_owned()]])?;
    /// let lambda = Atom::var(symbol!("lambda_0"));
    /// assert_eq!(split.labelled(|_| lambda.clone()), (&lambda * &split.terms[0].lorentz).expand());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn labelled(&self, label: impl Fn(usize) -> Atom) -> Atom {
        self.terms
            .iter()
            .enumerate()
            .map(|(t, term)| label(t) * &term.lorentz)
            .sum::<Atom>()
            .expand()
    }
}

/// What a factor of a rule's term is.
enum Kind {
    Group,
    Lorentz,
}

fn is_parameter(symbol: Symbol) -> bool {
    let name = symbol.get_name();
    name.starts_with(&format!("{PARAMETER_NAMESPACE}::"))
        || name.starts_with(&format!("{COMPLEX_PARAMETER_NAMESPACE}::"))
}

fn classify(view: AtomView) -> Result<Kind, RuleError> {
    let h = heads();
    let base = match view {
        AtomView::Pow(pow) => pow.get_base_exp().0,
        other => other,
    };
    let group_labels = |v: AtomView| {
        labels_in(v).iter().all(|l| {
            matches!(
                label_kind(l.as_view()),
                Some(LabelKind::Adjoint | LabelKind::Fundamental | LabelKind::Flavour)
            )
        })
    };
    let lorentz_labels = |v: AtomView| {
        labels_in(v).iter().all(|l| {
            matches!(
                label_kind(l.as_view()),
                Some(LabelKind::Lorentz | LabelKind::Spinor)
            )
        })
    };
    match base {
        AtomView::Num(_) => Ok(Kind::Lorentz),
        AtomView::Var(var) => Ok(if is_parameter(var.get_symbol()) {
            Kind::Group
        } else {
            Kind::Lorentz
        }),
        AtomView::Fun(fun) => {
            let s = fun.get_symbol();
            if s == Symbol::CONJ {
                let arg = fun.iter().next().expect("conj has an argument");
                return classify(arg);
            }
            let group_head = s == h.t || s == h.f || s == h.dsym || s == h.epsf || is_parameter(s);
            let lorentz_head = s == h.g
                || s == h.gbar
                || s == h.ghat
                || s == h.eps
                || s == h.p
                || s == h.sp
                || s == h.spbar
                || s == h.sphat
                || s == h.gamma
                || s == h.gammabar
                || s == h.gammahat
                || s == h.gamma5
                || s == h.pl
                || s == h.pr;
            if group_head && group_labels(base) {
                Ok(Kind::Group)
            } else if lorentz_head && lorentz_labels(base) {
                Ok(Kind::Lorentz)
            } else if s == h.delta && group_labels(base) {
                Ok(Kind::Group)
            } else if s == h.delta && lorentz_labels(base) {
                Ok(Kind::Lorentz)
            } else {
                Err(RuleError::Split(format!("cannot assign the factor {view}")))
            }
        }
        _ => Err(RuleError::Split(format!("cannot assign the factor {view}"))),
    }
}

/// The split of an expression with the free labels of `legs` (module documentation).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{functional::{heads, standard_legs, parameter}, rules::split_value};
/// use symbolica::atom::{Atom, AtomCore};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let legs = standard_legs(model.fields(), &["Ebar", "E", "B"])?;
/// let h = heads();
/// let (s, t, mu) = (&legs[0].labels[0], &legs[1].labels[0], &legs[2].labels[0]);
/// let gp = Atom::var(parameter(&model, "gp")?);
/// let v = Atom::num(-1) * &gp * h.gammabar.call((mu, s, t)) + Atom::num(2) * &gp * h.gamma5.call((s, t)) * h.p.call((1, mu));
/// let terms = split_value(&v, &legs)?;
/// assert_eq!(terms.len(), 1);
/// assert_eq!(terms[0].group, gp);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn split_value(value: &Atom, legs: &[Leg]) -> Result<Vec<VertexTerm>, RuleError> {
    let keep: Vec<Atom> = legs.iter().flat_map(|l| l.labels.iter().cloned()).collect();
    let expanded = value.expand();
    let mut collected: BTreeMap<String, (Atom, Atom)> = BTreeMap::new();
    for term in terms(&expanded) {
        let mut group = Vec::new();
        let mut lorentz = Vec::new();
        for fa in factors(term) {
            match classify(fa)? {
                Kind::Group => group.push(fa.to_owned()),
                Kind::Lorentz => lorentz.push(fa.to_owned()),
            }
        }
        // the canonical relabelling may bring out a sign (antisymmetric `f`, `epsf`): numbers go to `L_t`
        let relabelled = canonical_relabel(&Atom::mul_many(group.iter()), &keep)?;
        let mut g = Atom::num(1);
        for fa in factors(relabelled.as_view()) {
            if matches!(fa, AtomView::Num(_)) {
                lorentz.push(fa.to_owned());
            } else {
                g *= fa.to_owned();
            }
        }
        if labels_in(g.as_view()).iter().any(|l| {
            matches!(
                label_kind(l.as_view()),
                Some(LabelKind::Lorentz | LabelKind::Spinor)
            )
        }) {
            return Err(RuleError::Split(format!(
                "a group term with a Lorentz or spinor label: {g}"
            )));
        }
        let l = Atom::mul_many(lorentz.iter());
        let key = g.to_canonical_string();
        let entry = collected
            .entry(key)
            .or_insert_with(|| (g.clone(), Atom::Zero));
        entry.1 = &entry.1 + &l;
    }
    Ok(collected
        .into_values()
        .map(|(group, lorentz)| VertexTerm {
            group,
            lorentz: lorentz.expand(),
        })
        .filter(|t| !t.lorentz.is_zero())
        .collect())
}

/// The split of a vertex rule (module documentation).
///
/// # Examples
///
/// See the module documentation and [`VertexSplit`].
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let delta = feynkit_renorm::rules::tree_rules(&model, brst.breaking()?)?;
/// for rule in delta.values() {
///     assert_eq!(feynkit_renorm::rules::split_rule(rule)?.terms.len(), 1); // g T^a x (hatted structure)
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn split_rule(rule: &VertexRule) -> Result<VertexSplit, RuleError> {
    Ok(VertexSplit {
        legs: rule.legs.clone(),
        terms: split_value(&rule.value, &rule.legs)?,
    })
}
