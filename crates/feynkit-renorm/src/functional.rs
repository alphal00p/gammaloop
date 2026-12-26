//! Local functionals of fields and sources with exact Grassmann bookkeeping.
//!
//! # Representation
//!
//! A [`Monomial`] is `coefficient * X_1 X_2 ... X_n`: a Grassmann-even
//! coefficient (a Symbolica expression in the vocabulary of [`Heads`]) times an
//! *ordered* product of field occurrences `X_k = d_{mu_1} ... d_{mu_r} Phi_k`
//! ([`Occurrence`]: field name, one label per index slot of the field, the
//! Lorentz labels of the partial derivatives). The order of the occurrences is
//! the order of the Grassmann factors. Every label is explicit; a label that
//! appears twice in a monomial is contracted (with the metric for Lorentz
//! labels), a label that appears once is free.
//!
//! A [`Density`] is a sum of monomials (possibly with free labels, e.g. a field
//! variation `s Phi`). A [`LocalFunctional`] is the integral `int d^d x` of a
//! density without free labels; only for it are integration by parts,
//! functional derivatives and vertex functions defined.
//!
//! A density is stored as one canonical Symbolica expression,
//! `sum coefficient * occ(0, Phi_1, slots..) * dv(0, mu) * occ(1, ...)`:
//! occurrences are sorted by the field order of the
//! [`FieldTable`](crate::fields::FieldTable) (with the Grassmann sign of the
//! reordering), dummy labels are renamed canonically and equal monomials are
//! merged. Two densities are equal iff their canonical expressions are equal
//! (in one process: Symbolica's term order follows the creation order of
//! symbols). This is exact but uses neither integration by parts nor tensor
//! identities; equality up to those is decided by the fingerprints of
//! [`crate::fingerprint`].
//!
//! # The vocabulary, and what is kept as written
//!
//! The heads of [`Heads`] mirror those of the frozen Python oracle one to one
//! (same names, same symmetry attributes, namespace `feynkit_renorm` instead
//! of `hepkit_renorm`), so that the oracle's canonical strings are read without
//! translation ([`Density::from_oracle`]). The full, the barred and the hatted
//! metric (`g`, `gbar`, `ghat`) and gamma matrix (`gamma`, `gammabar`,
//! `gammahat`) are **distinct heads and stay as written**: a full metric is
//! never rewritten as barred plus hatted by any operation of this module except
//! the explicit split [`Density::split_lorentz`] (and the projections built on
//! it). A stored form is therefore the form that was stored (the GammaLoop
//! route inserts a full metric as full).
//!
//! # Sign conventions (report 02_method sec:m-objects, 03b sec:st-signs)
//!
//! * Left derivative: `F[X + dX] = F + int dX dL F/dX`; right derivative:
//!   `F + int (dR F/dX) dX`. For an even `F` and an odd `X`,
//!   `dR F/dX = - dL F/dX`.
//! * A graded derivation of parity `e` acts from the left:
//!   `delta(X_1 ... X_n) = sum_k (-1)^{e(|X_1|+..+|X_{k-1}|)} X_1 .. (delta X_k) .. X_n`,
//!   and commutes with partial derivatives.
//! * Vertex function: `V_Y(Phi_1(p_1), ..., Phi_n(p_n))` is the coefficient of
//!   `theta_1 ... theta_n` in `Y[sum_k theta_k e_k exp(-i p_k.x)]` with the
//!   polarisations stripped (free labels of the legs) and
//!   `(2 pi)^d delta(sum p)` removed: `d_mu -> -i p_mu` on the leg of incoming
//!   momentum `p`. The Feynman rule is `i V`. Exchanging two odd legs changes
//!   the sign of `V`.
//! * Hermitian conjugation reverses the order of the occurrences; a field maps
//!   to `conj_sign * conjugate` ([`crate::fields::FieldInfo`]), and the
//!   coefficient to its complex conjugate with the Dirac adjoint on spinor heads
//!   ([`conjugate_coefficient`]).

use std::{
    collections::{BTreeMap, HashMap},
    ops::{Add, Neg, Sub},
    sync::{
        LazyLock,
        atomic::{AtomicU64, Ordering},
    },
};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    coefficient::CoefficientView,
    parser::ParseSettings,
    symbol,
};
use thiserror::Error;

use crate::{
    fields::{FieldError, FieldTable, Space},
    spec::Model,
};

/// The namespace of the vocabulary.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{NAMESPACE, heads};
///
/// assert_eq!(heads().g.get_name(), format!("{NAMESPACE}::g"));
/// ```
pub const NAMESPACE: &str = "feynkit_renorm";

/// The namespace of the field symbols inside `occ(..)`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{FIELD_NAMESPACE, field_symbol};
///
/// assert_eq!(field_symbol("H").get_name(), format!("{FIELD_NAMESPACE}::H"));
/// ```
pub const FIELD_NAMESPACE: &str = "feynkit_renorm_field";

/// The namespace of real parameters and couplings.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{PARAMETER_NAMESPACE, parameter_symbol};
///
/// assert_eq!(parameter_symbol("g", true).get_name(), format!("{PARAMETER_NAMESPACE}::g"));
/// ```
pub const PARAMETER_NAMESPACE: &str = "feynkit_renorm_param";

/// The namespace of complex parameters (a Symbolica symbol keeps its
/// attributes, so real and complex parameters live in different namespaces).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{COMPLEX_PARAMETER_NAMESPACE, parameter_symbol};
///
/// assert_eq!(parameter_symbol("y", false).get_name(), format!("{COMPLEX_PARAMETER_NAMESPACE}::y"));
/// ```
pub const COMPLEX_PARAMETER_NAMESPACE: &str = "feynkit_renorm_cparam";

/// The namespace of the gauge-factor symbols inside `adj(F, n)`, `fund(F, n)`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{FACTOR_NAMESPACE, factor_symbol};
///
/// assert_eq!(factor_symbol("W").get_name(), format!("{FACTOR_NAMESPACE}::W"));
/// ```
pub const FACTOR_NAMESPACE: &str = "feynkit_renorm_factor";

/// The first number of the fresh labels: far above the canonical pool
/// (`0, 1, ...`) and the labels of [`standard_legs`] (`10000 + ...`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{FRESH_START, fresh, label_number}};
///
/// assert!(label_number(fresh(&Space::Lorentz).as_view()).unwrap() >= FRESH_START);
/// ```
pub const FRESH_START: u64 = 1_000_000;

/// Errors of the functional algebra.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{Density, FunctionalError, Occurrence};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let wrong = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("H", vec![])]);
/// assert!(matches!(wrong, Err(FunctionalError::SlotCount { .. })));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Error)]
pub enum FunctionalError {
    /// A field of the field table.
    #[error(transparent)]
    Field(#[from] FieldError),
    /// An occurrence with the wrong number of slot labels.
    #[error("{field} needs {expected} slot labels, got {got}")]
    SlotCount {
        /// The field.
        field: String,
        /// Its number of slots.
        expected: usize,
        /// The number of labels given.
        got: usize,
    },
    /// A local functional with free labels.
    #[error("a local functional has no free labels: {0}")]
    FreeLabels(String),
    /// A density whose monomials have different Grassmann parities.
    #[error("density of mixed parity")]
    MixedParity,
    /// The image of a field under a derivation has the wrong parity.
    #[error("the image of {0} has the wrong parity")]
    WrongParity(String),
    /// An expression that is not a sum of encoded monomials.
    #[error("not a monomial: {0}")]
    NotAMonomial(String),
    /// A string that Symbolica does not parse.
    #[error("cannot parse: {0}")]
    Parse(String),
    /// An unknown parameter of the model.
    #[error("unknown parameter {0}")]
    UnknownParameter(String),
    /// A derivative side other than left or right.
    #[error("a product of local functionals is not local; multiply densities")]
    NotLocal,
    /// The canonical relabelling of the dummy indices failed.
    #[error("canonical relabelling failed: {0}")]
    Canonical(String),
    /// The legs of a vertex function do not fit the request.
    #[error("{0}")]
    Legs(String),
}

/// The kind of an index label: the head of the label.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{LabelKind, label, label_kind}};
///
/// let a = label(&Space::Adjoint { factor: "G".into(), dim: 8 }, 3);
/// assert_eq!(label_kind(a.as_view()), Some(LabelKind::Adjoint));
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LabelKind {
    /// `lor(n)`: a Lorentz index (`d` dimensions; placement is irrelevant).
    Lorentz,
    /// `spin(n)`: a Dirac spinor index.
    Spinor,
    /// `adj(F, n)`: an adjoint index of the gauge factor `F`.
    Adjoint,
    /// `fund(F, n)`: a fundamental index of the gauge factor `F`.
    Fundamental,
    /// `flav(n)`: a flavour index.
    Flavour,
}

/// The heads of the coefficient vocabulary (report sections 03_setup and 03b).
///
/// Index labels (one head per index space; the space is part of the label):
/// `lor(n)`, `spin(n)`, `adj(F, n)`, `fund(F, n)`, `flav(n)`. Heads:
///
/// - `g(mu,nu)`, `gbar(mu,nu)`, `ghat(mu,nu)`: full, four-dimensional and
///   `(d-4)`-dimensional metric; `g(mu,mu) = d`, `gbar(mu,mu) = 4`,
///   `ghat(mu,mu) = d - 4`;
/// - `eps(mu,nu,rho,sigma)`: four-dimensional Levi-Civita tensor,
///   `eps^{0123} = +1` (Idenso's symbol is `-i` times this one);
/// - `p(k, mu)`: incoming momentum of leg `k` (vertex functions only);
///   `sp(k,l)`, `spbar(k,l)`, `sphat(k,l)`: `p_k.p_l` with the full, barred and
///   hatted metric;
/// - `gamma(mu,s,t)`, `gammabar`, `gammahat`: `(gamma^mu)_{st}`, its
///   four-dimensional and `(d-4)`-dimensional parts;
/// - `gamma5(s,t)`, `PL(s,t)`, `PR(s,t)`: `gamma5 = i g^0 g^1 g^2 g^3`,
///   `PL = (1 - gamma5)/2`, `PR = (1 + gamma5)/2`;
/// - `delta(i,j)`: Kronecker delta of any space;
/// - `T(a,i,j)`: generator in the fundamental, `Tr(T^a T^b) = delta^{ab}/2`;
///   `f(a,b,c)`, `dsym(a,b,c)`: structure constants and
///   `d^{abc} = 2 Tr(T^a {T^b,T^c})`; `epsf(i,j,..)`: Levi-Civita symbol of `N`
///   fundamental indices, `epsf(1,2,..,N) = +1`;
/// - `d`: the dimension `d = 4 - 2 eps`;
/// - `occ(pos, field, slots..)`, `dv(pos, mu)`: the encoding of an occurrence
///   at position `pos` and of a partial derivative acting on it.
///
/// The symmetry attributes are those of the Python oracle (symmetric `g`,
/// `gbar`, `ghat`, `sp`, `spbar`, `sphat`, `delta`, `dsym`; antisymmetric `eps`,
/// `f`, `epsf`; every head real except `occ` and `dv`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::heads;
/// use symbolica::atom::AtomCore;
///
/// let h = heads();
/// let a = h.lor.call((0,));
/// let b = h.lor.call((1,));
/// // a symmetric head: the order of the arguments is canonical
/// assert_eq!(h.g.call((&a, &b)), h.g.call((&b, &a)));
/// assert!(h.f.is_antisymmetric());
/// ```
#[allow(missing_docs)]
pub struct Heads {
    pub lor: Symbol,
    pub spin: Symbol,
    pub adj: Symbol,
    pub fund: Symbol,
    pub flav: Symbol,
    pub g: Symbol,
    pub gbar: Symbol,
    pub ghat: Symbol,
    pub eps: Symbol,
    pub p: Symbol,
    pub sp: Symbol,
    pub spbar: Symbol,
    pub sphat: Symbol,
    pub gamma: Symbol,
    pub gammabar: Symbol,
    pub gammahat: Symbol,
    pub gamma5: Symbol,
    pub pl: Symbol,
    pub pr: Symbol,
    pub delta: Symbol,
    pub t: Symbol,
    pub f: Symbol,
    pub dsym: Symbol,
    pub epsf: Symbol,
    pub d: Symbol,
    pub occ: Symbol,
    pub dv: Symbol,
}

static HEADS: LazyLock<Heads> = LazyLock::new(|| Heads {
    lor: symbol!("feynkit_renorm::lor"; Real),
    spin: symbol!("feynkit_renorm::spin"; Real),
    adj: symbol!("feynkit_renorm::adj"; Real),
    fund: symbol!("feynkit_renorm::fund"; Real),
    flav: symbol!("feynkit_renorm::flav"; Real),
    g: symbol!("feynkit_renorm::g"; Symmetric, Real),
    gbar: symbol!("feynkit_renorm::gbar"; Symmetric, Real),
    ghat: symbol!("feynkit_renorm::ghat"; Symmetric, Real),
    eps: symbol!("feynkit_renorm::eps"; Antisymmetric, Real),
    p: symbol!("feynkit_renorm::p"; Real),
    sp: symbol!("feynkit_renorm::sp"; Symmetric, Real),
    spbar: symbol!("feynkit_renorm::spbar"; Symmetric, Real),
    sphat: symbol!("feynkit_renorm::sphat"; Symmetric, Real),
    gamma: symbol!("feynkit_renorm::gamma"; Real),
    gammabar: symbol!("feynkit_renorm::gammabar"; Real),
    gammahat: symbol!("feynkit_renorm::gammahat"; Real),
    gamma5: symbol!("feynkit_renorm::gamma5"; Real),
    pl: symbol!("feynkit_renorm::PL"; Real),
    pr: symbol!("feynkit_renorm::PR"; Real),
    delta: symbol!("feynkit_renorm::delta"; Symmetric, Real),
    t: symbol!("feynkit_renorm::T"; Real),
    f: symbol!("feynkit_renorm::f"; Antisymmetric, Real),
    dsym: symbol!("feynkit_renorm::dsym"; Symmetric, Real),
    epsf: symbol!("feynkit_renorm::epsf"; Antisymmetric, Real),
    d: symbol!("feynkit_renorm::d"; Real),
    occ: symbol!("feynkit_renorm::occ"),
    dv: symbol!("feynkit_renorm::dv"),
});

/// The heads of the vocabulary (created on first use).
///
/// # Examples
///
/// See [`Heads`].
///
/// ```
/// assert_eq!(feynkit_renorm::functional::heads().pl.get_stripped_name(), "PL");
/// ```
pub fn heads() -> &'static Heads {
    &HEADS
}

/// The symbol of a field inside `occ(..)`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::field_symbol;
///
/// assert_eq!(field_symbol("Q"), field_symbol("Q"));
/// ```
pub fn field_symbol(name: &str) -> Symbol {
    symbol!(format!("{FIELD_NAMESPACE}::{name}"))
}

/// The symbol of a gauge factor inside `adj(F, n)` and `fund(F, n)`.
///
/// # Examples
///
/// ```
/// assert!(feynkit_renorm::functional::factor_symbol("G").is_real());
/// ```
pub fn factor_symbol(name: &str) -> Symbol {
    symbol!(format!("{FACTOR_NAMESPACE}::{name}"); Real)
}

/// The symbol of a parameter (real ones carry the `Real` attribute and live in
/// [`PARAMETER_NAMESPACE`], complex ones in [`COMPLEX_PARAMETER_NAMESPACE`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::parameter_symbol;
///
/// assert!(parameter_symbol("g_s", true).is_real());
/// assert!(!parameter_symbol("y_u", false).is_real());
/// ```
pub fn parameter_symbol(name: &str, real: bool) -> Symbol {
    if real {
        symbol!(format!("{PARAMETER_NAMESPACE}::{name}"); Real)
    } else {
        symbol!(format!("{COMPLEX_PARAMETER_NAMESPACE}::{name}"))
    }
}

/// Whether a parameter or coupling of the model is real (couplings always are).
fn parameter_is_real(model: &Model, name: &str) -> Result<bool, FunctionalError> {
    if let Some(par) = model.spec().parameters.iter().find(|p| p.name == name) {
        return Ok(par.real);
    }
    if model
        .group()
        .factors()
        .iter()
        .any(|factor| factor.coupling() == name)
    {
        return Ok(true);
    }
    // a symbolic multiplicity (N_g) is a real parameter
    if model.multiplicity().symbol() == Some(name) {
        return Ok(true);
    }
    Err(FunctionalError::UnknownParameter(name.to_owned()))
}

/// The symbol of a parameter or coupling of a model (real unless declared complex).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::parameter;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert!(parameter(&model, "lambda")?.is_real());
/// assert!(parameter(&model, "nothing").is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn parameter(model: &Model, name: &str) -> Result<Symbol, FunctionalError> {
    Ok(parameter_symbol(name, parameter_is_real(model, name)?))
}

/// The coupling symbol `g_r` of a gauge factor.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert_eq!(feynkit_renorm::functional::coupling(&model, "G")?.get_stripped_name(), "g_s");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn coupling(model: &Model, factor: &str) -> Result<Symbol, FunctionalError> {
    let factor = model
        .group()
        .factor(factor)
        .ok_or_else(|| FunctionalError::UnknownParameter(format!("factor {factor}")))?;
    Ok(parameter_symbol(factor.coupling(), true))
}

/// The label number `n` of a space.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::label};
///
/// assert_eq!(label(&Space::Spinor, 2).to_canonical_string(), "feynkit_renorm::{real}::spin(2)");
/// # use symbolica::atom::AtomCore;
/// ```
pub fn label(space: &Space, n: u64) -> Atom {
    let h = heads();
    match space {
        Space::Lorentz => h.lor.call((n,)),
        Space::Spinor => h.spin.call((n,)),
        Space::Flavour { .. } => h.flav.call((n,)),
        Space::Adjoint { factor, .. } => h.adj.call((Atom::var(factor_symbol(factor)), n)),
        Space::Fundamental { factor, .. } => h.fund.call((Atom::var(factor_symbol(factor)), n)),
    }
}

static FRESH: AtomicU64 = AtomicU64::new(FRESH_START);

/// A fresh label of a space: numbers start at [`FRESH_START`] and never repeat
/// in a process.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::fresh};
///
/// assert_ne!(fresh(&Space::Lorentz), fresh(&Space::Lorentz));
/// ```
pub fn fresh(space: &Space) -> Atom {
    label(space, FRESH.fetch_add(1, Ordering::Relaxed))
}

/// A fresh label of the same space as `label` (the same head and factor).
fn fresh_like(label: AtomView) -> Atom {
    let n = FRESH.fetch_add(1, Ordering::Relaxed);
    let AtomView::Fun(fun) = label else {
        unreachable!("labels are functions")
    };
    let mut builder = FunctionBuilder::new(fun.get_symbol());
    let args: Vec<AtomView> = fun.iter().collect();
    for arg in &args[..args.len() - 1] {
        builder = builder.add_arg(*arg);
    }
    builder.add_arg(Atom::num(n as i64)).finish()
}

/// The kind of a label, if `view` is a label.
///
/// # Examples
///
/// See [`LabelKind`].
///
/// ```
/// use feynkit_renorm::functional::{heads, label_kind};
///
/// assert_eq!(label_kind(heads().g.call((1, 2)).as_view()), None);
/// ```
pub fn label_kind(view: AtomView) -> Option<LabelKind> {
    let AtomView::Fun(fun) = view else {
        return None;
    };
    let h = heads();
    let s = fun.get_symbol();
    if s == h.lor {
        Some(LabelKind::Lorentz)
    } else if s == h.spin {
        Some(LabelKind::Spinor)
    } else if s == h.adj {
        Some(LabelKind::Adjoint)
    } else if s == h.fund {
        Some(LabelKind::Fundamental)
    } else if s == h.flav {
        Some(LabelKind::Flavour)
    } else {
        None
    }
}

/// How rule 1 counts a head that carries a Lorentz label ([`lorentz_count`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LorentzCount {
    /// `gamma`, `gammahat`: a hatted (or full) gamma matrix, counted in `h`.
    Gamma,
    /// `g`, `ghat` and `delta` on Lorentz labels (the identity map, the full
    /// metric in the evaluator): with an open index in `h`, contracted inside
    /// the term (a chain, a trace `= d`) or on two derivatives (a full scalar
    /// product) in `t`.
    Metric,
    /// `p(k, mu)`: a full momentum; with an open index in `h`, contracted with a
    /// derivative or with another momentum (a full scalar product) in `t`.
    Momentum,
    /// `gbar`, `gammabar`, `eps`: four-dimensional objects (the Levi-Civita
    /// symbol is four-dimensional in the scheme), never counted.
    FourDimensional,
}

/// The ONE list of the heads that may carry a Lorentz label, with the way rule 1
/// counts each. The evaluator ([`crate::fingerprint`]) refuses a Lorentz label on
/// any head outside it, and the rule-1 counter
/// ([`crate::orders::TermBound::of_atom`]) refuses such a head by name, so that no
/// head is ever read as a Lorentz object by one and left uncounted by the other.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{LorentzCount, heads, lorentz_count};
///
/// assert_eq!(lorentz_count(heads().delta), Some(LorentzCount::Metric));
/// assert_eq!(lorentz_count(heads().gamma5), None);
/// ```
pub fn lorentz_heads() -> Vec<(Symbol, LorentzCount)> {
    let h = heads();
    vec![
        (h.gamma, LorentzCount::Gamma),
        (h.gammahat, LorentzCount::Gamma),
        (h.g, LorentzCount::Metric),
        (h.ghat, LorentzCount::Metric),
        (h.delta, LorentzCount::Metric),
        (h.p, LorentzCount::Momentum),
        (h.gbar, LorentzCount::FourDimensional),
        (h.gammabar, LorentzCount::FourDimensional),
        (h.eps, LorentzCount::FourDimensional),
    ]
}

/// The counting rule of a head that carries a Lorentz label ([`lorentz_heads`]);
/// `None`: the head may not carry one.
pub fn lorentz_count(symbol: Symbol) -> Option<LorentzCount> {
    lorentz_heads()
        .into_iter()
        .find(|(s, _)| *s == symbol)
        .map(|(_, c)| c)
}

/// True if a Lorentz label occurs anywhere inside `view` (arguments of
/// arguments included).
pub fn carries_lorentz_label(view: AtomView) -> bool {
    if label_kind(view) == Some(LabelKind::Lorentz) {
        return true;
    }
    match view {
        AtomView::Fun(f) => f.iter().any(carries_lorentz_label),
        AtomView::Mul(m) => m.iter().any(carries_lorentz_label),
        AtomView::Add(a) => a.iter().any(carries_lorentz_label),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            carries_lorentz_label(b) || carries_lorentz_label(e)
        }
        _ => false,
    }
}

/// The gauge factor of an adjoint or fundamental label.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{label, label_factor}};
///
/// let i = label(&Space::Fundamental { factor: "W".into(), dim: 2 }, 0);
/// assert_eq!(label_factor(i.as_view()).as_deref(), Some("W"));
/// ```
pub fn label_factor(view: AtomView) -> Option<String> {
    match label_kind(view)? {
        LabelKind::Adjoint | LabelKind::Fundamental => {
            let AtomView::Fun(fun) = view else {
                return None;
            };
            match fun.iter().next()? {
                AtomView::Var(var) => Some(var.get_symbol().get_stripped_name().to_owned()),
                _ => None,
            }
        }
        _ => None,
    }
}

/// The number of a label.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{label, label_number}};
///
/// assert_eq!(label_number(label(&Space::Lorentz, 7).as_view()), Some(7));
/// ```
pub fn label_number(view: AtomView) -> Option<u64> {
    label_kind(view)?;
    let AtomView::Fun(fun) = view else {
        return None;
    };
    small_integer(fun.iter().last()?).and_then(|n| u64::try_from(n).ok())
}

/// The space key of a label as the oracle writes it (`lorentz`, `spinor`,
/// `adjoint:F`, `fund:F`, `flavour`): the group marker of the canonical
/// relabelling.
fn label_key(view: AtomView) -> Option<String> {
    Some(match label_kind(view)? {
        LabelKind::Lorentz => "lorentz".to_owned(),
        LabelKind::Spinor => "spinor".to_owned(),
        LabelKind::Flavour => "flavour".to_owned(),
        LabelKind::Adjoint => format!("adjoint:{}", label_factor(view)?),
        LabelKind::Fundamental => format!("fund:{}", label_factor(view)?),
    })
}

/// An integer that fits an `i64`.
pub(crate) fn small_integer(view: AtomView) -> Option<i64> {
    match view {
        AtomView::Num(num) => match num.get_coeff_view() {
            CoefficientView::Natural(n, 1, 0, _) => Some(n),
            _ => None,
        },
        _ => None,
    }
}

/// Every label occurrence of an expression, with multiplicity (`x^2` counts
/// twice), in a deterministic order.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{heads, labels_in};
///
/// let h = heads();
/// let (a, b) = (h.lor.call((0,)), h.lor.call((1,)));
/// let e = h.g.call((&a, &b)) * h.p.call((1, &a));
/// assert_eq!(labels_in(e.as_view()).len(), 3);
/// ```
pub fn labels_in(view: AtomView) -> Vec<Atom> {
    let mut out = Vec::new();
    collect_labels(view, 1, &mut out);
    out
}

fn collect_labels(view: AtomView, times: usize, out: &mut Vec<Atom>) {
    match view {
        AtomView::Fun(fun) => {
            if label_kind(view).is_some() {
                for _ in 0..times {
                    out.push(view.to_owned());
                }
                return;
            }
            for arg in fun.iter() {
                collect_labels(arg, times, out);
            }
        }
        AtomView::Mul(mul) => mul.iter().for_each(|a| collect_labels(a, times, out)),
        AtomView::Add(add) => add.iter().for_each(|a| collect_labels(a, times, out)),
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            let n = small_integer(exp)
                .and_then(|n| usize::try_from(n).ok())
                .unwrap_or(1)
                .max(1);
            collect_labels(base, times * n, out);
        }
        _ => {}
    }
}

/// Labels of a product with their counts, in order of first occurrence.
fn label_counts(view: AtomView) -> Vec<(Atom, usize)> {
    let mut out: Vec<(Atom, usize)> = Vec::new();
    let mut index: HashMap<Atom, usize> = HashMap::new();
    for lab in labels_in(view) {
        match index.get(&lab) {
            Some(&k) => out[k].1 += 1,
            None => {
                index.insert(lab.clone(), out.len());
                out.push((lab, 1));
            }
        }
    }
    out
}

/// Labels that occur exactly once in a product term (its free indices), in
/// first-occurrence order.
///
/// # Examples
///
/// See [`labels_in`].
///
/// ```
/// use feynkit_renorm::functional::{free_labels, heads};
///
/// let h = heads();
/// let (a, b) = (h.lor.call((0,)), h.lor.call((1,)));
/// let e = h.g.call((&a, &b)) * h.p.call((1, &a));
/// assert_eq!(free_labels(e.as_view()), vec![b]);
/// ```
pub fn free_labels(view: AtomView) -> Vec<Atom> {
    label_counts(view)
        .into_iter()
        .filter(|(_, c)| *c == 1)
        .map(|(l, _)| l)
        .collect()
}

/// Simultaneous renaming of labels.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{heads, rename};
///
/// let h = heads();
/// let (a, b) = (h.lor.call((0,)), h.lor.call((1,)));
/// let e = h.p.call((1, &a)) * h.p.call((2, &b));
/// let swapped = rename(&e, &[(a.clone(), b.clone()), (b.clone(), a.clone())]);
/// assert_eq!(swapped, h.p.call((1, &b)) * h.p.call((2, &a)));
/// ```
pub fn rename(expr: &Atom, mapping: &[(Atom, Atom)]) -> Atom {
    let map: HashMap<&Atom, &Atom> = mapping
        .iter()
        .filter(|(a, b)| a != b)
        .map(|(a, b)| (a, b))
        .collect();
    if map.is_empty() {
        return expr.clone();
    }
    expr.replace_map(|view, _, out| {
        if label_kind(view).is_some()
            && let Some(new) = map.get(&view.to_owned())
        {
            **out = (*new).clone();
        }
    })
}

/// The terms of an expanded expression (none for zero).
pub(crate) fn terms(expr: &Atom) -> Vec<AtomView<'_>> {
    match expr.as_view() {
        AtomView::Add(add) => add.iter().collect(),
        AtomView::Num(num) if num.is_zero() => Vec::new(),
        other => vec![other],
    }
}

/// The factors of a product term.
pub(crate) fn factors(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Mul(mul) => mul.iter().collect(),
        other => vec![other],
    }
}

/// Complex conjugate of a coefficient with the Dirac adjoint on spinor heads:
/// `gamma(mu,s,t) -> gamma(mu,t,s)` (also `gammabar`, `gammahat`),
/// `gamma5(s,t) -> -gamma5(t,s)`, `PL(s,t) -> PR(t,s)`, `PR(s,t) -> PL(t,s)`,
/// `T(a,i,j) -> T(a,j,i)` (hermitian generators), then Symbolica's complex
/// conjugation (`i -> -i`; real symbols and the real heads unchanged, other
/// symbols and parameter tensors become `conj(...)`). Together with the field
/// map `Psi -> Psibar` this is `(Psibar M Chi)^dagger = Chibar (gamma0 M^dagger gamma0) Psi`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{conjugate_coefficient, heads};
/// use symbolica::atom::Atom;
///
/// let h = heads();
/// let (s, t) = (h.spin.call((0,)), h.spin.call((1,)));
/// let e = Atom::i() * h.gamma5.call((&s, &t));
/// // (i gamma5)^dagger = -i (-gamma5): the adjoint of i gamma5 is itself
/// assert_eq!(conjugate_coefficient(&e), Atom::i() * h.gamma5.call((&t, &s)));
/// ```
pub fn conjugate_coefficient(expr: &Atom) -> Atom {
    let h = heads();
    let adjoint = expr.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else {
            return;
        };
        let s = fun.get_symbol();
        let args: Vec<AtomView> = fun.iter().collect();
        if (s == h.gamma || s == h.gammabar || s == h.gammahat || s == h.t) && args.len() == 3 {
            // the Dirac adjoint of a gamma matrix, the hermitian conjugate of a generator: transposed
            **out = s.call((args[0], args[2], args[1]));
        } else if s == h.gamma5 && args.len() == 2 {
            **out = -s.call((args[1], args[0]));
        } else if s == h.pl && args.len() == 2 {
            **out = h.pr.call((args[1], args[0]));
        } else if s == h.pr && args.len() == 2 {
            **out = h.pl.call((args[1], args[0]));
        }
    });
    adjoint.conj()
}

/// Absorb full metrics `g` and Kronecker deltas into the heads, field slots
/// and conjugate parameter tensors they contract with (`g(a,a) = d`,
/// `g(a,b)^2 = d`); nothing else is rewritten, so no full metric becomes
/// barred plus hatted.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{absorb, heads};
///
/// let h = heads();
/// let (a, b) = (h.lor.call((0,)), h.lor.call((1,)));
/// let e = h.g.call((&a, &b)) * h.p.call((1, &b)) + h.g.call((&a, &a));
/// assert_eq!(absorb(&e), h.p.call((1, &a)) + h.d);
/// ```
pub fn absorb(expr: &Atom) -> Atom {
    let expanded = expr.expand();
    terms(&expanded)
        .into_iter()
        .map(|t| absorb_term(t))
        .collect::<Vec<_>>()
        .into_iter()
        .sum()
}

/// The factor `parts[j]` of a product term replaced by the factors of `renamed` (its relabelled form) and the
/// factor `parts[k]` (`k != j`) that the relabelling absorbed removed. A relabelled antisymmetric head (`eps`) out
/// of order is Symbolica's signed product `-eps(..)`: its sign becomes a numeric part of its own and the head stays
/// a function that a later step classifies (barred absorption, hatted annihilation); a repeated label gives the
/// part `0`; every other relabelled factor is one factor and takes exactly the old place of `parts[j]`, so the
/// parts are unchanged. After the `n` pieces are spliced in at `j`, an index `k > j` has moved to `k + n - 1`.
/// The one place of this step for `project_term` and `groups::builders` `contract_term`.
pub(crate) fn splice_renamed(parts: &mut Vec<Atom>, j: usize, k: usize, renamed: &Atom) {
    let pieces = unrolled(renamed.as_view());
    let n = pieces.len();
    let _ = parts.splice(j..=j, pieces);
    let _ = parts.remove(if k > j { k + n - 1 } else { k });
}

/// A product term as a list of factors with integer powers expanded.
fn unrolled(view: AtomView) -> Vec<Atom> {
    let mut out = Vec::new();
    for f in factors(view) {
        if let AtomView::Pow(pow) = f {
            let (base, exp) = pow.get_base_exp();
            if let (AtomView::Fun(_), Some(n)) = (base, small_integer(exp))
                && n > 0
            {
                for _ in 0..n {
                    out.push(base.to_owned());
                }
                continue;
            }
        }
        out.push(f.to_owned());
    }
    out
}

fn absorb_term(view: AtomView) -> Atom {
    let h = heads();
    let mut parts = unrolled(view);
    'outer: loop {
        for k in 0..parts.len() {
            let AtomView::Fun(fun) = parts[k].as_view() else {
                continue;
            };
            let s = fun.get_symbol();
            if s != h.g && s != h.delta {
                continue;
            }
            let args: Vec<Atom> = fun.iter().map(|a| a.to_owned()).collect();
            if args.len() != 2 {
                continue;
            }
            if args[0] == args[1] {
                if s == h.g {
                    parts[k] = Atom::var(h.d);
                    continue 'outer;
                }
                continue;
            }
            // the other factor that carries one of the two labels
            for (keep, drop) in [(0, 1), (1, 0)] {
                let target = &args[drop];
                if let Some(j) = (0..parts.len())
                    .find(|&j| j != k && labels_in(parts[j].as_view()).contains(target))
                {
                    if parts[j] == parts[k] {
                        // g(a,b)^2: the second copy holds the same pair
                        parts[k] = if s == h.g {
                            Atom::var(h.d)
                        } else {
                            delta_trace(&args[0])
                        };
                        let _ = parts.remove(j);
                        continue 'outer;
                    }
                    parts[j] = rename(&parts[j], &[(target.clone(), args[keep].clone())]);
                    let _ = parts.remove(k);
                    continue 'outer;
                }
            }
        }
        break;
    }
    Atom::mul_many(parts.iter())
}

/// `delta(a,b) delta(a,b)` of a space: kept as `delta(a,a)` (its trace is a
/// number only in an explicit representation).
fn delta_trace(label: &Atom) -> Atom {
    heads().delta.call((label, label))
}

/// `d_{derivatives} field[slots]`: one Grassmann factor of a monomial.
///
/// `slots` holds one label per index slot of the field (order of
/// [`crate::fields::FieldInfo::slots`]); `derivatives` the Lorentz labels of the
/// partial derivatives acting on the field (their order is irrelevant).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{Occurrence, fresh}};
///
/// let mu = fresh(&Space::Lorentz);
/// let o = Occurrence::new("B", vec![mu.clone()]).with_derivatives(vec![mu]);
/// assert_eq!(o.derivatives.len(), 1);
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Occurrence {
    /// The field.
    pub field: String,
    /// One label per slot.
    pub slots: Vec<Atom>,
    /// The Lorentz labels of the partial derivatives.
    pub derivatives: Vec<Atom>,
}

impl Occurrence {
    /// An occurrence without derivatives.
    ///
    /// # Examples
    ///
    /// ```
    /// let o = feynkit_renorm::functional::Occurrence::new("gh_B", vec![]);
    /// assert!(o.slots.is_empty() && o.derivatives.is_empty());
    /// ```
    pub fn new(field: &str, slots: Vec<Atom>) -> Self {
        Self {
            field: field.to_owned(),
            slots,
            derivatives: Vec::new(),
        }
    }

    /// The same occurrence with these derivative labels.
    ///
    /// # Examples
    ///
    /// See [`Occurrence`].
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Occurrence, fresh}};
    ///
    /// let o = Occurrence::new("gh_B", vec![]).with_derivatives(vec![fresh(&Space::Lorentz)]);
    /// assert_eq!(o.derivatives.len(), 1);
    /// ```
    pub fn with_derivatives(mut self, derivatives: Vec<Atom>) -> Self {
        self.derivatives = derivatives;
        self
    }
}

/// `coefficient * occurrences[0] * occurrences[1] * ...` (ordered Grassmann product).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{Density, Occurrence};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let d = Density::monomial(model.fields(), Atom::num(3), vec![Occurrence::new("gh_B", vec![])])?;
/// let m = &d.monomials()?[0];
/// assert_eq!((m.coefficient.clone(), m.fields()), (Atom::num(3), vec!["gh_B"]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Monomial {
    /// The Grassmann-even coefficient.
    pub coefficient: Atom,
    /// The ordered occurrences.
    pub occurrences: Vec<Occurrence>,
}

impl Monomial {
    /// The fields of the occurrences, in order.
    ///
    /// # Examples
    ///
    /// See [`Monomial`].
    ///
    /// ```
    /// use feynkit_renorm::functional::{Monomial, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let m = Monomial { coefficient: Atom::num(1), occurrences: vec![Occurrence::new("gh_B", vec![])] };
    /// assert_eq!(m.fields(), vec!["gh_B"]);
    /// ```
    pub fn fields(&self) -> Vec<&str> {
        self.occurrences.iter().map(|o| o.field.as_str()).collect()
    }

    /// The same monomial with every slot and derivative label of every
    /// occurrence replaced by a fresh label tied to the old one by `g`
    /// (Lorentz) or `delta` in the coefficient: afterwards no two occurrences
    /// share a label directly, which is the form needed to strip polarisations.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Monomial, Occurrence, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let mu = fresh(&Space::Lorentz);
    /// let m = Monomial { coefficient: Atom::num(1), occurrences: vec![
    ///     Occurrence::new("B", vec![mu.clone()]), Occurrence::new("B", vec![mu.clone()])] };
    /// let s = m.separated();
    /// assert_ne!(s.occurrences[0].slots, s.occurrences[1].slots);
    /// ```
    pub fn separated(&self) -> Monomial {
        let h = heads();
        let mut coefficient = self.coefficient.clone();
        let mut occurrences = Vec::with_capacity(self.occurrences.len());
        for o in &self.occurrences {
            let mut slots = Vec::with_capacity(o.slots.len());
            for lab in &o.slots {
                let new = fresh_like(lab.as_view());
                let tie = if label_kind(lab.as_view()) == Some(LabelKind::Lorentz) {
                    h.g.call((lab, &new))
                } else {
                    h.delta.call((lab, &new))
                };
                coefficient = &coefficient * &tie;
                slots.push(new);
            }
            let mut derivatives = Vec::with_capacity(o.derivatives.len());
            for lab in &o.derivatives {
                let new = fresh_like(lab.as_view());
                coefficient = &coefficient * &h.g.call((lab, &new));
                derivatives.push(new);
            }
            occurrences.push(Occurrence {
                field: o.field.clone(),
                slots,
                derivatives,
            });
        }
        Monomial {
            coefficient,
            occurrences,
        }
    }

    fn encode(&self) -> Atom {
        encode(&self.coefficient, &self.occurrences)
    }
}

/// An external leg of a vertex function: field, the (free) labels of its
/// slots, momentum number `k` (its incoming momentum is `p(k, mu)`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::standard_legs;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let legs = standard_legs(model.fields(), &["Qbar", "Q", "G"])?;
/// assert_eq!((legs[2].field.as_str(), legs[2].momentum, legs[2].labels.len()), ("G", 3, 2));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Leg {
    /// The field.
    pub field: String,
    /// One free label per slot.
    pub labels: Vec<Atom>,
    /// The momentum number.
    pub momentum: usize,
}

/// Legs `names[0], names[1], ...` with momenta `1, 2, ...` and the
/// deterministic labels `space.label(10000 + 10 k + j)` (leg `k`, slot `j`),
/// which never collide with canonical or fresh ones.
///
/// # Examples
///
/// See [`Leg`].
///
/// ```
/// use feynkit_renorm::functional::{label_number, standard_legs};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let legs = standard_legs(model.fields(), &["H", "Hdag"])?;
/// assert_eq!(label_number(legs[1].labels[0].as_view()), Some(10_020));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn standard_legs<S: AsRef<str>>(
    fields: &FieldTable,
    names: &[S],
) -> Result<Vec<Leg>, FunctionalError> {
    names
        .iter()
        .enumerate()
        .map(|(k, name)| {
            let info = fields.field(name.as_ref())?;
            let k = k + 1;
            let labels = info
                .slots
                .iter()
                .enumerate()
                .map(|(j, slot)| label(&slot.space, (10_000 + 10 * k + j) as u64))
                .collect();
            Ok(Leg {
                field: info.name.clone(),
                labels,
                momentum: k,
            })
        })
        .collect()
}

// ------------------------------------------------------------------------------------------- encoding

fn encode(coefficient: &Atom, occurrences: &[Occurrence]) -> Atom {
    let h = heads();
    let mut parts: Vec<Atom> = Vec::with_capacity(1 + 2 * occurrences.len());
    parts.push(coefficient.clone());
    for (pos, o) in occurrences.iter().enumerate() {
        let mut b = FunctionBuilder::new(h.occ)
            .add_arg(Atom::num(pos as i64))
            .add_arg(Atom::var(field_symbol(&o.field)));
        for s in &o.slots {
            b = b.add_arg(s);
        }
        parts.push(b.finish());
        for mu in &o.derivatives {
            parts.push(h.dv.call((pos as i64, mu)));
        }
    }
    Atom::mul_many(parts.iter())
}

fn field_name(view: AtomView) -> Result<String, FunctionalError> {
    match view {
        AtomView::Var(var) => {
            let s = var.get_symbol();
            if s.get_namespace() == FIELD_NAMESPACE {
                Ok(s.get_stripped_name().to_owned())
            } else {
                Err(FunctionalError::NotAMonomial(format!(
                    "field symbol {view}"
                )))
            }
        }
        _ => Err(FunctionalError::NotAMonomial(format!(
            "field symbol {view}"
        ))),
    }
}

/// Decodes one product term `coefficient * occ(..) * dv(..)`.
fn decode(term: AtomView) -> Result<Monomial, FunctionalError> {
    let h = heads();
    let mut coefficient: Vec<AtomView> = Vec::new();
    let mut occs: BTreeMap<usize, (String, Vec<Atom>)> = BTreeMap::new();
    let mut ders: BTreeMap<usize, Vec<Atom>> = BTreeMap::new();
    let bad = || FunctionalError::NotAMonomial(term.to_string());
    for fa in factors(term) {
        match fa {
            AtomView::Fun(fun) if fun.get_symbol() == h.occ => {
                let args: Vec<AtomView> = fun.iter().collect();
                if args.len() < 2 {
                    return Err(bad());
                }
                let pos = small_integer(args[0])
                    .and_then(|n| usize::try_from(n).ok())
                    .ok_or_else(bad)?;
                let field = field_name(args[1])?;
                let slots = args[2..].iter().map(|a| a.to_owned()).collect();
                if occs.insert(pos, (field, slots)).is_some() {
                    return Err(FunctionalError::NotAMonomial(format!(
                        "two occurrences at position {pos} in {term}"
                    )));
                }
            }
            AtomView::Fun(fun) if fun.get_symbol() == h.dv => {
                let args: Vec<AtomView> = fun.iter().collect();
                if args.len() != 2 {
                    return Err(bad());
                }
                let pos = small_integer(args[0])
                    .and_then(|n| usize::try_from(n).ok())
                    .ok_or_else(bad)?;
                ders.entry(pos).or_default().push(args[1].to_owned());
            }
            AtomView::Pow(pow) => {
                let (base, exp) = pow.get_base_exp();
                match base {
                    AtomView::Fun(fun) if fun.get_symbol() == h.dv => {
                        let n = small_integer(exp)
                            .and_then(|n| usize::try_from(n).ok())
                            .ok_or_else(bad)?;
                        let args: Vec<AtomView> = fun.iter().collect();
                        let pos = small_integer(args[0])
                            .and_then(|n| usize::try_from(n).ok())
                            .ok_or_else(bad)?;
                        for _ in 0..n {
                            ders.entry(pos).or_default().push(args[1].to_owned());
                        }
                    }
                    AtomView::Fun(fun) if fun.get_symbol() == h.occ => {
                        return Err(FunctionalError::NotAMonomial(format!(
                            "repeated occurrence in {term}"
                        )));
                    }
                    _ => coefficient.push(fa),
                }
            }
            _ => coefficient.push(fa),
        }
    }
    let n = occs.len();
    if occs.keys().copied().ne(0..n) || ders.keys().any(|&k| k >= n) {
        return Err(FunctionalError::NotAMonomial(format!(
            "occurrence positions are not 0..n-1 in {term}"
        )));
    }
    let occurrences = occs
        .into_iter()
        .map(|(pos, (field, slots))| Occurrence {
            field,
            slots,
            derivatives: ders.remove(&pos).unwrap_or_default(),
        })
        .collect();
    Ok(Monomial {
        coefficient: Atom::mul_many(coefficient),
        occurrences,
    })
}

fn perm_sign(seq: &[usize]) -> i64 {
    let mut odd = false;
    for i in 0..seq.len() {
        for j in i + 1..seq.len() {
            odd ^= seq[i] > seq[j];
        }
    }
    if odd { -1 } else { 1 }
}

/// Grassmann sign of reordering `occs` into `order`.
fn odd_sign(
    fields: &FieldTable,
    occs: &[Occurrence],
    order: &[usize],
) -> Result<i64, FunctionalError> {
    let mut odd = Vec::new();
    for &i in order {
        if fields.field(&occs[i].field)?.odd {
            odd.push(i);
        }
    }
    Ok(perm_sign(&odd))
}

/// Every permutation of `items` (lexicographic in positions).
pub(crate) fn permutations<T: Clone>(items: &[T]) -> Vec<Vec<T>> {
    if items.is_empty() {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for k in 0..items.len() {
        let mut rest = items.to_vec();
        let first = rest.remove(k);
        for mut tail in permutations(&rest) {
            tail.insert(0, first.clone());
            out.push(tail);
        }
    }
    out
}

/// Canonical relabelling of the dummy labels of a single product term: dummies
/// (labels that occur twice) are renamed to the canonical pool
/// `lor(0), lor(1), ...` (per space, skipping numbers used by free labels or
/// `keep`) and canonicalised with Symbolica's `canonize_tensors`, which knows
/// the symmetry of `g`, `delta`, `eps`, `f`, ... Free labels and `keep` are never
/// renamed.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{canonical_relabel, heads};
///
/// let h = heads();
/// let (a, b) = (h.lor.call((7,)), h.lor.call((9,)));
/// let (x, y) = (h.lor.call((0,)), h.lor.call((1,)));
/// let one = h.p.call((1, &a)) * h.p.call((2, &a));
/// let two = h.p.call((1, &b)) * h.p.call((2, &b));
/// assert_eq!(canonical_relabel(&one, &[])?, canonical_relabel(&two, &[])?);
/// # let _ = (x, y);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn canonical_relabel(term: &Atom, keep: &[Atom]) -> Result<Atom, FunctionalError> {
    let counts = label_counts(term.as_view());
    let is_kept = |l: &Atom| keep.contains(l);
    let dummies: Vec<&Atom> = counts
        .iter()
        .filter(|(l, c)| *c >= 2 && !is_kept(l))
        .map(|(l, _)| l)
        .collect();
    if dummies.is_empty() {
        return Ok(term.clone());
    }
    let mut used: HashMap<String, Vec<u64>> = HashMap::new();
    for (l, c) in &counts {
        if *c < 2 || is_kept(l) {
            let key = label_key(l.as_view()).expect("a label");
            used.entry(key)
                .or_default()
                .push(label_number(l.as_view()).unwrap_or(u64::MAX));
        }
    }
    let mut next: HashMap<String, u64> = HashMap::new();
    let mut mapping = Vec::with_capacity(dummies.len());
    let mut pool: Vec<(Atom, String)> = Vec::with_capacity(dummies.len());
    for lab in dummies {
        let key = label_key(lab.as_view()).expect("a label");
        let taken = used.get(&key);
        let counter = next.entry(key.clone()).or_insert(0);
        while taken.is_some_and(|t| t.contains(counter)) {
            *counter += 1;
        }
        let new = with_number(lab.as_view(), *counter);
        *counter += 1;
        mapping.push((lab.clone(), new.clone()));
        pool.push((new, key));
    }
    let renamed = rename(term, &mapping);
    renamed
        .canonize_tensors(pool)
        .map(|c| c.canonical_form)
        .map_err(|e| FunctionalError::Canonical(e.to_string()))
}

fn with_number(label: AtomView, n: u64) -> Atom {
    let AtomView::Fun(fun) = label else {
        unreachable!("labels are functions")
    };
    let args: Vec<AtomView> = fun.iter().collect();
    let mut b = FunctionBuilder::new(fun.get_symbol());
    for a in &args[..args.len() - 1] {
        b = b.add_arg(*a);
    }
    b.add_arg(Atom::num(n as i64)).finish()
}

/// Canonical encoded form of one single-term monomial (`None` if it vanishes by
/// Grassmann antisymmetry).
fn canonical_term(fields: &FieldTable, m: &Monomial) -> Result<Option<Atom>, FunctionalError> {
    let occs = &m.occurrences;
    let mut order_keys = Vec::with_capacity(occs.len());
    for o in occs {
        order_keys.push(
            fields
                .order(&o.field)
                .ok_or_else(|| FunctionalError::Field(FieldError::UnknownField(o.field.clone())))?,
        );
    }
    let mut base: Vec<usize> = (0..occs.len()).collect();
    base.sort_by_key(|&i| order_keys[i]);
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in base {
        match groups.last_mut() {
            Some(g) if occs[g[0]].field == occs[i].field => g.push(i),
            _ => groups.push(vec![i]),
        }
    }
    let choices: Vec<Vec<Vec<usize>>> = groups.iter().map(|g| permutations(g)).collect();
    let mut best: Option<(String, Atom, [bool; 2])> = None;
    let mut counter = vec![0usize; choices.len()];
    loop {
        let order: Vec<usize> = counter
            .iter()
            .enumerate()
            .flat_map(|(g, &c)| choices[g][c].iter().copied())
            .collect();
        let sign = odd_sign(fields, occs, &order)?;
        let ordered: Vec<Occurrence> = order.iter().map(|&i| occs[i].clone()).collect();
        let canon = canonical_relabel(&encode(&m.coefficient, &ordered), &[])?;
        let key = canon.to_canonical_string();
        let slot = usize::from(sign < 0);
        match &mut best {
            Some((k, _, signs)) if *k == key => signs[slot] = true,
            Some((k, _, _)) if *k < key => {}
            _ => {
                let mut signs = [false; 2];
                signs[slot] = true;
                best = Some((key, canon, signs));
            }
        }
        // next combination
        let mut g = 0;
        loop {
            if g == counter.len() {
                let (_, canon, signs) = best.expect("at least one order");
                return Ok(match signs {
                    [true, true] => None,
                    [false, true] => Some(-canon),
                    _ => Some(canon),
                });
            }
            counter[g] += 1;
            if counter[g] < choices[g].len() {
                break;
            }
            counter[g] = 0;
            g += 1;
        }
    }
}

fn normalize(fields: &FieldTable, expr: &Atom) -> Result<Atom, FunctionalError> {
    let expanded = expr.expand();
    let mut out = Vec::new();
    for term in terms(&expanded) {
        if let Some(t) = canonical_term(fields, &decode(term)?)? {
            out.push(t);
        }
    }
    Ok(Atom::add_many(out.iter()))
}

/// Rename every non-free label of each term (except `keep`) to fresh labels.
fn fresh_dummies(expr: &Atom, keep: &[Atom]) -> Atom {
    terms(expr)
        .into_iter()
        .map(|term| {
            let mapping: Vec<(Atom, Atom)> = label_counts(term)
                .into_iter()
                .filter(|(l, c)| *c >= 2 && !keep.contains(l))
                .map(|(l, _)| {
                    let new = fresh_like(l.as_view());
                    (l, new)
                })
                .collect();
            rename(&term.to_owned(), &mapping)
        })
        .collect::<Vec<_>>()
        .iter()
        .sum()
}

// --------------------------------------------------------------------------------------------- Density

/// A sum of monomials (a local field polynomial, possibly with free labels),
/// in canonical form (module documentation). The operations that need the
/// field table take it as an argument; mixing densities of different tables is
/// the caller's error.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{Density, Occurrence};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// let qb = Occurrence::new("Ebar", vec![feynkit_renorm::functional::fresh(&feynkit_renorm::fields::Space::Spinor)]);
/// let w = Occurrence::new("gh_B", vec![]);
/// // two odd factors: exchanging them changes the sign
/// let a = Density::monomial(f, Atom::num(1), vec![qb.clone(), w.clone()])?;
/// let b = Density::monomial(f, Atom::num(1), vec![w, qb])?;
/// assert_eq!(a, -&b);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct Density {
    expr: Atom,
}

impl Density {
    /// The zero density.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::Density::zero().is_zero());
    /// ```
    pub fn zero() -> Self {
        Self { expr: Atom::new() }
    }

    /// The normalised density of an encoded expression
    /// `sum coefficient * occ(pos, field, slots..) * dv(pos, mu)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, field_symbol, heads};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let h = heads();
    /// let e = h.occ.call((1, symbolica::atom::Atom::var(field_symbol("gh_B"))))
    ///     * h.occ.call((0, symbolica::atom::Atom::var(field_symbol("gh_W")).clone(), h.adj.call((symbolica::atom::Atom::var(feynkit_renorm::functional::factor_symbol("W")), 5))));
    /// // canonical order: gh_W before gh_B in the field table? the order of the table decides
    /// assert_eq!(Density::from_expression(model.fields(), &e)?.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_expression(fields: &FieldTable, expr: &Atom) -> Result<Self, FunctionalError> {
        Ok(Self {
            expr: normalize(fields, expr)?,
        })
    }

    /// A density read from a canonical string of the frozen Python oracle
    /// (namespaces `hepkit_renorm*` mapped to `feynkit_renorm*`; the
    /// attributes written in the string must equal those of [`Heads`], which
    /// the parser checks).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::Density;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let text = "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)*hepkit_renorm_param::{real}::gp";
    /// assert_eq!(Density::from_oracle(model.fields(), text)?.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_oracle(fields: &FieldTable, text: &str) -> Result<Self, FunctionalError> {
        let _ = heads();
        let mapped = text
            .replace("hepkit_renorm_field::", &format!("{FIELD_NAMESPACE}::"))
            .replace("hepkit_renorm_param::", &format!("{PARAMETER_NAMESPACE}::"))
            .replace(
                "hepkit_renorm_cparam::",
                &format!("{COMPLEX_PARAMETER_NAMESPACE}::"),
            )
            .replace("hepkit_renorm_factor::", &format!("{FACTOR_NAMESPACE}::"))
            .replace("hepkit_renorm::", &format!("{NAMESPACE}::"));
        let atom = Atom::parse(&mapped, "feynkit_renorm_oracle", ParseSettings::symbolica())
            .map_err(FunctionalError::Parse)?;
        Self::from_expression(fields, &atom)
    }

    /// A single monomial; checks the number of slot labels of every occurrence.
    ///
    /// # Examples
    ///
    /// See [`Density`].
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("Q", vec![])]).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn monomial(
        fields: &FieldTable,
        coefficient: Atom,
        occurrences: Vec<Occurrence>,
    ) -> Result<Self, FunctionalError> {
        Self::from_monomials(
            fields,
            [Monomial {
                coefficient,
                occurrences,
            }],
        )
    }

    /// The sum of monomials; checks the number of slot labels of every occurrence.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Monomial, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let m = Monomial { coefficient: Atom::num(2), occurrences: vec![Occurrence::new("gh_B", vec![])] };
    /// assert_eq!(Density::from_monomials(model.fields(), [m.clone(), m])?.monomials()?[0].coefficient, Atom::num(4));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_monomials(
        fields: &FieldTable,
        monomials: impl IntoIterator<Item = Monomial>,
    ) -> Result<Self, FunctionalError> {
        let mut encoded = Vec::new();
        for m in monomials {
            for o in &m.occurrences {
                let info = fields.field(&o.field)?;
                if o.slots.len() != info.slots.len() {
                    return Err(FunctionalError::SlotCount {
                        field: o.field.clone(),
                        expected: info.slots.len(),
                        got: o.slots.len(),
                    });
                }
            }
            encoded.push(m.encode());
        }
        Self::from_expression(fields, &Atom::add_many(encoded.iter()))
    }

    /// The canonical expression.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::Density::zero().expression().is_zero());
    /// ```
    pub fn expression(&self) -> &Atom {
        &self.expr
    }

    /// The canonical monomials (one term each, canonical occurrence order and labels).
    ///
    /// # Examples
    ///
    /// See [`Monomial`].
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::Density::zero().monomials()?.is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn monomials(&self) -> Result<Vec<Monomial>, FunctionalError> {
        terms(&self.expr).into_iter().map(decode).collect()
    }

    /// The number of monomials.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::functional::Density::zero().len(), 0);
    /// ```
    pub fn len(&self) -> usize {
        terms(&self.expr).len()
    }

    /// Whether the density has no monomial (the same as [`Density::is_zero`]).
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::Density::zero().is_empty());
    /// ```
    pub fn is_empty(&self) -> bool {
        self.is_zero()
    }

    /// Whether the density is zero.
    ///
    /// # Examples
    ///
    /// See [`Density::zero`].
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::Density::default().is_zero());
    /// ```
    pub fn is_zero(&self) -> bool {
        terms(&self.expr).is_empty()
    }

    /// Free labels (the union over the terms), in first-occurrence order.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let mu = fresh(&Space::Lorentz);
    /// let d = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("B", vec![mu.clone()])])?;
    /// assert_eq!(d.free_labels(), vec![mu]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn free_labels(&self) -> Vec<Atom> {
        let mut out: Vec<Atom> = Vec::new();
        for t in terms(&self.expr) {
            for l in free_labels(t) {
                if !out.contains(&l) {
                    out.push(l);
                }
            }
        }
        out
    }

    /// Grassmann parity (`false` even, `true` odd); refuses mixed parities.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let w = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// assert!(w.parity(model.fields())?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn parity(&self, fields: &FieldTable) -> Result<bool, FunctionalError> {
        let mut found: Option<bool> = None;
        for m in self.monomials()? {
            let mut odd = false;
            for o in &m.occurrences {
                odd ^= fields.field(&o.field)?.odd;
            }
            match found {
                Some(f) if f != odd => return Err(FunctionalError::MixedParity),
                _ => found = Some(odd),
            }
        }
        Ok(found.unwrap_or(false))
    }

    /// The leg classes: the field multisets of the monomials, each in canonical
    /// field order, sorted by that order.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let d = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// assert_eq!(d.leg_classes(model.fields())?, vec![vec!["gh_B".to_owned()]]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn leg_classes(&self, fields: &FieldTable) -> Result<Vec<Vec<String>>, FunctionalError> {
        let mut classes: Vec<Vec<String>> = Vec::new();
        for m in self.monomials()? {
            let class: Vec<String> = m.fields().into_iter().map(str::to_owned).collect();
            if !classes.contains(&class) {
                classes.push(class);
            }
        }
        let key = |c: &Vec<String>| -> Vec<usize> {
            c.iter()
                .map(|x| fields.order(x).unwrap_or(usize::MAX))
                .collect()
        };
        classes.sort_by_key(key);
        Ok(classes)
    }

    /// The monomials whose field multiset is that of `class` (in any order).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let d = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// assert!(d.restricted(&["gh_B"])?.len() == 1 && d.restricted(&["gh_W"])?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn restricted<S: AsRef<str>>(&self, class: &[S]) -> Result<Density, FunctionalError> {
        let mut want: Vec<&str> = class.iter().map(|s| s.as_ref()).collect();
        want.sort_unstable();
        let mut kept = Vec::new();
        for t in terms(&self.expr) {
            let m = decode(t)?;
            let mut have = m.fields();
            have.sort_unstable();
            if have == want {
                kept.push(t);
            }
        }
        Ok(Density {
            expr: Atom::add_many(kept),
        })
    }

    /// Multiplication by a Grassmann-even coefficient (a scalar or a tensor
    /// whose labels are contracted with the density's free labels).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let d = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// assert_eq!(d.scale(model.fields(), &Atom::num(-1))?, -&d);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn scale(&self, fields: &FieldTable, c: &Atom) -> Result<Density, FunctionalError> {
        Self::from_expression(fields, &(&self.expr * c))
    }

    /// Graded product `self * other` (occurrences of `self` to the left). Dummy
    /// labels are renamed apart; free labels are shared (and hence contracted
    /// if equal).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let w = Density::monomial(f, Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// // an odd factor squares to zero
    /// assert!(w.product(f, &w)?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn product(
        &self,
        fields: &FieldTable,
        other: &Density,
    ) -> Result<Density, FunctionalError> {
        let left = fresh_dummies(&self.expr, &[]);
        let right = fresh_dummies(&other.expr, &[]);
        let lm: Vec<Monomial> = terms(&left)
            .into_iter()
            .map(decode)
            .collect::<Result<_, _>>()?;
        let rm: Vec<Monomial> = terms(&right)
            .into_iter()
            .map(decode)
            .collect::<Result<_, _>>()?;
        let mut out = Vec::with_capacity(lm.len() * rm.len());
        for a in &lm {
            for b in &rm {
                let mut occs = a.occurrences.clone();
                occs.extend(b.occurrences.iter().cloned());
                out.push(encode(&(&a.coefficient * &b.coefficient), &occs));
            }
        }
        Self::from_expression(fields, &Atom::add_many(out.iter()))
    }

    /// `d_mu` of the density (Leibniz rule over the occurrences).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let mu = fresh(&Space::Lorentz);
    /// let w = Density::monomial(f, Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// let dw = w.total_derivative(f, &mu)?;
    /// assert_eq!(dw.monomials()?[0].occurrences[0].derivatives, vec![mu]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn total_derivative(
        &self,
        fields: &FieldTable,
        mu: &Atom,
    ) -> Result<Density, FunctionalError> {
        let mut out = Vec::new();
        for m in self.monomials()? {
            for k in 0..m.occurrences.len() {
                let mut occs = m.occurrences.clone();
                occs[k].derivatives.push(mu.clone());
                out.push(encode(&m.coefficient, &occs));
            }
        }
        Self::from_expression(fields, &Atom::add_many(out.iter()))
    }

    /// Simultaneous renaming of (free) labels.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    /// let d = Density::monomial(model.fields(), Atom::num(1), vec![Occurrence::new("B", vec![mu.clone()])])?;
    /// assert_eq!(d.rename(model.fields(), &[(mu, nu.clone())])?.free_labels(), vec![nu]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn rename(
        &self,
        fields: &FieldTable,
        mapping: &[(Atom, Atom)],
    ) -> Result<Density, FunctionalError> {
        Self::from_expression(fields, &rename(&self.expr, mapping))
    }

    /// Apply `f` to every coefficient (e.g. a substitution of parameters).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let d = Density::monomial(model.fields(), Atom::num(2), vec![Occurrence::new("gh_B", vec![])])?;
    /// let z = d.map_coefficients(model.fields(), |c| c - Atom::num(2))?;
    /// assert!(z.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn map_coefficients(
        &self,
        fields: &FieldTable,
        f: impl Fn(&Atom) -> Atom,
    ) -> Result<Density, FunctionalError> {
        let mut out = Vec::new();
        for m in self.monomials()? {
            out.push(encode(&f(&m.coefficient), &m.occurrences));
        }
        Self::from_expression(fields, &Atom::add_many(out.iter()))
    }

    /// The density with its full metrics and Kronecker deltas absorbed into the
    /// heads and field slots they contract with ([`absorb`]); nothing else is
    /// rewritten (no full metric becomes barred plus hatted).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh, heads}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// let (x, y) = (fresh(&w), fresh(&w));
    /// let d = Density::monomial(f, heads().delta.call((&x, &y)),
    ///     vec![Occurrence::new("Hdag", vec![x.clone()]), Occurrence::new("H", vec![y])])?;
    /// let plain = Density::monomial(f, symbolica::atom::Atom::num(1),
    ///     vec![Occurrence::new("Hdag", vec![x.clone()]), Occurrence::new("H", vec![x])])?;
    /// assert_eq!(d.absorbed(f)?, plain);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn absorbed(&self, fields: &FieldTable) -> Result<Density, FunctionalError> {
        Self::from_expression(fields, &absorb(&self.expr))
    }

    /// Hermitian conjugate: occurrences reversed and conjugated
    /// (`X^dagger = conj_sign * conjugate`), coefficient by
    /// [`conjugate_coefficient`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Occurrence};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let d = Density::monomial(f, Atom::i(), vec![Occurrence::new("gh_B", vec![])])?;
    /// assert_eq!(d.conjugate(f)?, -&d); // omega^dagger = omega, i -> -i
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn conjugate(&self, fields: &FieldTable) -> Result<Density, FunctionalError> {
        let mut out = Vec::new();
        for m in self.monomials()? {
            let mut sign = 1;
            let mut occs = Vec::with_capacity(m.occurrences.len());
            for o in m.occurrences.iter().rev() {
                let info = fields.field(&o.field)?;
                sign *= info.conj_sign;
                occs.push(Occurrence {
                    field: info.conjugate.clone(),
                    slots: o.slots.clone(),
                    derivatives: o.derivatives.clone(),
                });
            }
            let c = conjugate_coefficient(&m.coefficient) * Atom::num(i64::from(sign));
            out.push(encode(&c, &occs));
        }
        Self::from_expression(fields, &Atom::add_many(out.iter()))
    }

    /// The explicit BMHV split: every Lorentz index of a field slot or
    /// derivative is written as the sum of its barred and hatted parts,
    /// `X_mu = (gbar + ghat)_mu^nu X_nu`; every full `g`, `gamma` and `sp` of the
    /// coefficients as barred plus hatted; then the projector algebra is applied
    /// (`gbar.ghat = 0`, `gbar.gbar = gbar`, `gbar(mu,mu) = 4`,
    /// `ghat(mu,mu) = d - 4`, `gammabar.ghat = 0`, `eps.ghat = 0`, ...).
    /// Afterwards every Lorentz label of a field or derivative is attached to a
    /// `gbar` or a `ghat`, and no full metric or full gamma matrix is left.
    /// This is the only operation of the module that rewrites a full object;
    /// its value is the value of the density (fingerprints).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh, heads}};
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    /// let h = heads();
    /// let d = Density::monomial(f, h.g.call((&mu, &nu)),
    ///     vec![Occurrence::new("B", vec![mu]), Occurrence::new("B", vec![nu])])?;
    /// let split = d.split_lorentz(f)?;
    /// assert_eq!(split.len(), 2); // B.gbar.B + B.ghat.B
    /// assert!(!split.expression().to_canonical_string().contains("::g("));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn split_lorentz(&self, fields: &FieldTable) -> Result<Density, FunctionalError> {
        let h = heads();
        let mut out = Vec::new();
        for m in self.monomials()? {
            let mut coefficient = split_full_heads(&m.coefficient);
            let mut occs = Vec::with_capacity(m.occurrences.len());
            for o in &m.occurrences {
                let mut slots = Vec::with_capacity(o.slots.len());
                for lab in &o.slots {
                    if label_kind(lab.as_view()) == Some(LabelKind::Lorentz) {
                        let nu = fresh(&Space::Lorentz);
                        coefficient *= h.gbar.call((lab, &nu)) + h.ghat.call((lab, &nu));
                        slots.push(nu);
                    } else {
                        slots.push(lab.clone());
                    }
                }
                let mut derivatives = Vec::with_capacity(o.derivatives.len());
                for lab in &o.derivatives {
                    let nu = fresh(&Space::Lorentz);
                    coefficient *= h.gbar.call((lab, &nu)) + h.ghat.call((lab, &nu));
                    derivatives.push(nu);
                }
                occs.push(Occurrence {
                    field: o.field.clone(),
                    slots,
                    derivatives,
                });
            }
            let expanded = encode(&coefficient, &occs).expand();
            for t in terms(&expanded) {
                out.push(project_term(t));
            }
        }
        Self::from_expression(fields, &Atom::add_many(out.iter()))
    }

    /// Physical projection `P` (report eq:Pproj): after
    /// [`Density::split_lorentz`], the terms without a hatted object (`ghat`,
    /// `gammahat`, `sphat`). Closed hatted traces have been evaluated
    /// (`ghat(mu,mu) = d - 4`) before the projection.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh, heads}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let mu = fresh(&Space::Lorentz);
    /// let d = Density::monomial(f, Atom::num(1), vec![
    ///     Occurrence::new("B", vec![mu.clone()]), Occurrence::new("B", vec![mu])])?;
    /// assert_eq!(&d.physical(f)? + &d.evanescent(f)?, d.split_lorentz(f)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn physical(&self, fields: &FieldTable) -> Result<Density, FunctionalError> {
        self.project(fields, false)
    }

    /// Evanescent part `E = 1 - P` (see [`Density::physical`]).
    ///
    /// # Examples
    ///
    /// See [`Density::physical`].
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let mu = fresh(&Space::Lorentz);
    /// let d = Density::monomial(f, Atom::num(1), vec![Occurrence::new("B", vec![mu.clone()]).with_derivatives(vec![mu])])?;
    /// assert_eq!(d.evanescent(f)?.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn evanescent(&self, fields: &FieldTable) -> Result<Density, FunctionalError> {
        self.project(fields, true)
    }

    /// `P` followed by `d -> 4`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, Occurrence, fresh, heads}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    /// let h = heads();
    /// // ghat(mu, nu) g(mu, nu) H^dag H: physical (d - 4) H^dag H, zero at d = 4
    /// let t = Density::monomial(f, h.ghat.call((&mu, &nu)) * h.g.call((&mu, &nu)),
    ///     vec![Occurrence::new("Hdag", vec![fresh(&Space::Fundamental { factor: "W".into(), dim: 2 })]),
    ///          Occurrence::new("H", vec![fresh(&Space::Fundamental { factor: "W".into(), dim: 2 })])])?;
    /// assert!(t.four_dimensional_limit(f)?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn four_dimensional_limit(&self, fields: &FieldTable) -> Result<Density, FunctionalError> {
        let d = heads().d;
        self.physical(fields)?.map_coefficients(fields, |c| {
            c.replace_map(|view, _, out| {
                if let AtomView::Var(var) = view
                    && var.get_symbol() == d
                {
                    **out = Atom::num(4);
                }
            })
        })
    }

    fn project(&self, fields: &FieldTable, keep_hat: bool) -> Result<Density, FunctionalError> {
        let split = self.split_lorentz(fields)?;
        let kept: Vec<AtomView> = terms(&split.expr)
            .into_iter()
            .filter(|t| is_evanescent(*t) == keep_hat)
            .collect();
        Ok(Density {
            expr: Atom::add_many(kept),
        })
    }
}

impl Add for &Density {
    type Output = Density;

    fn add(self, other: &Density) -> Density {
        Density {
            expr: (&self.expr + &other.expr).expand(),
        }
    }
}

impl Sub for &Density {
    type Output = Density;

    fn sub(self, other: &Density) -> Density {
        Density {
            expr: (&self.expr - &other.expr).expand(),
        }
    }
}

impl Neg for &Density {
    type Output = Density;

    fn neg(self) -> Density {
        Density {
            expr: (-&self.expr).expand(),
        }
    }
}

/// True if a term contains a hatted object (`ghat`, `gammahat`, `sphat`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::functional::{heads, is_evanescent};
///
/// let h = heads();
/// assert!(is_evanescent(h.sphat.call((1, 1)).as_view()));
/// assert!(!is_evanescent(h.spbar.call((1, 1)).as_view()));
/// ```
pub fn is_evanescent(view: AtomView) -> bool {
    let h = heads();
    let mut found = false;
    view.visitor(&mut |a| {
        if let AtomView::Fun(fun) = a {
            let s = fun.get_symbol();
            if s == h.ghat || s == h.gammahat || s == h.sphat {
                found = true;
            }
        }
        !found
    });
    found
}

/// Every full `g`, `gamma` and `sp` written as barred plus hatted.
fn split_full_heads(expr: &Atom) -> Atom {
    let h = heads();
    expr.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else {
            return;
        };
        let s = fun.get_symbol();
        let args: Vec<AtomView> = fun.iter().collect();
        if s == h.g && args.len() == 2 {
            **out = h.gbar.call((args[0], args[1])) + h.ghat.call((args[0], args[1]));
        } else if s == h.gamma && args.len() == 3 {
            **out = h.gammabar.call((args[0], args[1], args[2]))
                + h.gammahat.call((args[0], args[1], args[2]));
        } else if s == h.sp && args.len() == 2 {
            **out = h.spbar.call((args[0], args[1])) + h.sphat.call((args[0], args[1]));
        }
    })
    .expand()
}

/// The subspace of a Lorentz slot after the split.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Sub4 {
    Bar,
    Hat,
    Full,
}

/// The subspace of the Lorentz slots of a factor.
fn slot_types(view: AtomView) -> Option<Sub4> {
    let h = heads();
    let AtomView::Fun(fun) = view else {
        return None;
    };
    let s = fun.get_symbol();
    Some(if s == h.gbar || s == h.gammabar || s == h.eps {
        Sub4::Bar
    } else if s == h.ghat || s == h.gammahat {
        Sub4::Hat
    } else {
        Sub4::Full
    })
}

/// The projector algebra on one product term of the split form (see
/// [`Density::split_lorentz`]); returns zero when a barred and a hatted slot are
/// contracted.
fn project_term(view: AtomView) -> Atom {
    let h = heads();
    let mut parts = unrolled(view);
    'outer: loop {
        for k in 0..parts.len() {
            let AtomView::Fun(fun) = parts[k].as_view() else {
                continue;
            };
            let s = fun.get_symbol();
            if s != h.gbar && s != h.ghat {
                continue;
            }
            let ty = if s == h.gbar { Sub4::Bar } else { Sub4::Hat };
            let args: Vec<Atom> = fun.iter().map(|a| a.to_owned()).collect();
            if args[0] == args[1] {
                parts[k] = if ty == Sub4::Bar {
                    Atom::num(4)
                } else {
                    Atom::var(h.d) - Atom::num(4)
                };
                continue 'outer;
            }
            for (keep, drop) in [(0usize, 1usize), (1, 0)] {
                let target = &args[drop];
                let Some(j) = (0..parts.len())
                    .find(|&j| j != k && labels_in(parts[j].as_view()).contains(target))
                else {
                    continue;
                };
                if parts[j] == parts[k] {
                    // P(a,b)^2: the trace of the projector
                    parts[k] = if ty == Sub4::Bar {
                        Atom::num(4)
                    } else {
                        Atom::var(h.d) - Atom::num(4)
                    };
                    let _ = parts.remove(j);
                    continue 'outer;
                }
                match slot_types(parts[j].as_view()) {
                    Some(other) if other == ty => {
                        // the renamed factor split into its factors ([`splice_renamed`]): an antisymmetric head
                        // (`eps`) relabelled out of order is canonicalised to `-eps(..)`, a product; its sign
                        // becomes a numeric part of its own and the head stays a function that `slot_types`
                        // classifies (barred), so a later projector on it is absorbed or annihilates it
                        let renamed = rename(&parts[j], &[(target.clone(), args[keep].clone())]);
                        splice_renamed(&mut parts, j, k, &renamed);
                        continue 'outer;
                    }
                    Some(Sub4::Full) | None => {}
                    Some(_) => return Atom::new(),
                }
            }
        }
        if barred_meets_hatted(&parts) {
            return Atom::new();
        }
        // two full momenta: the scalar product, split
        break;
    }
    Atom::mul_many(parts.iter())
}

/// Whether two factors of a product term contract a barred Lorentz slot (`gbar`, `gammabar`, `eps`) with a hatted one
/// (`ghat`, `gammahat`) directly. The four-dimensional and the evanescent subspaces are orthogonal, so such a term
/// vanishes, whatever the order of its factors and the names of its dummies. The last step of the projector algebra
/// ([`project_term`]) and of the model's simplifier (`groups::builders` `contract_term`): after the projectors are
/// absorbed, a barred tensor met by a hatted gamma only through a dummy is caught here.
pub(crate) fn barred_meets_hatted(parts: &[Atom]) -> bool {
    let typed: Vec<(Sub4, Vec<Atom>)> = parts
        .iter()
        .filter_map(|p| match slot_types(p.as_view()) {
            Some(t @ (Sub4::Bar | Sub4::Hat)) => Some((t, lorentz_labels(p.as_view()))),
            _ => None,
        })
        .collect();
    typed.iter().enumerate().any(|(k, (tk, lk))| {
        typed[k + 1..]
            .iter()
            .any(|(tj, lj)| tj != tk && lk.iter().any(|l| lj.contains(l)))
    })
}

fn lorentz_labels(view: AtomView) -> Vec<Atom> {
    labels_in(view)
        .into_iter()
        .filter(|l| label_kind(l.as_view()) == Some(LabelKind::Lorentz))
        .collect()
}

// ---------------------------------------------------------------------------------------- LocalFunctional

/// `int d^d x` of a density without free labels.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{Density, LocalFunctional, Occurrence, fresh}};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// let mu = fresh(&Space::Lorentz);
/// let free = Density::monomial(f, Atom::num(1), vec![Occurrence::new("B", vec![mu.clone()])])?;
/// assert!(LocalFunctional::integrate(free).is_err());
/// let closed = Density::monomial(f, Atom::num(1), vec![Occurrence::new("B", vec![mu.clone()]).with_derivatives(vec![mu])])?;
/// assert_eq!(LocalFunctional::integrate(closed)?.density().len(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct LocalFunctional {
    density: Density,
}

impl LocalFunctional {
    /// `int d^d x density`; refuses free labels.
    ///
    /// # Examples
    ///
    /// See [`LocalFunctional`].
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, LocalFunctional};
    ///
    /// assert!(LocalFunctional::integrate(Density::zero())?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn integrate(density: Density) -> Result<Self, FunctionalError> {
        let free = density.free_labels();
        if !free.is_empty() {
            return Err(FunctionalError::FreeLabels(
                free.iter()
                    .map(|l| l.to_string())
                    .collect::<Vec<_>>()
                    .join(", "),
            ));
        }
        Ok(Self { density })
    }

    /// A functional read from a canonical string of the frozen Python oracle
    /// ([`Density::from_oracle`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::LocalFunctional;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let text = "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)";
    /// assert_eq!(LocalFunctional::from_oracle(model.fields(), text)?.leg_classes(model.fields())?.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_oracle(fields: &FieldTable, text: &str) -> Result<Self, FunctionalError> {
        Self::integrate(Density::from_oracle(fields, text)?)
    }

    /// A functional from its canonical text in the crate's OWN namespaces (`feynkit_renorm*`, the native store format):
    /// a text in the oracle's namespaces is refused, never mapped.
    ///
    /// # Errors
    ///
    /// [`FunctionalError::Parse`] for a text with an oracle namespace (`hepkit_renorm*`); as [`Self::from_oracle`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::LocalFunctional;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let text = "feynkit_renorm::{}::occ(0,feynkit_renorm_field::{}::gh_B)";
    /// assert_eq!(LocalFunctional::from_native(model.fields(), text)?.leg_classes(model.fields())?.len(), 1);
    /// assert!(LocalFunctional::from_native(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)").is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_native(fields: &FieldTable, text: &str) -> Result<Self, FunctionalError> {
        if text.contains("hepkit_renorm") {
            return Err(FunctionalError::Parse(format!(
                "a native text holds an oracle namespace (hepkit_renorm*): refused, never mapped: {}",
                text.chars().take(120).collect::<String>()
            )));
        }
        // the oracle's mapping leaves a text without an oracle namespace unchanged: one parser for both
        Self::from_oracle(fields, text)
    }

    /// The integrand.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::LocalFunctional::default().density().is_zero());
    /// ```
    pub fn density(&self) -> &Density {
        &self.density
    }

    /// Whether the functional has no monomial.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::functional::LocalFunctional::default().is_zero());
    /// ```
    pub fn is_zero(&self) -> bool {
        self.density.is_zero()
    }

    /// The leg classes of the functional ([`Density::leg_classes`]).
    ///
    /// # Examples
    ///
    /// See [`LocalFunctional::from_oracle`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(feynkit_renorm::functional::LocalFunctional::default().leg_classes(model.fields())?.is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn leg_classes(&self, fields: &FieldTable) -> Result<Vec<Vec<String>>, FunctionalError> {
        self.density.leg_classes(fields)
    }

    /// The functional split by field content: `{sorted field names: functional
    /// of those monomials}`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::LocalFunctional;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let text = "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)";
    /// let parts = LocalFunctional::from_oracle(model.fields(), text)?.by_class()?;
    /// assert!(parts.contains_key(&vec!["gh_B".to_owned()]));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn by_class(&self) -> Result<BTreeMap<Vec<String>, LocalFunctional>, FunctionalError> {
        let mut groups: BTreeMap<Vec<String>, Vec<AtomView>> = BTreeMap::new();
        for t in terms(&self.density.expr) {
            let m = decode(t)?;
            let mut key: Vec<String> = m.fields().into_iter().map(str::to_owned).collect();
            key.sort();
            groups.entry(key).or_default().push(t);
        }
        Ok(groups
            .into_iter()
            .map(|(k, ts)| {
                (
                    k,
                    LocalFunctional {
                        density: Density {
                            expr: Atom::add_many(ts),
                        },
                    },
                )
            })
            .collect())
    }

    /// `dL F / d field(x)` ([`Side::Left`]) or `dR F / d field(x)`
    /// ([`Side::Right`]); the result carries the free `labels` in the slots of
    /// `field`. Euler-Lagrange: `(-1)^r d_{mu_1..mu_r}` acts on the rest.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, LocalFunctional, Occurrence, Side, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let s = fresh(&Space::Spinor);
    /// let ee = LocalFunctional::integrate(Density::monomial(f, Atom::num(1), vec![
    ///     Occurrence::new("Ebar", vec![s.clone()]), Occurrence::new("E", vec![s])])?)?;
    /// let t = fresh(&Space::Spinor);
    /// let left = ee.functional_derivative(f, "E", &[t.clone()], Side::Left)?;
    /// let right = ee.functional_derivative(f, "E", &[t], Side::Right)?;
    /// assert_eq!(left, -&right); // odd field, even functional
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn functional_derivative(
        &self,
        fields: &FieldTable,
        field: &str,
        labels: &[Atom],
        side: Side,
    ) -> Result<Density, FunctionalError> {
        let info = fields.field(field)?;
        if labels.len() != info.slots.len() {
            return Err(FunctionalError::SlotCount {
                field: field.to_owned(),
                expected: info.slots.len(),
                got: labels.len(),
            });
        }
        let expr = fresh_dummies(&self.density.expr, &[]);
        let mut result = Density::zero();
        for term in terms(&expr) {
            let m = decode(term)?.separated();
            let occs = &m.occurrences;
            for (k, o) in occs.iter().enumerate() {
                if o.field != field {
                    continue;
                }
                let others = match side {
                    Side::Left => &occs[..k],
                    Side::Right => &occs[k + 1..],
                };
                let mut n_odd = 0;
                for x in others {
                    n_odd += usize::from(fields.field(&x.field)?.odd);
                }
                let mut sign: i64 = if info.odd && n_odd % 2 == 1 { -1 } else { 1 };
                let mut rest_occs = occs[..k].to_vec();
                rest_occs.extend(occs[k + 1..].iter().cloned());
                let mapping: Vec<(Atom, Atom)> = o
                    .slots
                    .iter()
                    .cloned()
                    .zip(labels.iter().cloned())
                    .collect();
                let rest = rename(&encode(&m.coefficient, &rest_occs), &mapping);
                let mut piece = Density::from_expression(fields, &absorb(&rest))?;
                for mu in &o.derivatives {
                    piece = piece.total_derivative(fields, mu)?;
                }
                if o.derivatives.len() % 2 == 1 {
                    sign = -sign;
                }
                result = &result + &piece.scale(fields, &Atom::num(sign))?;
            }
        }
        Ok(result)
    }

    /// Move all derivatives off the first occurrence of `field` in every
    /// monomial: `int (d_mu X) R = - int X d_mu R`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, LocalFunctional, Occurrence, fresh}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let mu = fresh(&Space::Lorentz);
    /// let k = LocalFunctional::integrate(Density::monomial(f, Atom::num(1), vec![
    ///     Occurrence::new("B", vec![mu.clone()]).with_derivatives(vec![mu.clone()]), Occurrence::new("gh_B", vec![])])?)?;
    /// let moved = k.integrate_by_parts(f, "B")?;
    /// assert!(moved.density().monomials()?.iter().all(|m| m.occurrences.iter()
    ///     .all(|o| o.field != "B" || o.derivatives.is_empty())));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn integrate_by_parts(
        &self,
        fields: &FieldTable,
        field: &str,
    ) -> Result<LocalFunctional, FunctionalError> {
        let mut current = self.clone();
        loop {
            let mut out = Vec::new();
            let mut changed = false;
            for m in current.density.monomials()? {
                let k = m.occurrences.iter().position(|o| o.field == field);
                let Some(k) = k.filter(|&k| !m.occurrences[k].derivatives.is_empty()) else {
                    out.push(m.encode());
                    continue;
                };
                changed = true;
                let o = &m.occurrences[k];
                let mu = o.derivatives[0].clone();
                let keep = o.derivatives[1..].to_vec();
                for j in 0..m.occurrences.len() {
                    if j == k {
                        continue;
                    }
                    let mut occs = m.occurrences.clone();
                    occs[k].derivatives = keep.clone();
                    occs[j].derivatives.push(mu.clone());
                    out.push(-encode(&m.coefficient, &occs));
                }
            }
            current = LocalFunctional::integrate(Density::from_expression(
                fields,
                &Atom::add_many(out.iter()),
            )?)?;
            if !changed {
                return Ok(current);
            }
        }
    }

    /// Vertex function `V(legs)` (module documentation; Feynman rule `i V`):
    /// the sum over the assignments of the occurrences to the legs, with the
    /// Grassmann sign of the odd legs and `-i p(k, mu)` per derivative. With
    /// `momentum_conservation` the momentum of the last leg is eliminated,
    /// `p_last = -sum(other p)`. Metrics and deltas are absorbed; nothing else
    /// is simplified.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, LocalFunctional, Occurrence, fresh, standard_legs}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    /// let ee = LocalFunctional::integrate(Density::monomial(f, feynkit_renorm::functional::heads().delta.call((&s, &t)), vec![
    ///     Occurrence::new("Ebar", vec![s]), Occurrence::new("E", vec![t])])?)?;
    /// let legs = standard_legs(f, &["Ebar", "E"])?;
    /// let swapped = vec![legs[1].clone(), legs[0].clone()];
    /// // exchanging two odd legs flips the sign
    /// assert_eq!(ee.vertex_function(f, &legs, false)?, -ee.vertex_function(f, &swapped, false)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn vertex_function(
        &self,
        fields: &FieldTable,
        legs: &[Leg],
        momentum_conservation: bool,
    ) -> Result<Atom, FunctionalError> {
        let h = heads();
        let mut want: Vec<&str> = legs.iter().map(|l| l.field.as_str()).collect();
        want.sort_unstable();
        let expr = fresh_dummies(&self.density.expr, &[]);
        let mut out = Vec::new();
        for term in terms(&expr) {
            let m = decode(term)?.separated();
            let mut have = m.fields();
            have.sort_unstable();
            if have != want {
                continue;
            }
            for assign in assignments(&m.occurrences, legs) {
                let mut odd_legs = Vec::new();
                for (i, o) in m.occurrences.iter().enumerate() {
                    if fields.field(&o.field)?.odd {
                        odd_legs.push(assign[i]);
                    }
                }
                let mut factor = Atom::num(perm_sign(&odd_legs));
                let mut mapping = Vec::new();
                for (i, o) in m.occurrences.iter().enumerate() {
                    let leg = &legs[assign[i]];
                    mapping.extend(o.slots.iter().cloned().zip(leg.labels.iter().cloned()));
                    for mu in &o.derivatives {
                        factor = factor * (-Atom::i()) * h.p.call((leg.momentum as i64, mu));
                    }
                }
                out.push(rename(&m.coefficient, &mapping) * factor);
            }
        }
        let mut total = Atom::add_many(out.iter());
        if momentum_conservation && let Some(last) = legs.last() {
            let others: Vec<usize> = legs[..legs.len() - 1].iter().map(|l| l.momentum).collect();
            let last = last.momentum as i64;
            total = total.replace_map(|view, _, out| {
                let AtomView::Fun(fun) = view else {
                    return;
                };
                if fun.get_symbol() != h.p {
                    return;
                }
                let args: Vec<AtomView> = fun.iter().collect();
                if args.len() == 2 && small_integer(args[0]) == Some(last) {
                    let sum: Atom = others
                        .iter()
                        .map(|&k| h.p.call((k as i64, args[1])))
                        .collect::<Vec<_>>()
                        .iter()
                        .sum();
                    **out = -sum;
                }
            });
        }
        Ok(absorb(&total))
    }
}

/// Every way to give the occurrences the legs of the class: for every
/// occurrence, the index of its leg (the legs of one field are permuted among
/// its occurrences). The occurrences must have the fields of the legs.
pub(crate) fn assignments(occurrences: &[Occurrence], legs: &[Leg]) -> Vec<Vec<usize>> {
    let mut groups: Vec<(&str, Vec<usize>, Vec<usize>)> = Vec::new();
    for (j, leg) in legs.iter().enumerate() {
        match groups.iter_mut().find(|(f, _, _)| *f == leg.field) {
            Some((_, _, ls)) => ls.push(j),
            None => groups.push((leg.field.as_str(), Vec::new(), vec![j])),
        }
    }
    for (i, o) in occurrences.iter().enumerate() {
        if let Some(g) = groups.iter_mut().find(|(f, _, _)| *f == o.field) {
            g.1.push(i);
        }
    }
    let mut out = vec![vec![0usize; occurrences.len()]];
    for (_, occs, ls) in &groups {
        let mut next = Vec::new();
        for base in &out {
            for perm in permutations(ls) {
                let mut extended = base.clone();
                for (o, l) in occs.iter().zip(perm) {
                    extended[*o] = l;
                }
                next.push(extended);
            }
        }
        out = next;
    }
    out
}

/// The side of a functional derivative.
///
/// # Examples
///
/// See [`LocalFunctional::functional_derivative`].
///
/// ```
/// assert_ne!(feynkit_renorm::functional::Side::Left, feynkit_renorm::functional::Side::Right);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Side {
    /// `F[X + dX] = F + int dX dL F/dX`.
    Left,
    /// `F[X + dX] = F + int (dR F/dX) dX`.
    Right,
}

// ---------------------------------------------------------------------------------------- derivations

/// The image `delta Phi` of a field under a derivation: a density whose free
/// labels are `labels`, one per slot of `Phi` (they are replaced by the slot
/// labels of each occurrence).
///
/// # Examples
///
/// See [`Derivation`].
///
/// ```
/// use feynkit_renorm::functional::{Density, FieldImage};
///
/// let image = FieldImage { labels: vec![], density: Density::zero() };
/// assert!(image.density.is_zero());
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FieldImage {
    /// The free labels standing for the slots of the field.
    pub labels: Vec<Atom>,
    /// The image.
    pub density: Density,
}

/// A graded derivation of parity `parity` acting from the left (module
/// documentation), defined by its images on fields; fields without an image
/// are annihilated. It commutes with partial derivatives.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
/// use feynkit_renorm::functional::{Density, Derivation, FieldImage, Occurrence};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// // s B_mu = d_mu omega (abelian), here without the index: s gh_B = 0, s b_B = 0
/// let w = Density::monomial(f, Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
/// let s = Derivation { parity: true, images: BTreeMap::from([("agh_B".to_owned(),
///     FieldImage { labels: vec![], density: Density::monomial(f, Atom::num(1), vec![Occurrence::new("b_B", vec![])])? })]) };
/// let wbar_w = Density::monomial(f, Atom::num(1), vec![Occurrence::new("agh_B", vec![]), Occurrence::new("gh_B", vec![])])?;
/// assert_eq!(s.apply(f, &wbar_w)?, Density::monomial(f, Atom::num(1), vec![Occurrence::new("b_B", vec![]), Occurrence::new("gh_B", vec![])])?);
/// # let _ = w;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Derivation {
    /// The Grassmann parity (`true`: odd).
    pub parity: bool,
    /// The images of the fields.
    pub images: BTreeMap<String, FieldImage>,
}

impl Derivation {
    /// Applies the derivation (acting from the left); refuses an image of the
    /// wrong parity.
    ///
    /// # Examples
    ///
    /// See [`Derivation`].
    ///
    /// ```
    /// use feynkit_renorm::functional::{Density, Derivation};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(Derivation::default().apply(model.fields(), &Density::zero())?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn apply(&self, fields: &FieldTable, d: &Density) -> Result<Density, FunctionalError> {
        for (name, img) in &self.images {
            if !img.density.is_zero()
                && img.density.parity(fields)? != (fields.field(name)?.odd ^ self.parity)
            {
                return Err(FunctionalError::WrongParity(name.clone()));
            }
        }
        let expr = fresh_dummies(&d.expr, &[]);
        let mut out = Vec::new();
        for term in terms(&expr) {
            let m = decode(term)?;
            let mut parity_left = false;
            for (k, o) in m.occurrences.iter().enumerate() {
                if let Some(img) = self.images.get(&o.field)
                    && !img.density.is_zero()
                {
                    let sign: i64 = if self.parity && parity_left { -1 } else { 1 };
                    let piece_expr = rename(
                        &fresh_dummies(&img.density.expr, &img.labels),
                        &img.labels
                            .iter()
                            .cloned()
                            .zip(o.slots.iter().cloned())
                            .collect::<Vec<_>>(),
                    );
                    let mut piece = Density::from_expression(fields, &piece_expr)?;
                    for mu in &o.derivatives {
                        piece = piece.total_derivative(fields, mu)?;
                    }
                    for t in terms(&piece.expr) {
                        let mm = decode(t)?;
                        let mut occs = m.occurrences[..k].to_vec();
                        occs.extend(mm.occurrences.iter().cloned());
                        occs.extend(m.occurrences[k + 1..].iter().cloned());
                        let c = &m.coefficient * &mm.coefficient * Atom::num(sign);
                        out.push(encode(&c, &occs));
                    }
                }
                parity_left ^= fields.field(&o.field)?.odd;
            }
        }
        Density::from_expression(fields, &Atom::add_many(out.iter()))
    }
}

#[cfg(test)]
mod splice_tests {
    use super::{Atom, fresh, heads, project_term, splice_renamed};
    use crate::fields::Space;
    use symbolica::atom::AtomCore;

    /// The removal index after a splice of `n >= 2` pieces when the absorbed factor comes AFTER the renamed one
    /// (`k > j`) and before it; a repeated label gives the part `0`.
    #[test]
    fn the_absorbed_factor_is_removed_after_a_signed_splice() {
        let h = heads();
        let l: Vec<Atom> = (0..5).map(|_| fresh(&Space::Lorentz)).collect();
        let x = h.p.call((1i64, &l[4]));
        let y = h.p.call((2i64, &l[4]));
        let renamed = h.eps.call((&l[4], &l[1], &l[2], &l[3]));
        assert!(
            !matches!(renamed.as_view(), symbolica::atom::AtomView::Fun(_)),
            "a signed product: {renamed}"
        );
        let bare = h.eps.call((&l[1], &l[2], &l[3], &l[4]));
        // the parts as a multiset (the place of the sign inside the product is Symbolica's)
        let same = |parts: &[Atom], want: &[&Atom]| {
            parts.len() == want.len()
                && want
                    .iter()
                    .all(|w| parts.iter().filter(|p| p == w).count() == 1)
        };
        // k > j: [eps(j=0), x, gbar(k=2)] -> {-1, eps, x}: the absorbed gbar, not x, is removed
        let mut parts = vec![
            h.eps.call((&l[0], &l[1], &l[2], &l[3])),
            x.clone(),
            h.gbar.call((&l[0], &l[4])),
        ];
        splice_renamed(&mut parts, 0, 2, &renamed);
        assert!(same(&parts, &[&Atom::num(-1), &bare, &x]), "{parts:?}");
        // k < j: [gbar(k=0), y, eps(j=2)] -> {y, -1, eps}
        let mut parts = vec![
            h.gbar.call((&l[0], &l[4])),
            y.clone(),
            h.eps.call((&l[0], &l[1], &l[2], &l[3])),
        ];
        splice_renamed(&mut parts, 2, 0, &renamed);
        assert!(same(&parts, &[&y, &Atom::num(-1), &bare]), "{parts:?}");
        // a repeated label: the part 0
        let mut parts = vec![
            h.eps.call((&l[0], &l[1], &l[2], &l[3])),
            h.gbar.call((&l[0], &l[1])),
        ];
        let zero = h.eps.call((&l[1], &l[1], &l[2], &l[3]));
        splice_renamed(&mut parts, 0, 1, &zero);
        assert_eq!(parts, vec![Atom::Zero]);
    }

    /// The projector algebra after a relabelling that reorders `eps`: the barred projector renames the fourth slot
    /// onto the smallest label, so `eps` becomes the signed product `-eps(..)`. The tensor must stay a barred head
    /// for the next step: a hatted gamma on its first slot annihilates the term (the typed-heads rule, which runs
    /// after every projector, whatever the order of the factors); a barred gamma keeps it, with the sign.
    #[test]
    fn a_reordered_eps_is_still_projected() {
        let h = heads();
        let l: Vec<Atom> = (0..5).map(|_| fresh(&Space::Lorentz)).collect();
        let (sa, sb) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
        let renamed = h.eps.call((&l[1], &l[2], &l[3], &l[0]));
        assert!(
            !matches!(renamed.as_view(), symbolica::atom::AtomView::Fun(_)),
            "the relabelling reorders the tensor: {renamed}"
        );
        let base = h.eps.call((&l[1], &l[2], &l[3], &l[4]))
            * h.gbar.call((&l[4], &l[0]))
            * h.p.call((1i64, &l[0]));
        let hatted = (&base * h.gammahat.call((&l[1], &sa, &sb))).expand();
        assert_eq!(project_term(hatted.as_view()), Atom::Zero, "{hatted}");
        let barred = (&base * h.gammabar.call((&l[1], &sa, &sb))).expand();
        let want =
            (&renamed * h.p.call((1i64, &l[0])) * h.gammabar.call((&l[1], &sa, &sb))).expand();
        let got = project_term(barred.as_view());
        assert!(
            (&got - &want).expand().is_zero(),
            "{barred}: {got} != {want}"
        );
    }
}

/// The projector algebra ([`project_term`]) and the model's simplifier (`groups::builders::Simplifier::simplify`) on
/// the SAME product terms, under EVERY renaming of their five Lorentz labels, so that neither the names of the dummies
/// nor the order in which a projector meets its partners can matter. A barred slot (`gbar`, `gammabar`, `eps`)
/// contracted with a hatted one (`ghat`, `gammahat`), directly or through a projector, vanishes in both; its barred
/// counterpart keeps its exact value in both, with the sign of an `eps` that a renaming reordered. Values are compared
/// after the canonical relabelling of their dummies ([`canonical_relabel`]); every disagreement of every renaming is
/// collected before the test fails.
#[cfg(test)]
mod typed_heads_tests {
    use super::{Atom, canonical_relabel, fresh, heads, permutations, project_term, rename};
    use crate::{fields::Space, groups::builders::simplifier, spec::Model};
    use symbolica::atom::AtomCore;

    #[test]
    fn opposing_typed_heads_vanish_and_barred_ones_keep_their_sign_under_every_renaming() {
        let h = heads();
        let simp = simplifier(&Model::builtin("sm_one_family").expect("the builtin model"));
        let l: Vec<Atom> = (0..5).map(|_| fresh(&Space::Lorentz)).collect();
        let s: Vec<Atom> = (0..4).map(|_| fresh(&Space::Spinor)).collect();
        let eps = |a: usize, b: usize, c: usize, d: usize| h.eps.call((&l[a], &l[b], &l[c], &l[d]));
        let gbar = |a: usize, b: usize| h.gbar.call((&l[a], &l[b]));
        let ghat = |a: usize, b: usize| h.ghat.call((&l[a], &l[b]));
        let gammabar = |a: usize, i: usize| h.gammabar.call((&l[a], &s[i], &s[i + 1]));
        let gammahat = |a: usize, i: usize| h.gammahat.call((&l[a], &s[i], &s[i + 1]));
        let p = |n: i64, a: usize| h.p.call((n, &l[a]));
        // (what, a term that vanishes, its barred counterpart, the counterpart's value)
        let cases: Vec<(&str, Atom, Atom, Atom)> = vec![
            (
                "a barred projector between eps and a hatted gamma (the two renamings of that case among them)",
                gbar(0, 4) * eps(0, 1, 2, 3) * gammahat(4, 0),
                gbar(0, 4) * eps(0, 1, 2, 3) * gammabar(4, 0),
                eps(4, 1, 2, 3) * gammabar(4, 0),
            ),
            (
                "eps contracted directly with a hatted gamma",
                eps(1, 2, 3, 4) * gammahat(4, 0),
                eps(1, 2, 3, 4) * gammabar(4, 0),
                eps(1, 2, 3, 4) * gammabar(4, 0),
            ),
            (
                "a barred and a hatted gamma contracted directly",
                gammabar(1, 0) * gammahat(1, 2),
                gammabar(1, 0) * gammabar(1, 2),
                gammabar(1, 0) * gammabar(1, 2),
            ),
            (
                "eps reordered by a barred projector, a momentum, a hatted gamma (the projector test of 44dc018622)",
                eps(1, 2, 3, 4) * gbar(4, 0) * p(1, 0) * gammahat(1, 0),
                eps(1, 2, 3, 4) * gbar(4, 0) * p(1, 0) * gammabar(1, 0),
                eps(1, 2, 3, 0) * p(1, 0) * gammabar(1, 0),
            ),
            (
                "a hatted projector between eps and a barred gamma; a barred projector onto a momentum",
                ghat(0, 4) * eps(0, 1, 2, 3) * gammabar(4, 0),
                gbar(0, 4) * eps(0, 1, 2, 3) * p(2, 4),
                eps(4, 1, 2, 3) * p(2, 4),
            ),
        ];
        let canon = |x: &Atom| canonical_relabel(&x.expand(), &[]).expect("a canonical form");
        let (mut tried, mut bad) = (0, Vec::new());
        for (what, zero, barred, value) in &cases {
            assert!(!value.is_zero(), "{what}: the barred value is not zero");
            let mut wrong = [0usize; 4];
            for image in permutations(&l) {
                let renaming: Vec<(Atom, Atom)> = l.iter().cloned().zip(image).collect();
                let zero = rename(zero, &renaming).expand();
                let barred = rename(barred, &renaming).expand();
                let want = canon(&rename(value, &renaming));
                let got = [
                    project_term(zero.as_view()),
                    simp.simplify(&zero),
                    project_term(barred.as_view()),
                    simp.simplify(&barred),
                ];
                for (k, g) in got.iter().enumerate() {
                    let ok = if k < 2 { g.is_zero() } else { canon(g) == want };
                    if !ok {
                        wrong[k] += 1;
                        if bad.len() < 8 {
                            bad.push(format!("{what}: reader {k}: {g}"));
                        }
                    }
                }
                tried += 1;
            }
            println!(
                "{what}: wrong of 120 renamings: projector zero {}, simplifier zero {}, projector barred {}, simplifier barred {}",
                wrong[0], wrong[1], wrong[2], wrong[3]
            );
        }
        assert_eq!(tried, cases.len() * 120);
        assert!(bad.is_empty(), "first disagreements: {bad:#?}");
    }
}
