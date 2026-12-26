//! The regularised classical action of a model specification.
//!
//! [`classical_action`] is `int d^d x (L_gauge + L_fermion + L_scalar - V + L_Yukawa)` of report eq:L0 in the
//! BMHV regularisation with sterile partners (report eq:Lgauge, eq:Lferm, eq:LHiggs, eq:LYuk):
//!
//! * `L_gauge = -1/4 F^a_{mu nu} F^{a mu nu}` per factor, with
//!   `F^a_{mu nu} = d_mu A^a_nu - d_nu A^a_mu + g f^{abc} A^b_mu A^c_nu`, every
//!   index `d`-dimensional (full metric);
//! * `L_fermion = sum_f [Psibar_f i gamma^mu d_mu Psi_f + Psibar_f gammabar^mu g_r T^a_f P_{c_f} Psi_f A^a_mu]`:
//!   the `d`-dimensional kinetic term of the Dirac field `Psi_f = psi_f + chi_f`
//!   (physical field plus sterile partner, full `gamma`) and the barred gauge
//!   vertex of the physical chirality only;
//! * `L_scalar = (D_mu phi)^dagger D^mu phi` (`1/2 (D phi)^2` for a real scalar);
//! * `-V` and the Yukawa terms `-y fbar phi P f + h.c.` as declared.
//!
//! The covariant derivative is `D_mu X = d_mu X - i g_r A^a_mu (T^a_R X)` (minus
//! sign, hermitian generators, canonical fields; `- i g' q B_mu X` for a U(1)
//! charge). The gauge-fixing, ghost and source terms are derived from the BRST
//! structure in [`crate::brst`] (`L_gf + L_ext = s Psi`).
//!
//! Group-theory coefficients come from [`crate::groups::builders`]; gauge
//! fields, ghosts and conjugates are read from the field table, never built from
//! a naming convention.
//!
//! What is not covered is refused by name before anything is built: other gauge groups and representations
//! ([`crate::groups::GroupError::UnsupportedGroup`], [`crate::groups::GroupError::UnsupportedRepresentation`]),
//! non-renormalisable terms ([`crate::spec::SpecError::NonRenormalisable`]; for an action supplied by hand
//! [`ActionError::NonRenormalisable`]), another gauge fixing
//! ([`crate::spec::SpecError::UnsupportedGaugeFixing`]), another regularisation
//! ([`crate::spec::SpecError::UnsupportedRegularisation`]).
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::action::classical_action;
//!
//! let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
//! let s = classical_action(&model)?;
//! assert!(s.leg_classes(model.fields())?.contains(&vec!["G".to_owned(), "Q".to_owned(), "Qbar".to_owned()]));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use symbolica::{atom::Atom, domains::rational::Rational};
use thiserror::Error;

use crate::{
    fields::{Chirality, FieldError, FieldKind, FieldTable, Space},
    fingerprint::FingerprintError,
    functional::{
        Density, FunctionalError, LocalFunctional, Occurrence, coupling, fresh, heads, parameter,
    },
    groups::{
        GaugeFactor, GroupError,
        builders::{adjoint_space, flavour_tensor, generator_expr, slot_labels, structure_expr},
    },
    spec::{Invariant, Model, SpecError},
};

/// Errors of the action, the BRST structure and the quadratic pieces.
///
/// Group errors are converted explicitly (no `From<GroupError>`: a second
/// such impl in the crate makes the generic closures of the group module
/// ambiguous).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::action::{ActionError, field_strength};
/// use feynkit_renorm::{fields::Space, functional::fresh};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let mu = fresh(&Space::Lorentz);
/// assert!(matches!(field_strength(&model, "X", &mu, &mu, None), Err(ActionError::UnknownFactor(_))));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Error)]
pub enum ActionError {
    /// The functional algebra.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// The field table.
    #[error(transparent)]
    Field(#[from] FieldError),
    /// The model specification.
    #[error(transparent)]
    Spec(#[from] SpecError),
    /// The fingerprint engine (zero tests).
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// The group module (converted explicitly).
    #[error("group: {0}")]
    Group(GroupError),
    /// A gauge factor that the model does not have.
    #[error("unknown gauge factor {0}")]
    UnknownFactor(String),
    /// A gauge factor whose gauge field, ghost, antighost or auxiliary field
    /// is missing or appears twice in the field table.
    #[error("gauge factor {factor}: {problem}")]
    GaugeSector {
        /// The factor.
        factor: String,
        /// What is wrong.
        problem: String,
    },
    /// A fermion whose first slot is not its spinor slot.
    #[error("fermion {0}: the first slot must be the spinor slot")]
    SpinorSlot(String),
    /// The source term of a field does not reproduce `s X` (up to a sign).
    #[error("the source term of {0} does not reproduce s {0}")]
    SourceTerm(String),
    /// The gauge fermion has no term `kappa X^* X` for a pair with `s X = 0`.
    #[error("the gauge fermion has no term {source_name} {field}")]
    GaugeFermionTerm {
        /// The source.
        source_name: String,
        /// The field.
        field: String,
    },
    /// The Slavnov-Taylor operator, its linearisation and `S_q` act on
    /// Grassmann-even functionals only.
    #[error("{0}: defined on Grassmann-even functionals only")]
    OddFunctional(&'static str),
    /// A term of an action supplied by hand whose operator has mass dimension
    /// above four (fields, derivatives and sources counted).
    #[error(
        "not renormalisable: the class {class:?} has an operator of mass dimension {dimension}"
    )]
    NonRenormalisable {
        /// The leg class.
        class: Vec<String>,
        /// Its mass dimension.
        dimension: String,
    },
    /// A term of an action supplied by hand that is Grassmann odd or has a
    /// non-zero ghost number.
    #[error("the action term of class {0:?} is not a Grassmann-even, ghost-number-zero operator")]
    NotAnAction(Vec<String>),
    /// A series that is not a Laurent series in `eps` alone (a power of the tag `eta`).
    #[error("{0}")]
    Series(String),
    /// A functional that still carries the loop factor `(1/(16 pi^2))^L` of a
    /// stored counterterm: the zero tests (and with them `prune`, `bd_image`,
    /// `tree_rules`) have no value for `pi`. Strip it first with
    /// [`crate::brst::without_loop_factor`].
    #[error(
        "{0}: the functional carries pi (the loop factor (1/(16 pi^2))^L of a stored counterterm); \
         strip it with brst::without_loop_factor(fields, functional, L) first"
    )]
    LoopFactor(String),
    /// The dimensions of a zero test (rule 1) cannot be chosen: the count of
    /// the functional is not decided within the evaluator's dimensions.
    #[error("zero test: {0}")]
    ZeroDimensions(String),
    /// The fields of the zero decision disagree (`orders::ConstructionZero::FieldsRefused`:
    /// `FieldsDisagree` and the disagreements within a pair, by name).
    #[error("zero decision refused: {0}")]
    Fields(String),
    /// The consumer's gate refused the certificates of a boundary (`crate::certificate::verify`).
    #[error("certificate gate refused: {0}")]
    Certificate(String),
}

/// Wrap a group error (no `From`, see [`ActionError`]).
pub(crate) fn group_error(error: GroupError) -> ActionError {
    ActionError::Group(error)
}

/// The gauge factor `name` of the model.
pub(crate) fn factor<'m>(model: &'m Model, name: &str) -> Result<&'m GaugeFactor, ActionError> {
    model
        .group()
        .factor(name)
        .ok_or_else(|| ActionError::UnknownFactor(name.to_owned()))
}

/// The one non-source field of `kind` whose factor is `factor` (field table lookup).
pub(crate) fn sector_field(
    fields: &FieldTable,
    factor: &str,
    kind: FieldKind,
) -> Result<String, ActionError> {
    let mut found = None;
    for info in fields {
        if info.factor.as_deref() != Some(factor) || info.is_source() || info.kind != kind {
            continue;
        }
        if found.is_some() {
            return Err(ActionError::GaugeSector {
                factor: factor.to_owned(),
                problem: format!("two fields of kind {kind}"),
            });
        }
        found = Some(info.name.clone());
    }
    found.ok_or_else(|| ActionError::GaugeSector {
        factor: factor.to_owned(),
        problem: format!("no field of kind {kind}"),
    })
}

/// A rational number as an atom.
pub(crate) fn rational(q: &Rational) -> Atom {
    Atom::num(q.clone())
}

/// The projector head of a chirality, called on two spinor labels.
pub(crate) fn projector(chirality: Chirality, s: &Atom, t: &Atom) -> Atom {
    let h = heads();
    match chirality {
        Chirality::Left => h.pl.call((s, t)),
        Chirality::Right => h.pr.call((s, t)),
    }
}

/// `(D_mu X)[labels]` of any field `X` of the table:
/// `d_mu X - i sum_r g_r A^a_{r mu} (T^a_R X)`, with `T_R` the representation
/// of each group slot of `X` and `q` for its U(1) charges. On a ghost this is
/// `(D_mu omega)^a = d_mu omega^a + g f^{abc} A^b_mu omega^c`. Free labels:
/// `mu` and `labels`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{action::covariant_derivative, fields::Space, functional::fresh, groups::builders::slot_labels};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let mu = fresh(&Space::Lorentz);
/// let h = slot_labels(model.fields(), "H")?;
/// // d_mu H, the W term and the B term
/// assert_eq!(covariant_derivative(&model, "H", &mu, &h)?.len(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn covariant_derivative(
    model: &Model,
    field: &str,
    mu: &Atom,
    labels: &[Atom],
) -> Result<Density, ActionError> {
    let fields = model.fields();
    let info = fields.field(field)?;
    let mut out = Density::monomial(
        fields,
        Atom::num(1),
        vec![Occurrence::new(field, labels.to_vec()).with_derivatives(vec![mu.clone()])],
    )?;
    for (k, slot) in info.slots.iter().enumerate() {
        let (Some(name), Some(rep)) = (&slot.factor, &slot.rep) else {
            continue;
        };
        let fac = factor(model, name)?;
        let Some(adj) = adjoint_space(fac) else {
            continue;
        };
        let gauge = sector_field(fields, name, FieldKind::Gauge)?;
        let a = fresh(&adj);
        let j = fresh(&slot.space);
        let mut inner = labels.to_vec();
        inner[k] = j.clone();
        let coeff = -Atom::i()
            * Atom::var(coupling(model, name)?)
            * generator_expr(fac, rep, &a, &labels[k], &j).map_err(group_error)?;
        out = &out
            + &Density::monomial(
                fields,
                coeff,
                vec![
                    Occurrence::new(&gauge, vec![mu.clone(), a]),
                    Occurrence::new(field, inner),
                ],
            )?;
    }
    for (name, q) in &info.charges {
        let gauge = sector_field(fields, name, FieldKind::Gauge)?;
        let coeff = -Atom::i() * Atom::var(coupling(model, name)?) * rational(q);
        out = &out
            + &Density::monomial(
                fields,
                coeff,
                vec![
                    Occurrence::new(&gauge, vec![mu.clone()]),
                    Occurrence::new(field, labels.to_vec()),
                ],
            )?;
    }
    Ok(out)
}

/// `F^a_{mu nu}` of a gauge factor (`a` is `None` for U(1)); free labels
/// `mu`, `nu`, `a`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{action::field_strength, fields::Space, functional::fresh};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
/// assert_eq!(field_strength(&model, "B", &mu, &nu, None)?.len(), 2);
/// let a = fresh(&Space::Adjoint { factor: "G".into(), dim: 8 });
/// assert_eq!(field_strength(&model, "G", &mu, &nu, Some(&a))?.len(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn field_strength(
    model: &Model,
    factor_name: &str,
    mu: &Atom,
    nu: &Atom,
    a: Option<&Atom>,
) -> Result<Density, ActionError> {
    let fields = model.fields();
    let fac = factor(model, factor_name)?;
    let gauge = sector_field(fields, factor_name, FieldKind::Gauge)?;
    let adj: Vec<Atom> = if fac.is_abelian() {
        Vec::new()
    } else {
        vec![
            a.ok_or_else(|| ActionError::GaugeSector {
                factor: factor_name.to_owned(),
                problem: "an adjoint label is needed".into(),
            })?
            .clone(),
        ]
    };
    let with = |first: &Atom| {
        let mut slots = vec![first.clone()];
        slots.extend(adj.iter().cloned());
        slots
    };
    let mut out = &Density::monomial(
        fields,
        Atom::num(1),
        vec![Occurrence::new(&gauge, with(nu)).with_derivatives(vec![mu.clone()])],
    )? - &Density::monomial(
        fields,
        Atom::num(1),
        vec![Occurrence::new(&gauge, with(mu)).with_derivatives(vec![nu.clone()])],
    )?;
    if let Some(space) = adjoint_space(fac) {
        let (b, c) = (fresh(&space), fresh(&space));
        let coeff = Atom::var(coupling(model, factor_name)?) * structure_expr(fac, &adj[0], &b, &c);
        out = &out
            + &Density::monomial(
                fields,
                coeff,
                vec![
                    Occurrence::new(&gauge, vec![mu.clone(), b]),
                    Occurrence::new(&gauge, vec![nu.clone(), c]),
                ],
            )?;
    }
    Ok(out)
}

/// `int -1/4 F^a_{mu nu} F^{a mu nu}` summed over the factors.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let gauge = feynkit_renorm::action::gauge_kinetic(&model)?;
/// // kinetic, three- and four-point classes of G and W, the kinetic class of B
/// assert_eq!(gauge.leg_classes(model.fields())?.len(), 7);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn gauge_kinetic(model: &Model) -> Result<LocalFunctional, ActionError> {
    let fields = model.fields();
    let mut total = Density::zero();
    for fac in model.group().factors() {
        let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
        let a = adjoint_space(fac).map(|s| fresh(&s));
        let f = field_strength(model, fac.name(), &mu, &nu, a.as_ref())?;
        total = &total
            + &f.product(fields, &f)?
                .scale(fields, &Atom::num(Rational::new(-1, 4)))?;
    }
    Ok(LocalFunctional::integrate(total)?)
}

/// The first slot of a fermion must be its spinor slot; its remaining labels.
fn spinor_first(fields: &FieldTable, name: &str) -> Result<Vec<Atom>, ActionError> {
    let info = fields.field(name)?;
    if info.slots.first().map(|s| &s.space) != Some(&Space::Spinor) {
        return Err(ActionError::SpinorSlot(name.to_owned()));
    }
    Ok(info.slots[1..].iter().map(|s| fresh(&s.space)).collect())
}

/// `d`-dimensional kinetic terms and barred physical gauge vertices of every
/// fermion multiplet.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = feynkit_renorm::action::fermion_terms(&model)?;
/// // Q: kinetic, G, W, B vertices; U, D: kinetic, G, B; L: kinetic, W, B; E: kinetic, B
/// assert_eq!(f.leg_classes(model.fields())?.len(), 4 + 3 + 3 + 3 + 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn fermion_terms(model: &Model) -> Result<LocalFunctional, ActionError> {
    let fields = model.fields();
    let h = heads();
    let mut total = Density::zero();
    for multiplet in &model.spec().fermions {
        let name = multiplet.name.as_str();
        let info = fields.field(name)?;
        let bar = info.conjugate.clone();
        let rest = spinor_first(fields, name)?;
        let mu = fresh(&Space::Lorentz);
        let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
        let with = |first: &Atom| {
            let mut v = vec![first.clone()];
            v.extend(rest.iter().cloned());
            v
        };
        total = &total
            + &Density::monomial(
                fields,
                Atom::i() * h.gamma.call((&mu, &s, &t)),
                vec![
                    Occurrence::new(&bar, with(&s)),
                    Occurrence::new(name, with(&t)).with_derivatives(vec![mu.clone()]),
                ],
            )?;
        let row = with(&s);
        for (k, slot) in info.slots.iter().enumerate() {
            let (Some(fname), Some(rep)) = (&slot.factor, &slot.rep) else {
                continue;
            };
            let fac = factor(model, fname)?;
            let Some(adj) = adjoint_space(fac) else {
                continue;
            };
            let gauge = sector_field(fields, fname, FieldKind::Gauge)?;
            let (a, j, u) = (fresh(&adj), fresh(&slot.space), fresh(&Space::Spinor));
            let mut inner = with(&t);
            inner[k] = j.clone();
            let coeff = h.gammabar.call((&mu, &s, &u))
                * projector(multiplet.chirality, &u, &t)
                * Atom::var(coupling(model, fname)?)
                * generator_expr(fac, rep, &a, &row[k], &j).map_err(group_error)?;
            total = &total
                + &Density::monomial(
                    fields,
                    coeff,
                    vec![
                        Occurrence::new(&bar, row.clone()),
                        Occurrence::new(name, inner),
                        Occurrence::new(&gauge, vec![mu.clone(), a]),
                    ],
                )?;
        }
        for (fname, q) in &info.charges {
            let gauge = sector_field(fields, fname, FieldKind::Gauge)?;
            let u = fresh(&Space::Spinor);
            let coeff = h.gammabar.call((&mu, &s, &u))
                * projector(multiplet.chirality, &u, &t)
                * Atom::var(coupling(model, fname)?)
                * rational(q);
            total = &total
                + &Density::monomial(
                    fields,
                    coeff,
                    vec![
                        Occurrence::new(&bar, row.clone()),
                        Occurrence::new(name, with(&t)),
                        Occurrence::new(&gauge, vec![mu.clone()]),
                    ],
                )?;
        }
    }
    Ok(LocalFunctional::integrate(total)?)
}

/// `int (D_mu phi)^dagger D^mu phi` (complex) or `int 1/2 D_mu phi D^mu phi`
/// (real), `d`-dimensional.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let k = feynkit_renorm::action::scalar_kinetic(&model)?;
/// assert!(k.leg_classes(model.fields())?.contains(&vec!["W".to_owned(), "W".to_owned(), "H".to_owned(), "Hdag".to_owned()]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn scalar_kinetic(model: &Model) -> Result<LocalFunctional, ActionError> {
    let fields = model.fields();
    let mut total = Density::zero();
    for multiplet in &model.spec().scalars {
        let mu = fresh(&Space::Lorentz);
        let labels = slot_labels(fields, &multiplet.name)?;
        let d_phi = covariant_derivative(model, &multiplet.name, &mu, &labels)?;
        total = if multiplet.complex {
            &total + &d_phi.conjugate(fields)?.product(fields, &d_phi)?
        } else {
            &total
                + &d_phi
                    .product(fields, &d_phi)?
                    .scale(fields, &Atom::num(Rational::new(1, 2)))?
        };
    }
    Ok(LocalFunctional::integrate(total)?)
}

/// `a^dagger b` with every slot contracted.
fn bilinear(fields: &FieldTable, a: &str, b: &str) -> Result<Density, ActionError> {
    let labels = slot_labels(fields, b)?;
    let conj = fields.field(a)?.conjugate.clone();
    Ok(Density::monomial(
        fields,
        Atom::num(1),
        vec![
            Occurrence::new(&conj, labels.clone()),
            Occurrence::new(b, labels),
        ],
    )?)
}

/// `-int V`: every potential term `factor * coupling * prod_k (a_k^dagger b_k)`.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let v = feynkit_renorm::action::potential(&model)?;
/// assert_eq!(v.leg_classes(model.fields())?.len(), 2); // m2 H^dag H and lambda (H^dag H)^2
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn potential(model: &Model) -> Result<LocalFunctional, ActionError> {
    let fields = model.fields();
    let mut total = Density::zero();
    for term in &model.spec().potential {
        let mut prod = Density::monomial(fields, Atom::num(1), Vec::new())?;
        for (a, b) in &term.bilinears {
            prod = prod.product(fields, &bilinear(fields, a, b)?)?;
        }
        let c = -rational(&term.factor) * Atom::var(parameter(model, &term.coupling)?);
        total = &total + &prod.scale(fields, &c)?;
    }
    Ok(LocalFunctional::integrate(total)?)
}

/// The flavour label of a field among `labels` (`None` without a flavour slot).
fn flavour_label<'a>(
    fields: &FieldTable,
    name: &str,
    labels: &'a [Atom],
) -> Result<Option<&'a Atom>, ActionError> {
    let info = fields.field(name)?;
    Ok(info
        .slots
        .iter()
        .zip(labels)
        .find(|(slot, _)| matches!(slot.space, Space::Flavour { .. }))
        .map(|(_, label)| label))
}

/// `int sum_k [-y_k fbar phi P f + h.c.]` with the derived group contractions
/// ([`Model::yukawa_structure`]).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let y = feynkit_renorm::action::yukawa_terms(&model)?;
/// assert_eq!(y.leg_classes(model.fields())?.len(), 6); // three terms and their conjugates
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn yukawa_terms(model: &Model) -> Result<LocalFunctional, ActionError> {
    let fields = model.fields();
    let h = heads();
    let mut total = Density::zero();
    for y in &model.spec().yukawas {
        let structure = model.yukawa_structure(y)?;
        let names = [
            fields.field(&y.fermion_bar)?.conjugate.clone(),
            y.scalar.clone(),
            y.fermion.clone(),
        ];
        let labels: Vec<Vec<Atom>> = names
            .iter()
            .map(|n| slot_labels(fields, n))
            .collect::<Result<_, _>>()?;
        let mut coeff = -projector(structure.projector, &labels[0][0], &labels[2][0]);
        for c in &structure.contractions {
            let [(k1, j1), (k2, j2)] = c.legs;
            let (l1, l2) = (&labels[k1][j1], &labels[k2][j2]);
            coeff *= match c.invariant {
                Invariant::Delta => h.delta.call((l1, l2)),
                Invariant::Epsilon => h.epsf.call((l1, l2)),
            };
        }
        let fl_bar = flavour_label(fields, &names[0], &labels[0])?;
        let fl = flavour_label(fields, &names[2], &labels[2])?;
        coeff *= flavour_tensor(model, &y.coupling, fl_bar, fl)?;
        let term = Density::monomial(
            fields,
            coeff,
            names
                .iter()
                .zip(&labels)
                .map(|(n, l)| Occurrence::new(n, l.clone()))
                .collect(),
        )?;
        total = &(&total + &term) + &term.conjugate(fields)?;
    }
    Ok(LocalFunctional::integrate(total)?)
}

/// The sectors of the classical action, in this order: `gauge`, `fermion`,
/// `scalar`, `potential`, `yukawa`.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let names: Vec<_> = feynkit_renorm::action::classical_sectors(&model)?.into_iter().map(|(n, _)| n).collect();
/// assert_eq!(names, ["gauge", "fermion", "scalar", "potential", "yukawa"]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn classical_sectors(
    model: &Model,
) -> Result<Vec<(&'static str, LocalFunctional)>, ActionError> {
    Ok(vec![
        ("gauge", gauge_kinetic(model)?),
        ("fermion", fermion_terms(model)?),
        ("scalar", scalar_kinetic(model)?),
        ("potential", potential(model)?),
        ("yukawa", yukawa_terms(model)?),
    ])
}

/// The regularised classical action (the sum of [`classical_sectors`]).
///
/// # Examples
///
/// See the module documentation.
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
/// assert!(!feynkit_renorm::action::classical_action(&model)?.is_zero());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn classical_action(model: &Model) -> Result<LocalFunctional, ActionError> {
    let mut total = Density::zero();
    for (_, part) in classical_sectors(model)? {
        total = &total + part.density();
    }
    Ok(LocalFunctional::integrate(total)?)
}

/// Refuse an action supplied by hand that is not a renormalisable,
/// Grassmann-even, ghost-number-zero local functional of the model: the mass
/// dimension of every monomial (fields, sources and derivatives counted; the
/// parameters make up the rest) must be at most four.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::action::{ActionError, check_renormalisable, classical_action};
/// use feynkit_renorm::functional::{Density, LocalFunctional, Occurrence};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// check_renormalisable(&model, &classical_action(&model)?)?;
/// // (B_mu B^mu)^3: dimension 6
/// let mu = feynkit_renorm::functional::fresh(&feynkit_renorm::fields::Space::Lorentz);
/// let nu = feynkit_renorm::functional::fresh(&feynkit_renorm::fields::Space::Lorentz);
/// let rho = feynkit_renorm::functional::fresh(&feynkit_renorm::fields::Space::Lorentz);
/// let b = |l: &Atom| Occurrence::new("B", vec![l.clone()]);
/// let six = LocalFunctional::integrate(Density::monomial(model.fields(), Atom::num(1),
///     vec![b(&mu), b(&mu), b(&nu), b(&nu), b(&rho), b(&rho)])?)?;
/// assert!(matches!(check_renormalisable(&model, &six), Err(ActionError::NonRenormalisable { .. })));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn check_renormalisable(model: &Model, action: &LocalFunctional) -> Result<(), ActionError> {
    let fields = model.fields();
    for m in action.density().monomials()? {
        let class: Vec<String> = m.fields().into_iter().map(str::to_owned).collect();
        let mut dimension = Rational::from(0);
        let mut ghost = 0;
        let mut odd = false;
        for o in &m.occurrences {
            let info = fields.field(&o.field)?;
            dimension =
                dimension + info.dimension.clone() + Rational::from(o.derivatives.len() as i64);
            ghost += info.ghost_number;
            odd ^= info.odd;
        }
        if ghost != 0 || odd {
            return Err(ActionError::NotAnAction(class));
        }
        if dimension > 4 {
            return Err(ActionError::NonRenormalisable {
                class,
                dimension: dimension.to_string(),
            });
        }
    }
    Ok(())
}
