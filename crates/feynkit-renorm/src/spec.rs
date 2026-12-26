//! The model specification: gauge group, matter, classical Lagrangian, gauge
//! fixing and regularisation, and the [`Model`] derived from it.
//!
//! A specification is a small declarative TOML document (the three shipped
//! models are in `models/`; [`Model::builtin`]):
//!
//! ```toml
//! name = "..."
//! generations = 1                         # flavour multiplicity
//!
//! [gauge]                                 # factors in order; the factor name is also its gauge field
//! G = { group = "SU(3)", coupling = "g_s" }
//! B = { group = "U(1)",  coupling = "gp" }
//!
//! [fermions]                              # chiral multiplets: physical chirality, reps, U(1) charges
//! Q = { chirality = "L", G = "F", B = "1/6" }
//!
//! [scalars]
//! H = { complex = true, B = "1/2" }
//!
//! [parameters]                            # besides the gauge couplings (real by default)
//! y_u = { flavour = true, real = false }
//!
//! [[potential]]                           # V = sum factor coupling prod (phi_i^dagger phi_j); L contains -V
//! coupling = "lambda"
//! bilinears = [["H", "H"], ["H", "H"]]
//!
//! [[yukawa]]                              # L contains -coupling fbar phi P f + h.c.
//! coupling = "y_u"
//! fermion_bar = "Q"
//! scalar = "Hdag"                         # a scalar field or its conjugate
//! fermion = "U"
//!
//! [gauge_fixing]
//! kind = "linear_covariant"
//! xi = "xi"                               # a parameter name or a number
//!
//! [regularisation]                        # the report's choices; anything else is refused
//! scheme = "BMHV"
//! ```
//!
//! Conventions (report `03_setup`): `D_mu = d_mu - i g_r T^a A^a_mu` on every
//! field; gauge kinetic term `-1/4 F^a F^a`; scalar kinetic term
//! `(D phi)^dagger D phi`; fermion kinetic term `Psibar i gamma.d Psi`
//! (`d`-dimensional) and gauge vertex `Psibar gbar^mu g_r T^a P_c Psi A^a_mu`.
//! The group contraction of a Yukawa term is derived per factor: a pair
//! (F, Fbar) or (A, A) is contracted with `delta`, a pair of two F (or two
//! Fbar) of SU(2) with `epsilon` (`epsilon_{12} = +1`, first-listed index
//! first); the U(1) charges must add up to zero and the two chiral projectors
//! must agree. Hermitian conjugate terms are generated, never typed.
//!
//! Flavour (`generations = N_f > 1`): every multiplet with `flavoured = true`
//! (default for fermions, not for scalars) carries a flavour slot of dimension
//! `N_f` (the last slot). A parameter with `flavour = true` is then an
//! `N_f x N_f` matrix ([`FlavourMatrix`]): the first index belongs to
//! `fermion_bar` (the row multiplet), the second to `fermion` (the column
//! multiplet). A matrix parameter may appear only in Yukawa terms between two
//! flavoured fermions with an unflavoured scalar, always with the same row and
//! column multiplets.
//!
//! What the Python oracle handles silently or half-way is refused here by name:
//! a representation other than `1`, `F`, `Fbar`, `A` (the oracle stops with a
//! bare `KeyError`), an operator of mass dimension above four such as
//! `(H^dagger H)^3` (the oracle accepts it and later passes it on half
//! processed: [`SpecError::NonRenormalisable`]), an empty potential term, and
//! unknown keys at every level of the document, and a declared name that
//! collides with a derived field name ([`SpecError::ReservedName`]).
//!
//! The rationals of the queries ([`Model::group_invariants`],
//! [`Model::anomaly_coefficients`]) are certified over several primes (see
//! the `groups` module), never reconstructed from one prime alone.
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::spec::Model;
//!
//! let model = Model::builtin("sm_one_family")?;
//! assert_eq!(model.fields().len(), 42);
//! assert_eq!(model.group().dim_adjoint(), 12);
//! let anomaly = model.anomaly_tensor(&feynkit_renorm::exact::PrimeField::standard())?;
//! assert!(anomaly.is_zero()); // report eq:Dabc for one family
//! # Ok::<(), feynkit_renorm::spec::SpecError>(())
//! ```

use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet},
    fmt,
};

use symbolica::domains::{integer::Integer, rational::Rational};
use thiserror::Error;
use toml::{
    Spanned,
    de::{DeTable, DeValue},
};

use crate::{
    exact::{ExactError, FieldArray, PrimeField, parse_rational},
    fields::{Chirality, FieldError, FieldInfo, FieldKind, FieldTable, Slot, Space},
    groups::{AnomalyCoefficient, GaugeFactor, GaugeGroup, GroupError, MultipletInvariants, Rep},
};

/// Errors of a model specification. Every refusal is named.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::{Model, SpecError};
///
/// let text = Model::builtin_text("sm_one_family").unwrap().replace(r#"G = "F", W"#, r#"G = "6", W"#);
/// assert!(matches!(Model::from_toml(&text), Err(SpecError::Representation { .. })));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum SpecError {
    /// The document is not valid TOML.
    #[error("not a valid TOML document: {0}")]
    Toml(String),
    /// No model of this name is shipped with the crate.
    #[error("no built-in model {0:?} (sm_one_family, sm, toy_flavour, sm_ng)")]
    UnknownModel(String),
    /// A key that the specification does not know.
    #[error("{context}: unknown key {key:?}")]
    UnknownKey {
        /// Where the key was found.
        context: String,
        /// The key.
        key: String,
    },
    /// A required key is missing.
    #[error("{context}: missing key {key:?}")]
    MissingKey {
        /// Where the key is required.
        context: String,
        /// The key.
        key: String,
    },
    /// A value of the wrong type.
    #[error("{context}: {key:?} must be {expected}")]
    WrongType {
        /// Where the value was found.
        context: String,
        /// The key.
        key: String,
        /// What is expected.
        expected: &'static str,
    },
    /// A gauge group the crate does not implement.
    #[error("gauge factor {factor}: {source}")]
    Group {
        /// The factor.
        factor: String,
        /// The refusal of the group module.
        source: GroupError,
    },
    /// A representation the crate does not implement, or one of the wrong kind
    /// for its factor (a charge of SU(N), a matrix representation of U(1)).
    #[error("multiplet {multiplet}: {source}")]
    Representation {
        /// The multiplet.
        multiplet: String,
        /// The refusal of the group module.
        source: GroupError,
    },
    /// A multiplet refers to a gauge factor that is not declared.
    #[error("multiplet {multiplet}: unknown key or gauge factor {factor:?}")]
    UnknownFactor {
        /// The multiplet.
        multiplet: String,
        /// The unknown name.
        factor: String,
    },
    /// Factor, fermion and scalar names must be distinct.
    #[error("the name {0} is used twice among factors, fermions and scalars")]
    DuplicateName(String),
    /// A declared name collides with the name of a derived field (`Xbar` of a
    /// fermion `X`, `Xdag` of a complex scalar, `gh_X`, `agh_X`, `b_X` of a
    /// gauge factor, `src_X` of every field with a source).
    #[error(
        "the field name {0} arises twice: a declared name collides with a derived one \
         (Xbar, Xdag, gh_X, agh_X, b_X, src_X)"
    )]
    ReservedName(String),
    /// A parameter is declared twice.
    #[error("the parameter {0} is declared twice")]
    DuplicateParameter(String),
    /// A gauge coupling also listed as a parameter.
    #[error("the coupling {0} is also listed as a parameter")]
    CouplingIsParameter(String),
    /// A fermion multiplet without a physical chirality `L` or `R`.
    #[error(
        "fermion {multiplet}: chirality {chirality:?} is not implemented (only chiral L/R multiplets)"
    )]
    UnsupportedChirality {
        /// The multiplet.
        multiplet: String,
        /// The chirality as given.
        chirality: String,
    },
    /// A term refers to a parameter that is not declared.
    #[error("parameter {0:?} is not declared")]
    UndeclaredParameter(String),
    /// A potential term without bilinears (a field-independent constant).
    #[error("potential term {0}: no bilinears (a field-independent constant is not an operator)")]
    EmptyPotentialTerm(String),
    /// A potential bilinear that is not made of scalars.
    #[error("potential term {coupling}: bilinear ({left}, {right}) is not made of scalars")]
    PotentialNotScalars {
        /// The coupling of the term.
        coupling: String,
        /// The first entry.
        left: String,
        /// The second entry.
        right: String,
    },
    /// A potential bilinear `a^dagger b` that is not invariant.
    #[error("potential term {coupling}: bilinear {left}^dagger {right} is not invariant")]
    BilinearNotInvariant {
        /// The coupling of the term.
        coupling: String,
        /// The first scalar.
        left: String,
        /// The second scalar.
        right: String,
    },
    /// A Yukawa term with an unknown fermion or scalar.
    #[error("Yukawa {coupling}: unknown {what} {name}")]
    YukawaUnknownField {
        /// The coupling of the term.
        coupling: String,
        /// `fermion` or `scalar`.
        what: &'static str,
        /// The name.
        name: String,
    },
    /// A Yukawa term whose two fermions have the same chirality (it vanishes).
    #[error("Yukawa {0}: fbar P f vanishes (equal chiralities)")]
    EqualChiralities(String),
    /// A Yukawa term that does not conserve a U(1) charge.
    #[error("Yukawa {coupling}: the {factor} charges do not add up to zero")]
    ChargesNotConserved {
        /// The coupling of the term.
        coupling: String,
        /// The U(1) factor.
        factor: String,
    },
    /// A Yukawa term whose contraction under a factor is not a pair of indices.
    #[error("Yukawa {coupling}: {factor} contraction of {indices} indices is not implemented")]
    YukawaContraction {
        /// The coupling of the term.
        coupling: String,
        /// The factor.
        factor: String,
        /// The number of non-trivial group indices.
        indices: usize,
    },
    /// A Yukawa term with a pair of representations without invariant.
    #[error("Yukawa {coupling}: ({first}, {second}) of {group} has no invariant")]
    NoInvariant {
        /// The coupling of the term.
        coupling: String,
        /// The group.
        group: String,
        /// The first representation.
        first: String,
        /// The second representation.
        second: String,
    },
    /// A rule of the flavour layer is broken (see the module documentation).
    #[error("flavour: {0}")]
    Flavour(String),
    /// `generations` must be at least one.
    #[error("generations must be at least 1, got {0}")]
    Generations(i64),
    /// A symbolic multiplicity that is not a plain name (a letter, then letters,
    /// digits or `_`) or that collides with a factor, field, coupling or
    /// parameter name.
    #[error("generations = {0:?}: a symbolic multiplicity must be a plain name distinct from every factor, field, coupling and parameter")]
    MultiplicityName(String),
    /// A model with a symbolic multiplicity was built without a sampling size:
    /// every operation that evaluates flavour needs one ([`Model::sampled`]).
    #[error(
        "NoSamplingSize: model {model} has the symbolic multiplicity {multiplicity} and no sampling size \
         (build it with Model::sampled or with_sampling_dimension)"
    )]
    NoSamplingSize {
        /// The model.
        model: String,
        /// The multiplicity symbol.
        multiplicity: String,
    },
    /// A sampling size for a model whose multiplicity is a number.
    #[error("model {model}: a sampling size is only for a symbolic multiplicity (generations = {generations})")]
    NumericMultiplicity {
        /// The model.
        model: String,
        /// Its number of generations.
        generations: usize,
    },
    /// A sampling size whose declared minimum is below two, or whose size
    /// (minimum plus margin) does not fit into a machine word.
    #[error(
        "model {model}: sampling size {size} refused (the declared minimum {minimum} must be at least 2 and \
         minimum + margin must fit)"
    )]
    SamplingSize {
        /// The model.
        model: String,
        /// The size asked for.
        size: usize,
        /// The declared minimum.
        minimum: usize,
    },
    /// An operation would give the symbolic multiplicity a value ([`NumericFlavourTrace`]).
    #[error(transparent)]
    NumericFlavourTrace(#[from] NumericFlavourTrace),
    /// A real scalar in a complex representation.
    #[error("real scalar {0} must be in a real representation")]
    RealScalarComplexRep(String),
    /// A regularisation option other than the report's.
    #[error("regularisation option {option} = {value} is not implemented")]
    UnsupportedRegularisation {
        /// The option.
        option: String,
        /// The value as given.
        value: String,
    },
    /// A gauge fixing other than the linear covariant gauge.
    #[error("gauge fixing {0:?} is not implemented (only linear_covariant)")]
    UnsupportedGaugeFixing(String),
    /// One parameter derived with two different mass dimensions.
    #[error("parameter {parameter} has the dimensions {first} and {second}")]
    DimensionConflict {
        /// The parameter.
        parameter: String,
        /// The first dimension.
        first: String,
        /// The second dimension.
        second: String,
    },
    /// Parameters of odd or non-integer mass dimension.
    #[error(
        "model {model}: parameters of odd or non-integer mass dimension {parameters:?}; the operator \
         bases are only validated for even parameter dimensions"
    )]
    OddParameterDimension {
        /// The model.
        model: String,
        /// The parameters and their dimensions.
        parameters: Vec<(String, String)>,
    },
    /// Parameters of negative mass dimension: operators of dimension above four.
    #[error(
        "model {model}: parameters of negative mass dimension {parameters:?}, i.e. operators of mass \
         dimension above four, which the renormalisation of this crate does not treat"
    )]
    NonRenormalisable {
        /// The model.
        model: String,
        /// The parameters and their dimensions.
        parameters: Vec<(String, String)>,
    },
    /// An error of the field registry: an unknown field or multiplet named in
    /// a query, or an inconsistent derived table (an internal error; a name
    /// collision of the specification is [`SpecError::ReservedName`]).
    #[error(transparent)]
    Fields(#[from] FieldError),
    /// An error of exact arithmetic (a missing root, a reconstruction).
    #[error(transparent)]
    Exact(#[from] ExactError),
    /// An error of the group module outside the declarations.
    #[error(transparent)]
    GroupEvaluation(GroupError),
}

impl From<GroupError> for SpecError {
    fn from(error: GroupError) -> Self {
        SpecError::GroupEvaluation(error)
    }
}

// ---------------------------------------------------------------------------------------------- multiplicity

/// A plain name: an ASCII letter, then ASCII letters, digits or `_`.
fn plain_name(s: &str) -> bool {
    let mut chars = s.chars();
    chars.next().is_some_and(|c| c.is_ascii_alphabetic())
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
}

/// The flavour multiplicity of a specification (`generations`): a number of
/// generations, or a symbol (`generations = "N_g"`) that stays a variable of
/// every result.
///
/// A symbolic multiplicity is never given a value. Flavour is evaluated on
/// random matrices of a *sampling size* `M` ([`SamplingSize`]): words in the
/// flavour matrices are told apart there, while `N_g` (a closed generation
/// cycle without a matrix) is an independent variable. Every place that would
/// turn the multiplicity into a value refuses by name ([`NumericFlavourTrace`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::{Model, ModelSpec, Multiplicity};
///
/// let spec = ModelSpec::from_toml(Model::builtin_text("sm_ng").unwrap())?;
/// assert_eq!(spec.generations, Multiplicity::Symbol("N_g".into()));
/// assert_eq!(spec.generations.to_string(), "N_g");
/// assert_eq!(Multiplicity::Number(3).to_string(), "3");
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Multiplicity {
    /// A number of generations (at least one).
    Number(usize),
    /// A symbolic number of generations.
    Symbol(String),
}

impl Multiplicity {
    /// The number of generations of a numeric multiplicity.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::Multiplicity;
    ///
    /// assert_eq!((Multiplicity::Number(3).number(), Multiplicity::Symbol("N_g".into()).number()), (Some(3), None));
    /// ```
    pub fn number(&self) -> Option<usize> {
        match self {
            Multiplicity::Number(n) => Some(*n),
            Multiplicity::Symbol(_) => None,
        }
    }

    /// The name of a symbolic multiplicity.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::Multiplicity;
    ///
    /// assert_eq!(Multiplicity::Symbol("N_g".into()).symbol(), Some("N_g"));
    /// assert_eq!(Multiplicity::Number(1).symbol(), None);
    /// ```
    pub fn symbol(&self) -> Option<&str> {
        match self {
            Multiplicity::Number(_) => None,
            Multiplicity::Symbol(s) => Some(s),
        }
    }
}

impl fmt::Display for Multiplicity {
    /// The number, or the symbol's name.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Multiplicity::Number(n) => write!(f, "{n}"),
            Multiplicity::Symbol(s) => f.write_str(s),
        }
    }
}

/// The sampling size `M` of a model with a symbolic multiplicity: the
/// dimension of the random flavour matrices and vectors that tell words
/// apart. `minimum` is what the evaluated objects need (derived from the
/// classes and the loop order, `flavour::sampling_minimum`; for an order step
/// `classes::step_sampling_minimum`), `margin` is
/// declared; both are recorded, the size is their sum. `M` is never the value
/// of the multiplicity.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::SamplingSize;
///
/// let m = SamplingSize { minimum: 5, margin: 2 };
/// assert_eq!((m.size(), m.to_string()), (7, "7 (minimum 5, margin 2)".to_owned()));
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SamplingSize {
    /// The derived minimum.
    pub minimum: usize,
    /// The declared margin.
    pub margin: usize,
}

impl SamplingSize {
    /// `minimum + margin` (saturating; [`Model::sampled`] refuses a sum that
    /// does not fit).
    pub fn size(&self) -> usize {
        self.minimum.saturating_add(self.margin)
    }
}

impl fmt::Display for SamplingSize {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} (minimum {}, margin {})",
            self.size(),
            self.minimum,
            self.margin
        )
    }
}

/// The guard of a symbolic multiplicity: an operation would give `N_g` a
/// value (the trace of the identity of a flavour space: a closed flavour delta,
/// an empty trace, a sum over generation components, a weight by the number
/// of generations). Refused by name wherever it would happen; a model with a
/// numeric multiplicity never refuses.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::{Model, SamplingSize};
///
/// let m = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?;
/// let refused = m.refuse_flavour_trace("a test", "delta(flav(1),flav(1))").unwrap_err();
/// assert!(refused.to_string().starts_with("NumericFlavourTrace: model sm_ng"));
/// assert!(Model::builtin("sm")?.refuse_flavour_trace("a test", "anything").is_ok());
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Error)]
#[error(
    "NumericFlavourTrace: model {model}: {site}: {what} would give the symbolic multiplicity {multiplicity} a value"
)]
pub struct NumericFlavourTrace {
    /// The model.
    pub model: String,
    /// The multiplicity symbol.
    pub multiplicity: String,
    /// Where (module and operation).
    pub site: String,
    /// What would have been evaluated.
    pub what: String,
}

// ---------------------------------------------------------------------------------------------- document

/// A TOML value with its tables in source order (independent of the
/// `preserve_order` feature of `toml`: the order is read from the spans).
#[derive(Clone, Debug)]
enum Doc {
    Str(String),
    Int(i64),
    Float(String),
    Bool(bool),
    Array(Vec<Doc>),
    Table(Vec<(String, Doc)>),
    Datetime,
}

impl Doc {
    fn read(value: &Spanned<DeValue<'_>>) -> Result<Doc, SpecError> {
        Ok(match value.get_ref() {
            DeValue::String(s) => Doc::Str(s.to_string()),
            DeValue::Integer(i) => {
                Doc::Int(i64::from_str_radix(i.as_str(), i.radix()).map_err(|_| {
                    SpecError::Toml(format!("integer {i} does not fit into 64 bits"))
                })?)
            }
            DeValue::Float(x) => Doc::Float(x.as_str().to_owned()),
            DeValue::Boolean(b) => Doc::Bool(*b),
            DeValue::Datetime(_) => Doc::Datetime,
            DeValue::Array(items) => {
                Doc::Array(items.iter().map(Doc::read).collect::<Result<_, _>>()?)
            }
            DeValue::Table(table) => Doc::table(table)?,
        })
    }

    fn table(table: &DeTable<'_>) -> Result<Doc, SpecError> {
        let mut entries: Vec<(usize, String, Doc)> = table
            .iter()
            .map(|(k, v)| Ok((k.span().start, k.get_ref().to_string(), Doc::read(v)?)))
            .collect::<Result<_, SpecError>>()?;
        entries.sort_by_key(|(start, _, _)| *start);
        Ok(Doc::Table(
            entries.into_iter().map(|(_, k, v)| (k, v)).collect(),
        ))
    }

    /// The text of a scalar value as Python's `str()` gives it for the values
    /// a specification uses (strings, numbers).
    fn scalar_text(&self) -> Option<Cow<'_, str>> {
        match self {
            Doc::Str(s) => Some(Cow::Borrowed(s)),
            Doc::Int(i) => Some(Cow::Owned(i.to_string())),
            Doc::Float(x) => Some(Cow::Borrowed(x)),
            _ => None,
        }
    }
}

/// The entries of one table of the document, consumed key by key; the keys
/// left over are refused.
struct Entries {
    context: String,
    entries: Vec<(String, Doc)>,
}

impl Entries {
    fn new(context: impl Into<String>, doc: Doc) -> Result<Self, SpecError> {
        let context = context.into();
        match doc {
            Doc::Table(entries) => Ok(Self { context, entries }),
            _ => Err(SpecError::WrongType {
                context: context.clone(),
                key: context,
                expected: "a table",
            }),
        }
    }

    fn take(&mut self, key: &str) -> Option<Doc> {
        let k = self.entries.iter().position(|(name, _)| name == key)?;
        Some(self.entries.remove(k).1)
    }

    fn wrong(&self, key: &str, expected: &'static str) -> SpecError {
        SpecError::WrongType {
            context: self.context.clone(),
            key: key.to_owned(),
            expected,
        }
    }

    fn string(&mut self, key: &str) -> Result<Option<String>, SpecError> {
        match self.take(key) {
            None => Ok(None),
            Some(Doc::Str(s)) => Ok(Some(s)),
            Some(_) => Err(self.wrong(key, "a string")),
        }
    }

    fn required_string(&mut self, key: &str) -> Result<String, SpecError> {
        self.string(key)?.ok_or_else(|| SpecError::MissingKey {
            context: self.context.clone(),
            key: key.to_owned(),
        })
    }

    fn boolean(&mut self, key: &str, default: bool) -> Result<bool, SpecError> {
        match self.take(key) {
            None => Ok(default),
            Some(Doc::Bool(b)) => Ok(b),
            Some(_) => Err(self.wrong(key, "true or false")),
        }
    }

    fn rational(&mut self, key: &str) -> Result<Option<Rational>, SpecError> {
        match self.take(key) {
            None => Ok(None),
            Some(value) => {
                let text = value
                    .scalar_text()
                    .ok_or_else(|| self.wrong(key, "a rational number"))?;
                parse_rational(&text)
                    .map(Some)
                    .map_err(|_| self.wrong(key, "a rational number"))
            }
        }
    }

    fn table(&mut self, key: &str) -> Result<Option<Entries>, SpecError> {
        let context = format!("{}.{key}", self.context);
        self.take(key)
            .map(|doc| Entries::new(context, doc))
            .transpose()
    }

    fn array(&mut self, key: &str) -> Result<Vec<Doc>, SpecError> {
        match self.take(key) {
            None => Ok(Vec::new()),
            Some(Doc::Array(items)) => Ok(items),
            Some(_) => Err(self.wrong(key, "an array")),
        }
    }

    /// Refuses any key not consumed.
    fn finish(self) -> Result<(), SpecError> {
        match self.entries.into_iter().next() {
            None => Ok(()),
            Some((key, _)) => Err(SpecError::UnknownKey {
                context: self.context,
                key,
            }),
        }
    }

    /// The remaining entries, in source order.
    fn rest(self) -> Vec<(String, Doc)> {
        self.entries
    }
}

// ---------------------------------------------------------------------------------------------- declarations

/// A chiral fermion multiplet `f`: physical chirality, representation per gauge
/// factor (the factors it is charged under; U(1) entries are charges), and
/// whether it carries the flavour index.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fields::Chirality;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let e = &model.spec().fermions[4];
/// assert_eq!((e.name.as_str(), e.chirality, e.flavoured), ("E", Chirality::Right, true));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FermionMultiplet {
    /// The name.
    pub name: String,
    /// The physical chirality.
    pub chirality: Chirality,
    /// Declared representations by factor, in declaration order.
    pub reps: Vec<(String, Rep)>,
    /// Whether the multiplet carries the flavour index.
    pub flavoured: bool,
}

/// A scalar multiplet; a complex scalar has a conjugate field `<name>dag`.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let h = &model.spec().scalars[0];
/// assert!(h.complex && !h.flavoured);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ScalarMultiplet {
    /// The name.
    pub name: String,
    /// Whether the scalar is complex.
    pub complex: bool,
    /// Declared representations by factor, in declaration order.
    pub reps: Vec<(String, Rep)>,
    /// Whether the multiplet carries the flavour index.
    pub flavoured: bool,
}

/// A Lagrangian parameter besides the gauge couplings. `flavour`: a matrix
/// over the flavour indices of the fields it couples (only meaningful when
/// `generations > 1`).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm")?;
/// let y_u = model.spec().parameters.iter().find(|p| p.name == "y_u").unwrap();
/// assert!(!y_u.real && y_u.flavour);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Parameter {
    /// The name.
    pub name: String,
    /// Whether the parameter is real.
    pub real: bool,
    /// Whether the parameter is a flavour matrix.
    pub flavour: bool,
}

/// A matrix-valued parameter (`generations > 1`): `y(i, j)` with `i` in the
/// flavour space of the `row` multiplet (the barred fermion of its Yukawa
/// terms) and `j` in that of the `column` multiplet.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm")?;
/// let y_e = &model.flavour_matrices()[2];
/// assert_eq!((y_e.name.as_str(), y_e.row.as_str(), y_e.column.as_str()), ("y_e", "L", "E"));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlavourMatrix {
    /// The parameter.
    pub name: String,
    /// The row multiplet.
    pub row: String,
    /// The column multiplet.
    pub column: String,
}

/// `factor * coupling * prod_k (phi_{i_k}^dagger phi_{j_k})` in `V`
/// (`L` contains `-V`).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert_eq!(model.spec().potential[1].bilinears.len(), 2); // lambda (H^dag H)^2
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PotentialTerm {
    /// The coupling.
    pub coupling: String,
    /// The bilinears `(phi_i, phi_j)` of scalar multiplets.
    pub bilinears: Vec<(String, String)>,
    /// The rational factor.
    pub factor: Rational,
}

/// `-coupling * fermion_bar scalar fermion + h.c.` in `L`; `scalar` is a
/// scalar field or its conjugate (`Hdag`).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert_eq!(model.spec().yukawas[0].scalar, "Hdag");
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct YukawaTerm {
    /// The coupling.
    pub coupling: String,
    /// The barred fermion multiplet.
    pub fermion_bar: String,
    /// The scalar field or its conjugate.
    pub scalar: String,
    /// The fermion multiplet.
    pub fermion: String,
}

/// The coefficient `xi` of the linear covariant gauge: a parameter or a number.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::GaugeParameter;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert_eq!(model.spec().gauge_fixing, GaugeParameter::Parameter("xi".into()));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GaugeParameter {
    /// A parameter of the model.
    Parameter(String),
    /// A number.
    Number(Rational),
}

/// The regularisation of the regulated action. Only the report's choice is
/// implemented: BMHV with sterile partners, a `d`-dimensional fermion kinetic
/// term, barred physical gauge vertices and `d`-dimensional bosons; anything
/// else is refused by name ([`SpecError::UnsupportedRegularisation`]).
/// It corresponds to `feynkit_model::RegularizationScheme::Bmhv`; that enum's
/// `Ndr` has no counterpart here, by design (a test keeps the two in step).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::{Model, Regularisation};
///
/// assert_eq!(Model::builtin("sm")?.spec().regularisation, Regularisation::Bmhv);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Regularisation {
    /// Breitenlohner-Maison-'t Hooft-Veltman with the report's options.
    Bmhv,
}

/// A model specification as declared: the input of [`Model::new`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::ModelSpec;
///
/// let spec = ModelSpec::from_toml(feynkit_renorm::spec::Model::builtin_text("toy_flavour").unwrap())?;
/// assert_eq!(spec.name.as_str(), "toy_flavour");
/// assert_eq!(spec.generations, feynkit_renorm::spec::Multiplicity::Number(2));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelSpec {
    /// The model name.
    pub name: String,
    /// The flavour multiplicity (a number or a symbol).
    pub generations: Multiplicity,
    /// The gauge group.
    pub group: GaugeGroup,
    /// The fermion multiplets.
    pub fermions: Vec<FermionMultiplet>,
    /// The scalar multiplets.
    pub scalars: Vec<ScalarMultiplet>,
    /// The parameters besides the gauge couplings (the gauge parameter last
    /// when it is a parameter that was not declared).
    pub parameters: Vec<Parameter>,
    /// The scalar potential.
    pub potential: Vec<PotentialTerm>,
    /// The Yukawa terms.
    pub yukawas: Vec<YukawaTerm>,
    /// The parameter of the linear covariant gauge.
    pub gauge_fixing: GaugeParameter,
    /// The regularisation scheme (with the report's fixed options).
    pub regularisation: Regularisation,
}

const TOP_KEYS: [&str; 10] = [
    "name",
    "generations",
    "gauge",
    "fermions",
    "scalars",
    "parameters",
    "potential",
    "yukawa",
    "gauge_fixing",
    "regularisation",
];

impl ModelSpec {
    /// Reads a specification document (TOML). Refuses unknown keys at every
    /// level, unsupported groups and representations, and options other than
    /// the report's, each by name.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, ModelSpec, SpecError};
    ///
    /// let text = Model::builtin_text("sm_one_family").unwrap();
    /// assert_eq!(ModelSpec::from_toml(text)?.fermions.len(), 5);
    /// let bad = text.replace("gauge_vertex = \"barred_physical\"", "gauge_vertex = \"full\"");
    /// assert!(matches!(ModelSpec::from_toml(&bad), Err(SpecError::UnsupportedRegularisation { .. })));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn from_toml(text: &str) -> Result<Self, SpecError> {
        let table = DeTable::parse(text).map_err(|error| SpecError::Toml(error.to_string()))?;
        let mut doc = Entries::new("specification", Doc::table(table.get_ref())?)?;
        if let Some((key, _)) = doc
            .entries
            .iter()
            .find(|(k, _)| !TOP_KEYS.contains(&k.as_str()))
        {
            return Err(SpecError::UnknownKey {
                context: "specification".into(),
                key: key.clone(),
            });
        }
        let name = doc.required_string("name")?;
        let generations = match doc.take("generations") {
            None => Multiplicity::Number(1),
            Some(Doc::Int(n)) if n >= 1 => Multiplicity::Number(n as usize),
            Some(Doc::Int(n)) => return Err(SpecError::Generations(n)),
            Some(Doc::Str(s)) => {
                if !plain_name(&s) {
                    return Err(SpecError::MultiplicityName(s));
                }
                Multiplicity::Symbol(s)
            }
            Some(_) => {
                return Err(doc.wrong(
                    "generations",
                    "an integer or the name of a symbolic multiplicity",
                ));
            }
        };

        let mut factors = Vec::new();
        let gauge = doc.table("gauge")?.ok_or_else(|| SpecError::MissingKey {
            context: "specification".into(),
            key: "gauge".into(),
        })?;
        for (factor, entry) in gauge.rest() {
            let mut entry = Entries::new(format!("gauge.{factor}"), entry)?;
            let group = entry.required_string("group")?;
            let coupling = entry.required_string("coupling")?;
            entry.finish()?;
            factors.push(
                GaugeFactor::new(&factor, &group, &coupling).map_err(|source| {
                    SpecError::Group {
                        factor: factor.clone(),
                        source,
                    }
                })?,
            );
        }
        let group = GaugeGroup::new(factors).map_err(|error| match error {
            GroupError::DuplicateFactor(name) => SpecError::DuplicateName(name),
            other => SpecError::GroupEvaluation(other),
        })?;

        let reps_of = |multiplet: &str,
                       rest: Vec<(String, Doc)>|
         -> Result<Vec<(String, Rep)>, SpecError> {
            rest.into_iter()
                .map(|(key, value)| {
                    let factor = group.factor(&key).ok_or_else(|| SpecError::UnknownFactor {
                        multiplet: multiplet.to_owned(),
                        factor: key.clone(),
                    })?;
                    let refuse = |source| SpecError::Representation {
                        multiplet: multiplet.to_owned(),
                        source,
                    };
                    let rep = match value.scalar_text() {
                        Some(text) => factor.parse_rep(&text).map_err(refuse)?,
                        None => {
                            return Err(refuse(
                                factor.parse_rep("(not a string or number)").unwrap_err(),
                            ));
                        }
                    };
                    Ok((key, rep))
                })
                .collect()
        };

        let mut fermions = Vec::new();
        if let Some(table) = doc.table("fermions")? {
            for (name, entry) in table.rest() {
                let mut entry = Entries::new(format!("fermions.{name}"), entry)?;
                let chirality = match entry.required_string("chirality")?.as_str() {
                    "L" => Chirality::Left,
                    "R" => Chirality::Right,
                    other => {
                        return Err(SpecError::UnsupportedChirality {
                            multiplet: name,
                            chirality: other.to_owned(),
                        });
                    }
                };
                let flavoured = entry.boolean("flavoured", true)?;
                let reps = reps_of(&name, entry.rest())?;
                fermions.push(FermionMultiplet {
                    name,
                    chirality,
                    reps,
                    flavoured,
                });
            }
        }

        let mut scalars = Vec::new();
        if let Some(table) = doc.table("scalars")? {
            for (name, entry) in table.rest() {
                let mut entry = Entries::new(format!("scalars.{name}"), entry)?;
                let complex = entry.boolean("complex", true)?;
                let flavoured = entry.boolean("flavoured", false)?;
                let reps = reps_of(&name, entry.rest())?;
                scalars.push(ScalarMultiplet {
                    name,
                    complex,
                    reps,
                    flavoured,
                });
            }
        }

        let mut parameters = Vec::new();
        if let Some(table) = doc.table("parameters")? {
            for (name, entry) in table.rest() {
                let mut entry = Entries::new(format!("parameters.{name}"), entry)?;
                let real = entry.boolean("real", true)?;
                let flavour = entry.boolean("flavour", false)?;
                entry.finish()?;
                if parameters.iter().any(|p: &Parameter| p.name == name) {
                    return Err(SpecError::DuplicateParameter(name));
                }
                parameters.push(Parameter {
                    name,
                    real,
                    flavour,
                });
            }
        }

        let gauge_fixing = {
            let (kind, xi) = match doc.table("gauge_fixing")? {
                None => ("linear_covariant".to_owned(), Doc::Str("xi".into())),
                Some(mut gf) => {
                    let kind = gf.string("kind")?.unwrap_or_else(|| "(missing)".into());
                    let xi = gf.take("xi").unwrap_or_else(|| Doc::Str("xi".into()));
                    gf.finish()?;
                    (kind, xi)
                }
            };
            if kind != "linear_covariant" {
                return Err(SpecError::UnsupportedGaugeFixing(kind));
            }
            let text = xi.scalar_text().ok_or_else(|| SpecError::WrongType {
                context: "specification.gauge_fixing".into(),
                key: "xi".into(),
                expected: "a parameter name or a number",
            })?;
            match parse_rational(&text) {
                Ok(q) => GaugeParameter::Number(q),
                Err(_) => {
                    let name = text.into_owned();
                    if !parameters.iter().any(|p| p.name == name) {
                        parameters.push(Parameter {
                            name: name.clone(),
                            real: true,
                            flavour: false,
                        });
                    }
                    GaugeParameter::Parameter(name)
                }
            }
        };

        let mut potential = Vec::new();
        for (k, term) in doc.array("potential")?.into_iter().enumerate() {
            let mut term = Entries::new(format!("potential[{k}]"), term)?;
            let coupling = term.required_string("coupling")?;
            let mut bilinears = Vec::new();
            for pair in term.array("bilinears")? {
                match pair {
                    Doc::Array(items) => match items.as_slice() {
                        [Doc::Str(a), Doc::Str(b)] => bilinears.push((a.clone(), b.clone())),
                        _ => return Err(term.wrong("bilinears", "a list of pairs of scalar names")),
                    },
                    _ => return Err(term.wrong("bilinears", "a list of pairs of scalar names")),
                }
            }
            let factor = term
                .rational("factor")?
                .unwrap_or_else(|| Rational::from(1));
            term.finish()?;
            potential.push(PotentialTerm {
                coupling,
                bilinears,
                factor,
            });
        }

        let mut yukawas = Vec::new();
        for (k, term) in doc.array("yukawa")?.into_iter().enumerate() {
            let mut term = Entries::new(format!("yukawa[{k}]"), term)?;
            let yukawa = YukawaTerm {
                coupling: term.required_string("coupling")?,
                fermion_bar: term.required_string("fermion_bar")?,
                scalar: term.required_string("scalar")?,
                fermion: term.required_string("fermion")?,
            };
            term.finish()?;
            yukawas.push(yukawa);
        }

        let regularisation = match doc.table("regularisation")? {
            None => Regularisation::Bmhv,
            Some(reg) => Self::regularisation(reg)?,
        };
        doc.finish()?;
        Ok(Self {
            name,
            generations,
            group,
            fermions,
            scalars,
            parameters,
            potential,
            yukawas,
            gauge_fixing,
            regularisation,
        })
    }

    /// The report's regularisation is the only one implemented: BMHV with
    /// sterile partners, a `d`-dimensional fermion kinetic term, barred physical
    /// gauge vertices and `d`-dimensional bosons.
    fn regularisation(mut reg: Entries) -> Result<Regularisation, SpecError> {
        const ALLOWED: [(&str, &str); 4] = [
            ("sterile_partners", "true"),
            ("fermion_kinetic", "d_dimensional"),
            ("gauge_vertex", "barred_physical"),
            ("bosonic", "d_dimensional"),
        ];
        let refuse = |option: &str, value: String| SpecError::UnsupportedRegularisation {
            option: option.to_owned(),
            value,
        };
        let text = |doc: Doc| match doc {
            Doc::Str(s) => s,
            Doc::Bool(b) => b.to_string(),
            other => format!("{other:?}"),
        };
        let scheme = match reg.take("scheme").map(text) {
            None => Regularisation::Bmhv,
            Some(s) if s == "BMHV" => Regularisation::Bmhv,
            Some(s) => return Err(refuse("scheme", s)),
        };
        for (option, allowed) in ALLOWED {
            if let Some(value) = reg.take(option) {
                let is_bool = matches!(value, Doc::Bool(_));
                let value = text(value);
                if value != allowed || (option == "sterile_partners") != is_bool {
                    return Err(refuse(option, value));
                }
            }
        }
        reg.finish()?;
        Ok(scheme)
    }
}

// ---------------------------------------------------------------------------------------------- the model

/// The two invariants a Yukawa contraction can use.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::{Invariant, Model};
///
/// let model = Model::builtin("sm_one_family")?;
/// let y_u = model.yukawa_structure(&model.spec().yukawas[0])?;
/// assert_eq!(y_u.contractions[1].invariant, Invariant::Epsilon);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Invariant {
    /// `delta` of a pair (F, Fbar) or (A, A).
    Delta,
    /// `epsilon` of two F (or two Fbar) of SU(2).
    Epsilon,
}

/// The contraction of one non-abelian factor in a Yukawa term: the invariant and
/// the two legs, each as (field, slot) with field 0 = `fermion_bar`, 1 =
/// `scalar`, 2 = `fermion` and the position of the group slot.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::{Invariant, Model, YukawaContraction};
///
/// let model = Model::builtin("sm_one_family")?;
/// let y_e = model.yukawa_structure(&model.spec().yukawas[2])?;
/// let w = YukawaContraction { factor: "W".into(), invariant: Invariant::Delta, legs: [(0, 1), (1, 0)] };
/// assert_eq!(y_e.contractions, vec![w]);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct YukawaContraction {
    /// The factor.
    pub factor: String,
    /// The invariant.
    pub invariant: Invariant,
    /// The two legs (field, slot).
    pub legs: [(usize, usize); 2],
}

/// The derived structure of a Yukawa term: the chirality of the projector between
/// `fermion_bar` and `fermion`, and the group contractions per non-abelian
/// factor.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fields::Chirality;
/// use feynkit_renorm::spec::Model;
///
/// let model = Model::builtin("sm_one_family")?;
/// let y_d = model.yukawa_structure(&model.spec().yukawas[1])?;
/// assert_eq!(y_d.projector, Chirality::Right);
/// assert_eq!(y_d.contractions.len(), 2);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct YukawaStructure {
    /// The projector `P_L` or `P_R`: the chirality of `fermion`.
    pub projector: Chirality,
    /// The contractions of the non-abelian factors.
    pub contractions: Vec<YukawaContraction>,
}

/// The group invariants of a model (report eq:invariants) at one generation,
/// as coefficients of the squared couplings.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::PrimeField;
/// use symbolica::domains::rational::Rational;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let invariants = model.group_invariants(&PrimeField::standard())?;
/// assert_eq!(invariants.dynkin("U", "B"), Some(Rational::new(4, 3))); // S_U^(B) = 4/3 gp^2
/// assert_eq!(invariants.adjoint, vec![Rational::from(3), Rational::from(2), Rational::from(0)]);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GroupInvariants {
    /// The factors, in group order.
    pub factors: Vec<String>,
    /// Per matter multiplet (fermions, then scalars, in specification order).
    pub multiplets: Vec<(String, MultipletInvariants)>,
    /// `C_ad / g_r^2` per factor: `C_2(A)` for SU(N), 0 for U(1).
    pub adjoint: Vec<Rational>,
}

impl GroupInvariants {
    fn multiplet(&self, multiplet: &str) -> Option<&MultipletInvariants> {
        self.multiplets
            .iter()
            .find(|(m, _)| m == multiplet)
            .map(|(_, inv)| inv)
    }

    fn factor_index(&self, factor: &str) -> Option<usize> {
        self.factors.iter().position(|f| f == factor)
    }

    /// `S^(r) / g_r^2` of a multiplet: `Tr(cal(T)^a cal(T)^b) = S delta^{ab}`
    /// over all group components of the multiplet, `a, b` in factor `r`.
    ///
    /// # Examples
    ///
    /// See [`GroupInvariants`].
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let inv = model.group_invariants(&feynkit_renorm::exact::PrimeField::standard())?;
    /// assert_eq!(inv.dynkin("Q", "W"), Some(Rational::new(3, 2)));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn dynkin(&self, multiplet: &str, factor: &str) -> Option<Rational> {
        Some(self.multiplet(multiplet)?.dynkin[self.factor_index(factor)?].clone())
    }

    /// The coefficient of `g_r^2` in the Casimir `C` of a multiplet,
    /// `sum_b cal(T)^b cal(T)^b = C 1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let inv = model.group_invariants(&feynkit_renorm::exact::PrimeField::standard())?;
    /// assert_eq!(inv.casimir("Q", "B"), Some(Rational::new(1, 36)));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn casimir(&self, multiplet: &str, factor: &str) -> Option<Rational> {
        Some(self.multiplet(multiplet)?.casimir[self.factor_index(factor)?].clone())
    }
}

/// The anomaly trace of one fermion multiplet and its weight in the anomaly
/// of the model: `+1` (left-handed) or `-1` (right-handed), times the number
/// of generations for a flavoured multiplet.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::PrimeField;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm")?;
/// let parts = model.anomaly_contributions(&PrimeField::standard())?;
/// assert_eq!(parts.iter().map(|p| p.weight).collect::<Vec<_>>(), vec![3, -3, -3, 3, -3]);
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AnomalyContribution {
    /// The fermion multiplet.
    pub multiplet: String,
    /// The weight in the sum.
    pub weight: i64,
    /// `Tr(T^a {T^b, T^c})` over the multiplet's group components at unit
    /// couplings ([`GaugeGroup::anomaly_trace`]).
    pub trace: FieldArray,
}

/// A validated model specification and its derived data: the field registry,
/// the flavour matrices and the mass dimensions of the parameters.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::Model;
///
/// let model = Model::builtin("sm")?;
/// assert_eq!(model.generations(), 3);
/// assert!(model.is_matrix("y_d"));
/// let q = model.fields().get("Q").unwrap();
/// assert_eq!(q.slots.last().unwrap().space.key(), "flavour");
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Model {
    spec: ModelSpec,
    sampling: Option<SamplingSize>,
    fields: FieldTable,
    flavour_matrices: Vec<FlavourMatrix>,
    parameter_dimensions: Vec<(String, Rational)>,
}

const BUILTIN: [(&str, &str); 4] = [
    (
        "sm_one_family",
        include_str!("../models/sm_one_family.toml"),
    ),
    ("sm", include_str!("../models/sm.toml")),
    ("toy_flavour", include_str!("../models/toy_flavour.toml")),
    ("sm_ng", include_str!("../models/sm_ng.toml")),
];

impl fmt::Display for Model {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "model {} ({} fields)", self.spec.name, self.fields.len())
    }
}

impl Model {
    /// Validates a specification and derives the field table, the flavour
    /// matrices and the parameter dimensions.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, ModelSpec};
    ///
    /// let spec = ModelSpec::from_toml(Model::builtin_text("toy_flavour").unwrap())?;
    /// assert_eq!(Model::new(spec)?.fields().len(), 22);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    ///
    /// A specification with a symbolic multiplicity is refused
    /// ([`SpecError::NoSamplingSize`]): build it with [`Model::sampled`].
    pub fn new(spec: ModelSpec) -> Result<Self, SpecError> {
        if let Multiplicity::Symbol(symbol) = &spec.generations {
            return Err(SpecError::NoSamplingSize {
                model: spec.name.clone(),
                multiplicity: symbol.clone(),
            });
        }
        Self::derive(spec, None)
    }

    /// A model with a symbolic multiplicity, evaluated on flavour matrices of
    /// the sampling size `M = sampling.size()` ([`Model::generations`]).
    /// Refuses a numeric multiplicity ([`SpecError::NumericMultiplicity`]), a
    /// declared minimum below two (a margin does not make up for it) and a
    /// size that overflows ([`SpecError::SamplingSize`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, ModelSpec, SamplingSize, SpecError};
    ///
    /// let spec = Model::builtin_spec("sm_ng")?;
    /// assert!(matches!(Model::new(spec.clone()), Err(SpecError::NoSamplingSize { .. })));
    /// let m = Model::sampled(spec, SamplingSize { minimum: 7, margin: 2 })?;
    /// assert_eq!((m.generations(), m.multiplicity().to_string()), (9, "N_g".to_owned()));
    /// assert!(m.is_matrix("y_u"));
    /// let too_small = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 1, margin: 0 });
    /// assert!(matches!(too_small, Err(SpecError::SamplingSize { size: 1, .. })));
    /// // the margin does not make up for a minimum below two
    /// let hidden = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 1, margin: 4 });
    /// assert!(matches!(hidden, Err(SpecError::SamplingSize { minimum: 1, .. })));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn sampled(spec: ModelSpec, sampling: SamplingSize) -> Result<Self, SpecError> {
        if let Multiplicity::Number(generations) = spec.generations {
            return Err(SpecError::NumericMultiplicity {
                model: spec.name.clone(),
                generations,
            });
        }
        if sampling.minimum < 2 || sampling.minimum.checked_add(sampling.margin).is_none() {
            return Err(SpecError::SamplingSize {
                model: spec.name.clone(),
                size: sampling.size(),
                minimum: sampling.minimum,
            });
        }
        Self::derive(spec, Some(sampling))
    }

    /// The same symbolic model at another sampling size ([`Model::sampled`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, SamplingSize};
    ///
    /// let m = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?;
    /// let n = m.with_sampling_dimension(SamplingSize { minimum: 5, margin: 4 })?;
    /// assert_eq!((m.generations(), n.generations()), (5, 9));
    /// assert_eq!(n.sampling(), Some(SamplingSize { minimum: 5, margin: 4 }));
    /// assert!(Model::builtin("sm")?.with_sampling_dimension(SamplingSize { minimum: 5, margin: 0 }).is_err());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn with_sampling_dimension(&self, sampling: SamplingSize) -> Result<Self, SpecError> {
        Self::sampled(self.spec.clone(), sampling)
    }

    fn derive(spec: ModelSpec, sampling: Option<SamplingSize>) -> Result<Self, SpecError> {
        let mut model = Self {
            spec,
            sampling,
            fields: FieldTable::new(Vec::new())?,
            flavour_matrices: Vec::new(),
            parameter_dimensions: Vec::new(),
        };
        model.validate()?;
        model.flavour_matrices = model.derive_flavour_matrices()?;
        let infos = model.derive_fields()?;
        let mut seen = BTreeSet::new();
        if let Some(clash) = infos.iter().find(|info| !seen.insert(info.name.as_str())) {
            return Err(SpecError::ReservedName(clash.name.clone()));
        }
        model.fields = FieldTable::new(infos)?;
        model.parameter_dimensions = model.derive_parameter_dimensions()?;
        model.check_parameter_dimensions()?;
        Ok(model)
    }

    /// Reads and validates a specification document.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, SpecError};
    ///
    /// // a dimension-six operator c6 (H^dag H)^3: refused by name
    /// let text = Model::builtin_text("sm_one_family").unwrap().replace("lambda = {}", "lambda = {}\nc6 = {}");
    /// let pairs = r#"[["H", "H"], ["H", "H"], ["H", "H"]]"#;
    /// let dim6 = format!("{text}\n[[potential]]\ncoupling = \"c6\"\nbilinears = {pairs}\n");
    /// assert!(matches!(Model::from_toml(&dim6), Err(SpecError::NonRenormalisable { .. })));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn from_toml(text: &str) -> Result<Self, SpecError> {
        Self::new(ModelSpec::from_toml(text)?)
    }

    /// The text of a specification shipped with the crate (`sm_one_family`,
    /// `sm`, `toy_flavour`: copies of the Python oracle's
    /// `hepkit_renorm/models/*.toml`).
    ///
    /// # Examples
    ///
    /// ```
    /// let text = feynkit_renorm::spec::Model::builtin_text("sm").unwrap();
    /// assert!(text.contains("generations = 3"));
    /// ```
    pub fn builtin_text(name: &str) -> Option<&'static str> {
        BUILTIN
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, text)| *text)
    }

    /// A specification shipped with the crate, validated.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, SpecError};
    ///
    /// assert_eq!(Model::builtin("toy_flavour")?.name(), "toy_flavour");
    /// assert!(matches!(Model::builtin("mssm"), Err(SpecError::UnknownModel(_))));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn builtin(name: &str) -> Result<Self, SpecError> {
        Self::new(Self::builtin_spec(name)?)
    }

    /// The specification of a model shipped with the crate.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, Multiplicity};
    ///
    /// assert_eq!(Model::builtin_spec("sm")?.generations, Multiplicity::Number(3));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn builtin_spec(name: &str) -> Result<ModelSpec, SpecError> {
        ModelSpec::from_toml(
            Self::builtin_text(name).ok_or_else(|| SpecError::UnknownModel(name.to_owned()))?,
        )
    }

    /// A model with a symbolic multiplicity shipped with the crate, at a
    /// sampling size ([`Model::sampled`]).
    ///
    /// # Examples
    ///
    /// See [`Model::sampled`].
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, SamplingSize};
    ///
    /// let m = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?;
    /// assert_eq!(m.name(), "sm_ng");
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn builtin_sampled(name: &str, sampling: SamplingSize) -> Result<Self, SpecError> {
        Self::sampled(Self::builtin_spec(name)?, sampling)
    }

    /// The specification as declared.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(model.spec().scalars.len(), 1);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn spec(&self) -> &ModelSpec {
        &self.spec
    }

    /// The model name.
    ///
    /// # Examples
    ///
    /// See [`Model::builtin`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::spec::Model::builtin("sm")?.name(), "sm");
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn name(&self) -> &str {
        &self.spec.name
    }

    /// The dimension of the flavour index: the number of generations of a
    /// numeric multiplicity, the sampling size `M` of a symbolic one (never the
    /// value of the multiplicity: [`Model::multiplicity`]).
    ///
    /// # Examples
    ///
    /// See [`Model`] and [`Model::sampled`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::spec::Model::builtin("sm_one_family")?.generations(), 1);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn generations(&self) -> usize {
        match (&self.spec.generations, self.sampling) {
            (Multiplicity::Number(n), _) => *n,
            (Multiplicity::Symbol(_), Some(m)) => m.size(),
            (Multiplicity::Symbol(_), None) => {
                unreachable!("a symbolic model is only built with a sampling size (Model::sampled)")
            }
        }
    }

    /// The flavour multiplicity as declared (`generations`).
    ///
    /// # Examples
    ///
    /// See [`Model::sampled`].
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, Multiplicity};
    ///
    /// assert_eq!(Model::builtin("sm")?.multiplicity(), &Multiplicity::Number(3));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn multiplicity(&self) -> &Multiplicity {
        &self.spec.generations
    }

    /// True if the multiplicity is a symbol.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Model, SamplingSize};
    ///
    /// assert!(!Model::builtin("sm")?.is_symbolic());
    /// assert!(Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?.is_symbolic());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn is_symbolic(&self) -> bool {
        matches!(self.spec.generations, Multiplicity::Symbol(_))
    }

    /// The sampling size of a symbolic model (`None` for a numeric one).
    ///
    /// # Examples
    ///
    /// See [`Model::with_sampling_dimension`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::spec::Model::builtin("sm")?.sampling(), None);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn sampling(&self) -> Option<SamplingSize> {
        self.sampling
    }

    /// `Ok` for a numeric multiplicity; for a symbolic one the refusal
    /// [`NumericFlavourTrace`] of `what` at `site` (the guard of every place
    /// that would give the multiplicity a value).
    ///
    /// # Errors
    ///
    /// [`NumericFlavourTrace`] for a symbolic model.
    ///
    /// # Examples
    ///
    /// See [`NumericFlavourTrace`].
    ///
    /// ```
    /// assert!(feynkit_renorm::spec::Model::builtin("sm_one_family")?.refuse_flavour_trace("x", "y").is_ok());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn refuse_flavour_trace(
        &self,
        site: &str,
        what: impl Into<String>,
    ) -> Result<(), NumericFlavourTrace> {
        match &self.spec.generations {
            Multiplicity::Number(_) => Ok(()),
            Multiplicity::Symbol(symbol) => Err(NumericFlavourTrace {
                model: self.spec.name.clone(),
                multiplicity: symbol.clone(),
                site: site.to_owned(),
                what: what.into(),
            }),
        }
    }

    /// True if flavoured multiplets carry a flavour slot: several generations
    /// or a symbolic multiplicity.
    fn flavoured_form(&self) -> bool {
        match self.spec.generations {
            Multiplicity::Number(n) => n > 1,
            Multiplicity::Symbol(_) => true,
        }
    }

    /// The gauge group.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
    /// assert_eq!(model.group().factors()[0].coupling(), "e");
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn group(&self) -> &GaugeGroup {
        &self.spec.group
    }

    /// The field registry.
    ///
    /// # Examples
    ///
    /// See [`crate::fields`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(model.fields().get("src_Hdag").is_some());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn fields(&self) -> &FieldTable {
        &self.fields
    }

    /// The flavour matrices in parameter order (empty with one generation).
    ///
    /// # Examples
    ///
    /// See [`FlavourMatrix`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(model.flavour_matrices().is_empty());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn flavour_matrices(&self) -> &[FlavourMatrix] {
        &self.flavour_matrices
    }

    /// The mass dimension of every coupling and parameter that occurs in the
    /// classical action, derived from the terms it multiplies (four minus the
    /// dimensions of the fields of the term), in the order gauge couplings,
    /// potential, Yukawa terms, gauge parameter. Parameters that occur in no
    /// term are omitted.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let dims = model.parameter_dimensions();
    /// assert_eq!(dims[3], ("m2".to_owned(), Rational::from(2)));
    /// assert_eq!(dims.len(), 9);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn parameter_dimensions(&self) -> &[(String, Rational)] {
        &self.parameter_dimensions
    }

    /// Whether a parameter is a flavour matrix (`flavour = true` and
    /// `generations > 1`).
    ///
    /// # Examples
    ///
    /// See [`Model`].
    ///
    /// ```
    /// assert!(!feynkit_renorm::spec::Model::builtin("sm_one_family")?.is_matrix("y_u"));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn is_matrix(&self, name: &str) -> bool {
        self.flavour_matrices.iter().any(|m| m.name == name)
    }

    /// The matter multiplets with a flavour slot (empty with one generation),
    /// fermions then scalars, in specification order.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
    /// assert_eq!(model.flavoured_multiplets(), vec!["L", "A", "B"]);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn flavoured_multiplets(&self) -> Vec<&str> {
        if !self.flavoured_form() {
            return Vec::new();
        }
        let fermions = self
            .spec
            .fermions
            .iter()
            .filter(|m| m.flavoured)
            .map(|m| m.name.as_str());
        let scalars = self
            .spec
            .scalars
            .iter()
            .filter(|m| m.flavoured)
            .map(|m| m.name.as_str());
        fermions.chain(scalars).collect()
    }

    fn declared_reps(&self, multiplet: &str) -> Option<&[(String, Rep)]> {
        self.spec
            .fermions
            .iter()
            .find(|m| m.name == multiplet)
            .map(|m| m.reps.as_slice())
            .or_else(|| {
                self.spec
                    .scalars
                    .iter()
                    .find(|m| m.name == multiplet)
                    .map(|m| m.reps.as_slice())
            })
    }

    /// The representation of a matter multiplet under every factor, in group
    /// order (the trivial representation where none is declared).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::Rep;
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let l = model.multiplet_reps("L").unwrap();
    /// assert_eq!(l, vec![Rep::Singlet, Rep::Fundamental, Rep::Charge(Rational::new(-1, 2))]);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn multiplet_reps(&self, multiplet: &str) -> Option<Vec<Rep>> {
        let declared = self.declared_reps(multiplet)?;
        Some(
            self.group()
                .factors()
                .iter()
                .map(|f| {
                    declared
                        .iter()
                        .find(|(name, _)| name == f.name())
                        .map_or_else(|| f.trivial_rep(), |(_, rep)| rep.clone())
                })
                .collect(),
        )
    }

    fn reps(&self, multiplet: &str) -> Vec<Rep> {
        self.multiplet_reps(multiplet)
            .expect("multiplets are checked before their representations are read")
    }

    /// The scalar multiplet of a scalar field or of its conjugate (`Hdag` ->
    /// `H`).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(model.scalar_multiplet("Hdag"), Some("H"));
    /// assert_eq!(model.scalar_multiplet("Q"), None);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn scalar_multiplet<'a>(&'a self, scalar: &str) -> Option<&'a str> {
        let base = scalar
            .strip_suffix("dag")
            .filter(|b| !self.is_scalar(scalar) && self.is_scalar(b));
        let name = base.unwrap_or(scalar);
        self.spec
            .scalars
            .iter()
            .find(|m| m.name == name)
            .map(|m| m.name.as_str())
    }

    fn is_scalar(&self, name: &str) -> bool {
        self.spec.scalars.iter().any(|m| m.name == name)
    }

    fn is_fermion(&self, name: &str) -> bool {
        self.spec.fermions.iter().any(|m| m.name == name)
    }

    fn fermion(&self, name: &str) -> Option<&FermionMultiplet> {
        self.spec.fermions.iter().find(|m| m.name == name)
    }

    fn parameter(&self, name: &str) -> Option<&Parameter> {
        self.spec.parameters.iter().find(|p| p.name == name)
    }

    /// The names of the matter fields (fermions, their conjugates, scalars and
    /// conjugates) in field order.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
    /// assert_eq!(model.matter_fields(), vec!["L", "Lbar", "A", "Abar", "B", "Bbar", "phi", "phidag"]);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn matter_fields(&self) -> Vec<&str> {
        self.fields
            .iter()
            .filter(|f| {
                matches!(
                    f.kind,
                    FieldKind::Fermion
                        | FieldKind::FermionBar
                        | FieldKind::Scalar
                        | FieldKind::ScalarConj
                )
            })
            .map(|f| f.name.as_str())
            .collect()
    }

    // ------------------------------------------------------------------ validation

    fn validate(&self) -> Result<(), SpecError> {
        let spec = &self.spec;
        let mut names: Vec<&str> = spec.group.factors().iter().map(GaugeFactor::name).collect();
        names.extend(spec.fermions.iter().map(|m| m.name.as_str()));
        names.extend(spec.scalars.iter().map(|m| m.name.as_str()));
        for (k, name) in names.iter().enumerate() {
            if names[..k].contains(name) {
                return Err(SpecError::DuplicateName((*name).to_owned()));
            }
        }
        if let Multiplicity::Symbol(symbol) = &spec.generations {
            let coupling = spec.group.factors().iter().any(|f| f.coupling() == symbol);
            if !plain_name(symbol)
                || names.contains(&symbol.as_str())
                || coupling
                || self.parameter(symbol).is_some()
            {
                return Err(SpecError::MultiplicityName(symbol.clone()));
            }
        }
        for factor in spec.group.factors() {
            if self.parameter(factor.coupling()).is_some() {
                return Err(SpecError::CouplingIsParameter(factor.coupling().to_owned()));
            }
        }
        for (multiplet, reps) in spec
            .fermions
            .iter()
            .map(|m| (&m.name, &m.reps))
            .chain(spec.scalars.iter().map(|m| (&m.name, &m.reps)))
        {
            for (factor, rep) in reps {
                let f = spec
                    .group
                    .factor(factor)
                    .ok_or_else(|| SpecError::UnknownFactor {
                        multiplet: multiplet.clone(),
                        factor: factor.clone(),
                    })?;
                f.check_rep(rep)
                    .map_err(|source| SpecError::Representation {
                        multiplet: multiplet.clone(),
                        source,
                    })?;
            }
        }
        for term in &spec.potential {
            self.parameter(&term.coupling)
                .ok_or_else(|| SpecError::UndeclaredParameter(term.coupling.clone()))?;
            if term.bilinears.is_empty() {
                return Err(SpecError::EmptyPotentialTerm(term.coupling.clone()));
            }
            for (a, b) in &term.bilinears {
                if !self.is_scalar(a) || !self.is_scalar(b) {
                    return Err(SpecError::PotentialNotScalars {
                        coupling: term.coupling.clone(),
                        left: a.clone(),
                        right: b.clone(),
                    });
                }
                if self.reps(a) != self.reps(b) {
                    return Err(SpecError::BilinearNotInvariant {
                        coupling: term.coupling.clone(),
                        left: a.clone(),
                        right: b.clone(),
                    });
                }
            }
        }
        for yukawa in &spec.yukawas {
            self.parameter(&yukawa.coupling)
                .ok_or_else(|| SpecError::UndeclaredParameter(yukawa.coupling.clone()))?;
            self.yukawa_structure(yukawa)?;
        }
        if let GaugeParameter::Parameter(xi) = &spec.gauge_fixing {
            self.parameter(xi)
                .ok_or_else(|| SpecError::UndeclaredParameter(xi.clone()))?;
        }
        Ok(())
    }

    /// The derived structure of a Yukawa term; refuses one whose fermions are
    /// unknown or of equal chirality, whose scalar is unknown, whose charges
    /// are not conserved or whose group indices have no pairwise invariant.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::spec::{Invariant, Model, YukawaContraction};
    ///
    /// let model = Model::builtin("sm_one_family")?;
    /// let y_u = model.yukawa_structure(&model.spec().yukawas[0])?;
    /// assert_eq!(
    ///     y_u.contractions,
    ///     vec![
    ///         YukawaContraction { factor: "G".into(), invariant: Invariant::Delta, legs: [(0, 1), (2, 1)] },
    ///         YukawaContraction { factor: "W".into(), invariant: Invariant::Epsilon, legs: [(0, 2), (1, 0)] },
    ///     ]
    /// );
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn yukawa_structure(&self, yukawa: &YukawaTerm) -> Result<YukawaStructure, SpecError> {
        let coupling = &yukawa.coupling;
        let unknown = |what, name: &str| SpecError::YukawaUnknownField {
            coupling: coupling.clone(),
            what,
            name: name.to_owned(),
        };
        let fb = self
            .fermion(&yukawa.fermion_bar)
            .ok_or_else(|| unknown("fermion", &yukawa.fermion_bar))?;
        let ff = self
            .fermion(&yukawa.fermion)
            .ok_or_else(|| unknown("fermion", &yukawa.fermion))?;
        if fb.chirality == ff.chirality {
            return Err(SpecError::EqualChiralities(coupling.clone()));
        }
        let conj_scalar = yukawa
            .scalar
            .strip_suffix("dag")
            .and_then(|base| self.spec.scalars.iter().find(|m| m.name == base))
            .is_some_and(|m| m.complex);
        let sname = if conj_scalar {
            &yukawa.scalar[..yukawa.scalar.len() - 3]
        } else {
            yukawa.scalar.as_str()
        };
        if !self.is_scalar(sname) {
            return Err(unknown("scalar", &yukawa.scalar));
        }
        let legs = [fb.name.as_str(), sname, ff.name.as_str()];
        let (rb, rs, rf) = (self.reps(legs[0]), self.reps(legs[1]), self.reps(legs[2]));
        let mut contractions = Vec::new();
        for (n, factor) in self.group().factors().iter().enumerate() {
            let mut reps = [factor.conjugate_rep(&rb[n]), rs[n].clone(), rf[n].clone()];
            if conj_scalar {
                reps[1] = factor.conjugate_rep(&reps[1]);
            }
            if factor.is_abelian() {
                let total = reps.iter().fold(Rational::from(0), |acc, r| match r {
                    Rep::Charge(q) => acc + q.clone(),
                    _ => acc,
                });
                if !total.is_zero() {
                    return Err(SpecError::ChargesNotConserved {
                        coupling: coupling.clone(),
                        factor: factor.name().to_owned(),
                    });
                }
                continue;
            }
            let slots: Vec<(usize, &Rep)> = reps
                .iter()
                .enumerate()
                .filter(|(_, r)| !r.is_trivial())
                .collect();
            if slots.is_empty() {
                continue;
            }
            let &[(k1, r1), (k2, r2)] = slots.as_slice() else {
                return Err(SpecError::YukawaContraction {
                    coupling: coupling.clone(),
                    factor: factor.name().to_owned(),
                    indices: slots.len(),
                });
            };
            let invariant = match (r1, r2) {
                (Rep::Fundamental, Rep::Antifundamental)
                | (Rep::Antifundamental, Rep::Fundamental)
                | (Rep::Adjoint, Rep::Adjoint) => Invariant::Delta,
                (Rep::Fundamental, Rep::Fundamental)
                | (Rep::Antifundamental, Rep::Antifundamental)
                    if factor.n() == 2 =>
                {
                    Invariant::Epsilon
                }
                _ => {
                    return Err(SpecError::NoInvariant {
                        coupling: coupling.clone(),
                        group: factor.group_name(),
                        first: r1.to_string(),
                        second: r2.to_string(),
                    });
                }
            };
            contractions.push(YukawaContraction {
                factor: factor.name().to_owned(),
                invariant,
                legs: [
                    (k1, self.group_slot(factor.name(), legs[k1])),
                    (k2, self.group_slot(factor.name(), legs[k2])),
                ],
            });
        }
        Ok(YukawaStructure {
            projector: ff.chirality,
            contractions,
        })
    }

    /// The position of the slot of `factor` among the slots of a multiplet (the
    /// same for its conjugate).
    fn group_slot(&self, factor: &str, multiplet: &str) -> usize {
        self.matter_slots(multiplet, false)
            .iter()
            .position(|s| s.factor.as_deref() == Some(factor))
            .expect("a non-trivial representation has a slot")
    }

    fn derive_flavour_matrices(&self) -> Result<Vec<FlavourMatrix>, SpecError> {
        if !self.flavoured_form() {
            return Ok(Vec::new());
        }
        let flavoured = self.flavoured_multiplets();
        let mut typing: Vec<(String, (String, String))> = Vec::new();
        for y in &self.spec.yukawas {
            let par = self.parameter(&y.coupling).expect("validated");
            let ends = (
                flavoured.contains(&y.fermion_bar.as_str()),
                flavoured.contains(&y.fermion.as_str()),
            );
            let scalar = self.scalar_multiplet(&y.scalar).expect("validated");
            if flavoured.contains(&scalar) {
                return Err(SpecError::Flavour(format!(
                    "Yukawa {}: a flavoured scalar needs a three-index flavour tensor",
                    y.coupling
                )));
            }
            if ends == (true, true) && !par.flavour {
                return Err(SpecError::Flavour(format!(
                    "Yukawa {} between flavoured fermions needs a flavour matrix (flavour = true)",
                    y.coupling
                )));
            }
            if par.flavour && ends != (true, true) {
                return Err(SpecError::Flavour(format!(
                    "Yukawa {}: a flavour matrix between a flavoured and an unflavoured fermion (a flavour vector)",
                    y.coupling
                )));
            }
            if !par.flavour {
                continue;
            }
            let pair = (y.fermion_bar.clone(), y.fermion.clone());
            match typing.iter().find(|(n, _)| *n == y.coupling) {
                Some((_, first)) if *first != pair => {
                    return Err(SpecError::Flavour(format!(
                        "flavour matrix {} couples {first:?} and {pair:?}",
                        y.coupling
                    )));
                }
                Some(_) => {}
                None => typing.push((y.coupling.clone(), pair)),
            }
        }
        for t in &self.spec.potential {
            if self.parameter(&t.coupling).is_some_and(|p| p.flavour) {
                return Err(SpecError::Flavour(format!(
                    "flavour matrix {} in the scalar potential",
                    t.coupling
                )));
            }
        }
        let unused: Vec<&str> = self
            .spec
            .parameters
            .iter()
            .filter(|p| p.flavour && !typing.iter().any(|(n, _)| *n == p.name))
            .map(|p| p.name.as_str())
            .collect();
        if !unused.is_empty() {
            return Err(SpecError::Flavour(format!(
                "flavour matrices {unused:?} appear in no Yukawa term (their indices have no type)"
            )));
        }
        Ok(self
            .spec
            .parameters
            .iter()
            .filter_map(|p| {
                typing
                    .iter()
                    .find(|(n, _)| *n == p.name)
                    .map(|(n, (row, column))| FlavourMatrix {
                        name: n.clone(),
                        row: row.clone(),
                        column: column.clone(),
                    })
            })
            .collect())
    }

    // ------------------------------------------------------------------ derived fields

    fn matter_slots(&self, multiplet: &str, conjugate: bool) -> Vec<Slot> {
        let mut slots = Vec::new();
        if self.is_fermion(multiplet) {
            slots.push(Slot::plain(Space::Spinor));
        }
        for (factor, rep) in self.group().factors().iter().zip(self.reps(multiplet)) {
            if factor.is_abelian() || rep.is_trivial() {
                continue;
            }
            let space = if rep == Rep::Adjoint {
                Space::Adjoint {
                    factor: factor.name().to_owned(),
                    dim: factor.dim_adjoint(),
                }
            } else {
                Space::Fundamental {
                    factor: factor.name().to_owned(),
                    dim: factor.n(),
                }
            };
            let rep = if conjugate {
                factor.conjugate_rep(&rep)
            } else {
                rep
            };
            slots.push(Slot {
                space,
                factor: Some(factor.name().to_owned()),
                rep: Some(rep),
            });
        }
        let flavoured = self
            .spec
            .fermions
            .iter()
            .find(|m| m.name == multiplet)
            .map(|m| m.flavoured)
            .or_else(|| {
                self.spec
                    .scalars
                    .iter()
                    .find(|m| m.name == multiplet)
                    .map(|m| m.flavoured)
            })
            .unwrap_or(false);
        if flavoured && self.flavoured_form() {
            slots.push(Slot::plain(Space::Flavour {
                dim: self.generations(),
            }));
        }
        slots
    }

    fn charges(&self, multiplet: &str, sign: i64) -> BTreeMap<String, Rational> {
        self.group()
            .factors()
            .iter()
            .zip(self.reps(multiplet))
            .filter_map(|(factor, rep)| match rep {
                Rep::Charge(q) if factor.is_abelian() && !q.is_zero() => {
                    Some((factor.name().to_owned(), q * Rational::from(sign)))
                }
                _ => None,
            })
            .collect()
    }

    #[allow(clippy::too_many_arguments)]
    fn field(
        name: String,
        kind: FieldKind,
        odd: bool,
        ghost_number: i32,
        dimension: Rational,
        slots: Vec<Slot>,
        conjugate: String,
        conj_sign: i32,
    ) -> FieldInfo {
        FieldInfo {
            name,
            kind,
            odd,
            ghost_number,
            dimension,
            slots,
            charges: BTreeMap::new(),
            conjugate,
            conj_sign,
            factor: None,
            multiplet: None,
            chirality: None,
            source_of: None,
            source: None,
        }
    }

    fn derive_fields(&self) -> Result<Vec<FieldInfo>, SpecError> {
        let mut infos = Vec::new();
        let (one, two, three_halves) = (Rational::from(1), Rational::from(2), Rational::new(3, 2));
        for factor in self.group().factors() {
            let n = factor.name();
            let adjoint: Vec<Slot> = if factor.is_abelian() {
                Vec::new()
            } else {
                vec![Slot {
                    space: Space::Adjoint {
                        factor: n.to_owned(),
                        dim: factor.dim_adjoint(),
                    },
                    factor: Some(n.to_owned()),
                    rep: Some(Rep::Adjoint),
                }]
            };
            let mut gauge_slots = vec![Slot::plain(Space::Lorentz)];
            gauge_slots.extend(adjoint.iter().cloned());
            let sector = [
                (
                    n.to_owned(),
                    FieldKind::Gauge,
                    false,
                    0,
                    one.clone(),
                    gauge_slots,
                    1,
                    true,
                ),
                (
                    format!("gh_{n}"),
                    FieldKind::Ghost,
                    true,
                    1,
                    one.clone(),
                    adjoint.clone(),
                    1,
                    true,
                ),
                (
                    format!("agh_{n}"),
                    FieldKind::Antighost,
                    true,
                    -1,
                    one.clone(),
                    adjoint.clone(),
                    -1,
                    false,
                ),
                (
                    format!("b_{n}"),
                    FieldKind::Auxiliary,
                    false,
                    0,
                    two.clone(),
                    adjoint.clone(),
                    1,
                    false,
                ),
            ];
            for (name, kind, odd, gh, dim, slots, conj_sign, has_source) in sector {
                let mut info = Self::field(
                    name.clone(),
                    kind,
                    odd,
                    gh,
                    dim,
                    slots,
                    name.clone(),
                    conj_sign,
                );
                info.factor = Some(n.to_owned());
                info.source = has_source.then(|| format!("src_{name}"));
                infos.push(info);
            }
        }
        for fermion in &self.spec.fermions {
            let name = &fermion.name;
            for (field_name, kind, conjugate, conjugated, sign) in [
                (
                    name.clone(),
                    FieldKind::Fermion,
                    format!("{name}bar"),
                    false,
                    1,
                ),
                (
                    format!("{name}bar"),
                    FieldKind::FermionBar,
                    name.clone(),
                    true,
                    -1,
                ),
            ] {
                let mut info = Self::field(
                    field_name.clone(),
                    kind,
                    true,
                    0,
                    three_halves.clone(),
                    self.matter_slots(name, conjugated),
                    conjugate,
                    1,
                );
                info.charges = self.charges(name, sign);
                info.multiplet = Some(name.clone());
                info.chirality = Some(fermion.chirality);
                info.source = Some(format!("src_{field_name}"));
                infos.push(info);
            }
        }
        for scalar in &self.spec.scalars {
            let name = &scalar.name;
            if scalar.complex {
                for (field_name, kind, conjugate, conjugated, sign) in [
                    (
                        name.clone(),
                        FieldKind::Scalar,
                        format!("{name}dag"),
                        false,
                        1,
                    ),
                    (
                        format!("{name}dag"),
                        FieldKind::ScalarConj,
                        name.clone(),
                        true,
                        -1,
                    ),
                ] {
                    let mut info = Self::field(
                        field_name.clone(),
                        kind,
                        false,
                        0,
                        one.clone(),
                        self.matter_slots(name, conjugated),
                        conjugate,
                        1,
                    );
                    info.charges = self.charges(name, sign);
                    info.multiplet = Some(name.clone());
                    info.source = Some(format!("src_{field_name}"));
                    infos.push(info);
                }
            } else {
                if !self.reps(name).iter().all(Rep::is_real) {
                    return Err(SpecError::RealScalarComplexRep(name.clone()));
                }
                let mut info = Self::field(
                    name.clone(),
                    FieldKind::Scalar,
                    false,
                    0,
                    one.clone(),
                    self.matter_slots(name, false),
                    name.clone(),
                    1,
                );
                info.multiplet = Some(name.clone());
                info.source = Some(format!("src_{name}"));
                infos.push(info);
            }
        }
        let mut sources = Vec::new();
        for info in &infos {
            let Some(source) = &info.source else { continue };
            let real = info.conjugate == info.name;
            let partner_source = infos
                .iter()
                .find(|p| p.name == info.conjugate)
                .and_then(|p| p.source.clone())
                .expect("the conjugate of a field with a source has a source");
            let slots = info
                .slots
                .iter()
                .map(|s| Slot {
                    space: s.space.clone(),
                    factor: s.factor.clone(),
                    rep: match (&s.factor, &s.rep) {
                        (Some(f), Some(r)) => Some(
                            self.group()
                                .factor(f)
                                .expect("slots name declared factors")
                                .conjugate_rep(r),
                        ),
                        _ => None,
                    },
                })
                .collect();
            let mut src = Self::field(
                source.clone(),
                FieldKind::Source,
                !info.odd,
                -1 - info.ghost_number,
                Rational::from(3) - info.dimension.clone(),
                slots,
                if real { source.clone() } else { partner_source },
                if real { -1 } else { 1 },
            );
            src.charges = info
                .charges
                .iter()
                .map(|(k, q)| (k.clone(), -q.clone()))
                .collect();
            src.factor = info.factor.clone();
            src.multiplet = info.multiplet.clone();
            src.chirality = info.chirality;
            src.source_of = Some(info.name.clone());
            sources.push(src);
        }
        infos.extend(sources);
        Ok(infos)
    }

    // ------------------------------------------------------------------ parameter dimensions

    fn derive_parameter_dimensions(&self) -> Result<Vec<(String, Rational)>, SpecError> {
        let mut out: Vec<(String, Rational)> = Vec::new();
        let mut record = |name: &str, value: Rational| -> Result<(), SpecError> {
            match out.iter().find(|(n, _)| n == name) {
                Some((_, first)) if *first != value => Err(SpecError::DimensionConflict {
                    parameter: name.to_owned(),
                    first: first.to_string(),
                    second: value.to_string(),
                }),
                Some(_) => Ok(()),
                None => {
                    out.push((name.to_owned(), value));
                    Ok(())
                }
            }
        };
        let dim = |name: &str| -> Rational {
            self.fields
                .get(name)
                .map(|f| f.dimension.clone())
                .expect("terms refer to derived fields")
        };
        let four = Rational::from(4);
        for factor in self.group().factors() {
            record(factor.coupling(), Rational::from(1) - dim(factor.name()))?;
        }
        for term in &self.spec.potential {
            let fields = term
                .bilinears
                .iter()
                .fold(Rational::from(0), |acc, (a, b)| acc + dim(a) + dim(b));
            record(&term.coupling, four.clone() - fields)?;
        }
        for y in &self.spec.yukawas {
            let fields = dim(&format!("{}bar", y.fermion_bar)) + dim(&y.scalar) + dim(&y.fermion);
            record(&y.coupling, four.clone() - fields)?;
        }
        if let GaugeParameter::Parameter(xi) = &self.spec.gauge_fixing {
            for factor in self.group().factors() {
                record(
                    xi,
                    four.clone() - Rational::from(2) * dim(&format!("b_{}", factor.name())),
                )?;
            }
        }
        Ok(out)
    }

    /// Refuses parameters of odd or non-integer mass dimension (the operator
    /// bases are validated only for even ones) and parameters of negative mass
    /// dimension (operators of dimension above four).
    fn check_parameter_dimensions(&self) -> Result<(), SpecError> {
        let listed = |pred: &dyn Fn(&Rational) -> bool| -> Vec<(String, String)> {
            let mut bad: Vec<(String, String)> = self
                .parameter_dimensions
                .iter()
                .filter(|(_, v)| pred(v))
                .map(|(n, v)| (n.clone(), v.to_string()))
                .collect();
            bad.sort();
            bad
        };
        let odd = listed(&|v| !v.is_integer() || !(v.numerator() % &Integer::from(2)).is_zero());
        if !odd.is_empty() {
            return Err(SpecError::OddParameterDimension {
                model: self.spec.name.clone(),
                parameters: odd,
            });
        }
        let negative = listed(&|v| v.is_negative());
        if !negative.is_empty() {
            return Err(SpecError::NonRenormalisable {
                model: self.spec.name.clone(),
                parameters: negative,
            });
        }
        Ok(())
    }

    // ------------------------------------------------------------------ group theory of the content

    /// The coupling-weighted generators `cal(T)^a` of a matter multiplet on its
    /// group components (one generation), combined adjoint index over all
    /// factors ([`GaugeGroup::multiplet_generators`]); `couplings` gives the
    /// values of the factor couplings in group order (default 1).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let field = PrimeField::standard();
    /// let t = model.multiplet_generators("E", &field, Some(&[5, 7, 11]))?;
    /// assert_eq!(t.get(&[11, 0, 0]), field.int(-11)); // gp q with q = -1
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn multiplet_generators(
        &self,
        multiplet: &str,
        field: &PrimeField,
        couplings: Option<&[u64]>,
    ) -> Result<FieldArray, SpecError> {
        let reps = self
            .multiplet_reps(multiplet)
            .ok_or_else(|| SpecError::Fields(FieldError::UnknownField(multiplet.to_owned())))?;
        Ok(self.group().multiplet_generators(&reps, field, couplings)?)
    }

    /// The group invariants of report eq:invariants at one generation:
    /// `S^(r)` and `C` of every matter multiplet and `C_ad` of every factor,
    /// certified over several primes ([`GaugeGroup::invariants`]).
    ///
    /// # Examples
    ///
    /// See [`GroupInvariants`].
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let inv = model.group_invariants(&feynkit_renorm::exact::PrimeField::standard())?;
    /// assert_eq!(inv.dynkin("H", "W"), Some(Rational::new(1, 2)));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn group_invariants(&self, field: &PrimeField) -> Result<GroupInvariants, SpecError> {
        let names = self
            .spec
            .fermions
            .iter()
            .map(|m| &m.name)
            .chain(self.spec.scalars.iter().map(|m| &m.name));
        let multiplets = names
            .map(|name| {
                Ok((
                    name.clone(),
                    self.group().invariants(&self.reps(name), field)?,
                ))
            })
            .collect::<Result<Vec<_>, SpecError>>()?;
        let adjoint = self
            .group()
            .factors()
            .iter()
            .map(|f| {
                if f.is_abelian() {
                    Ok(Rational::from(0))
                } else {
                    f.casimir(&Rep::Adjoint, field)
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(GroupInvariants {
            factors: self
                .group()
                .factors()
                .iter()
                .map(|f| f.name().to_owned())
                .collect(),
            multiplets,
            adjoint,
        })
    }

    /// The anomaly trace of every fermion multiplet with its weight
    /// ([`AnomalyContribution`]), in specification order.
    ///
    /// # Examples
    ///
    /// See [`AnomalyContribution`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
    /// let parts = model.anomaly_contributions(&feynkit_renorm::exact::PrimeField::standard())?;
    /// assert_eq!(parts.len(), 3);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn anomaly_contributions(
        &self,
        field: &PrimeField,
    ) -> Result<Vec<AnomalyContribution>, SpecError> {
        self.spec
            .fermions
            .iter()
            .map(|m| {
                let sign = if m.chirality == Chirality::Left {
                    1
                } else {
                    -1
                };
                let multiplicity = if m.flavoured {
                    self.refuse_flavour_trace(
                        "spec::anomaly_contributions",
                        format!("the weight of the flavoured multiplet {}", m.name),
                    )?;
                    self.generations() as i64
                } else {
                    1
                };
                Ok(AnomalyContribution {
                    multiplet: m.name.clone(),
                    weight: sign * multiplicity,
                    trace: self.group().anomaly_trace(&self.reps(&m.name), field)?,
                })
            })
            .collect()
    }

    /// The anomaly tensor `D^{abc} = sum_lh Tr(T^a {T^b, T^c}) - sum_rh
    /// Tr(T^a {T^b, T^c})` (report eq:Dabc) at unit couplings, summed over
    /// generations, over the combined adjoint index.
    ///
    /// # Examples
    ///
    /// See the module documentation.
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm")?;
    /// assert!(model.anomaly_tensor(&feynkit_renorm::exact::PrimeField::standard())?.is_zero());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn anomaly_tensor(&self, field: &PrimeField) -> Result<FieldArray, SpecError> {
        let n = self.group().dim_adjoint();
        let mut total = FieldArray::zeros(&[n, n, n]);
        for part in self.anomaly_contributions(field)? {
            let weight = field.int(part.weight);
            total = total.zip_with(&part.trace, |acc, x| field.add(acc, field.mul(weight, x)))?;
        }
        Ok(total)
    }

    /// The exact coefficients of the anomaly tensor of the model
    /// ([`Model::anomaly_tensor`]) per combination of factors
    /// ([`GaugeGroup::anomaly_coefficients`]), certified over several primes:
    /// the model is anomaly free iff every value is zero.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm")?;
    /// let coefficients = model.anomaly_coefficients(&PrimeField::standard())?;
    /// assert_eq!(coefficients.len(), 10);
    /// assert!(coefficients.iter().all(|c| c.value.is_zero()));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn anomaly_coefficients(
        &self,
        field: &PrimeField,
    ) -> Result<Vec<AnomalyCoefficient>, SpecError> {
        self.group()
            .anomaly_coefficients(|f| self.anomaly_tensor(f), field)
    }
}
