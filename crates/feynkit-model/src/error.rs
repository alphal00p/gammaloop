use std::{io, path::PathBuf};

use symbolica_notation::MathMlSubsetError;
use thiserror::Error;

/// A named collection in a physics model.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EntityKind {
    Order,
    Parameter,
    Particle,
    Propagator,
    LorentzStructure,
    Coupling,
    VertexRule,
    ModelFunction,
    FormFactor,
}

impl EntityKind {
    /// Whether names of this kind are lowered to `UFO::` Symbolica symbols in expressions.
    pub(crate) fn is_symbolic_name(self) -> bool {
        matches!(
            self,
            Self::Parameter | Self::Coupling | Self::ModelFunction | Self::FormFactor
        )
    }
}

impl std::fmt::Display for EntityKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Order => "order",
            Self::Parameter => "parameter",
            Self::Particle => "particle",
            Self::Propagator => "propagator",
            Self::LorentzStructure => "Lorentz structure",
            Self::Coupling => "coupling",
            Self::VertexRule => "vertex rule",
            Self::ModelFunction => "model function",
            Self::FormFactor => "form factor",
        })
    }
}

/// A structural error in a model definition.
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum ModelValidationError {
    #[error("Covariant cut multiplet {physical} {reason}")]
    CovariantCutMultiplet { physical: i64, reason: String },
    #[error("model name must not be empty")]
    EmptyModelName,
    #[error("duplicate {kind} name '{name}'")]
    DuplicateName { kind: EntityKind, name: String },
    #[error(
        "{kind} name '{name}' must not end with '_' because Symbolica interprets trailing underscores as wildcards"
    )]
    TrailingUnderscoreName { kind: EntityKind, name: String },
    #[error("duplicate particle PDG code {pdg}")]
    DuplicatePdg { pdg: i64 },
    #[error("{kind} '{name}' references unknown {target_kind} '{target}' through '{field}'")]
    UnknownReference {
        kind: EntityKind,
        name: String,
        field: &'static str,
        target_kind: EntityKind,
        target: String,
    },
    #[error(
        "particle '{particle}' names '{antiparticle}' as its antiparticle, but '{antiparticle}' names '{actual_antiparticle}'"
    )]
    NonReciprocalAntiparticle {
        particle: String,
        antiparticle: String,
        actual_antiparticle: String,
    },
    #[error(
        "particle '{particle}' references propagator '{propagator}', which belongs to particle '{propagator_particle}'"
    )]
    PropagatorParticleMismatch {
        particle: String,
        propagator: String,
        propagator_particle: String,
    },
    #[error(
        "Lorentz structure '{lorentz_structure}' has spin signature {lorentz_spins:?}, but vertex rule '{vertex}' requires {particle_spins:?}"
    )]
    LorentzSpinMismatch {
        vertex: String,
        lorentz_structure: String,
        particle_spins: Vec<i64>,
        lorentz_spins: Vec<i64>,
    },
    #[error("external parameter '{name}' has no value")]
    ExternalParameterWithoutValue { name: String },
    #[error("internal parameter '{name}' has neither a value nor an expression")]
    UnresolvedInternalParameter { name: String },
    #[error("vertex rule '{name}' has {actual} coupling rows, but {expected} color structures")]
    CouplingRowCount {
        name: String,
        expected: usize,
        actual: usize,
    },
    #[error(
        "coupling row {row} of vertex rule '{name}' has {actual} entries, but {expected} Lorentz structures"
    )]
    CouplingColumnCount {
        name: String,
        row: usize,
        expected: usize,
        actual: usize,
    },
    /// The name of an entry, or of an argument of a function.
    #[error("{kind} '{name}': the name '{target}' {reason}")]
    DeclaredName {
        kind: EntityKind,
        name: String,
        target: String,
        reason: &'static str,
    },
    /// A name where an expression cannot have it.
    #[error("`{field}` of {kind} '{name}' has '{target}', but {reason}")]
    MisplacedName {
        kind: EntityKind,
        name: String,
        field: &'static str,
        target: String,
        reason: &'static str,
    },
}

/// Errors returned by model and parameter-card APIs.
#[derive(Debug, Error)]
pub enum ModelError {
    #[error(
        "model '{model}' has no supported minimal photon–fermion or photon–scalar vertex from which to infer electric charge"
    )]
    MissingElectricCharge { model: String },
    #[error(
        "model '{model}' has inconsistent electric charge normalizations in its photon vertices"
    )]
    InconsistentElectricCharge { model: String },
    #[error("could not read model data from '{}': {source}", path.display())]
    Read {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    #[error("could not write model data to '{}': {source}", path.display())]
    Write {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    #[error("invalid mathmlname for parameter '{name}': {source}")]
    InvalidParameterMathMl {
        name: String,
        #[source]
        source: MathMlSubsetError,
    },
    #[error("invalid JSON: {0}")]
    Json(#[from] serde_json::Error),
    #[error(
        "could not parse {kind} '{name}' field '{field}' as a symbolic expression: {message}; expression: {expression}"
    )]
    SymbolicParse {
        kind: EntityKind,
        name: String,
        field: &'static str,
        expression: String,
        message: String,
    },
    #[error(transparent)]
    Validation(#[from] ModelValidationError),
    #[error("{kind} '{key}' was not found in model '{model}'")]
    NotFound {
        model: String,
        kind: EntityKind,
        key: String,
    },
    /// A particle selected for a sector, such as the quarks of [`Model::qcd_sector`], that the
    /// sector cannot keep; `expected` describes the particles it admits.
    ///
    /// [`Model::qcd_sector`]: crate::Model::qcd_sector
    #[error("cannot keep particle '{particle}' in the {sector} sector: it is not {expected}")]
    NotInSector {
        sector: &'static str,
        particle: String,
        expected: &'static str,
    },
    #[error("parameter card references unknown parameter '{name}'")]
    UnknownCardParameter { name: String },
    #[error("parameter card cannot assign non-zero value to exact-zero parameter '{name}'")]
    ExactZeroCardParameter { name: String },
    #[error("cyclic internal parameter definitions prevent expansion of {parameters:?}")]
    CyclicParameterDefinitions { parameters: Vec<String> },
    #[error("external parameter '{name}' has no value for the default parameter card")]
    MissingCardValue { name: String },
    #[error("parameter '{name}' has a non-finite scalar value")]
    NonFiniteScalarBinding { name: String },
    #[error("scalar bindings have a cyclic or unresolved named dependency")]
    UnresolvedScalarBindings,
}
