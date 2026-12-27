use std::{io, path::PathBuf};

use thiserror::Error;

use crate::{FieldKind, LaurentError, OrderKind, VertexRole};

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
    /// A declared operator (format version 2).
    Operator,
    /// A declared gauge group (format version 2).
    GaugeGroup,
    /// The regularisation block (format version 2).
    Regularization,
    /// The flavour block (format version 2).
    Flavour,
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
            Self::Operator => "operator",
            Self::GaugeGroup => "gauge group",
            Self::Regularization => "regularization",
            Self::Flavour => "flavour matrix",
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
    #[error(
        "model format version {found} is not supported; this reader supports up to {supported}"
    )]
    UnsupportedSchemaVersion { found: u32, supported: u32 },
    #[error(
        "unknown key '{key}' in {path}: version 2 of the model format has no such key (the data of a tool belong in 'extensions')"
    )]
    UnknownKey { path: String, key: String },
    #[error("particle '{particle}' and its antiparticle '{antiparticle}' disagree in {property}")]
    ConjugationMismatch {
        particle: String,
        antiparticle: String,
        property: &'static str,
    },
    #[error("particle '{particle}' of kind {field_kind} cannot have ghost number {ghost_number}")]
    FieldKindGhostNumber {
        particle: String,
        field_kind: FieldKind,
        ghost_number: i64,
    },
    #[error("BRST source '{particle}' is invalid: {reason}")]
    InvalidSource { particle: String, reason: String },
    #[error(
        "vertex rule '{vertex}' declares Grassmann order {declared:?}, which is not a permutation of its odd legs {odd_legs:?}"
    )]
    GrassmannOrder {
        vertex: String,
        declared: Vec<usize>,
        odd_legs: Vec<usize>,
    },
    #[error("vertex rule '{vertex}' with role {role} cannot have loop order {loop_order}")]
    RoleLoopOrder {
        vertex: String,
        role: VertexRole,
        loop_order: u32,
    },
    #[error("vertex rule '{vertex}' with role {role} cannot have {sources} BRST-source legs")]
    RoleSourceLegs {
        vertex: String,
        role: VertexRole,
        sources: usize,
    },
    #[error(
        "vertex rule '{vertex}' with role {role} has ghost number {ghost_number} and {odd_legs} Grassmann-odd legs; rules of the action are even with ghost number 0, rules of the breaking insertion odd with ghost number 1"
    )]
    RoleGhostNumber {
        vertex: String,
        role: VertexRole,
        ghost_number: i64,
        odd_legs: usize,
    },
    #[error(
        "the couplings of vertex rule '{vertex}' (role {role}) carry different coupling orders"
    )]
    MixedCouplingOrders { vertex: String, role: VertexRole },
    #[error(
        "coupling '{coupling}' of vertex rule '{vertex}' has power {actual} of the {kind} order '{order}', expected {expected}"
    )]
    OrderKindPower {
        vertex: String,
        coupling: String,
        order: String,
        kind: OrderKind,
        expected: usize,
        actual: usize,
    },
    #[error("order '{order}' of kind {kind} {reason}")]
    OrderDeclaration {
        order: String,
        kind: OrderKind,
        reason: &'static str,
    },
    #[error("vertex rule '{vertex}' does not match its operator '{operator}': {reason}")]
    OperatorMismatch {
        vertex: String,
        operator: String,
        reason: String,
    },
    #[error("invalid squared mass of particle '{particle}': {reason}")]
    MassSquared { particle: String, reason: String },
    #[error("the Laurent variable '{variable}' of coupling '{coupling}' {reason}")]
    LaurentVariable {
        coupling: String,
        variable: String,
        reason: &'static str,
    },
    #[error("invalid Laurent block of coupling '{coupling}': {source}")]
    LaurentCoefficient {
        coupling: String,
        #[source]
        source: LaurentError,
    },
    #[error("the Laurent block of coupling '{coupling}' does not sum to its expression")]
    LaurentMismatch { coupling: String },
    #[error("coupling '{coupling}' depends on the regulator '{epsilon}' but {reason}")]
    RegulatorDependence {
        coupling: String,
        epsilon: String,
        reason: &'static str,
    },
    #[error("invalid index spaces in {kind} '{name}': {reason}")]
    IndexSpace {
        kind: EntityKind,
        name: String,
        reason: String,
    },
    #[error("invalid regularization block: {reason}")]
    Regularization { reason: String },
    #[error("invalid gauge group '{group}': {reason}")]
    GaugeGroup { group: String, reason: String },
    #[error("invalid representation of particle '{particle}' under '{group}': {reason}")]
    Representation {
        particle: String,
        group: String,
        reason: String,
    },
    #[error("invalid multiplet '{multiplet}' of particle '{particle}': {reason}")]
    Multiplet {
        multiplet: String,
        particle: String,
        reason: String,
    },
    #[error("invalid flavour block: {reason}")]
    Flavour { reason: String },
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
    #[error("parameter card references unknown parameter '{name}'")]
    UnknownCardParameter { name: String },
    #[error("cyclic internal parameter definitions prevent expansion of {parameters:?}")]
    CyclicParameterDefinitions { parameters: Vec<String> },
    #[error("external parameter '{name}' has no value for the default parameter card")]
    MissingCardValue { name: String },
    #[error("parameter '{name}' has a non-finite scalar value")]
    NonFiniteScalarBinding { name: String },
    #[error("scalar bindings have a cyclic or unresolved named dependency")]
    UnresolvedScalarBindings,
}
