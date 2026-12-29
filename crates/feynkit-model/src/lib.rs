//! Standalone particle-physics model types.
//!
//! This crate owns the validated, serializable model representation shared by
//! feynkit consumers. Import DTOs retain the strings used by UFO/JSON files,
//! while validated model records own parsed Symbolica expressions and typed
//! identifiers for every cross-reference.

#![forbid(unsafe_code)]

mod card;
mod error;
mod evaluation;
pub mod levi_civita;
mod model;
mod scalar_bindings;

pub use card::{ComplexValue, ParameterCard};
pub use error::{EntityKind, ModelError, ModelValidationError};
pub use evaluation::{
    EvaluatedValues, EvaluationFormFactor, EvaluationFunction, EvaluationRequest, ModelEvaluator,
    ModelExpression, RecomputeError,
};
pub use model::{
    CountertermConvention, CountertermVertexNormalization, Coupling, CouplingId, FieldKind,
    Flavour, FlavourMatrix, GaugeGroup, GaugeGroupId, GaugeGroupKind, IndexSpace, LaurentError,
    LaurentSeries, LineForm, LineKind, LineStyle, LoopFactorConvention, LorentzStructure,
    LorentzStructureId, Model, ModelFingerprint, ModelFormFactor, ModelFormFactorId, ModelFunction,
    ModelFunctionId, Multiplet, NativeIndexSpace, Operator, OperatorId, Order, OrderId, OrderKind,
    Parameter, ParameterId, ParameterNature, ParameterType, Particle, ParticleId, Propagator,
    PropagatorId, Regularization, RegularizationScheme, RenormalizationScheme, SchemaVersion,
    Statistics, UnknownVertexRole, UnreadNumerator, VertexRole, VertexRule, VertexRuleId,
};
pub use scalar_bindings::resolve_scalar_bindings;
