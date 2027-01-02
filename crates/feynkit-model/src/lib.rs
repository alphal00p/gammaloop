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
mod model;
mod scalar_bindings;

pub use card::{ComplexValue, ParameterCard};
pub use error::{EntityKind, ModelError, ModelValidationError};
pub use evaluation::{
    EvaluatedValues, EvaluationFormFactor, EvaluationFunction, EvaluationRequest, ModelEvaluator,
    ModelExpression, RecomputeError,
};
pub use model::quantum_number::{quantum_number_from_float, quantum_number_from_json};
pub use model::{
    Coupling, CouplingId, HalfEdgeIndexKind, HalfEdgeIndexSlot, LineKind, LineStyle,
    LorentzStructure, LorentzStructureId, Model, ModelFingerprint, ModelFormFactor,
    ModelFormFactorId, ModelFunction, ModelFunctionId, Order, OrderId, Parameter, ParameterId,
    ParameterMathMl, ParameterNature, ParameterType, Particle, ParticleId, Propagator,
    PropagatorId, UnreadNumerator, VertexRule, VertexRuleId, is_model_symbol,
};
pub use scalar_bindings::resolve_scalar_bindings;
