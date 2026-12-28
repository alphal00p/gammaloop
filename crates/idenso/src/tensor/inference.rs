//! Tensor-aware interface inference shared by Rust and Python entry points.
//!
//! Cached interfaces retain raw logical ports. Only enclosing algebra contracts
//! explicit pairs; unresolved port identities are canonicalized per occurrence.

use std::{
    borrow::Borrow,
    collections::{HashMap, HashSet},
};

use ahash::{AHashMap, AHashSet};
use spenso::{
    network::{
        library::symbolic::{ETS, ExplicitKey},
        parsing::{AtomStructureExt, ParseState, StrictTensorFilter},
        tags::SPENSO_TAG,
    },
    shadowing,
    structure::{
        Canonicalized, OrderedStructure, StructureError, TensorStructure,
        abstract_index::{AIND_SYMBOLS, AbstractIndex},
        dimension::Dimension,
        partial::{PartialIndex, PartialSlot, PartialStructure, PartialStructureExt},
        representation::{LibraryRep, Minkowski, RepName, Representation},
        slot::{IsAbstractSlot, Slot, SlotMatch, SlotMatcher, SlotView},
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol},
    domains::rational::Rational,
    evaluate::EvaluatorBuilder,
    state::Workspace,
};
use thiserror::Error;

use super::{
    SymbolicTensor,
    composition::{self, ExplicitIndexOccurrences, TensorCompositionError},
    simplification::observation::DomainObservations,
};
use crate::{
    color::CS,
    dirac::{AGS, DiracSimplifier},
    epsilon::EPSILON_SYMBOL,
    representations::{Bispinor, ColorAdjoint, ColorAntiFundamental, ColorFundamental},
};

#[derive(Debug, Error)]
pub enum TensorInferenceError {
    #[error("transformation interrupted")]
    Interrupted,
    #[error("{0}")]
    Invalid(String),
    /// Two sums of one product have one name, so nothing says which two places are one sum.
    #[error("the index {slot} stands {times} times in one product {step}: two sums have one name")]
    OneNameForTwoSums {
        slot: String,
        times: usize,
        step: &'static str,
    },
    /// `PiBar` with a port of the hatted space, or `PiHat` with one of the barred space: zero as it is written, and
    /// written by nobody on purpose.
    #[error("{embedding} {step} embeds a port of the other subspace")]
    OppositeEmbedding {
        embedding: String,
        step: &'static str,
    },
    /// A name is open in `d` and in 4 or `dh` in one term or in one copy of the base of a power, so nothing says whether it
    /// is one index or two.
    #[error("the name of {full} is open as {part} too, in one term {step}: one index or two")]
    OpenInTwoSpaces {
        full: String,
        part: String,
        step: &'static str,
    },
    /// The data of a declared scalar hold an index, `F(g(a, b) p(a))`. They are a label and no operands, but the
    /// contraction would read them and write `F(p(b))`, another scalar.
    #[error(
        "the data of the scalar {scalar} hold the index {slot} {step}: they are a label and no operands"
    )]
    IndexInScalarData {
        scalar: String,
        slot: String,
        step: &'static str,
    },
    /// The data of a declared scalar hold an object of the spinor space, or a trace or a chain of another space than the
    /// Lorentz one, `F(trace(bis(4), gamma5))`. No index stands in it, but the algebra opens such a word wherever it is and
    /// would write `F(0)`.
    #[error(
        "the data of the scalar {scalar} hold {part} {step}, which the algebra opens without an index: they are a label \
         and no operands"
    )]
    WordInScalarData {
        scalar: String,
        part: String,
        step: &'static str,
    },
    #[error("predefined tensor `{factory}` requires {signature}")]
    InvalidBuiltinSignature {
        factory: &'static str,
        signature: &'static str,
    },
    #[error(transparent)]
    Composition(#[from] TensorCompositionError),
    #[error(transparent)]
    Network(#[from] crate::NetworkToolingError),
}

impl TensorInferenceError {
    pub(super) fn invalid(message: impl Into<String>) -> Self {
        Self::Invalid(message.into())
    }
}

type InferenceResult<T> = Result<T, TensorInferenceError>;

mod observation;
pub(super) use observation::ObservationScope;

/// A transient view of one admitted source. Its proof cells are borrowed so
/// observations update the original carrier rather than a detached clone.
#[derive(Clone, Copy)]
pub(super) struct BorrowedTensorParts<'a> {
    pub(super) expression: &'a Atom,
    pub(super) structure: &'a PartialStructure,
    pub(super) is_metric: bool,
    pub(super) is_composite: bool,
    pub(super) proofs: &'a super::TensorProofs,
}

impl BorrowedTensorParts<'_> {
    fn is_scalar(&self) -> bool {
        self.structure.canonical().is_scalar()
    }

    pub(super) fn ensure_validated(&self) -> InferenceResult<()> {
        if self.proofs.validated.get() == Some(&true) {
            return Ok(());
        }
        self.validate_parts()?;
        let _ = self.proofs.validated.set(true);
        Ok(())
    }

    fn validate_parts(&self) -> InferenceResult<()> {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::Validation,
        );
        let mut inference = InterfaceInference::default();
        if let AtomView::Fun(function) = self.expression.as_view()
            && function.get_symbol().has_tag(&SPENSO_TAG.tensor)
            && function.iter().all(|argument| {
                inference
                    .slots
                    .parse::<LibraryRep, AbstractIndex>(argument)
                    .is_ok_and(|slot| !matches!(slot.aind(), AbstractIndex::Open { .. }))
            })
        {
            // An unchecked explicit leaf still needs validation, but its
            // physical ports are readable without tree inference.
            let occurrences = InterfaceInference::scoped_occurrences(
                self.expression.as_view(),
                &mut inference.slots,
            )?;
            inference.validate_tensor_syntax_after_scopes(self.expression.as_view())?;
            let interface = inference
                .direct_leaf_interface(function, LeafInference::Observe)
                .ok_or_else(|| {
                    TensorInferenceError::invalid("invalid explicit tensor interface")
                })?;
            let interface = InterfaceInference::merge_explicit_interface_sequence(&[interface])?;
            occurrences.validate()?;
            if !InterfaceInference::additive_interfaces_match(self.structure, &interface) {
                return Err(TensorInferenceError::invalid(
                    "transformed expression does not preserve a compatible tensor interface",
                ));
            }
            return Ok(());
        }
        let (_, occurrences) = SymbolicTensor::<PartialStructure>::validate_observed_interface(
            self.expression,
            self.structure,
            LeafInference::Observe,
        )?;
        let occurrences = match occurrences {
            Some(occurrences) => occurrences,
            None => InterfaceInference::scoped_occurrences(
                self.expression.as_view(),
                &mut SlotMatcher::default(),
            )?,
        };
        occurrences.validate().map_err(Into::into)
    }

    pub(super) fn normalization_is_intrinsic(&self) -> bool {
        *self.proofs.intrinsic.get_or_init(|| {
            !self.expression.as_view().needs_normalization()
                && InterfaceInference::normalization_is_intrinsic(self.expression.as_view())
        })
    }

    pub(super) fn established_interface_is_valid(&self) -> bool {
        *self
            .proofs
            .validated
            .get_or_init(|| self.validate_parts().is_ok())
    }

    pub(super) fn algebra_preserves_interface(&self) -> bool {
        *self.proofs.algebra.get_or_init(|| {
            self.structure.open_positions().is_empty()
                && !self.expression.as_view().needs_normalization()
                && InterfaceInference::default()
                    .algebra_preserves_leaf_interfaces(self.expression.as_view())
                && self.established_interface_is_valid()
        })
    }

    pub(super) fn rewrites_preserve_interface(&self) -> bool {
        *self.proofs.rewrite.get_or_init(|| {
            self.structure.open_positions().is_empty()
                && !self.expression.as_view().needs_normalization()
                && InterfaceInference::default()
                    .rewrites_preserve_leaf_interfaces(self.expression.as_view())
                && self.established_interface_is_valid()
        })
    }

    pub(super) fn with_checked_expression(
        &self,
        expression: Atom,
    ) -> InferenceResult<SymbolicTensor<PartialStructure>> {
        if expression.as_view() != self.expression.as_view()
            && !expression.as_view().is_zero()
            && !self.structure.open_positions().is_empty()
        {
            return self.finish_checked_open_expression(expression);
        }
        self.finish_checked_expression(expression, self.structure, LeafInference::Observe)
    }

    fn finish_checked_open_expression(
        &self,
        expression: Atom,
    ) -> InferenceResult<SymbolicTensor<PartialStructure>> {
        // The source already supplies the interface; recover only its encoded
        // boundary identities here. Validate scopes on the actual result once.
        let encoded = InterfaceInference {
            leaf_inference: LeafInference::ObserveEncoded,
            ..Default::default()
        }
        .infer_view(self.expression.as_view())
        .and_then(|interface| {
            InterfaceInference::merge_explicit_interface_sequence(&[interface])
                .map(|interface| interface.canonicalize_open_ports())
        });
        if let Ok(encoded) = encoded
            && (encoded.open_positions().is_empty()
                || InterfaceInference::unambiguous_anonymous_ports(&encoded))
        {
            // Retain occurrence/axis identities when explicit ports move past
            // AUTO ports. Observing only anonymous positions can silently swap
            // tensor components after a callback changes normalized factor order.
            let partial = PartialStructure::from_logical_slots(
                encoded.logical_slots().into_iter().map(|slot| {
                    slot.rep().slot(match slot.aind {
                        PartialIndex::Explicit(index) => {
                            InterfaceInference::partial_index(index, LeafInference::Observe)
                        }
                        open => open,
                    })
                }),
            );
            if partial.canonical() == self.structure.canonical()
                && (encoded.open_positions().is_empty()
                    || partial.logical_slots() == self.structure.logical_slots())
            {
                return self.finish_checked_expression(
                    expression,
                    &encoded,
                    LeafInference::ObserveEncoded,
                );
            }
        }
        // Closed scalar factors do not identify anonymous tensor ports. Keep
        // the ordered non-scalar factors as witnesses. One changed rank-one
        // anonymous factor has one possible port correspondence if every other
        // factor stays exactly in place; multiple changed factors do not have
        // that certificate, even when their ranks and representations agree.
        self.ensure_validated()?;
        let tensor_factors =
            |expression: AtomView<'_>| -> InferenceResult<Vec<(Atom, PartialStructure)>> {
                let factors = match expression {
                    AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                    expression => vec![expression],
                };
                let mut inference = InterfaceInference {
                    leaf_inference: LeafInference::Observe,
                    ..Default::default()
                };
                let mut tensors = Vec::new();
                for factor in factors {
                    // Scalar weights carry no anonymous-axis identity. Match
                    // ordinary product inference here; the checked finisher
                    // still validates the complete result's syntax and scopes.
                    if !InterfaceInference::has_structured_syntax(factor) {
                        continue;
                    }
                    let interface = inference.infer_view(factor)?;
                    if !interface.canonical().is_scalar() {
                        tensors.push((factor.to_owned(), interface));
                    }
                }
                Ok(tensors)
            };
        let retained = tensor_factors(self.expression.as_view())?;
        let rewritten = tensor_factors(expression.as_view())?;
        let mut changed_vectors = 0;
        let retained_ports = !retained.is_empty()
            && retained.len() == rewritten.len()
            && retained
                .iter()
                .zip(&rewritten)
                .all(|((before, left), (after, right))| {
                    if before == after {
                        return true;
                    }
                    changed_vectors += 1;
                    changed_vectors == 1
                        && left.canonical().order() == 1
                        && left.open_positions().len() == 1
                        && left.logical_slots() == right.logical_slots()
                });
        if retained_ports {
            return self.finish_checked_expression(
                expression,
                self.structure,
                LeafInference::Observe,
            );
        }
        // Report invalid result syntax before refusing an otherwise valid
        // rewrite whose unresolved identities have no safe witness. This
        // observation cannot admit the rewrite or replay a normalizer.
        SymbolicTensor::<PartialStructure>::validate_interface(&expression, self.structure)?;
        Err(TensorInferenceError::invalid(
            "cannot certify unresolved tensor port identities after transformation",
        ))
    }

    fn finish_checked_expression(
        &self,
        expression: Atom,
        observed: &PartialStructure,
        policy: LeafInference,
    ) -> InferenceResult<SymbolicTensor<PartialStructure>> {
        if expression.as_view() == self.expression.as_view() {
            return Ok(SymbolicTensor {
                proofs: self.proofs.clone(),
                expression,
                structure: self.structure.clone(),
                is_metric: self.is_metric,
                is_composite: self.is_composite,
            });
        }
        let (inferred, occurrences) =
            SymbolicTensor::<PartialStructure>::validate_observed_interface(
                &expression,
                observed,
                policy,
            )?;
        if policy == LeafInference::ObserveEncoded && !expression.as_view().is_zero() {
            // Explicit ports can move around unresolved ones, but relabelling
            // same-representation AUTO axes by their new syntax positions would
            // change the tensor's component map.
            if !InterfaceInference::encoded_open_orders_match(observed, &inferred) {
                return Err(TensorInferenceError::invalid(
                    "transformed expression changes the ordered identities of unresolved tensor ports",
                ));
            }
        }
        let occurrences = match occurrences {
            Some(occurrences) => occurrences,
            None => InterfaceInference::scoped_occurrences(
                expression.as_view(),
                &mut SlotMatcher::default(),
            )?,
        };
        occurrences.validate()?;
        let value = SymbolicTensor::<PartialStructure>::from_normalized_parts(
            expression,
            self.structure.clone(),
        );
        let _ = value.proofs.validated.set(true);
        value.finish_parts()
    }

    pub(super) fn with_algebra_result(
        &self,
        expression: Atom,
    ) -> InferenceResult<SymbolicTensor<PartialStructure>> {
        if expression.as_view() == self.expression.as_view() {
            return Ok(SymbolicTensor {
                proofs: self.proofs.clone(),
                expression,
                structure: self.structure.clone(),
                is_metric: self.is_metric,
                is_composite: self.is_composite,
            });
        }
        if expression.as_view().is_zero() || self.algebra_preserves_interface() {
            return Ok(SymbolicTensor::<PartialStructure>::from_validated_parts(
                expression,
                self.structure.clone(),
            ));
        }
        if !self.structure.open_positions().is_empty() {
            return self.with_rewritten_expression(expression);
        }
        self.with_checked_expression(expression)
    }

    pub(super) fn with_rewritten_expression(
        &self,
        expression: Atom,
    ) -> InferenceResult<SymbolicTensor<PartialStructure>> {
        if expression.as_view() == self.expression.as_view() {
            return Ok(SymbolicTensor {
                proofs: self.proofs.clone(),
                expression,
                structure: self.structure.clone(),
                is_metric: self.is_metric,
                is_composite: self.is_composite,
            });
        }
        if expression.as_view().is_zero()
            || (self.structure.open_positions().is_empty()
                && !self.expression.as_view().needs_normalization()
                && {
                    let mut inference = InterfaceInference::default();
                    self.rewrites_preserve_interface()
                        // Reserve source validation for substantial trace expansion.
                        || (expression.as_view().get_byte_size()
                            > self.expression.as_view().get_byte_size().saturating_mul(2)
                            && inference.terminal_trace_preserves_interface(
                                self.expression,
                                self.structure,
                            ))
                })
        {
            return Ok(SymbolicTensor::<PartialStructure>::from_validated_parts(
                expression,
                self.structure.clone(),
            ));
        }
        self.with_checked_expression(expression)
    }

    pub(super) fn with_transformed_expression(
        &self,
        expression: Atom,
    ) -> InferenceResult<(SymbolicTensor<PartialStructure>, bool)> {
        if expression.as_view() == self.expression.as_view() {
            return Ok((
                SymbolicTensor {
                    proofs: self.proofs.clone(),
                    expression,
                    structure: self.structure.clone(),
                    is_metric: self.is_metric,
                    is_composite: self.is_composite,
                },
                false,
            ));
        }
        let (structure, inferred_contraction) = if expression.as_view().is_zero() {
            (self.structure.clone(), false)
        } else if self.is_scalar()
            || InterfaceInference::has_structured_syntax(expression.as_view())
        {
            let (value, contracted) =
                SymbolicTensor::<PartialStructure>::infer_with_contractions(expression.clone())?;
            (value.structure, contracted)
        } else {
            return Err(TensorInferenceError::invalid(
                "Tensor transformation removed the tensor syntax of a non-scalar expression",
            ));
        };
        let raw_rank = structure.canonical().order();
        let value = SymbolicTensor::<PartialStructure>::checked_parts(expression, structure)?;
        let contracted = inferred_contraction || value.rank() != raw_rank;
        Ok((value, contracted))
    }
}

impl SymbolicTensor<PartialStructure> {
    pub(super) fn borrowed_parts(&self) -> BorrowedTensorParts<'_> {
        BorrowedTensorParts {
            expression: &self.expression,
            structure: &self.structure,
            is_metric: self.is_metric,
            is_composite: self.is_composite,
            proofs: &self.proofs,
        }
    }

    /// Admit an unchecked carrier once at an algebra boundary. Derived tensors
    /// retain this fact; it is invalidated with mutable payload/interface access.
    pub(crate) fn ensure_validated(&self) -> InferenceResult<()> {
        self.borrowed_parts().ensure_validated()
    }

    /// Construct parts whose algebra owner has established their interface.
    /// This performs no inference, validation, or normalization. Callers must
    /// account for callbacks before publishing a derived tensor through it.
    pub(crate) fn from_validated_parts(expression: Atom, structure: PartialStructure) -> Self {
        let value = Self::from_normalized_parts(expression, structure);
        let _ = value.proofs.validated.set(true);
        value
    }

    pub(crate) fn normalization_is_intrinsic(&self) -> bool {
        self.borrowed_parts().normalization_is_intrinsic()
    }

    /// Publish an identity implemented by our algebra, preserving its proven
    /// logical interface. User callbacks remain a checked result boundary.
    pub(crate) fn with_identity_result(
        &self,
        expression: Atom,
        observations: Option<DomainObservations>,
    ) -> InferenceResult<Self> {
        self.ensure_validated()?;
        if expression == self.expression {
            return Ok(self.clone());
        }
        let intrinsic = self.normalization_is_intrinsic();
        let result = if expression.is_zero() || intrinsic {
            Self::from_validated_parts(expression, self.structure.clone())
        } else {
            self.with_rewritten_expression(expression)?
        };
        if intrinsic && let Some(observations) = observations {
            let _ = result
                .proofs
                .intrinsic
                .set(observations.candidates.intrinsic);
            let _ = result
                .proofs
                .observations
                .set(std::sync::Arc::new(observations));
        }
        if self.proofs.observations.get().is_some() {
            result.observe_replacement(self);
        }
        Ok(result)
    }

    /// Cached facts belong to this exact payload/interface pair. Unchecked
    /// storage construction starts with no facts; mutable trait access clears them.
    pub(super) fn established_interface_is_valid(&self) -> bool {
        self.borrowed_parts().established_interface_is_valid()
    }

    pub(super) fn rewrites_preserve_interface(&self) -> bool {
        self.borrowed_parts().rewrites_preserve_interface()
    }

    /// Construct an unresolved tensor from a named, canonically ordered signature.
    pub fn from_signature(
        value: &Canonicalized<ExplicitKey<AbstractIndex>>,
    ) -> InferenceResult<Self> {
        let signature = value.canonical();
        let name = signature
            .global_name
            .ok_or_else(|| TensorInferenceError::invalid("tensor structure has no name"))?;
        let arguments = signature.additional_args.as_deref().unwrap_or_default();
        let canonical = signature.external_reps_iter().collect::<Vec<_>>();
        let logical = value.layout().canonical_to_logical(&canonical);
        let axes = (0..logical.len()).collect::<Vec<_>>();
        let canonical_axes = value.layout().logical_to_canonical(&axes);
        let owner = AbstractIndex::fresh_open_owner();
        let expression = FunctionBuilder::new(name)
            .add_args(arguments)
            .add_args(
                canonical
                    .iter()
                    .zip(canonical_axes)
                    .map(|(representation, axis)| {
                        representation
                            .slot::<AbstractIndex, _>(AbstractIndex::Open { owner, axis })
                            .to_atom()
                    }),
            )
            .finish();
        if !InterfaceInference::intrinsic_normalization_head(name) {
            // The constructor spells ports in canonical storage order, while
            // the declared layout retains their public logical order. Check a
            // user normalizer against that physical signature before attaching
            // the unchanged logical layout.
            let physical = PartialStructure::from_logical_slots(canonical.iter().enumerate().map(
                |(position, representation)| representation.slot(PartialIndex::open(position)),
            ));
            Self::validate_interface(&expression, &physical)?;
        }
        let structure =
            PartialStructure::from_logical_slots(logical.into_iter().enumerate().map(
                |(position, representation)| representation.slot(PartialIndex::open(position)),
            ));
        Self::checked_parts(expression, structure)
    }

    /// Infer an ordered interface from symbolic syntax, lowering unresolved powers.
    pub fn infer(atom: Atom) -> InferenceResult<Self> {
        #[cfg(feature = "reference-cases")]
        let _phase =
            crate::reference_cases::timing::scope(crate::reference_cases::timing::Phase::Admission);
        Self::infer_with_contractions(atom).map(|(value, _)| value)
    }

    fn infer_with_contractions(atom: Atom) -> InferenceResult<(Self, bool)> {
        let atom = crate::shorthands::schoonschip::DotNormalizer::nested_vectors(atom.as_view());
        let atom = InterfaceInference::lower_tensor_powers(atom.as_view())?.unwrap_or(atom);
        let mut inference = InterfaceInference::default();
        let (structure, _) = inference.infer_observed(atom.as_view())?;
        let raw_rank = structure.canonical().order();
        let structure = InterfaceInference::merge_explicit_interface_sequence(&[structure])?
            .canonicalize_open_ports();
        let contracted = structure.canonical().order() != raw_rank;
        let (atom, unchanged) = match Self::normalize_products(atom.as_view()) {
            symbolica::atom::AtomOrView::View(_) => (atom, true),
            normalized => (normalized.into_owned(), false),
        };
        let value = Self::from_normalized_parts(atom, structure);
        // Admission already checked signatures, placeholder scopes and index
        // multiplicities. With intrinsic normalization its inferred interface
        // belongs to this unchanged payload, including chains and traces.
        // Callback-sensitive materialization can observe a different interface
        // and therefore cannot supply this certificate.
        if unchanged
            && !value.expression.as_view().needs_normalization()
            && inference.normalization_is_intrinsic_cached(value.expression.as_view())
        {
            let _ = value.proofs.validated.set(true);
            let _ = value.proofs.intrinsic.set(true);
            if value.structure.open_positions().is_empty()
                && inference
                    .algebra_preserves_leaf_interfaces_impl(value.expression.as_view(), true)
            {
                let _ = value.proofs.rewrite.set(true);
                let _ = value.proofs.algebra.set(true);
            }
        }
        Ok((value, contracted))
    }

    /// Raise a typed value to a scalar power without losing its logical interface.
    /// Non-scalar powers use the existing tensor-product plan for each occurrence.
    pub fn pow(&self, exponent: &Self) -> InferenceResult<Self> {
        if !self.established_interface_is_valid() || !exponent.established_interface_is_valid() {
            return Err(TensorInferenceError::invalid(
                "power operands have invalid tensor interfaces",
            ));
        }
        if !exponent.is_scalar() {
            return Err(TensorInferenceError::invalid(
                "a tensor exponent must be scalar",
            ));
        }
        let exponent_atom = Self::scalar_power_expression(exponent.expression.clone());
        if exponent_atom.is_one() {
            return Ok(self.clone());
        }
        if exponent_atom.is_zero() {
            return Self::checked_parts(Atom::one(), PartialStructure::from_logical_slots([]));
        }
        let description = format!("{}^({})", self.expression, exponent_atom);
        let interface = InterfaceInference::power_interface(
            &self.structure,
            exponent_atom.as_view(),
            &description,
        )?;
        if self.is_scalar() {
            let expression =
                Self::scalar_power_expression(self.expression.clone()).pow(&exponent_atom);
            Self::validate_interface(&expression, &interface)?;
            return Self::checked_parts(expression, interface);
        }
        let rational = Rational::try_from(exponent_atom.as_view()).map_err(|_| {
            TensorInferenceError::invalid("a non-scalar tensor power requires an integer exponent")
        })?;
        if rational.denominator() != 1 || rational.numerator().is_negative() {
            return Err(TensorInferenceError::invalid(
                "a non-scalar tensor power requires a non-negative integer exponent",
            ));
        }
        let repetitions = usize::try_from(rational.numerator().clone()).map_err(|_| {
            TensorInferenceError::invalid("tensor power exponent is too large to materialize")
        })?;
        if repetitions == 0 {
            return Self::checked_parts(Atom::one(), interface);
        }
        if repetitions == 1 {
            return Ok(self.clone());
        }
        if self.is_zero() {
            return Self::checked_parts(Atom::Zero, interface);
        }
        if self.structure.open_positions().is_empty() {
            // Explicit labels already identify every pairing; inference validates
            // multiplicities in the original base before the result is admitted.
            let expression = self.expression.pow(&exponent_atom);
            Self::validate_interface(&expression, &interface)?;
            return Self::checked_parts(expression, interface);
        }
        let mut result = self.clone();
        for _ in 1..repetitions {
            result = result.multiply(self)?;
        }
        Ok(result)
    }

    /// Divide by a scalar tensor, retaining any scoped contractions in its inverse.
    pub fn divide(&self, denominator: &Self) -> InferenceResult<Self> {
        if !denominator.is_scalar() {
            return Err(TensorInferenceError::invalid(
                "cannot divide by a non-scalar tensor; tensor division requires a scalar denominator",
            ));
        }
        let inverse = denominator.pow(&Self::from_normalized_parts(
            Atom::num(-1),
            PartialStructure::from_logical_slots([]),
        ))?;
        Ok(self.multiply(&inverse)?)
    }

    /// Finish tensor-aware parts without inferring their established interface again.
    pub fn checked_parts(expression: Atom, structure: PartialStructure) -> InferenceResult<Self> {
        Self::from_normalized_parts(expression, structure).finish_parts()
    }

    /// Admit an external expression with its declared ordered interface.
    ///
    /// Unlike attaching parts whose interface was established by an algebra
    /// owner, this checks the payload, tensor scopes, index multiplicities and
    /// declared ports together. Observation does not replay user normalizers.
    /// Zero retains the declared rank and logical order.
    pub fn from_declared_parts(
        expression: Atom,
        structure: PartialStructure,
    ) -> InferenceResult<Self> {
        let value = Self::from_normalized_parts(expression, structure);
        if !value.established_interface_is_valid() {
            return Err(TensorInferenceError::invalid(
                "expression does not match its declared tensor interface",
            ));
        }
        Ok(value)
    }

    /// Finish an existing carrier without detaching its established facts.
    /// Unknown parts still undergo scope and multiplicity validation; changed
    /// product syntax or logical layout cannot inherit the original proofs.
    pub fn finish_parts(mut self) -> InferenceResult<Self> {
        if self.proofs.validated.get() != Some(&true) {
            Self::validate_atom(&self.expression)?;
        }
        let normalized = match Self::normalize_products(self.expression.as_view()) {
            symbolica::atom::AtomOrView::View(_) => None,
            normalized => Some(normalized.into_owned()),
        };
        if let Some(expression) = normalized {
            self = Self::from_normalized_parts(expression, self.structure);
        }
        // Publishing proven tensor parts must retain their chosen notation.
        // Chain closure belongs to explicit composition and permitted contraction;
        // doing it here would reverse undo_trace and ignore collect_traces=false.
        let structure = InterfaceInference::merge_explicit_interface_sequence(
            std::slice::from_ref(&self.structure),
        )?
        .canonicalize_open_ports();
        if structure != self.structure {
            self.invalidate_proofs();
            self.structure = structure;
        }
        Ok(self)
    }

    /// Check an arbitrary result against this interface and finish it once.
    /// Observation checks tensor scopes before index multiplicity; scalar results
    /// still check those scopes after their interface has been accepted.
    pub fn with_checked_expression(&self, expression: Atom) -> InferenceResult<Self> {
        self.borrowed_parts().with_checked_expression(expression)
    }

    /// Build a symbolic evaluator without expanding or contracting this payload.
    /// Component-valued tensors use the network/library materialization boundary;
    /// symbolic tensor leaves may instead be explicit evaluator inputs.
    pub fn evaluator<P: AtomCore>(&self, parameters: &[P]) -> EvaluatorBuilder<'_> {
        self.expression.evaluator(parameters)
    }

    /// Expand scalar algebra while retaining the established tensor interface.
    /// A selected variable or polynomial mode uses the corresponding Symbolica
    /// operation unchanged. Callback-sensitive results retain normal validation.
    pub fn expanded(&self, var: Option<AtomView<'_>>, via_poly: bool) -> InferenceResult<Self> {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::Materialization,
        );
        let expression = if let Some(var) = var {
            if !matches!(var, AtomView::Var(_) | AtomView::Fun(_)) {
                return Err(TensorInferenceError::invalid(
                    "Expansion must be done wrt an indeterminate",
                ));
            }
            if via_poly {
                self.expression
                    .expand_via_poly::<i32, Atom>(Some(var.to_owned()))
            } else {
                self.expression.expand_in(var)
            }
        } else if via_poly {
            self.expression.expand_via_poly::<i32, Atom>(None)
        } else {
            if !self.expression.as_view().needs_normalization()
                && self.expression.is_expanded::<Atom>(None)
            {
                return Ok(self.clone());
            }
            if self.structure.open_positions().is_empty()
                && let Some(expression) =
                    crate::shorthands::schoonschip::SlotContraction::expand_scalar_sum(
                        self.expression.as_view(),
                    )
            {
                if expression == self.expression {
                    return Ok(self.clone());
                }
                // Private intake proved every original leaf scalar and intrinsic,
                // before cancellation, and emitted only its normalized original.
                // This is the same successful scalar-algebra interface proof.
                return Ok(Self::from_normalized_parts(
                    expression,
                    self.structure.clone(),
                ));
            }
            self.expression.expand()
        };
        self.with_algebra_result(expression)
    }

    /// Retain this interface after scalar algebra which treats tensor leaves as opaque.
    pub fn with_algebra_result(&self, expression: Atom) -> InferenceResult<Self> {
        self.borrowed_parts().with_algebra_result(expression)
    }

    /// Retain this interface after a tensor identity, checking callback-sensitive results.
    /// Arbitrary replacements must validate or infer their new interface instead.
    pub fn with_rewritten_expression(&self, expression: Atom) -> InferenceResult<Self> {
        self.borrowed_parts().with_rewritten_expression(expression)
    }

    /// Infer an arbitrary transformation and report whether finishing contracted
    /// raw inferred ports. Presentation adapters use that fact to discard a
    /// stored-data descriptor, even when the input and final ranks are equal.
    pub fn with_transformed_expression(&self, expression: Atom) -> InferenceResult<(Self, bool)> {
        self.borrowed_parts()
            .with_transformed_expression(expression)
    }

    /// Change four-dimensional Lorentz ports in the expression and its logical interface.
    /// Newly equal explicit indices contract; callback-sensitive results must still
    /// carry the resulting interface without replaying normalization during validation.
    pub fn with_lorentz_dimension(&self, dimension: Dimension) -> InferenceResult<Self> {
        self.map_representation_dimensions(|representation, current| {
            if representation == (Minkowski {}).into() && current == Atom::num(4).as_view() {
                dimension.to_symbolic()
            } else {
                current.to_owned()
            }
        })
    }

    /// Map representation dimensions in both the payload and its logical ports.
    /// Portable encoded dimensions are presented to the mapper in source notation;
    /// only the resulting dimension is encoded again. Index identities are untouched.
    /// Each distinct representation/dimension pair is mapped once, including ports
    /// carried only by a ranked zero. Scalar coefficients outside representations
    /// are not substituted by this operation.
    pub fn map_representation_dimensions(
        &self,
        mut map: impl FnMut(LibraryRep, AtomView<'_>) -> Atom,
    ) -> InferenceResult<Self> {
        let cooking = crate::CookSettings::indices()
            .with_mode(crate::CookMode::ReversibleEncoding)
            .with_representation_payloads(false, true);
        let mut dimensions = HashMap::<Representation<LibraryRep>, Dimension>::new();
        let mut mapped_representation = |representation: Representation<LibraryRep>| {
            let dimension = if let Some(dimension) = dimensions.get(&representation) {
                *dimension
            } else {
                let encoded = representation.dim.to_symbolic();
                let source = encoded
                    .get_symbol()
                    .and_then(crate::CookSettings::dimension_payload)
                    .unwrap_or(encoded);
                let mapped = map(representation.rep, source.as_view());
                let compact = representation.rep.to_symbolic([mapped]);
                let compact = cooking.try_cook(compact.as_view()).map_err(|error| {
                    TensorInferenceError::invalid(format!(
                        "cannot encode mapped dimension: {error}"
                    ))
                })?;
                let dimension = Representation::<LibraryRep>::try_from(compact.as_view())
                    .map_err(|error| {
                        TensorInferenceError::invalid(format!("invalid mapped dimension: {error}"))
                    })?
                    .dim;
                dimensions.insert(representation, dimension);
                dimension
            };
            Ok::<_, TensorInferenceError>(Representation {
                rep: representation.rep,
                dim: dimension,
            })
        };
        let mut mapped_structure = |structure: &PartialStructure| {
            structure
                .logical_slots()
                .into_iter()
                .map(|slot| Ok(mapped_representation(slot.rep())?.slot(slot.aind)))
                .collect::<InferenceResult<Vec<_>>>()
                .map(PartialStructure::from_logical_slots)
        };
        let structure = mapped_structure(&self.structure)?;
        let physical = if !InterfaceInference::normalization_is_intrinsic(self.expression.as_view())
        {
            let (physical, _) = Self::observed_interface(&self.expression, LeafInference::Observe)?;
            Some(InterfaceInference::merge_explicit_interface_sequence(&[
                mapped_structure(&physical)?,
            ])?)
        } else {
            None
        };
        let mut slots = SlotMatcher::default();
        let mut failure = None;
        let expression = self.expression.replace_map(|view, _, output| {
            if failure.is_some() {
                return;
            }
            let (representation, index) = if let SlotMatch::Explicit(slot) = slots.classify(view) {
                let representation = match Representation::<LibraryRep>::try_from(view) {
                    Ok(representation) => representation,
                    Err(error) => {
                        failure = Some(TensorInferenceError::invalid(format!(
                            "invalid source representation: {error}"
                        )));
                        return;
                    }
                };
                (representation, Some(slot.index().to_owned()))
            } else if let Ok(representation) = slots.parse_representation::<LibraryRep>(view) {
                (representation, None)
            } else {
                return;
            };
            match mapped_representation(representation) {
                Ok(mapped) if mapped != representation => {
                    **output = mapped.to_symbolic(index);
                }
                Ok(_) => output.set_from_view(&view),
                Err(error) => failure = Some(error),
            }
        });
        if let Some(error) = failure {
            return Err(error);
        }
        let mut value = if expression == self.expression && structure == self.structure {
            // Finishing an unchanged carrier retains its established proofs while
            // still validating unchecked inputs and normalizing unfinished parts.
            self.clone().finish_parts()?
        } else {
            Self::checked_parts(expression, structure)?
        };
        if let Some(expected) = physical {
            // Named signatures can encode canonical storage order while exposing
            // a different logical order. Validate independently mapped physical
            // ports, retaining the mapped public layout without callback replay.
            Self::validate_interface(&value.expression, &expected)?;
        }
        if value.expression == self.expression {
            value.is_metric = self.is_metric;
            value.is_composite = self.is_composite;
        }
        Ok(value)
    }

    /// Scope explicit indices and their logical ports; AUTO identities are unchanged.
    /// With `dummies_only`, protect the established external slots from scoping.
    pub fn wrap_indices(&self, scope: Symbol, dummies_only: bool) -> InferenceResult<Self> {
        let mut structure = self.structure.logical_slots();
        let external = structure
            .iter()
            .filter_map(|slot| match slot.aind {
                PartialIndex::Explicit(index) => Some(slot.rep().slot(index)),
                PartialIndex::Open(_) => None,
            })
            .collect::<std::collections::HashSet<_>>();
        let expression = AbstractIndex::wrap_expression(self.expression.as_view(), scope, |slot| {
            !dummies_only || !external.contains(slot)
        });
        if !dummies_only {
            for slot in &mut structure {
                if let PartialIndex::Explicit(index) = slot.aind {
                    slot.aind = PartialIndex::Explicit(index.scoped(scope));
                }
            }
        }
        let structure = PartialStructure::from_logical_slots(structure);
        if !InterfaceInference::normalization_is_intrinsic(self.expression.as_view()) {
            // A user callback can erase or introduce a port when its scoped
            // argument is rebuilt. Such output cannot inherit the old interface.
            Self::validate_interface(&expression, &structure)?;
        }
        Self::checked_parts(expression, structure)
    }

    /// Cook both encoded indices and their logical interface, contracting collisions.
    pub fn with_cooked_indices(&self, settings: &crate::CookSettings) -> InferenceResult<Self> {
        let cook = |atom: &Atom| {
            settings.try_cook_indices(atom.as_view()).map_err(|error| {
                TensorInferenceError::invalid(format!("cannot cook indices: {error:?}"))
            })
        };
        let expression = cook(&self.expression)?;
        if !self.structure.open_positions().is_empty() && !expression.as_view().is_zero() {
            // Unresolved interface metadata does not encode the occurrence which
            // cooking may turn into an explicit index.
            return self
                .with_transformed_expression(expression)
                .map(|(value, _)| value);
        }
        let slots = self
            .structure
            .logical_slots()
            .into_iter()
            .map(|slot| {
                if matches!(slot.aind, PartialIndex::Open(_)) {
                    return Ok(slot);
                }
                let cooked = cook(&composition::port_atom(slot))?;
                let cooked = Slot::<LibraryRep, AbstractIndex>::try_from(cooked.as_view())
                    .map_err(|error| {
                        TensorInferenceError::invalid(format!(
                            "cannot cook interface slot: {error}"
                        ))
                    })?;
                Ok(cooked.rep().slot(PartialIndex::Explicit(cooked.aind())))
            })
            .collect::<InferenceResult<Vec<_>>>()?;
        let value = Self::checked_parts(expression, PartialStructure::from_logical_slots(slots))?;
        if !self.rewrites_preserve_interface() {
            Self::validate_interface(&value.expression, &value.structure)?;
        }
        Ok(value)
    }

    /// Rename symbols in the payload and its interface. The renaming must be
    /// injective and avoid symbols already present, so the established
    /// interface and validation carry over unchanged.
    pub(crate) fn with_renamed_symbols(
        &self,
        renaming: &HashMap<Symbol, Symbol>,
    ) -> InferenceResult<Self> {
        let rename = |atom: AtomView<'_>| {
            atom.replace_map(|node, _context, out| {
                if let AtomView::Var(variable) = node
                    && let Some(target) = renaming.get(&variable.get_symbol())
                {
                    **out = Atom::var(*target);
                }
            })
        };
        let slots = self
            .structure
            .logical_slots()
            .into_iter()
            .map(|slot| {
                let renamed = rename(composition::port_atom(slot).as_view());
                if matches!(slot.aind, PartialIndex::Open(_)) {
                    return Representation::<LibraryRep>::try_from(renamed.as_view())
                        .map(|representation| representation.slot(slot.aind))
                        .map_err(|error| {
                            TensorInferenceError::invalid(format!(
                                "cannot rename interface representation: {error}"
                            ))
                        });
                }
                let renamed = Slot::<LibraryRep, AbstractIndex>::try_from(renamed.as_view())
                    .map_err(|error| {
                        TensorInferenceError::invalid(format!(
                            "cannot rename interface slot: {error}"
                        ))
                    })?;
                Ok(renamed.rep().slot(PartialIndex::Explicit(renamed.aind())))
            })
            .collect::<InferenceResult<Vec<_>>>()?;
        Ok(Self::from_validated_parts(
            rename(self.expression.as_view()),
            PartialStructure::from_logical_slots(slots),
        ))
    }

    /// Simultaneously rename symbols without merging distinct source identities.
    /// Swaps are allowed; an unmapped existing target or a noninjective map is not.
    /// Logical ports, including those of zero, follow the same substitution.
    /// Normalizers triggered by rebuilding the payload must preserve that mapped
    /// interface; observing their result does not replay them.
    pub fn rename_symbols(&self, renaming: &HashMap<Symbol, Symbol>) -> InferenceResult<Self> {
        self.ensure_validated()?;
        let mut present = self.expression.get_all_symbols(true);
        for slot in self.structure.logical_slots() {
            present.extend(composition::port_atom(slot).get_all_symbols(true));
        }
        let mut targets = HashSet::new();
        for (source, target) in renaming {
            if !targets.insert(*target) {
                return Err(TensorInferenceError::invalid(
                    "symbol renaming must be injective",
                ));
            }
            if source != target && present.contains(target) && !renaming.contains_key(target) {
                return Err(TensorInferenceError::invalid(
                    "symbol renaming targets an existing unmapped symbol",
                ));
            }
        }
        let mut value = self.with_renamed_symbols(renaming)?;
        if !InterfaceInference::normalization_is_intrinsic(self.expression.as_view()) {
            let (physical, _) = Self::observed_interface(&self.expression, LeafInference::Observe)?;
            let physical =
                Self::from_normalized_parts(Atom::Zero, physical).with_renamed_symbols(renaming)?;
            Self::validate_interface(&value.expression, &physical.structure)?;
        } else {
            // Injectivity proves the mapped interface; validate scopes and index
            // multiplicities in the actual rebuilt expression once.
            Self::validate_atom(&value.expression)?;
        }
        if value.expression == self.expression {
            value.is_metric = self.is_metric;
            value.is_composite = self.is_composite;
        }
        Ok(value)
    }

    /// Add tensors with compatible logical interfaces, retaining the left order.
    pub fn try_add(&self, right: &Self) -> InferenceResult<Self> {
        if !InterfaceInference::additive_interfaces_match(&self.structure, &right.structure) {
            return Err(TensorInferenceError::invalid(
                "addition requires compatible tensor interfaces",
            ));
        }
        let left_expression = self.additive_operand()?;
        let right_expression = right.additive_operand()?;
        self.with_additive_result(left_expression.as_view() + right_expression.as_view())
    }

    /// Sum compatible tensors in bulk, retaining the first tensor's logical order.
    ///
    /// Validate each input before cancellation can hide invalid scopes or a
    /// mismatched interface, including typed zeros. Established validation
    /// proofs are reused: adding admitted terms changes only their coefficients,
    /// so the result inherits the interface without another payload traversal.
    /// An empty iterator is an error because it supplies no tensor interface;
    /// include a typed zero to retain that interface when no other terms remain.
    pub fn try_sum<T: Borrow<Self>>(terms: impl IntoIterator<Item = T>) -> InferenceResult<Self> {
        let terms = terms.into_iter().collect::<Vec<_>>();
        let first: &Self = terms
            .first()
            .ok_or_else(|| {
                TensorInferenceError::invalid("cannot sum tensors without an interface")
            })?
            .borrow();
        let mut expressions = Vec::with_capacity(terms.len());
        for term in &terms {
            let term: &Self = term.borrow();
            if !InterfaceInference::additive_interfaces_match(&first.structure, &term.structure) {
                return Err(TensorInferenceError::invalid(
                    "addition requires compatible tensor interfaces",
                ));
            }
            expressions.push(term.additive_operand()?);
        }
        if terms.len() == 1 {
            let expression = expressions.pop().unwrap();
            return if matches!(expression, AtomOrView::View(_)) {
                Ok(first.clone())
            } else {
                first.with_additive_result(expression.into_owned())
            };
        }
        first.with_additive_result(Atom::add_many(expressions))
    }

    /// Sum tensors with the checked bulk operation, retaining the first interface.
    ///
    /// # Panics
    ///
    /// Panics if the iterator is empty or any input is invalid or has an
    /// incompatible interface. Use [`Self::try_sum`] to handle these errors.
    pub fn sum<T: Borrow<Self>>(terms: impl IntoIterator<Item = T>) -> Self {
        Self::try_sum(terms).expect("cannot sum tensors: invalid inputs or incompatible interfaces")
    }

    /// Subtract tensors with compatible logical interfaces, retaining typed zero.
    pub fn try_sub(&self, right: &Self) -> InferenceResult<Self> {
        if !InterfaceInference::additive_interfaces_match(&self.structure, &right.structure) {
            return Err(TensorInferenceError::invalid(
                "subtraction requires compatible tensor interfaces",
            ));
        }
        let left_expression = self.additive_operand()?;
        let right_expression = right.additive_operand()?;
        self.with_additive_result(left_expression.as_view() - right_expression.as_view())
    }

    /// Normalized addition copies tensor bodies without invoking their callbacks.
    /// Dirty operands cross the checked rewrite boundary before they can cancel.
    fn additive_operand(&self) -> InferenceResult<AtomOrView<'_>> {
        self.ensure_validated()?;
        if !self.expression.as_view().needs_normalization() {
            return Ok(self.expression.as_view().into());
        }
        let mut expression = Atom::new();
        Workspace::get_local().with(|workspace| {
            self.expression
                .as_view()
                .normalize(workspace, &mut expression);
        });
        Ok(self
            .with_checked_expression(expression)?
            .into_expression()
            .into())
    }

    /// Compatible admitted summands keep their branch-local contractions.
    /// Numerical domain failures can still collapse a tensor to a nonzero scalar.
    fn with_additive_result(&self, expression: Atom) -> InferenceResult<Self> {
        if !self.is_scalar()
            && matches!(expression.as_view(), AtomView::Num(number) if !number.is_zero())
        {
            return Err(TensorInferenceError::invalid(
                "addition produced a nonzero scalar for a non-scalar tensor interface",
            ));
        }
        Ok(Self::from_validated_parts(
            expression,
            self.structure.clone(),
        ))
    }

    /// Validate index multiplicity and the scopes of chain and trace placeholders.
    pub fn validate_atom(atom: &Atom) -> InferenceResult<()> {
        InterfaceInference::scoped_occurrences(atom.as_view(), &mut SlotMatcher::default())?
            .validate()?;
        Ok(())
    }

    /// Check a rewrite against an established interface, retaining typed zeros.
    ///
    /// Index substitution can invoke a user normalizer which changes tensor rank;
    /// inspect the resulting syntax without invoking that normalizer again with
    /// synthetic indices. Constructors still materialize compact callback leaves.
    pub fn validate_interface(atom: &Atom, structure: &PartialStructure) -> InferenceResult<()> {
        Self::validate_observed_interface(atom, structure, LeafInference::Observe).map(|_| ())
    }

    /// Check network storage indices without discarding encoded open-port owners.
    pub(crate) fn validate_encoded_interface(
        atom: &Atom,
        structure: &PartialStructure,
    ) -> InferenceResult<()> {
        Self::validate_observed_interface(atom, structure, LeafInference::ObserveEncoded)
            .map(|_| ())
    }

    pub(super) fn validate_observed_interface(
        atom: &Atom,
        structure: &PartialStructure,
        policy: LeafInference,
    ) -> InferenceResult<(PartialStructure, Option<ExplicitIndexOccurrences>)> {
        if atom.as_view().is_zero() {
            return Ok((structure.clone(), None));
        }
        let (inferred, occurrences) = match Self::observed_interface(atom, policy) {
            Err(TensorInferenceError::Invalid(_))
                if structure.canonical().order() != 0
                    && !InterfaceInference::has_structured_syntax(atom.as_view()) =>
            {
                // A nonzero scalar cannot replace an established tensor. Keep
                // that interface error ahead of malformed scalar scope errors;
                // scalar destinations still require full syntax admission.
                (PartialStructure::from_logical_slots([]), None)
            }
            result => result?,
        };
        if !InterfaceInference::additive_interfaces_match(structure, &inferred)
            && !(matches!(
                policy,
                LeafInference::ObserveEncoded | LeafInference::ObserveStorage
            ) && InterfaceInference::unambiguous_anonymous_ports(structure)
                && InterfaceInference::unambiguous_anonymous_ports(&inferred)
                && structure.canonical() == inferred.canonical())
        {
            return Err(TensorInferenceError::invalid(
                "transformed expression does not preserve a compatible tensor interface",
            ));
        }
        Ok((inferred, occurrences))
    }

    /// Observe encoded port order without materializing compact callback leaves.
    fn observed_interface(
        atom: &Atom,
        policy: LeafInference,
    ) -> InferenceResult<(PartialStructure, Option<ExplicitIndexOccurrences>)> {
        // Scalar results share syntax admission with constructor results. In
        // particular an untagged structural carrier cannot bypass validation
        // merely because the graph's Tagged policy treats it as opaque.
        let (interface, occurrences) = InterfaceInference {
            leaf_inference: policy,
            ..InterfaceInference::default()
        }
        .infer_observed(atom.as_view())?;
        let interface = if policy == LeafInference::ObserveStorage {
            interface
        } else {
            InterfaceInference::merge_explicit_interface_sequence(&[interface])?
        };
        Ok((interface.canonicalize_open_ports(), Some(occurrences)))
    }
}

impl InterfaceInference {
    /// Zeta's library normalizer performs pure scalar math. Its numerical
    /// evaluator is not called by Atom normalization. Inspect descendants as
    /// usual; this does not admit arbitrary normalizers or evaluators.
    fn intrinsic_scalar_normalizer(symbol: Symbol) -> bool {
        // Unrelated heads can be inspected during State initialization, before
        // SpecialSymbols exists. Only its registered zeta handle may enter the
        // existing cache; a user function in the same namespace is insufficient.
        symbol.get_name() == "symbolica::zeta" && symbol == symbolica::transcendental::zeta()
    }

    // These structural builtins cannot invoke user code themselves. Delta only
    // compares fixed components; cyclic only unwraps a sole sym projector.
    // Their descendants remain checked for user callbacks.
    pub(crate) fn intrinsic_normalization_head(symbol: Symbol) -> bool {
        (symbol.get_evaluation_info().is_none()
            && (symbol == ETS.metric
                || symbol == ETS.delta
                || symbol == SPENSO_TAG.dot
                || symbol.get_normalization_function().is_none()
                || symbol == AIND_SYMBOLS.dind
                || symbol == *shadowing::CYCLIC))
            || Self::intrinsic_scalar_normalizer(symbol)
    }

    /// Index substitution can retain a planned interface when reconstruction
    /// invokes only intrinsic normalization, including within scalar metadata.
    pub fn normalization_is_intrinsic(value: AtomView<'_>) -> bool {
        Self::normalization_is_intrinsic_with_metric(value, &mut None)
    }

    fn intrinsic_head_with_metric(symbol: Symbol, metric: &mut Option<Symbol>) -> bool {
        #[cfg(test)]
        tests::INTRINSIC_HEAD_CHECKS.with(|count| count.set(count.get() + 1));
        (symbol.get_evaluation_info().is_none()
            && (symbol == *metric.get_or_insert_with(|| ETS.metric)
                || symbol == ETS.delta
                || symbol == SPENSO_TAG.dot
                || symbol.get_normalization_function().is_none()
                || symbol == AIND_SYMBOLS.dind
                || symbol == *shadowing::CYCLIC))
            || Self::intrinsic_scalar_normalizer(symbol)
    }

    fn normalization_is_intrinsic_with_metric(
        value: AtomView<'_>,
        metric: &mut Option<Symbol>,
    ) -> bool {
        let mut intrinsic = true;
        let mut slots = SlotMatcher::default();
        value.visitor(&mut |node| {
            if let AtomView::Fun(function) = node {
                intrinsic &= Self::intrinsic_head_with_metric(function.get_symbol(), metric);
                if let SlotMatch::Explicit(slot) = slots.classify(node) {
                    intrinsic &= Self::intrinsic_slot_metadata(slot, metric);
                    return false;
                }
            }
            intrinsic
        });
        intrinsic
    }

    fn intrinsic_slot_metadata(slot: SlotView<'_>, metric: &mut Option<Symbol>) -> bool {
        // Substitution copies a complete index identity. Its payload is not
        // rebuilt, so callbacks written inside it cannot change tensor rank.
        (slot.representation().wrapper().is_none()
            || Self::intrinsic_head_with_metric(slot.representation().head(), metric))
            && Self::normalization_is_intrinsic_with_metric(slot.dimension(), metric)
    }

    fn normalization_is_intrinsic_cached(&mut self, value: AtomView<'_>) -> bool {
        let mut metric = None;
        let mut intrinsic = true;
        value.visitor(&mut |node| {
            if let AtomView::Fun(function) = node {
                if intrinsic
                    && !node.needs_normalization()
                    && node.get_byte_size() <= Self::CACHE_KEY_BYTES
                {
                    if !self.intrinsic_functions.contains(node.get_data()) {
                        intrinsic = Self::normalization_is_intrinsic_with_metric(node, &mut metric);
                        if intrinsic && self.intrinsic_functions.len() < Self::CACHE_ENTRIES {
                            self.intrinsic_functions.insert(node.get_data().to_vec());
                        }
                    }
                    // This complete subtree has already been inspected. Only
                    // positive normalized proofs survive across calls.
                    return false;
                }
                // Preserve the visitor's original failure-tail behavior: false
                // prunes this node, but remaining siblings are still inspected.
                intrinsic &= Self::intrinsic_head_with_metric(function.get_symbol(), &mut metric);
                if let SlotMatch::Explicit(slot) = self.slots.classify(node) {
                    intrinsic &= Self::intrinsic_slot_metadata(slot, &mut metric);
                    return false;
                }
            }
            intrinsic
        });
        intrinsic
    }

    /// Certify that index rewriting cannot invoke a user callback through tensor
    /// leaves or scalar metadata. Only intrinsic metric, delta, dual and cyclic
    /// normalizers are admitted; their descendants remain checked.
    pub fn rewrites_preserve_leaf_interfaces(&mut self, value: AtomView<'_>) -> bool {
        self.normalization_is_intrinsic_cached(value)
            && self.algebra_preserves_leaf_interfaces_impl(value, true)
    }

    /// Prove terminal trace identities on the short source word instead of
    /// inferring the interface of the resulting pairing polynomial.
    fn terminal_trace_preserves_interface(
        &mut self,
        expression: &Atom,
        structure: &PartialStructure,
    ) -> bool {
        let Some((cyclic, indices)) =
            DiracSimplifier::terminal_trace_interface_inputs(expression.as_view())
        else {
            return false;
        };
        // Canonical traces use this intrinsic cyclic wrapper. Its normalizer
        // only unwraps a symmetric projector, which terminal-word admission
        // excludes; it cannot invoke a component callback.
        let mut intrinsic = true;
        expression.as_view().visitor(&mut |node| {
            if let AtomView::Fun(function) = node {
                let symbol = function.get_symbol();
                intrinsic &= if Some(node) == cyclic {
                    symbol.get_evaluation_info().is_none()
                } else {
                    // This shortcut certifies one terminal word, not nested
                    // cyclic metadata, even when its normalization is intrinsic.
                    symbol != *shadowing::CYCLIC && Self::intrinsic_normalization_head(symbol)
                };
                if let SlotMatch::Explicit(slot) = self.slots.classify(node) {
                    intrinsic &= Self::intrinsic_slot_metadata(slot, &mut None);
                    return false;
                }
            }
            intrinsic
        });
        if !intrinsic {
            return false;
        }
        if !indices
            .into_iter()
            .all(|index| match self.slots.classify(index) {
                SlotMatch::Explicit(_) => self
                    .slots
                    .parse::<LibraryRep, AbstractIndex>(index)
                    .is_ok_and(|slot| {
                        !matches!(slot.aind(), AbstractIndex::Open { .. })
                            && slot.rep().rep.is_self_dual()
                    }),
                SlotMatch::Other => {
                    let AtomView::Fun(vector) = index else {
                        return false;
                    };
                    self.direct_leaf_interface(vector, self.leaf_inference)
                        .is_some_and(|interface| {
                            matches!(interface.logical_slots().as_slice(), [slot]
                        if matches!(slot.aind, PartialIndex::Open(_))
                            && slot.rep().rep.is_self_dual())
                        })
                }
                SlotMatch::Opaque => false,
            })
        {
            return false;
        }
        SymbolicTensor::<PartialStructure>::validate_atom(expression).is_ok()
            && SymbolicTensor::<PartialStructure>::validate_interface(expression, structure).is_ok()
    }

    /// Scalar algebra treats tensor leaves as indeterminates. Reuse their
    /// interfaces only when inference cannot run callbacks or change power semantics.
    pub fn algebra_preserves_leaf_interfaces(&mut self, value: AtomView<'_>) -> bool {
        self.algebra_preserves_leaf_interfaces_impl(value, false)
    }

    fn algebra_preserves_leaf_interfaces_impl(
        &mut self,
        value: AtomView<'_>,
        intrinsic_proven: bool,
    ) -> bool {
        if matches!(value, AtomView::Fun(_))
            && !value.needs_normalization()
            && value.get_byte_size() <= Self::CACHE_KEY_BYTES
            && self.proven_leaf_interfaces.contains(value.get_data())
        {
            return true;
        }
        match value {
            AtomView::Add(sum) => sum
                .iter()
                .all(|term| self.algebra_preserves_leaf_interfaces_impl(term, intrinsic_proven)),
            AtomView::Mul(product) => product.iter().all(|factor| {
                self.algebra_preserves_leaf_interfaces_impl(factor, intrinsic_proven)
            }),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                // Existing occurrence validation does not multiply power counts.
                // Only opaque dots of compact vectors expose no repeated indices.
                let scalar_dot = matches!(base, AtomView::Fun(function)
                if self.direct_dot_ports(function).is_some_and(|ports| {
                    ports.iter().all(|slot| matches!(slot.aind, PartialIndex::Open(_)))
                }));
                !Self::has_structured_syntax(exponent)
                    && (!Self::has_structured_syntax(base) || scalar_dot)
                    && self.algebra_preserves_leaf_interfaces_impl(base, intrinsic_proven)
                    && self.algebra_preserves_leaf_interfaces_impl(exponent, intrinsic_proven)
            }
            AtomView::Fun(function) if Self::has_structured_syntax(value) => {
                let preserved = self.function_preserves_leaf_interface(function, intrinsic_proven);
                if preserved
                    && !value.needs_normalization()
                    && value.get_byte_size() <= Self::CACHE_KEY_BYTES
                    && self.proven_leaf_interfaces.len() < Self::CACHE_ENTRIES
                {
                    self.proven_leaf_interfaces
                        .insert(value.get_data().to_vec());
                }
                preserved
            }
            // Scalar functions own their metadata, so expansion leaves it opaque.
            _ => true,
        }
    }

    fn function_preserves_leaf_interface(
        &mut self,
        function: symbolica::atom::representation::FunView<'_>,
        intrinsic_proven: bool,
    ) -> bool {
        #[cfg(test)]
        tests::LEAF_PROOF_CALLS.with(|count| count.set(count.get() + 1));
        let value = function.as_view();
        let symbol = function.get_symbol();
        let arguments = function.iter().collect::<Vec<_>>();
        if self.direct_dot_ports(function).is_some() {
            // Compact dots consume their operands' ports inside the
            // opaque function. Full inference still checks compatibility.
            return true;
        }
        if arguments.iter().all(|argument| {
            self.slots
                .parse::<LibraryRep, AbstractIndex>(*argument)
                .is_ok_and(|slot| {
                    !matches!(slot.aind(), AbstractIndex::Open { .. })
                        && slot.rep().rep.is_self_dual()
                })
        }) && self
            .builtin_tensor_structure(symbol, &arguments, false)
            .is_ok_and(|structure| structure.is_some())
        {
            return true;
        }
        let bound_ports = arguments
            .iter()
            .any(|argument| self.compact_vector_port(*argument));
        let interface = self.direct_leaf_interface(function, self.leaf_inference);
        let interface = if bound_ports || interface.is_none() {
            let plain = |head: Symbol| {
                head.get_normalization_function().is_none()
                    && head.get_evaluation_info().is_none()
                    && !head.is_symmetric()
                    && !head.is_antisymmetric()
                    && !head.is_cyclesymmetric()
                    && !head.is_linear()
                    && !head.is_flat()
            };
            // This proof is also used by scalar algebra without an outer
            // callback guard. Inspect opaque metadata before validation,
            // which must never execute a callback merely to reject reuse.
            if !symbol.has_tag(&SPENSO_TAG.tensor)
                || !plain(symbol)
                || (!intrinsic_proven && !Self::normalization_is_intrinsic(value))
            {
                return false;
            }
            for argument in &arguments {
                if self.compact_vector_port(*argument) {
                    let AtomView::Fun(vector) = argument else {
                        unreachable!()
                    };
                    if !plain(vector.get_symbol())
                        || !self
                            .slots
                            .vector_argument(*vector)
                            .and_then(|port| {
                                self.slots.parse_representation::<LibraryRep>(port).ok()
                            })
                            .is_some_and(|rep| rep.rep.is_self_dual())
                    {
                        return false;
                    }
                }
            }
            if self.validate_tensor_metadata(function).is_err() {
                return false;
            }
            // Scalar algebra preserves these normalized leaves. Read
            // their ports without the constructor's dummy materialization
            // of function-valued metadata, including opaque scalar wrappers.
            self.direct_leaf_interface(function, LeafInference::Observe)
        } else {
            interface
        };
        interface.is_some_and(|interface| {
            interface.logical_slots().iter().all(|slot| {
                matches!(slot.aind, PartialIndex::Explicit(_)) && slot.rep().rep.is_self_dual()
            })
        })
    }

    fn direct_dot_ports(
        &mut self,
        function: symbolica::atom::representation::FunView<'_>,
    ) -> Option<[PartialSlot; 2]> {
        if !(function.get_symbol() == ETS.metric || function.get_symbol() == SPENSO_TAG.dot)
            || function.get_nargs() != 2
        {
            return None;
        }
        let mut ports = Vec::with_capacity(2);
        for operand in function.iter() {
            let AtomView::Fun(operand) = operand else {
                return None;
            };
            if operand
                .iter()
                .any(|argument| self.compact_vector_port(argument))
            {
                return None;
            }
            let interface = self.direct_leaf_interface(operand, self.leaf_inference)?;
            let slots = interface.logical_slots();
            let [slot] = slots.as_slice() else {
                return None;
            };
            ports.push(*slot);
        }
        ports.try_into().ok()
    }

    fn builtin_tensor_structure(
        &mut self,
        symbol: Symbol,
        arguments: &[AtomView<'_>],
        logical_arguments: bool,
    ) -> InferenceResult<Option<Canonicalized<ExplicitKey<AbstractIndex>>>> {
        let builtin = symbol == *EPSILON_SYMBOL
            || symbol == ETS.metric
            || symbol == ETS.flat
            || symbol == AGS.gamma
            || symbol == AGS.gamma5
            || symbol == AGS.projm
            || symbol == AGS.projp
            || symbol == AGS.sigma
            || symbol == CS.f
            || symbol == CS.t;
        if !builtin {
            return Ok(None);
        }

        let compact_metric = symbol == ETS.metric
            && arguments.len() == 2
            && arguments.iter().all(|argument| {
                self.slots
                    .parse::<LibraryRep, AbstractIndex>(*argument)
                    .is_err()
                    && self
                        .slots
                        .parse_representation::<LibraryRep>(*argument)
                        .is_err()
                    && !Self::is_chain_placeholder(*argument)
                    && Self::has_structured_syntax(*argument)
            });
        if compact_metric {
            return Ok(None);
        }

        let ports = arguments
            .iter()
            .map(|argument| {
                if Self::is_chain_placeholder(*argument) {
                    Ok(None)
                } else {
                    self.slots
                        .parse::<LibraryRep, AbstractIndex>(*argument)
                        .map(|slot| Some(slot.rep()))
                        .or_else(|_| {
                            self.slots
                                .parse_representation::<LibraryRep>(*argument)
                                .map(Some)
                        })
                        .map_err(|_| ())
                        .or_else(|_| {
                            // A consumed compact vector contributes its declared port,
                            // not the result of constructing a fresh component. Replaying
                            // its normalizer here can change rank before the rewrite runs.
                            if let AtomView::Fun(vector) = *argument
                                && self.compact_vector_port(*argument)
                            {
                                self.validate_tensor_metadata(vector).map_err(|_| ())?;
                                let compact = self.slots.vector_argument(vector).ok_or(())?;
                                return self
                                    .slots
                                    .parse_representation::<LibraryRep>(compact)
                                    .map(Some)
                                    .map_err(|_| ());
                            }
                            let interface = self.infer_validated(*argument).map_err(|_| ())?;
                            let slots = interface.logical_slots();
                            match slots.as_slice() {
                                [slot] if matches!(slot.aind, PartialIndex::Open(_)) => {
                                    Ok(Some(slot.rep()))
                                }
                                _ => Err(()),
                            }
                        })
                }
            })
            .collect::<Result<Vec<_>, _>>();
        let dimension = |representation: LibraryRep| {
            ports
                .as_ref()
                .ok()
                .and_then(|ports| {
                    ports
                        .iter()
                        .flatten()
                        .find(|port| port.rep == representation)
                })
                .map(|port| port.dim)
        };
        let invalid = |factory: &'static str, signature: &'static str| {
            TensorInferenceError::InvalidBuiltinSignature { factory, signature }
        };

        let (factory, signature, expected): (
            _,
            _,
            Option<Canonicalized<ExplicitKey<AbstractIndex>>>,
        ) = if symbol == ETS.metric || symbol == ETS.flat {
            let factory = if symbol == ETS.metric { "g" } else { "flat" };
            let ports = ports
                .as_ref()
                .map_err(|_| invalid(factory, "two compatible representation ports"))?;
            if arguments.len() != 2 {
                return Err(invalid(factory, "two compatible representation ports"));
            }
            let visible = ports.iter().flatten().copied().collect::<Vec<_>>();
            let compatible = visible.len() < 2
                || if symbol == ETS.metric {
                    visible[0] == visible[1] || visible[0].matches(&visible[1])
                } else {
                    visible[0] == visible[1]
                };
            if !compatible {
                return Err(invalid(factory, "two compatible representation ports"));
            }
            let expected = match visible.as_slice() {
                [left, right] => Some(ExplicitKey::from_iter([*left, *right], symbol, None)),
                _ => None,
            };
            (factory, "two compatible representation ports", expected)
        } else if symbol == *EPSILON_SYMBOL {
            let signature = "equal representation ports or contracted vectors";
            let ports = ports.as_ref().map_err(|_| invalid("epsilon", signature))?;
            let visible = ports
                .iter()
                .copied()
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| invalid("epsilon", signature))?;
            if visible.is_empty() || visible.iter().any(|port| *port != visible[0]) {
                return Err(invalid("epsilon", signature));
            }
            (
                "epsilon",
                signature,
                Some(ExplicitKey::from_iter(visible, symbol, None)),
            )
        } else if symbol == AGS.gamma {
            (
                "gamma",
                if logical_arguments {
                    "one Minkowski and two equal bispinor ports"
                } else {
                    "one Minkowski and two four-dimensional bispinor ports"
                },
                Some(
                    AGS.gamma_strct(
                        dimension(Minkowski {}.into()).unwrap_or(Dimension::Concrete(1)),
                    ),
                ),
            )
        } else if symbol == AGS.gamma5 || symbol == AGS.projm || symbol == AGS.projp {
            let dimension = dimension(Bispinor {}.into()).unwrap_or(Dimension::Concrete(1));
            let (factory, expected) = if symbol == AGS.gamma5 {
                ("gamma5", AGS.gamma5_strct(dimension))
            } else if symbol == AGS.projm {
                ("projm", AGS.projm_strct(dimension))
            } else {
                ("projp", AGS.projp_strct(dimension))
            };
            (factory, "two equal bispinor ports", Some(expected))
        } else if symbol == AGS.sigma {
            (
                "sigma",
                if logical_arguments {
                    "two equal Minkowski and two equal bispinor ports"
                } else {
                    "two equal Minkowski and two four-dimensional bispinor ports"
                },
                Some(
                    AGS.sigma_strct(
                        dimension(Minkowski {}.into()).unwrap_or(Dimension::Concrete(1)),
                    ),
                ),
            )
        } else if symbol == CS.f {
            (
                "f",
                "three equal adjoint ports",
                Some(
                    CS.f_strct(dimension(ColorAdjoint {}.into()).unwrap_or(Dimension::Concrete(1))),
                ),
            )
        } else if symbol == CS.t {
            let adjoint_dimension =
                dimension(ColorAdjoint {}.into()).unwrap_or(Dimension::Concrete(1));
            let fundamental_dimension = dimension(ColorFundamental {}.into())
                .or_else(|| dimension(ColorAntiFundamental {}.into()))
                .unwrap_or(Dimension::Concrete(1));
            (
                "t",
                "adjoint, fundamental, and antifundamental ports with matching color dimensions",
                Some(CS.t_strct(fundamental_dimension, adjoint_dimension)),
            )
        } else {
            unreachable!("every predefined tensor symbol was handled")
        };

        let ports = ports.map_err(|_| invalid(factory, signature))?;
        let placeholders = arguments
            .iter()
            .enumerate()
            .filter_map(|(position, argument)| {
                let AtomView::Var(variable) = *argument else {
                    return None;
                };
                let symbol = variable.get_symbol();
                Self::is_chain_placeholder(*argument).then_some((position, symbol))
            })
            .collect::<Vec<_>>();
        if !placeholders.is_empty()
            && (!matches!(placeholders.as_slice(), [(_, input), (_, output)] if *input != *output)
                || !placeholders
                    .iter()
                    .any(|(_, symbol)| *symbol == SPENSO_TAG.chain_in)
                || !placeholders
                    .iter()
                    .any(|(_, symbol)| *symbol == SPENSO_TAG.chain_out))
        {
            return Err(invalid(factory, signature));
        }
        let Some(expected) = expected else {
            return Ok(None);
        };
        let expected_ports = expected
            .canonical()
            .external_reps_iter()
            .collect::<Vec<_>>();
        // A metric signature is built from its observed ports; its symmetric
        // Atom argument order need not match representation storage order.
        // Standalone factory atoms still spell canonical storage ports, while
        // chain/trace words retain the factory's logical order around in/out.
        let mut expected_ports =
            if symbol == ETS.metric || logical_arguments || !placeholders.is_empty() {
                expected.layout().canonical_to_logical(&expected_ports)
            } else {
                expected_ports
            };
        // A bound formal word inherits its spin space from the chain/trace
        // channel. The factory's bis(4) default remains the standalone tensor
        // signature; four-dimensional algebra identities have their own guards.
        if logical_arguments
            && (symbol == AGS.gamma || symbol == AGS.sigma)
            && let Some(spin) = ports
                .iter()
                .flatten()
                .find(|port| port.rep == LibraryRep::from(Bispinor {}))
        {
            for expected in &mut expected_ports {
                if expected.rep == spin.rep {
                    expected.dim = spin.dim;
                }
            }
        }
        if ports.len() != expected_ports.len()
            || ports
                .iter()
                .zip(&expected_ports)
                .any(|(actual, expected)| actual.is_some_and(|actual| actual != *expected))
        {
            return Err(invalid(factory, signature));
        }
        if !placeholders.is_empty() {
            let input = placeholders
                .iter()
                .find(|(_, symbol)| *symbol == SPENSO_TAG.chain_in)
                .expect("placeholder names were validated")
                .0;
            let output = placeholders
                .iter()
                .find(|(_, symbol)| *symbol == SPENSO_TAG.chain_out)
                .expect("placeholder names were validated")
                .0;
            let input = expected_ports[input];
            let output = expected_ports[output];
            let oriented =
                input.rep.is_self_dual() || (input.rep.is_base() && output.rep.is_dual());
            if !input.matches(&output) || !oriented {
                return Err(invalid(factory, signature));
            }
        }
        Ok(Some(expected))
    }

    fn validate_builtin_placeholder_channels(
        &mut self,
        value: AtomView<'_>,
        input: Representation<LibraryRep>,
        output: Representation<LibraryRep>,
    ) -> InferenceResult<()> {
        match value {
            AtomView::Add(add) => {
                for term in add.iter() {
                    self.validate_builtin_placeholder_channels(term, input, output)?;
                }
            }
            AtomView::Mul(mul) => {
                for factor in mul.iter() {
                    self.validate_builtin_placeholder_channels(factor, input, output)?;
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                self.validate_builtin_placeholder_channels(base, input, output)?;
                self.validate_builtin_placeholder_channels(exponent, input, output)?;
            }
            AtomView::Fun(function) => {
                let arguments = function.iter().collect::<Vec<_>>();
                if arguments
                    .iter()
                    .any(|argument| Self::is_chain_placeholder(*argument))
                {
                    let resolved = arguments
                        .iter()
                        .map(|argument| match *argument {
                            AtomView::Var(variable)
                                if variable.get_symbol() == SPENSO_TAG.chain_in =>
                            {
                                input.to_symbolic([])
                            }
                            AtomView::Var(variable)
                                if variable.get_symbol() == SPENSO_TAG.chain_out =>
                            {
                                output.to_symbolic([])
                            }
                            argument => argument.to_owned(),
                        })
                        .collect::<Vec<_>>();
                    let resolved = resolved.iter().map(Atom::as_view).collect::<Vec<_>>();
                    self.builtin_tensor_structure(function.get_symbol(), &resolved, true)?;
                }
                for argument in arguments {
                    if !Self::is_chain_placeholder(argument) {
                        self.validate_builtin_placeholder_channels(argument, input, output)?;
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }
}

impl InterfaceInference {
    pub fn infer_validated(&mut self, atom: AtomView<'_>) -> InferenceResult<PartialStructure> {
        self.infer_observed(atom).map(|(interface, _)| interface)
    }

    fn infer_observed(
        &mut self,
        atom: AtomView<'_>,
    ) -> InferenceResult<(PartialStructure, ExplicitIndexOccurrences)> {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::InterfaceDiscovery,
        );
        #[cfg(test)]
        tests::INFERENCE_CALLS.with(|count| count.set(count.get() + 1));
        let occurrences = Self::scoped_occurrences(atom, &mut self.slots)?;
        self.validate_tensor_syntax_after_scopes(atom)?;
        occurrences.validate()?;
        if self.leaf_inference == LeafInference::Materialize {
            self.dummies.reserve_indices(atom);
        }
        // Scalar expressions still pass the same scope and signature checks;
        // Scalar-tagged metadata does not expose tensor ports.
        let interface = if Self::has_structured_syntax(atom) {
            self.infer_view(atom)?
        } else {
            PartialStructure::from_logical_slots([])
        };
        Ok((interface, occurrences))
    }

    fn validate_tensor_syntax_after_scopes(&mut self, atom: AtomView<'_>) -> InferenceResult<()> {
        let mut syntax_error = None;
        let mut checked_functions = AHashSet::new();
        atom.visitor(&mut |value| {
        if syntax_error.is_some() {
            return false;
        }

        match value {
            AtomView::Var(variable) if variable.get_symbol().has_tag(&SPENSO_TAG.tensor) => {
                syntax_error = Some(TensorInferenceError::invalid(format!(
                    "tensor symbol `{}` must be called with at least one structural port",
                    variable.get_symbol()
                )));
            }
            AtomView::Fun(function) => {
                if value.get_byte_size() <= InterfaceInference::CACHE_KEY_BYTES
                    && checked_functions.contains(&value)
                {
                    return false;
                }
                let symbol = function.get_symbol();
                // Explicit scalar functions own their metadata, which may itself
                // contain tensor syntax without exposing any tensor ports.
                if SPENSO_TAG.is_scalar_metadata(symbol)
                    || symbol == SPENSO_TAG.scalar
                    || symbol == SPENSO_TAG.pure_scalar
                {
                    return false;
                }
                let arguments = function.iter().collect::<Vec<_>>();
                // A representation carrying an index must be a valid slot. Falling back
                // to its bare representation would turn contracted indices into open ports.
                if symbol.has_tag(&SPENSO_TAG.representation)
                    && arguments.len() > 1
                    && (arguments.len() != 2
                        || self.slots.parse::<LibraryRep, AbstractIndex>(value).is_err())
                {
                    syntax_error = Some(TensorInferenceError::invalid(format!(
                        "invalid indexed representation `{value}`; cook nested indices before inferring a tensor interface"
                    )));
                    return false;
                }
                // A complete slot/representation owns its dimension and index
                // metadata. A valid symbol index can also name a tensor head;
                // it is not a standalone tensor expression at this boundary.
                if self.slots.parse::<LibraryRep, AbstractIndex>(value).is_ok()
                    || self.slots.parse_representation::<LibraryRep>(value).is_ok()
                {
                    return false;
                }
                if symbol == SPENSO_TAG.bracket && arguments.is_empty() {
                    syntax_error = Some(TensorInferenceError::invalid("ordered tensor products require at least one operand"));
                    return false;
                }
                if symbol == SPENSO_TAG.dot && arguments.len() != 2 {
                    syntax_error = Some(TensorInferenceError::invalid("dot requires exactly two operands"));
                    return false;
                }
                if symbol == SPENSO_TAG.chain && arguments.len() < 2 {
                    syntax_error = Some(TensorInferenceError::invalid("chain requires explicit start and end ports"));
                    return false;
                }
                if symbol == SPENSO_TAG.trace {
                    let Some(representation) = arguments.first() else {
                        syntax_error = Some(TensorInferenceError::invalid("trace requires a representation"));
                        return false;
                    };
                    if self.slots.parse_representation::<LibraryRep>(*representation).is_err() {
                        syntax_error =
                            Some(TensorInferenceError::invalid("trace metadata is not a Spenso representation"));
                        return false;
                    }
                }
                if symbol.has_tag(&SPENSO_TAG.broadcast) && arguments.len() != 1 {
                    syntax_error = Some(TensorInferenceError::invalid(format!(
                        "broadcast function `{symbol}` requires exactly one argument"
                    )));
                    return false;
                }
                if !symbol.has_tag(&SPENSO_TAG.tensor) {
                    // Typed admission uses the same tagged tensor grammar as
                    // its graph consumers. Ordinary scalar functions remain
                    // opaque, but cannot silently discard direct tensor ports.
                    if !composition::is_composite_head(symbol, &SPENSO_TAG)
                        && symbol != SPENSO_TAG.dot
                        && arguments.iter().any(|argument| {
                            self.slots.parse::<LibraryRep, AbstractIndex>(*argument).is_ok()
                                || self.slots.parse_representation::<LibraryRep>(*argument).is_ok()
                        })
                    {
                        syntax_error = Some(TensorInferenceError::invalid(format!(
                            "function `{symbol}` carries structural ports but is not tagged as a tensor"
                        )));
                        return false;
                    }
                    return true;
                }

                let compact_metric = symbol == ETS.metric
                    && arguments.len() == 2
                    && arguments.iter().all(|argument| {
                        self.slots.parse::<LibraryRep, AbstractIndex>(*argument).is_err()
                            && self.slots.parse_representation::<LibraryRep>(*argument).is_err()
                            && Self::has_structured_syntax(*argument)
                    });
                let builtin = match self.builtin_tensor_structure(symbol, &arguments, false) {
                    Ok(builtin) => builtin,
                    Err(error) => {
                        syntax_error = Some(error);
                        return false;
                    }
                };

                if let Some(structure) = &builtin
                    && !symbol.has_tag(&SPENSO_TAG.rank1)
                    && arguments.iter().all(|argument| self.slots.parse::<LibraryRep, AbstractIndex>(*argument)
                        .is_ok_and(|slot| !matches!(slot.aind(), AbstractIndex::Open { .. })))
                {
                    // The builtin signature established every explicit port.
                    // Slots own their metadata, so neither generic leaf ordering
                    // nor another child syntax walk can add a validation here.
                    if checked_functions.len() < InterfaceInference::CACHE_ENTRIES
                        && value.get_byte_size() <= InterfaceInference::CACHE_KEY_BYTES
                    {
                        self.builtin_interface(value, &arguments, structure);
                        checked_functions.insert(value);
                    }
                    return false;
                }

                let ports = arguments
                    .iter()
                    .enumerate()
                    .filter(|(position, argument)| {
                        if symbol.has_tag(&SPENSO_TAG.rank1)
                            && let Some(component) = self.slots.concrete_component(**argument)
                        {
                            if component.is_err() {
                                syntax_error = Some(TensorInferenceError::invalid(format!(
                                    "rank-one tensor function `{symbol}` requires one nonnegative integer concrete component"
                                )));
                            }
                            // δ(cind(k), port) is a basis vector. Its first
                            // concrete marker selects the component; only the
                            // final argument is a tensor port.
                            if symbol == ETS.delta
                                && *position == 0
                                && arguments.len() == 2
                                && matches!(**argument, AtomView::Fun(marker)
                                    if marker.get_symbol() == AIND_SYMBOLS.cind)
                            {
                                return false;
                            }
                            // This counts the declared rank for syntax only. The
                            // existing leaf reader exposes no axis for a fixed component.
                            return true;
                        }
                        self.slots.parse::<LibraryRep, AbstractIndex>(**argument).is_ok()
                            || self.slots.parse_representation::<LibraryRep>(**argument).is_ok()
                            || (!symbol.has_tag(&SPENSO_TAG.rank1)
                                && self.compact_vector_port(**argument))
                            || matches!(
                                **argument,
                                AtomView::Var(variable)
                                    if variable.get_symbol() == SPENSO_TAG.chain_in
                                        || variable.get_symbol() == SPENSO_TAG.chain_out
                            )
                    })
                    .map(|(position, _)| position)
                    .collect::<Vec<_>>();
                if syntax_error.is_some() {
                    return false;
                }
                let ports_are_final = ports
                    .iter()
                    .copied()
                    .eq(arguments.len().saturating_sub(ports.len())..arguments.len());
                if !ports_are_final && !compact_metric && builtin.is_none() {
                    syntax_error = Some(TensorInferenceError::invalid(format!(
                        "tensor function `{symbol}` requires scalar arguments before structural ports"
                    )));
                } else if symbol.has_tag(&SPENSO_TAG.rank1) && ports.len() != 1 {
                    syntax_error = Some(TensorInferenceError::invalid(format!(
                        "rank-one tensor function `{symbol}` requires exactly one final structural port"
                    )));
                }
                // Explicit built-ins and directly readable leaves have no
                // materialization effects during syntax validation. The first
                // visit still checks every child before a later occurrence is skipped.
                if syntax_error.is_none()
                    && checked_functions.len() < InterfaceInference::CACHE_ENTRIES
                    && value.get_byte_size() <= InterfaceInference::CACHE_KEY_BYTES
                    && self.direct_leaf_interface(function, self.leaf_inference).is_some()
                {
                    checked_functions.insert(value);
                }
            }
            _ => {}
        }
        true
    });
        if let Some(error) = syntax_error {
            return Err(error);
        }

        Ok(())
    }
}

#[derive(Default)]
pub struct InterfaceInference {
    reusable_interfaces: AHashMap<Vec<u8>, PartialStructure>,
    // Shape inference alone does not establish this stronger rewrite proof.
    proven_leaf_interfaces: AHashSet<Vec<u8>>,
    // A leaf-interface proof can leave scalar metadata opaque; this separate
    // certificate covers every function in a complete normalized subtree.
    intrinsic_functions: AHashSet<Vec<u8>>,
    slots: SlotMatcher,
    dummies: ParseState<AbstractIndex>,
    leaf_inference: LeafInference,
}

#[derive(Clone, Copy, Default, PartialEq)]
pub(super) enum LeafInference {
    #[default]
    Materialize,
    Observe,
    ObserveEncoded,
    // A parsed leaf keeps locally sewn axes in its graph storage.
    ObserveStorage,
}

impl InterfaceInference {
    /// Observe local replacement ports without materialization or loss of
    /// encoded open-index owners. Scalar RHS expressions also undergo the
    /// normal syntax checks, including rejection of bare tagged tensor names.
    pub(crate) fn replacement_interface(atom: AtomView<'_>) -> InferenceResult<PartialStructure> {
        Self::replacement_observation(atom, &mut SlotMatcher::default())
            .map(|(interface, _)| interface)
    }

    pub(super) fn replacement_observation(
        atom: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> InferenceResult<(PartialStructure, ExplicitIndexOccurrences)> {
        let occurrences = Self::scoped_occurrences(atom, slots)?;
        let mut inference = Self {
            leaf_inference: LeafInference::ObserveEncoded,
            ..Self::default()
        };
        inference.validate_tensor_syntax_after_scopes(atom)?;
        let interface = if Self::has_structured_syntax(atom) {
            Self::merge_explicit_interface_sequence(&[inference.infer_view(atom)?])?
                .canonicalize_open_ports()
        } else {
            PartialStructure::from_logical_slots([])
        };
        Ok((interface, occurrences))
    }

    const CACHE_ENTRIES: usize = 256;
    const CACHE_KEY_BYTES: usize = 256;

    pub(super) fn partial_index(
        index: AbstractIndex,
        policy: LeafInference,
    ) -> PartialIndex<AbstractIndex> {
        match index {
            AbstractIndex::Open { axis, .. }
                if !matches!(
                    policy,
                    LeafInference::ObserveEncoded | LeafInference::ObserveStorage
                ) =>
            {
                PartialIndex::open(axis)
            }
            index => PartialIndex::Explicit(index),
        }
    }

    /// Call only for interfaces independent of materialization callbacks and
    /// fresh dummy identities. Open ports remain occurrence-local positions.
    fn cache_interface(&mut self, atom: AtomView<'_>, interface: &PartialStructure) {
        if self.reusable_interfaces.len() < Self::CACHE_ENTRIES
            && atom.get_byte_size() <= Self::CACHE_KEY_BYTES
        {
            self.reusable_interfaces
                .insert(atom.get_data().to_vec(), interface.clone());
        }
    }

    #[cfg(test)]
    fn infer(&mut self, atom: &Atom) -> InferenceResult<PartialStructure> {
        self.dummies.reserve_indices(atom.as_view());
        self.infer_view(atom.as_view())
    }

    /// A direct compact tagged vector consumes one tensor port. Its scalar
    /// metadata is checked separately; it contributes no external index.
    pub fn compact_vector_port(&mut self, value: AtomView<'_>) -> bool {
        let AtomView::Fun(function) = value else {
            return false;
        };
        function.get_symbol().has_tag(&SPENSO_TAG.rank1)
            && self
                .slots
                .vector_argument(function)
                .is_some_and(|argument| {
                    self.slots
                        .parse_representation::<LibraryRep>(argument)
                        .is_ok()
                })
    }

    /// Validate metadata without materializing a consumed compact vector.
    /// Scalar wrappers keep their contents opaque; an unwrapped tensor must
    /// either be scalar or occupy a canonical consumed port of a generic leaf.
    fn validate_tensor_metadata(
        &mut self,
        function: symbolica::atom::representation::FunView<'_>,
    ) -> InferenceResult<()> {
        let symbol = function.get_symbol();
        for argument in function.iter() {
            if self
                .slots
                .parse::<LibraryRep, AbstractIndex>(argument)
                .is_ok()
                || self
                    .slots
                    .parse_representation::<LibraryRep>(argument)
                    .is_ok()
                || Self::is_chain_placeholder(argument)
                || !Self::has_structured_syntax(argument)
            {
                continue;
            }
            if !symbol.has_tag(&SPENSO_TAG.rank1) && self.compact_vector_port(argument) {
                let AtomView::Fun(vector) = argument else {
                    unreachable!()
                };
                // The vector's earlier arguments remain scalar metadata, not
                // further consumed ports. Its rank-one tag enforces that rule.
                self.validate_tensor_metadata(vector)?;
            } else if !self.infer_view(argument)?.canonical().is_scalar() {
                return Err(TensorInferenceError::invalid(format!(
                    "tensor metadata for `{symbol}` must be scalar"
                )));
            }
        }
        Ok(())
    }

    /// Read ordinary leaf ports in their existing syntactic order. Compact
    /// representations denote occurrence-local open ports; no dummy atom or
    /// function reconstruction is needed to discover their representation.
    fn direct_leaf_interface(
        &mut self,
        function: symbolica::atom::representation::FunView<'_>,
        policy: LeafInference,
    ) -> Option<PartialStructure> {
        let symbol = function.get_symbol();
        let bound_ports = symbol.has_tag(&SPENSO_TAG.tensor)
            && !symbol.has_tag(&SPENSO_TAG.rank1)
            && function
                .iter()
                .any(|argument| self.compact_vector_port(argument));
        if !matches!(self.slots.classify(function.as_view()), SlotMatch::Other)
            || (!bound_ports
                && policy == LeafInference::Materialize
                && (symbol.get_normalization_function().is_some()
                    || symbol.get_evaluation_info().is_some()
                    || symbol.is_symmetric()
                    || symbol.is_antisymmetric()
                    || symbol.is_cyclesymmetric()
                    || symbol.is_linear()))
        {
            return None;
        }
        let mut logical = Vec::new();
        let mut explicit_ports = 0;
        let mut function_metadata = false;
        for argument in function.iter() {
            if let Ok(slot) = self.slots.parse::<LibraryRep, AbstractIndex>(argument) {
                explicit_ports += 1;
                let index = Self::partial_index(slot.aind(), policy);
                logical.push(slot.rep().slot(index));
            } else if let Ok(rep) = self.slots.parse_representation::<LibraryRep>(argument) {
                logical.push(rep.slot(PartialIndex::open(logical.len())));
            } else if bound_ports {
                // The normalized bound leaf has already passed metadata checks.
                // Read its surviving direct ports without introducing dummy
                // indices inside the consumed vector or replaying callbacks.
                continue;
            } else {
                // Nested function metadata may contain compact representations,
                // bundles, or callbacks affected by legacy materialization.
                // Keep that existing owner for those forms.
                let mut contains_function = false;
                argument.visitor(&mut |node| {
                    contains_function |= matches!(node, AtomView::Fun(_));
                    !contains_function
                });
                if contains_function && policy == LeafInference::Materialize {
                    return None;
                }
                function_metadata |= contains_function;
            }
        }
        if function_metadata {
            // Observation may ignore scalar metadata, but must not hide a
            // structural bundle that the existing fast leaf parser exposes.
            let inferred = match function
                .as_view()
                .infer_structure::<OrderedStructure<LibraryRep, AbstractIndex>>()
            {
                Ok(inferred) => inferred.canonical().order(),
                Err(StructureError::EmptyStructure(_)) => 0,
                Err(_) => return None,
            };
            if inferred != explicit_ports {
                return None;
            }
        }
        Some(PartialStructure::from_logical_slots(logical))
    }

    /// Reuse a checked builtin signature without constructing its factory again.
    /// Fully explicit ports need no callback or fresh dummy materialization.
    fn builtin_interface(
        &mut self,
        atom: AtomView<'_>,
        arguments: &[AtomView<'_>],
        structure: &Canonicalized<ExplicitKey<AbstractIndex>>,
    ) -> PartialStructure {
        let canonical_ports = arguments
            .iter()
            .enumerate()
            .map(|(position, argument)| {
                if let Ok(slot) = self.slots.parse::<LibraryRep, AbstractIndex>(*argument) {
                    let index = Self::partial_index(slot.aind(), self.leaf_inference);
                    Some(slot.rep().slot(index))
                } else {
                    self.slots
                        .parse_representation::<LibraryRep>(*argument)
                        .ok()
                        .map(|representation| representation.slot(PartialIndex::open(position)))
                }
            })
            .collect::<Vec<_>>();
        // Only fully explicit built-in leaves are independent of fresh
        // port materialization and normalization callbacks.
        let reusable = canonical_ports.iter().all(
            |port| matches!(port, Some(slot) if matches!(slot.aind, PartialIndex::Explicit(_))),
        );
        // Compact arguments are contracted vectors, and chain placeholders
        // are wiring labels. Neither exposes an external tensor port.
        let logical_ports = if arguments
            .iter()
            .any(|argument| Self::is_chain_placeholder(*argument))
        {
            canonical_ports
        } else {
            structure.layout().canonical_to_logical(&canonical_ports)
        };
        let interface = PartialStructure::from_logical_slots(logical_ports.into_iter().flatten());
        if reusable {
            // Keep repeated indices and logical ordering intact: enclosing
            // products still own contraction and multiplicity validation.
            self.cache_interface(atom, &interface);
            if !atom.needs_normalization()
                && atom.get_byte_size() <= Self::CACHE_KEY_BYTES
                && self.proven_leaf_interfaces.len() < Self::CACHE_ENTRIES
                && interface
                    .logical_slots()
                    .iter()
                    .all(|slot| slot.rep().rep.is_self_dual()
                        && matches!(slot.aind, PartialIndex::Explicit(index) if !matches!(index, AbstractIndex::Open { .. })))
            {
                self.proven_leaf_interfaces.insert(atom.get_data().to_vec());
            }
        }
        interface
    }

    fn cached_interface(&self, atom: AtomView<'_>) -> Option<&PartialStructure> {
        if matches!(atom, AtomView::Fun(_)) && atom.get_byte_size() <= Self::CACHE_KEY_BYTES {
            self.reusable_interfaces.get(atom.get_data())
        } else {
            None
        }
    }

    fn infer_view(&mut self, atom: AtomView<'_>) -> InferenceResult<PartialStructure> {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::InterfaceDiscovery,
        );
        if self.leaf_inference == LeafInference::ObserveStorage {
            return self.infer_storage_view(atom);
        }
        if let Some(interface) = self.cached_interface(atom) {
            return Ok(interface.clone());
        }

        if let AtomView::Add(sum) = atom {
            let mut expected = None;
            let mut has_scalar_term = false;
            for term in sum.iter() {
                if !Self::has_structured_syntax(term) {
                    has_scalar_term = true;
                    continue;
                }
                let actual = Self::merge_explicit_interface_sequence(&[self.infer_view(term)?])?;
                let Some(current) = &expected else {
                    expected = Some(actual);
                    continue;
                };
                if !Self::additive_interfaces_match(current, &actual)
                    || (self.leaf_inference == LeafInference::ObserveEncoded
                        && !Self::encoded_open_orders_match(current, &actual))
                {
                    return Err(TensorInferenceError::invalid(
                        "tensor summands do not have compatible tensor interfaces",
                    ));
                }
            }
            let Some(expected) = expected else {
                return Err(TensorInferenceError::invalid(
                    "expression does not contain valid tagged Spenso tensor syntax",
                ));
            };
            if has_scalar_term && !expected.canonical().is_scalar() {
                return Err(TensorInferenceError::invalid(
                    "cannot add a scalar expression to a non-scalar tensor",
                ));
            }
            return Ok(expected);
        }

        if let AtomView::Mul(product) = atom {
            let mut interfaces = Vec::new();
            for factor in product.iter() {
                if let Some(interface) = self.cached_interface(factor) {
                    // Successful cached leaves already established tensor syntax.
                    // This reuses shape only; validation and rewrite proofs stay separate.
                    interfaces.push(interface.clone());
                } else if Self::has_structured_syntax(factor) {
                    interfaces.push(self.infer_view(factor)?);
                }
            }
            if interfaces.is_empty() {
                return Err(TensorInferenceError::invalid(
                    "expression does not contain valid tagged Spenso tensor syntax",
                ));
            }
            return Self::merge_explicit_interface_sequence(&interfaces);
        }

        if let AtomView::Pow(power) = atom {
            let (base, exponent) = power.get_base_exp();
            if !Self::has_structured_syntax(base) {
                return Err(TensorInferenceError::invalid(
                    "expression does not contain valid tagged Spenso tensor syntax",
                ));
            }
            let interface = self.infer_view(base)?;
            if Self::has_structured_syntax(exponent)
                && !self.infer_view(exponent)?.canonical().is_scalar()
            {
                return Err(TensorInferenceError::invalid(
                    "a tensor exponent must be scalar",
                ));
            }
            return Self::power_interface(&interface, exponent, &atom.to_string());
        }

        if let AtomView::Fun(function) = atom {
            let symbol = function.get_symbol();
            let arguments = function.iter().collect::<Vec<_>>();
            let unmaterialized_tensor_leaf = Self::is_unmaterialized_tensor_leaf(atom);
            if symbol == *shadowing::SYM
                || symbol == *shadowing::ANTISYM
                || symbol == *shadowing::CYCLIC
            {
                let mut interfaces = Vec::new();
                for argument in arguments {
                    if !Self::has_structured_syntax(argument) {
                        continue;
                    }
                    interfaces.push(self.infer_view(argument)?);
                }
                if interfaces.is_empty() {
                    return Err(TensorInferenceError::invalid(
                        "tensor projectors require at least one tensor operand",
                    ));
                }
                return Self::merge_explicit_interface_sequence(&interfaces);
            }

            if symbol == SPENSO_TAG.bracket {
                let mut interfaces = Vec::new();
                for argument in arguments {
                    if !Self::has_structured_syntax(argument) {
                        continue;
                    }
                    interfaces.push(self.infer_view(argument)?);
                }
                if interfaces.is_empty() {
                    return Err(TensorInferenceError::invalid(
                        "ordered tensor products require at least one tensor operand",
                    ));
                }
                return Self::merge_explicit_interface_sequence(&interfaces);
            }

            let compact_metric = symbol == ETS.metric
                && arguments.len() == 2
                && arguments.iter().all(|argument| {
                    self.slots
                        .parse::<LibraryRep, AbstractIndex>(*argument)
                        .is_err()
                        && self
                            .slots
                            .parse_representation::<LibraryRep>(*argument)
                            .is_err()
                        && !Self::is_chain_placeholder(*argument)
                        && Self::has_structured_syntax(*argument)
                });
            if symbol == SPENSO_TAG.dot || compact_metric {
                let [left, right] = arguments.as_slice() else {
                    return Err(TensorInferenceError::invalid(
                        "inner products require exactly two operands",
                    ));
                };
                if !Self::has_structured_syntax(*left) || !Self::has_structured_syntax(*right) {
                    return Err(TensorInferenceError::invalid(
                        "inner products require rank-one tensor operands",
                    ));
                }
                let compact_representations = self
                    .slots
                    .compact_inner_product_parts::<AbstractIndex>(function)
                    .map(|(_, _, left, right)| [left, right]);
                let mut operand_interface = |argument| {
                    if let AtomView::Fun(vector) = argument
                        && self.compact_vector_port(argument)
                    {
                        // Like a gamma's consumed vector, a dot operand has no
                        // component to materialize. Observe its declared port;
                        // constructing a fresh component would replay its hook.
                        self.validate_tensor_metadata(vector)?;
                        if let Some(interface) =
                            self.direct_leaf_interface(vector, LeafInference::Materialize)
                        {
                            // Keep the existing callback-free reusable admission.
                            // Consumed callback-bearing ports remain observation-only.
                            self.cache_interface(argument, &interface);
                            return Ok(interface);
                        }
                        self.direct_leaf_interface(vector, LeafInference::Observe)
                            .ok_or_else(|| {
                                TensorInferenceError::invalid(
                                    "inner-product vector has no observable port",
                                )
                            })
                    } else {
                        self.infer_view(argument)
                    }
                };
                let left = operand_interface(*left)?;
                let right = operand_interface(*right)?;
                if symbol == SPENSO_TAG.dot
                    && (left.logical_slots().len() != 1 || right.logical_slots().len() != 1)
                {
                    return Err(TensorInferenceError::invalid(
                        "dot requires rank-one operands; use a metric or explicit contraction for partial contractions",
                    ));
                }
                let reusable = arguments
                    .iter()
                    .all(|argument| self.reusable_interfaces.contains_key(argument.get_data()));
                let consumed = |interface: &PartialStructure, representation: Option<_>| {
                    let mut slots = interface.logical_slots();
                    let mut compact = slots.iter().enumerate().filter_map(|(position, slot)| {
                        matches!(
                            slot.aind,
                            PartialIndex::Open(_)
                                | PartialIndex::Explicit(AbstractIndex::Open { .. })
                        )
                        .then_some(position)
                    });
                    let position = match (compact.next(), compact.next()) {
                        (Some(position), None) => position,
                        (None, None) if slots.len() == 1 => 0,
                        _ => {
                            return Err(TensorInferenceError::invalid(
                                "inner-product operands require one compact axis or one explicit port",
                            ));
                        }
                    };
                    let port = slots.remove(position);
                    if representation.is_some_and(|rep| rep != port.rep()) {
                        return Err(TensorInferenceError::invalid(
                            "inner-product compact axis disagrees with its observed interface",
                        ));
                    }
                    Ok((port, PartialStructure::from_logical_slots(slots)))
                };
                let (left, left_spectators) =
                    consumed(&left, compact_representations.map(|reps| reps[0]))?;
                let (right, right_spectators) =
                    consumed(&right, compact_representations.map(|reps| reps[1]))?;
                if !left.rep().matches(&right.rep()) {
                    return Err(TensorInferenceError::invalid(
                        "inner-product operands carry incompatible representations",
                    ));
                }
                if matches!(
                    (left.aind, right.aind),
                    (PartialIndex::Explicit(left), PartialIndex::Explicit(right)) if left != right
                ) {
                    return Err(TensorInferenceError::invalid(
                        "inner-product operands carry unequal explicit indices",
                    ));
                }
                let interface =
                    Self::merge_explicit_interface_sequence(&[left_spectators, right_spectators])?;
                if reusable {
                    // A dot consumes only its paired axes. Cached operands establish that
                    // repeating their inference has no materialization effects.
                    self.cache_interface(atom, &interface);
                }
                return Ok(interface);
            }

            if symbol.has_tag(&SPENSO_TAG.broadcast) {
                let argument = arguments[0];
                if !Self::has_structured_syntax(argument) {
                    return Err(TensorInferenceError::invalid(format!(
                        "broadcast function `{symbol}` does not contain a structured tensor argument"
                    )));
                }
                return self.infer_view(argument);
            }

            if let Some(structure) = self.builtin_tensor_structure(symbol, &arguments, false)? {
                return Ok(self.builtin_interface(atom, &arguments, &structure));
            }

            if symbol == SPENSO_TAG.chain {
                let mut exposed = Vec::new();
                let endpoints = arguments[..2]
                    .iter()
                    .map(|argument| {
                        if let Ok(slot) = self.slots.parse::<LibraryRep, AbstractIndex>(*argument) {
                            let slot = slot
                                .rep()
                                .slot(Self::partial_index(slot.aind(), self.leaf_inference));
                            exposed.push(slot);
                            Ok(slot.rep())
                        } else if let Ok(representation) =
                            self.slots.parse_representation::<LibraryRep>(*argument)
                        {
                            exposed.push(representation.slot(PartialIndex::open(0)));
                            Ok(representation)
                        } else if let AtomView::Fun(vector) = *argument
                            && self.compact_vector_port(*argument)
                        {
                            self.validate_tensor_metadata(vector)?;
                            let (rep, dimension) = self.slots.port_representation(*argument).unwrap();
                            Ok(Representation {
                                rep,
                                dim: Dimension::try_from(dimension).map_err(|error| {
                                    TensorInferenceError::invalid(error.to_string())
                                })?,
                            })
                        } else {
                            Err(TensorInferenceError::invalid(
                                "chain endpoints must be Spenso slots, representations, or compact rank-one tensors",
                            ))
                        }
                    })
                    .collect::<InferenceResult<Vec<_>>>()?;
                let input = endpoints[0];
                let output = endpoints[1];
                if !input.matches(&output)
                    || !(input.rep.is_self_dual() || (input.rep.is_base() && output.rep.is_dual()))
                {
                    return Err(TensorInferenceError::invalid(
                        "chain endpoints do not form a compatible input-to-output channel",
                    ));
                }
                let mut interfaces = Vec::new();
                for factor in &arguments[2..] {
                    if !Self::has_structured_syntax(*factor) {
                        return Err(TensorInferenceError::invalid(
                            "chain factors must contain structured tensors",
                        ));
                    }
                    self.validate_builtin_placeholder_channels(*factor, input, output)?;
                    interfaces.push(self.infer_view(*factor)?);
                }
                let spectators = Self::merge_explicit_interface_sequence(&interfaces)?;
                return Ok(PartialStructure::from_logical_slots(
                    exposed.into_iter().chain(spectators.logical_slots()),
                ));
            } else if symbol == SPENSO_TAG.trace {
                let representation = self
                    .slots
                    .parse_representation::<LibraryRep>(arguments[0])
                    .map_err(|_| {
                        TensorInferenceError::invalid(
                            "trace metadata is not a Spenso representation",
                        )
                    })?;
                let dual = representation.dual();
                let mut interfaces = Vec::new();
                for factor in shadowing::trace_factor_views(&arguments[1..]) {
                    if !Self::has_structured_syntax(factor) {
                        return Err(TensorInferenceError::invalid(
                            "trace factors must contain structured tensors",
                        ));
                    }
                    self.validate_builtin_placeholder_channels(factor, representation, dual)?;
                    interfaces.push(self.infer_view(factor)?);
                }
                return Self::merge_explicit_interface_sequence(&interfaces);
            } else if symbol.has_tag(&SPENSO_TAG.tensor) {
                self.validate_tensor_metadata(function)?;
                if unmaterialized_tensor_leaf {
                    return Ok(PartialStructure::from_logical_slots([]));
                }
            }
        }

        if !Self::has_structured_syntax(atom) {
            return Err(TensorInferenceError::invalid(
                "expression does not contain valid tagged Spenso tensor syntax",
            ));
        }

        if let AtomView::Fun(function) = atom
            && let Some(interface) = self.direct_leaf_interface(function, self.leaf_inference)
        {
            // OpenPortIds are local positions, canonicalized when interfaces are
            // combined. Direct parsing allocates no dummy or callback-sensitive state.
            self.cache_interface(atom, &interface);
            return Ok(interface);
        }

        self.infer_storage_view(atom)
    }

    // The existing structural parser owns stored leaf axes, including trace
    // spectator incidences that the logical interface contracts locally.
    fn infer_storage_view(&mut self, atom: AtomView<'_>) -> InferenceResult<PartialStructure> {
        let atom = atom.to_owned();
        let mut open_markers = HashSet::new();
        // Constructors retain their historical compact-port materialization.
        // A result check observes the already normalized expression instead:
        // replaying a leaf callback with a fresh dummy could change its rank.
        let materialized = if self.leaf_inference != LeafInference::Materialize {
            atom.clone()
        } else {
            atom.replace_map(|value, _, output| {
                if self.slots.parse::<LibraryRep, AbstractIndex>(value).is_ok() {
                    return;
                }
                if let Ok(representation) = self.slots.parse_representation::<LibraryRep>(value) {
                    let marker = self.dummies.fresh_index();
                    open_markers.insert(marker);
                    **output = representation.slot::<AbstractIndex, _>(marker).to_atom();
                }
            })
        };
        let inferred =
            match materialized.infer_structure::<OrderedStructure<LibraryRep, AbstractIndex>>() {
                Ok(inferred) => inferred,
                Err(StructureError::EmptyStructure(_)) => {
                    return Ok(PartialStructure::from_logical_slots([]));
                }
                Err(error) => {
                    return Err(TensorInferenceError::invalid(format!(
                        "invalid Spenso expression: {error}"
                    )));
                }
            };
        // Spenso retains source order alongside canonical storage, including
        // structural bundles. No second walk of the leaf is needed.
        let logical = inferred
            .layout()
            .canonical_to_logical(&inferred.canonical().external_structure());
        Ok(PartialStructure::from_logical_slots(
            logical.into_iter().map(|slot| {
                let index = if open_markers.contains(&slot.aind()) {
                    PartialIndex::open(0)
                } else {
                    Self::partial_index(slot.aind(), self.leaf_inference)
                };
                slot.rep().slot(index)
            }),
        ))
    }
}

impl InterfaceInference {
    fn unambiguous_anonymous_ports(interface: &PartialStructure) -> bool {
        let mut unresolved = HashSet::new();
        interface.logical_slots().into_iter().all(|slot| {
            !matches!(
                slot.aind,
                PartialIndex::Open(_) | PartialIndex::Explicit(AbstractIndex::Open { .. })
            ) || unresolved.insert(slot.rep())
        })
    }

    fn encoded_open_orders_match(left: &PartialStructure, right: &PartialStructure) -> bool {
        let open_order = |interface: &PartialStructure| {
            let mut order = HashMap::<_, Vec<_>>::new();
            for slot in interface.logical_slots() {
                if let PartialIndex::Explicit(index @ AbstractIndex::Open { .. }) = slot.aind {
                    order.entry(slot.rep()).or_default().push(index);
                }
            }
            order
        };
        open_order(left) == open_order(right)
    }

    pub fn additive_interfaces_match(left: &PartialStructure, right: &PartialStructure) -> bool {
        // Unresolved ports remain positional; only explicit indices identify ports across terms.
        let left_slots = left.logical_slots();
        let mut right_slots = right.logical_slots();
        if left_slots == right_slots {
            return true;
        }
        if left_slots.len() != right_slots.len()
            || left_slots
                .iter()
                .chain(&right_slots)
                .any(|slot| matches!(slot.aind, PartialIndex::Open(_)))
        {
            return false;
        }
        if left.canonical() == right.canonical() {
            return true;
        }
        // Symbolic dimensions need not have a total canonical ordering. Compare
        // complete explicit ports by equality, retaining multiplicity and the
        // caller's logical order instead of trusting their storage permutation.
        for slot in left_slots {
            let Some(position) = right_slots.iter().position(|candidate| *candidate == slot) else {
                return false;
            };
            right_slots.swap_remove(position);
        }
        true
    }

    pub fn has_structured_syntax(value: AtomView<'_>) -> bool {
        value.is_tensorial(StrictTensorFilter::Tagged)
            || Self::is_unmaterialized_tensor_leaf(value)
            || matches!(
                value,
                AtomView::Fun(projector)
                    if projector.get_symbol() == *shadowing::SYM
                        || projector.get_symbol() == *shadowing::ANTISYM
                        || projector.get_symbol() == *shadowing::CYCLIC
            )
    }

    fn is_unmaterialized_tensor_leaf(value: AtomView<'_>) -> bool {
        let AtomView::Fun(function) = value else {
            return false;
        };
        function.get_symbol().has_tag(&SPENSO_TAG.tensor)
            && function.iter().any(Self::is_chain_placeholder)
            && function.iter().all(|argument| {
                Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_err()
                    && Representation::<LibraryRep>::try_from(argument).is_err()
            })
    }

    fn is_chain_placeholder(value: AtomView<'_>) -> bool {
        matches!(
            value,
            AtomView::Var(variable)
                if variable.get_symbol() == SPENSO_TAG.chain_in
                    || variable.get_symbol() == SPENSO_TAG.chain_out
        )
    }

    /// Namespaced `in`/`out` placeholders are wiring labels, not free abstract indices. They may
    /// only occur as direct ports of tensor leaves inside a chain or trace factor.
    pub fn validate_placeholder_scope(
        value: AtomView<'_>,
        inside_factor: bool,
    ) -> Result<(), String> {
        Self::observe_indices(
            value,
            &mut SlotMatcher::default(),
            &mut AHashMap::new(),
            ObservationScope {
                inside_factor,
                validate: true,
                ..ObservationScope::default()
            },
            &mut |_| false,
        )
        .map(|_| ())
        .map_err(|error| error.to_string())
    }

    fn power_interface(
        interface: &PartialStructure,
        exponent: AtomView<'_>,
        description: &str,
    ) -> InferenceResult<PartialStructure> {
        if interface.canonical().is_scalar() {
            return Ok(interface.clone());
        }
        if !interface
            .logical_slots()
            .iter()
            .all(|slot| slot.rep().rep.is_self_dual())
        {
            return Err(TensorInferenceError::invalid(format!(
                "invalid power of non-self-dual tensor `{description}`"
            )));
        }
        let exponent = Rational::try_from(exponent).map_err(|_| {
            TensorInferenceError::invalid(format!("invalid tensor power `{description}`"))
        })?;
        if exponent.denominator() != 1 {
            return Err(TensorInferenceError::invalid(format!(
                "fractional tensor power `{description}` has no well-defined interface"
            )));
        }
        let repetitions = exponent.numerator().abs();
        let slots = interface.logical_slots();
        for slot in &slots {
            let PartialIndex::Explicit(index) = slot.aind else {
                continue;
            };
            let compatible = slots
            .iter()
            .filter(|candidate| {
                matches!(candidate.aind, PartialIndex::Explicit(candidate_index) if candidate_index == index)
                && slot.rep().matches(&candidate.rep())
            })
            .count();
            let exceeds_einstein_multiplicity = match repetitions.to_i64() {
                Some(0) => false,
                Some(1) => compatible > 2,
                Some(2) => compatible > 1,
                _ => compatible > 0,
            };
            if exceeds_einstein_multiplicity {
                return Err(TensorInferenceError::invalid(format!(
                    "explicit index `{index}` occurs on more than two compatible ports in `{description}`"
                )));
            }
        }
        if exponent.numerator() % 2 == 0 {
            return Ok(PartialStructure::from_logical_slots([]));
        }
        Ok(interface.clone())
    }

    /// Delay replacement storage until a child changes; the common explicit
    /// tensor leaves have no powers to lower. Every child is still visited once,
    /// preserving callback execution and error order.
    fn lower_tensor_power_arguments<'a>(
        arguments: impl Iterator<Item = AtomView<'a>> + Clone,
    ) -> InferenceResult<Option<Vec<AtomOrView<'a>>>> {
        let original = arguments.clone();
        let mut arguments = arguments.enumerate();
        while let Some((position, argument)) = arguments.next() {
            if let Some(lowered) = Self::lower_tensor_powers(argument)? {
                let mut replacements = original
                    .take(position)
                    .map(AtomOrView::View)
                    .collect::<Vec<_>>();
                replacements.push(AtomOrView::Atom(lowered));
                for (_, argument) in arguments {
                    replacements.push(match Self::lower_tensor_powers(argument)? {
                        Some(lowered) => AtomOrView::Atom(lowered),
                        None => AtomOrView::View(argument),
                    });
                }
                return Ok(Some(replacements));
            }
        }
        Ok(None)
    }

    /// Lower tensor powers, returning no replacement when the normalized atom is unchanged.
    pub fn lower_tensor_powers(value: AtomView<'_>) -> InferenceResult<Option<Atom>> {
        let lowered = match value {
            AtomView::Add(sum) => {
                let Some(terms) = Self::lower_tensor_power_arguments(sum.iter())? else {
                    return Ok(None);
                };
                terms.iter().map(AtomCore::as_atom_view).sum()
            }
            AtomView::Mul(product) => {
                let Some(factors) = Self::lower_tensor_power_arguments(product.iter())? else {
                    return Ok(None);
                };
                factors.iter().map(AtomCore::as_atom_view).product()
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let lowered_base = Self::lower_tensor_powers(base)?;
                let lowered_exponent = Self::lower_tensor_powers(exponent)?;
                let base = lowered_base.as_ref().map_or(base, Atom::as_view);
                let exponent = lowered_exponent.as_ref().map_or(exponent, Atom::as_view);
                if !Self::has_structured_syntax(base) {
                    if lowered_base.is_none() && lowered_exponent.is_none() {
                        return Ok(None);
                    }
                    base.pow(exponent)
                } else {
                    // Validate multiplicity before lowering through tensor-aware multiplication.
                    let mut inference = InterfaceInference::default();
                    inference.infer_view(base.pow(exponent).as_view())?;
                    let raw_interface = inference.infer_validated(base)?;
                    let interface = Self::merge_explicit_interface_sequence(&[raw_interface])?;
                    if interface.canonical().is_scalar() {
                        base.pow(exponent)
                    } else {
                        let exponent = Rational::try_from(exponent).map_err(|_| {
                            TensorInferenceError::invalid(
                                "a non-scalar tensor power requires an integer exponent",
                            )
                        })?;
                        if exponent.denominator() != 1 || exponent.numerator().is_negative() {
                            return Err(TensorInferenceError::invalid(
                                "a non-scalar tensor power requires a non-negative integer exponent",
                            ));
                        }
                        let repetitions =
                            usize::try_from(exponent.numerator().clone()).map_err(|_| {
                                TensorInferenceError::invalid(
                                    "tensor power exponent is too large to materialize",
                                )
                            })?;
                        if repetitions == 0 {
                            Atom::num(1)
                        } else if interface.open_positions().is_empty() {
                            // Explicit labels already identify the contractions; only open
                            // ports need the pair selection of tensor multiplication.
                            base.pow(Atom::num(repetitions))
                        } else {
                            let factor =
                                SymbolicTensor::<PartialStructure>::new(base.to_owned(), interface);
                            let mut result = factor.clone();
                            for _ in 1..repetitions {
                                result = result.multiply(&factor)?;
                            }
                            result.expression
                        }
                    }
                }
            }
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                if SPENSO_TAG.is_scalar_metadata(symbol) {
                    return Ok(None);
                }
                let arguments = Self::lower_tensor_power_arguments(function.iter())?;
                if arguments.is_none()
                    && symbol.get_normalization_function().is_none()
                    && symbol.get_evaluation_info().is_none()
                {
                    return Ok(None);
                }
                // Preserve existing callback invocation when rebuilding is observable.
                let builder = FunctionBuilder::new(symbol);
                match arguments {
                    Some(arguments) => builder.add_args(arguments).finish(),
                    None => builder.add_args(function.iter()).finish(),
                }
            }
            _ => return Ok(None),
        };
        Ok((lowered.as_view() != value).then_some(lowered))
    }

    pub fn merge_explicit_interface_sequence(
        interfaces: &[PartialStructure],
    ) -> InferenceResult<PartialStructure> {
        let slots = interfaces
            .iter()
            .flat_map(PartialStructureExt::logical_slots)
            .collect::<Vec<_>>();
        let mut contracted = HashSet::new();
        for (position, slot) in slots.iter().enumerate() {
            let PartialIndex::Explicit(index) = slot.aind else {
                continue;
            };
            let compatible = slots
            .iter()
            .enumerate()
            .filter(|(candidate_position, candidate)| {
                if *candidate_position == position {
                    return true;
                }
                matches!(candidate.aind, PartialIndex::Explicit(candidate_index) if candidate_index == index)
                    && slot.rep().matches(&candidate.rep())
            })
            .map(|(candidate_position, _)| candidate_position)
            .collect::<Vec<_>>();
            if compatible.len() > 2 {
                return Err(TensorInferenceError::invalid(format!(
                    "explicit index `{index}` occurs on more than two compatible ports {compatible:?}"
                )));
            }
            if compatible.len() == 2 {
                contracted.extend(compatible);
            }
        }

        Ok(PartialStructure::from_logical_slots(
            slots
                .into_iter()
                .enumerate()
                .filter(|(position, _)| !contracted.contains(position))
                .map(|(_, slot)| slot),
        ))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    mod auto_axis;
    mod builtin_words;
    use super::*;
    use crate::shorthands::schoonschip::{Schoonschip, SchoonschipSettings};
    use spenso::structure::representation::ExtendibleReps;

    thread_local! {
        pub(in crate::tensor) static OCCURRENCE_FUNCTION_VISITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
        pub(super) static INTRINSIC_HEAD_CHECKS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
        pub(crate) static INFERENCE_CALLS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
        pub(super) static LEAF_PROOF_CALLS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
        pub(crate) static SCOPE_VALIDATIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }

    #[test]
    fn certified_identity_does_not_certify_new_callback_heads() {
        crate::test_support::test_initialize();
        let source = SymbolicTensor::infer(Atom::one()).unwrap();
        let callback = symbolica::symbol!("trusted_identity_new_callback"; Scalar;
            norm = |_value, _out| {});
        let result = source
            .with_identity_result(FunctionBuilder::new(callback).add_arg(7).finish(), None)
            .unwrap();
        assert_eq!(result.proofs.validated.get(), Some(&true));
        assert!(!result.normalization_is_intrinsic());
        let tensor = FunctionBuilder::new(spenso::tensor_symbol!("trusted_identity_added_port"))
            .add_arg(spenso::mink!(4, 98491))
            .finish();
        assert!(result.with_identity_result(tensor, None).is_err());
    }

    #[test]
    fn shared_expansion_preserves_variable_polynomial_dispatch_and_identity() {
        let x = Atom::var(symbolica::symbol!("shared_expansion_x"));
        let y = Atom::var(symbolica::symbol!("shared_expansion_y"));
        let f = FunctionBuilder::new(symbolica::symbol!("shared_expansion_f"))
            .add_arg(&y)
            .finish();
        let source = (&x + &f).pow(3) + (&x + &y) * (&f - &y);
        let typed = SymbolicTensor::<PartialStructure>::checked_parts(
            source.clone(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        for var in [None, Some(x.as_view()), Some(f.as_view())] {
            for via_poly in [false, true] {
                let expected = match (var, via_poly) {
                    (Some(var), true) => source.expand_via_poly::<i32, Atom>(Some(var.to_owned())),
                    (Some(var), false) => source.expand_in(var),
                    (None, true) => source.expand_via_poly::<i32, Atom>(None),
                    (None, false) => source.expand(),
                };
                let result = typed.expanded(var, via_poly).unwrap();
                assert_eq!(result.expression, expected);
                assert_eq!(result.structure, typed.structure);
            }
        }
        for via_poly in [false, true] {
            assert_eq!(
                typed
                    .expanded(Some(Atom::num(2).as_view()), via_poly)
                    .unwrap_err()
                    .to_string(),
                "Expansion must be done wrt an indeterminate"
            );
        }
        let mut unchanged = SymbolicTensor::<PartialStructure>::checked_parts(
            source.expand(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        unchanged.is_metric = true;
        unchanged.is_composite = false;
        assert_eq!(unchanged.expanded(None, false).unwrap(), unchanged);
        assert_eq!(typed.expression, source);
    }

    #[test]
    fn polynomial_expansion_accepts_exponents_larger_than_i16() {
        let x = Atom::var(symbolica::symbol!("large_expansion_x"));
        let y = Atom::var(symbolica::symbol!("large_expansion_y"));
        let source = x.pow(32768) * (&x + &y);
        let expected = x.pow(32769) + x.pow(32768) * &y;
        let typed = SymbolicTensor::<PartialStructure>::infer(source).unwrap();
        for var in [None, Some(x.as_view())] {
            let result = typed.expanded(var, true).unwrap();
            assert_eq!(result.expression, expected);
            assert_eq!(result.structure, typed.structure);
        }
    }

    #[test]
    fn shared_expansion_preserves_tensor_ports_zero_and_callback_fallback() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let rep = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let slots = [821, 823].map(|i| {
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(i))
                .to_atom()
        });
        let leaf = FunctionBuilder::new(spenso::tensor_symbol!("shared_expand_tensor"))
            .add_args(&slots)
            .finish();
        let x = Atom::var(symbolica::symbol!("shared_expand_port_x"));
        let y = Atom::var(symbolica::symbol!("shared_expand_port_y"));
        for source in [
            (&x + &y) * &leaf + &x * &leaf,
            (&x + &y) * &leaf - &x * &leaf - &y * &leaf,
        ] {
            let mut typed = SymbolicTensor::<PartialStructure>::infer(source.clone()).unwrap();
            typed.structure = PartialStructure::from_logical_slots(
                typed.structure.logical_slots().into_iter().rev(),
            );
            let result = typed.expanded(None, false).unwrap();
            assert_eq!(result.expression, source.expand());
            assert_eq!(result.structure, typed.structure);
            assert_eq!(typed.expression, source);
        }
        let unresolved = FunctionBuilder::new(spenso::tensor_symbol!("shared_expand_unresolved"))
            .add_arg(rep.to_symbolic([]))
            .finish();
        let source = (&x + &y) * unresolved;
        let typed = SymbolicTensor::<PartialStructure>::infer(source.clone()).unwrap();
        assert!(!typed.structure.open_positions().is_empty());
        let expected = typed.with_algebra_result(source.expand()).unwrap();
        assert_eq!(typed.expanded(None, false).unwrap(), expected);

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let hook = symbolica::symbol!(
            "shared_expand_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let scalar = FunctionBuilder::new(symbolica::symbol!("shared_expand_opaque"; Scalar))
            .add_arg(FunctionBuilder::new(hook).add_arg(&leaf).finish())
            .finish();
        let source = (&x + &y) * scalar + Atom::num(1);
        let typed = SymbolicTensor::<PartialStructure>::checked_parts(
            source.clone(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        let expected = typed.with_algebra_result(source.expand()).unwrap();
        let old_calls = calls.load(Ordering::Relaxed);
        calls.store(0, Ordering::Relaxed);
        assert_eq!(typed.expanded(None, false).unwrap(), expected);
        assert_eq!(calls.load(Ordering::Relaxed), old_calls);
    }

    #[test]
    fn native_delta_normalization_is_intrinsic_for_fixed_components() {
        crate::test_support::test_initialize();
        assert!(InterfaceInference::intrinsic_normalization_head(ETS.delta));
        let mut inference = InterfaceInference::default();
        for dimension in [
            Atom::num(4),
            Atom::var(symbolica::symbol!("intrinsic_delta_d")),
        ] {
            for component in 0..4 {
                let selector = symbolica::function!(AIND_SYMBOLS.cind, component);
                let basis = symbolica::function!(
                    ETS.delta,
                    &selector,
                    spenso::mink!(
                        spenso::structure::dimension::Dimension::try_from(dimension.as_view())
                            .unwrap()
                    )
                );
                assert!(InterfaceInference::normalization_is_intrinsic(
                    basis.as_view()
                ));
                assert!(inference.normalization_is_intrinsic_cached(basis.as_view()));
                let same = symbolica::function!(ETS.delta, &selector, &selector);
                let different = symbolica::function!(
                    ETS.delta,
                    &selector,
                    symbolica::function!(AIND_SYMBOLS.cind, (component + 1) % 4)
                );
                assert_eq!(same, Atom::one());
                assert!(different.is_zero());
            }
        }
    }

    #[test]
    fn native_delta_normalization_keeps_descendant_callback_guards() {
        use spenso::structure::representation::BaseRepName;
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        crate::test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let hook = symbolica::symbol!("intrinsic_delta_payload"; Scalar;
            norm = move |_, _| { observed.fetch_add(1, Ordering::Relaxed); });
        let observed = Arc::clone(&calls);
        let custom = spenso::vector_symbol!(
            "intrinsic_delta_custom",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let payload = symbolica::function!(hook, 7);
        let selector = symbolica::function!(AIND_SYMBOLS.cind, 0);
        let nested = symbolica::function!(
            ETS.delta,
            &selector,
            symbolica::function!(
                spenso::vector_symbol!("intrinsic_delta_p"),
                &payload,
                spenso::mink!(4)
            )
        );
        let dimension = symbolica::function!(
            ETS.delta,
            &selector,
            symbolica::function!(Minkowski::selfless_symbol(), &payload)
        );
        let custom = symbolica::function!(custom, spenso::mink!(4));
        calls.store(0, Ordering::Relaxed);
        let mut inference = InterfaceInference::default();
        for value in [&nested, &dimension, &custom] {
            assert!(!InterfaceInference::normalization_is_intrinsic(
                value.as_view()
            ));
            assert!(!inference.normalization_is_intrinsic_cached(value.as_view()));
            assert!(!inference.rewrites_preserve_leaf_interfaces(value.as_view()));
        }
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        let source = SymbolicTensor::infer(spenso::dot!(&custom, &custom).pow(2)).unwrap();
        calls.store(0, Ordering::Relaxed);
        assert!(
            source
                .coefficient_list(spenso::shadowing::TensorCollectFilter::<0>::Tensors)
                .is_err()
        );
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn structural_dual_normalization_is_intrinsic_without_hiding_nested_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        crate::test_support::test_initialize();
        let port = ColorAntiFundamental {}
            .new_rep(3)
            .slot::<AbstractIndex, _>(97111)
            .to_atom();
        assert!(
            matches!(port.as_view(), AtomView::Fun(function) if function.get_symbol() == AIND_SYMBOLS.dind)
        );
        let leaf = FunctionBuilder::new(spenso::tensor_symbol!("intrinsic_dual_leaf"))
            .add_arg(&port)
            .finish();
        assert!(InterfaceInference::intrinsic_normalization_head(
            AIND_SYMBOLS.dind
        ));
        assert!(InterfaceInference::normalization_is_intrinsic(
            leaf.as_view()
        ));
        let mut inference = InterfaceInference::default();
        assert!(inference.normalization_is_intrinsic_cached(leaf.as_view()));
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let hook = symbolica::symbol!(
            "intrinsic_dual_payload_hook",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let nested = FunctionBuilder::new(AIND_SYMBOLS.dind)
            .add_arg(FunctionBuilder::new(hook).add_arg(&port).finish())
            .finish();
        calls.store(0, Ordering::Relaxed);
        assert!(!InterfaceInference::normalization_is_intrinsic(
            nested.as_view()
        ));
        assert!(!inference.normalization_is_intrinsic_cached(nested.as_view()));
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "observing the dual wrapper must neither skip nor execute its user payload"
        );
    }

    #[test]
    fn admitted_index_callbacks_are_opaque_to_interface_proofs_and_contraction() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        crate::test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let label = symbolica::symbol!(
            "intrinsic_index_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            },
            tags = [SPENSO_TAG.index.clone()]
        );
        let a = spenso::mink!(4, symbolica::function!(label, 7, 0));
        let b = spenso::mink!(4, symbolica::function!(label, 7, 1));
        let spectator = symbolica::parse_lit!((intrinsic_index_x + intrinsic_index_y) ^ 9);
        let vector = spenso::vector_symbol!("intrinsic_index_vector");
        let expected = &spectator * symbolica::function!(vector, &b);
        let source = SymbolicTensor::infer(
            &spectator * spenso::g!(&a, &b) * symbolica::function!(vector, &a),
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        let mut inference = InterfaceInference::default();
        assert!(InterfaceInference::normalization_is_intrinsic(
            source.expression.as_view()
        ));
        assert!(inference.normalization_is_intrinsic_cached(source.expression.as_view()));
        assert!(inference.rewrites_preserve_leaf_interfaces(source.expression.as_view()));
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "interface proof replayed label callbacks"
        );
        let result = source.contract(Default::default()).unwrap();
        assert_eq!(result.expression, expected);
        assert_eq!(result.structure, source.structure);
        assert_eq!(
            result.reduction_status(),
            crate::tensor::ReductionStatus::Complete
        );
        let again = result.contract(Default::default()).unwrap();
        assert_eq!(again.expression, expected);
        assert_eq!(again.structure, result.structure);
        assert_eq!(
            again.reduction_status(),
            crate::tensor::ReductionStatus::Complete
        );
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "copying index identities must not invoke their normalizers"
        );

        // The same function outside an index is ordinary metadata and remains
        // a callback boundary. Its syntax alone is not a general exemption.
        let metadata = symbolica::function!(label, 9, 0);
        let with_metadata = symbolica::function!(vector, metadata, &b);
        calls.store(0, Ordering::Relaxed);
        assert!(!InterfaceInference::normalization_is_intrinsic(
            with_metadata.as_view()
        ));
        assert!(!inference.normalization_is_intrinsic_cached(with_metadata.as_view()));
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn structural_cyclic_normalization_checks_nested_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        crate::test_support::test_initialize();
        let a = Atom::var(symbolica::symbol!("intrinsic_cyclic_a"));
        let b = Atom::var(symbolica::symbol!("intrinsic_cyclic_b"));
        let cyclic = shadowing::cyclic([&a, &b]);
        assert!(matches!(cyclic.as_view(), AtomView::Fun(function)
            if function.get_symbol() == *shadowing::CYCLIC));
        assert!(InterfaceInference::intrinsic_normalization_head(
            *shadowing::CYCLIC
        ));
        let mut inference = InterfaceInference::default();
        assert!(InterfaceInference::normalization_is_intrinsic(
            cyclic.as_view()
        ));
        assert!(inference.normalization_is_intrinsic_cached(cyclic.as_view()));
        let symmetric = shadowing::sym([&a, &b]);
        assert_eq!(shadowing::cyclic([&symmetric]), symmetric);

        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let hook = symbolica::symbol!(
            "intrinsic_cyclic_payload_hook",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        assert!(!InterfaceInference::intrinsic_normalization_head(hook));
        let payload = FunctionBuilder::new(hook).add_arg(&a).finish();
        let nested = shadowing::cyclic([&payload, &b]);
        let nested_symmetric = shadowing::sym([&payload, &b]);
        let unwrapped = shadowing::cyclic([&nested_symmetric]);
        assert_eq!(unwrapped, nested_symmetric);
        calls.store(0, Ordering::Relaxed);
        for expression in [&nested, &unwrapped] {
            assert!(!InterfaceInference::normalization_is_intrinsic(
                expression.as_view()
            ));
            assert!(!inference.normalization_is_intrinsic_cached(expression.as_view()));
            assert!(!inference.rewrites_preserve_leaf_interfaces(expression.as_view()));
        }
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "observing cyclic and unwrapped sym must neither skip nor execute user payloads"
        );
    }

    #[test]
    fn intrinsic_zeta_owner_retains_callback_and_evaluator_boundaries() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        use symbolica::atom::{EvaluationInfo, SymbolBuilder};
        crate::test_support::test_initialize();
        let zeta = symbolica::transcendental::zeta();
        assert!(zeta.get_normalization_function().is_some());
        assert!(zeta.get_evaluation_info().is_some());
        assert!(InterfaceInference::intrinsic_normalization_head(zeta));
        let original = zeta.call(3);
        let mut inference = InterfaceInference::default();
        assert!(InterfaceInference::normalization_is_intrinsic(
            original.as_view()
        ));
        assert!(inference.normalization_is_intrinsic_cached(original.as_view()));

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let lookalike = symbolica::symbol!(
            "intrinsic_zeta_owner::zeta",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let observed = Arc::clone(&calls);
        let same_namespace = symbolica::symbol!(
            "symbolica::idenso_zeta_owner_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let observed = Arc::clone(&calls);
        let evaluator = SymbolBuilder::new(symbolica::wrap_symbol!(
            "symbolica::idenso_zeta_owner_evaluator"
        ))
        .with_evaluation_info(EvaluationInfo::new().register(move |args: &[f64]| {
            observed.fetch_add(1, Ordering::Relaxed);
            args[0]
        }))
        .build()
        .unwrap();
        for head in [lookalike, same_namespace, evaluator] {
            assert!(!InterfaceInference::intrinsic_normalization_head(head));
            let payload = head.call(3);
            let nested = zeta.call(&payload);
            calls.store(0, Ordering::Relaxed);
            for expression in [&payload, &nested] {
                assert!(!InterfaceInference::normalization_is_intrinsic(
                    expression.as_view()
                ));
                assert!(!inference.normalization_is_intrinsic_cached(expression.as_view()));
            }
            assert_eq!(calls.load(Ordering::Relaxed), 0);
        }
    }

    #[test]
    fn intrinsic_subtree_cache_reuses_complete_normalized_functions() {
        let rep = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let p = FunctionBuilder::new(spenso::vector_symbol!("intrinsic_subtree_p"))
            .add_arg(rep.to_symbolic([]))
            .finish();
        let metadata = FunctionBuilder::new(symbolica::symbol!("intrinsic_subtree_meta"; Scalar))
            .add_arg(&p)
            .finish();
        let leaf = FunctionBuilder::new(spenso::tensor_symbol!("intrinsic_subtree_tensor"))
            .add_arg(metadata)
            .add_arg(&p)
            .add_arg(
                rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(731))
                    .to_atom(),
            )
            .finish();
        assert!(leaf.as_view().get_byte_size() <= InterfaceInference::CACHE_KEY_BYTES);
        let repeated = Atom::var(symbolica::symbol!("intrinsic_subtree_x")) * &leaf
            + Atom::var(symbolica::symbol!("intrinsic_subtree_y")) * &leaf;
        let mut inference = InterfaceInference::default();
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        assert!(InterfaceInference::normalization_is_intrinsic(
            leaf.as_view()
        ));
        let once = INTRINSIC_HEAD_CHECKS.with(|n| n.get());
        assert!(once > 3);
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        LEAF_PROOF_CALLS.with(|n| n.set(0));
        assert!(inference.rewrites_preserve_leaf_interfaces(repeated.as_view()));
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|n| n.get()), once);
        assert_eq!(LEAF_PROOF_CALLS.with(|n| n.get()), 1);
        assert_eq!(inference.intrinsic_functions.len(), 1);
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        assert!(inference.rewrites_preserve_leaf_interfaces(repeated.as_view()));
        assert!(inference.algebra_preserves_leaf_interfaces(leaf.as_view()));
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|n| n.get()), 0);
        assert_eq!(LEAF_PROOF_CALLS.with(|n| n.get()), 1);
    }

    #[test]
    fn intrinsic_subtree_cache_preserves_global_barrier_and_failure_tail() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let m = spenso::mink!(4);
        let compact = FunctionBuilder::new(spenso::vector_symbol!("intrinsic_subtree_barrier_p"))
            .add_arg(&m)
            .finish();
        let head = spenso::tensor_symbol!("intrinsic_subtree_barrier_tensor");
        let plain_metadata =
            FunctionBuilder::new(symbolica::symbol!("intrinsic_subtree_barrier_meta"; Scalar))
                .add_arg(&compact)
                .finish();
        let leaf = FunctionBuilder::new(head)
            .add_arg(plain_metadata)
            .add_arg(spenso::mink!(4, 739))
            .finish();
        let seen = Arc::clone(&calls);
        let hook = symbolica::symbol!(
            "intrinsic_subtree_hook",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let bad = FunctionBuilder::new(hook).add_arg(&compact).finish();
        let tail = FunctionBuilder::new(symbolica::symbol!("intrinsic_subtree_tail"))
            .add_arg(&compact)
            .finish();
        // Products order distinct function heads by Symbol ID. Verify that
        // the safe structured leaf precedes rejection and a sibling follows.
        let source = &leaf * &bad * &tail;
        let AtomView::Mul(terms) = source.as_view() else {
            unreachable!()
        };
        assert_eq!(
            terms.iter().collect::<Vec<_>>(),
            vec![leaf.as_view(), bad.as_view(), tail.as_view()]
        );
        calls.store(0, Ordering::Relaxed);
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        assert!(!InterfaceInference::normalization_is_intrinsic(
            source.as_view()
        ));
        let old_checks = INTRINSIC_HEAD_CHECKS.with(|n| n.get());
        let mut inference = InterfaceInference::default();
        LEAF_PROOF_CALLS.with(|n| n.set(0));
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        assert!(!inference.rewrites_preserve_leaf_interfaces(source.as_view()));
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|n| n.get()), old_checks);
        assert_eq!(LEAF_PROOF_CALLS.with(|n| n.get()), 0);
        // A prior positive algebra proof must not bypass the global barrier.
        assert!(inference.algebra_preserves_leaf_interfaces(leaf.as_view()));
        LEAF_PROOF_CALLS.with(|n| n.set(0));
        for _ in 0..2 {
            assert!(!inference.rewrites_preserve_leaf_interfaces(source.as_view()));
            assert!(
                !inference
                    .intrinsic_functions
                    .contains(bad.as_view().get_data())
            );
        }
        assert_eq!(LEAF_PROOF_CALLS.with(|n| n.get()), 0);
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn intrinsic_subtree_cache_keeps_raw_negative_and_capacity_boundaries() {
        use symbolica::atom::UserData;
        let head = symbolica::symbol!("intrinsic_subtree_capacity");
        let mut inference = InterfaceInference::default();
        let mut first = None;
        for i in 0..InterfaceInference::CACHE_ENTRIES + 2 {
            let leaf = FunctionBuilder::new(head)
                .add_arg(Atom::num(i as i64))
                .finish();
            assert!(inference.normalization_is_intrinsic_cached(leaf.as_view()));
            first.get_or_insert_with(|| leaf.clone());
        }
        assert_eq!(
            inference.intrinsic_functions.len(),
            InterfaceInference::CACHE_ENTRIES
        );
        let first = first.unwrap();
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        assert!(inference.normalization_is_intrinsic_cached(first.as_view()));
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|n| n.get()), 0);
        let missing = FunctionBuilder::new(head).add_arg(Atom::num(1000)).finish();
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        for _ in 0..2 {
            assert!(inference.normalization_is_intrinsic_cached(missing.as_view()));
        }
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|n| n.get()), 2);
        // A raw view of a previously admitted call must still traverse its head.
        let mut encoded = Vec::new();
        UserData::Atom(first.clone()).write(&mut encoded).unwrap();
        let mut raw_head = Atom::new();
        raw_head.to_fun(head);
        let offset = encoded.len() - first.as_view().get_byte_size();
        encoded[offset] = raw_head.as_view().get_data()[0];
        let UserData::Atom(raw) = UserData::read(&mut encoded.as_slice()).unwrap() else {
            unreachable!()
        };
        assert!(raw.as_view().needs_normalization());
        INTRINSIC_HEAD_CHECKS.with(|n| n.set(0));
        for _ in 0..2 {
            assert!(inference.normalization_is_intrinsic_cached(raw.as_view()));
        }
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|n| n.get()), 2);
        assert!(
            !inference
                .intrinsic_functions
                .contains(raw.as_view().get_data())
        );
        let oversized = FunctionBuilder::new(head)
            .add_args((0..300).map(Atom::num))
            .finish();
        assert!(oversized.as_view().get_byte_size() > InterfaceInference::CACHE_KEY_BYTES);
        let mut fresh = InterfaceInference::default();
        for _ in 0..2 {
            assert!(fresh.normalization_is_intrinsic_cached(oversized.as_view()));
        }
        assert!(fresh.intrinsic_functions.is_empty());
    }

    #[test]
    fn intrinsic_subtree_cache_matches_two_phase_proof_for_reused_owners() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        use symbolica::atom::{EvaluationInfo, SymbolBuilder};
        crate::test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let hook = symbolica::symbol!(
            "intrinsic_subtree_matrix_hook",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let seen = Arc::clone(&calls);
        let eval = SymbolBuilder::new(symbolica::wrap_symbol!("intrinsic_subtree_matrix_eval"))
            .with_evaluation_info(EvaluationInfo::new().register(move |args: &[f64]| {
                seen.fetch_add(1, Ordering::Relaxed);
                args[0]
            }))
            .build()
            .unwrap();
        let tensor = spenso::tensor_symbol!("intrinsic_subtree_matrix_tensor");
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let compact = FunctionBuilder::new(spenso::vector_symbol!("intrinsic_subtree_matrix_p"))
            .add_arg(m.to_symbolic([]))
            .finish();
        let slot = m
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(745))
            .to_atom();
        let leaf = FunctionBuilder::new(tensor).add_arg(&slot).finish();
        let dot = FunctionBuilder::new(ETS.metric)
            .add_arg(&compact)
            .add_arg(&compact)
            .finish();
        let mut values = vec![
            Atom::num(0),
            leaf.clone(),
            dot.clone(),
            dot.pow(Atom::num(3)),
            leaf.pow(Atom::num(3)),
            FunctionBuilder::new(tensor)
                .add_arg(&compact)
                .add_arg(&slot)
                .finish(),
            FunctionBuilder::new(tensor)
                .add_arg(m.to_symbolic([]))
                .finish(),
            FunctionBuilder::new(tensor)
                .add_arg(
                    m.slot::<AbstractIndex, _>(AbstractIndex::Open {
                        owner: 746,
                        axis: 0,
                    })
                    .to_atom(),
                )
                .finish(),
            FunctionBuilder::new(ETS.metric).add_arg(&slot).finish(),
            FunctionBuilder::new(
                spenso::tensor_symbol!("intrinsic_subtree_matrix_symmetric"; Symmetric),
            )
            .add_arg(&slot)
            .finish(),
        ];
        for head in [hook, eval] {
            let bad = FunctionBuilder::new(head).add_arg(Atom::num(2)).finish();
            let opaque =
                FunctionBuilder::new(symbolica::symbol!("intrinsic_subtree_matrix_scalar"; Scalar))
                    .add_arg(&bad)
                    .finish();
            values.push(
                FunctionBuilder::new(tensor)
                    .add_arg(&opaque)
                    .add_arg(&slot)
                    .finish(),
            );
            values.push(opaque);
            values.push(Atom::var(symbolica::symbol!("intrinsic_subtree_matrix_x")).pow(&bad));
        }
        calls.store(0, Ordering::Relaxed);
        for policy in [
            LeafInference::Materialize,
            LeafInference::Observe,
            LeafInference::ObserveEncoded,
        ] {
            let mut inference = InterfaceInference {
                leaf_inference: policy,
                ..Default::default()
            };
            for value in values.iter().chain(values.iter().rev()) {
                let bytes = value.as_view().get_data().to_vec();
                let expected = InterfaceInference::normalization_is_intrinsic(value.as_view())
                    && InterfaceInference {
                        leaf_inference: policy,
                        ..Default::default()
                    }
                    .algebra_preserves_leaf_interfaces(value.as_view());
                assert_eq!(
                    inference.rewrites_preserve_leaf_interfaces(value.as_view()),
                    expected,
                    "{value}"
                );
                assert_eq!(value.as_view().get_data(), bytes);
                assert_eq!(calls.load(Ordering::Relaxed), 0);
            }
        }
    }

    fn explicit_interface(
        representation: Representation<LibraryRep>,
        index: AbstractIndex,
    ) -> PartialStructure {
        PartialStructure::from_logical_slots([representation.slot(PartialIndex::Explicit(index))])
    }

    #[test]
    fn checked_results_validate_scopes_once_and_preserve_logical_ports() {
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let euclidean = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let head = spenso::tensor_symbol!("checked_result_layout");
        for slots in [
            [
                euclidean.slot(PartialIndex::Explicit(AbstractIndex::Normal(74001))),
                minkowski.slot(PartialIndex::Explicit(AbstractIndex::Normal(74003))),
            ],
            [
                euclidean.slot(PartialIndex::open(0)),
                minkowski.slot(PartialIndex::open(1)),
            ],
        ] {
            let leaf = FunctionBuilder::new(head)
                .add_args(slots.map(composition::port_atom))
                .finish();
            let logical = if matches!(slots[0].aind, PartialIndex::Explicit(_)) {
                // Explicit ports can have a public order distinct from syntax.
                PartialStructure::from_logical_slots(slots.into_iter().rev())
            } else {
                PartialStructure::from_logical_slots(slots)
            };
            let source = SymbolicTensor::<PartialStructure>::new(leaf.clone(), logical);
            let expression = &leaf * Atom::num(2);
            SCOPE_VALIDATIONS.with(|count| count.set(0));
            SymbolicTensor::validate_interface(&expression, &source.structure).unwrap();
            let reference =
                SymbolicTensor::checked_parts(expression.clone(), source.structure.clone())
                    .unwrap();
            assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 2);

            SCOPE_VALIDATIONS.with(|count| count.set(0));
            let result = source.with_checked_expression(expression).unwrap();
            assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 1);
            assert_eq!(result, reference);
            assert_eq!(
                result.structure.logical_slots(),
                source.structure.logical_slots()
            );

            let zero = source.with_checked_expression(Atom::Zero).unwrap();
            assert!(zero.expression.is_zero());
            assert_eq!(zero.structure, source.structure);
        }
    }

    #[test]
    fn checked_results_preserve_error_precedence_and_branch_validation() {
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let a = representation.slot::<AbstractIndex, _>(AbstractIndex::Normal(74011));
        let b = representation.slot::<AbstractIndex, _>(AbstractIndex::Normal(74013));
        let head = spenso::tensor_symbol!("checked_result_errors");
        let leaf = |slots: &[Atom]| FunctionBuilder::new(head).add_args(slots).finish();
        let tensor = SymbolicTensor::<PartialStructure>::new(
            leaf(&[a.to_atom()]),
            explicit_interface(representation, a.aind()),
        );
        let scalar = SymbolicTensor::<PartialStructure>::new(
            Atom::one(),
            PartialStructure::from_logical_slots([]),
        );
        let placeholder = Atom::var(SPENSO_TAG.chain_in);
        for (source, expression, expected) in [
            (&tensor, placeholder.clone(), "compatible tensor interface"),
            (&scalar, placeholder, "chain"),
            (
                &tensor,
                leaf(&[a.to_atom()]) + leaf(&[b.to_atom()]),
                "compatible",
            ),
            (
                &scalar,
                leaf(&[a.to_atom(), a.to_atom(), a.to_atom()]),
                "more than two",
            ),
        ] {
            let reference = SymbolicTensor::validate_interface(&expression, &source.structure)
                .and_then(|()| {
                    SymbolicTensor::checked_parts(expression.clone(), source.structure.clone())
                })
                .unwrap_err()
                .to_string();
            let actual = source
                .with_checked_expression(expression)
                .unwrap_err()
                .to_string();
            assert_eq!(actual, reference);
            assert!(actual.contains(expected), "{actual}");
        }
    }

    #[test]
    fn observed_network_indices_preserve_partial_observation_policy() {
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let a = m.slot::<AbstractIndex, _>(AbstractIndex::Open {
            owner: 101,
            axis: 0,
        });
        let b = m.slot::<AbstractIndex, _>(AbstractIndex::Open {
            owner: 102,
            axis: 0,
        });
        let tensor = spenso::tensor_symbol!("encoded_observation_tensor");
        for (atom, slots) in [
            (
                FunctionBuilder::new(tensor)
                    .add_arg(a.to_atom())
                    .add_arg(b.to_atom())
                    .finish(),
                vec![a, b],
            ),
            (
                FunctionBuilder::new(ETS.metric)
                    .add_arg(a.to_atom())
                    .add_arg(b.to_atom())
                    .finish(),
                vec![a, b],
            ),
        ] {
            let encoded = PartialStructure::from_logical_slots(
                slots
                    .iter()
                    .map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind()))),
            );
            SymbolicTensor::validate_encoded_interface(&atom, &encoded).unwrap();
            let mut changed = slots.clone();
            changed[0].set_aind(AbstractIndex::Open {
                owner: 103,
                axis: 0,
            });
            let changed = PartialStructure::from_logical_slots(
                changed
                    .iter()
                    .map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind()))),
            );
            assert!(SymbolicTensor::validate_encoded_interface(&atom, &changed).is_err());
            let unresolved = PartialStructure::from_logical_slots(
                slots
                    .iter()
                    .map(|slot| slot.rep().slot(PartialIndex::open(0))),
            );
            SymbolicTensor::validate_interface(&atom, &unresolved).unwrap();
        }
        // A bare slot is scalar metadata, not a standalone tensor leaf.
        let scalar = PartialStructure::from_logical_slots([]);
        SymbolicTensor::validate_encoded_interface(&a.to_atom(), &scalar).unwrap();
        assert!(
            SymbolicTensor::validate_encoded_interface(
                &a.to_atom(),
                &explicit_interface(m, a.aind())
            )
            .is_err()
        );
    }

    #[test]
    fn compact_bound_ports_preserve_surviving_logical_order() {
        let tensor = spenso::tensor_symbol!("bound_port_order_tensor");
        let vector = spenso::vector_symbol!("bound_port_order_vector");
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let e = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slots = [
            m.slot(AbstractIndex::Normal(1)),
            e.slot(AbstractIndex::Normal(2)),
            m.slot(AbstractIndex::Normal(3)),
        ];
        for bound in 0..3 {
            let compact = FunctionBuilder::new(vector)
                .add_arg(slots[bound].rep().to_symbolic([]))
                .finish();
            let atom = FunctionBuilder::new(tensor)
                .add_args(slots.iter().enumerate().map(|(position, slot)| {
                    if position == bound {
                        compact.clone()
                    } else {
                        slot.to_atom()
                    }
                }))
                .finish();
            let expected = PartialStructure::from_logical_slots(
                slots
                    .iter()
                    .enumerate()
                    .filter(|(position, _)| *position != bound)
                    .map(|(_, slot)| slot.rep().slot(PartialIndex::Explicit(slot.aind()))),
            );
            let inferred = InterfaceInference::default()
                .infer_validated(atom.as_view())
                .unwrap();
            assert_eq!(inferred, expected, "bound argument {bound}");
            SymbolicTensor::<PartialStructure>::validate_interface(&atom, &expected).unwrap();
        }
        let compact = FunctionBuilder::new(vector)
            .add_arg(m.to_symbolic([]))
            .finish();
        let open = FunctionBuilder::new(tensor)
            .add_arg(e.to_symbolic([]))
            .add_arg(&compact)
            .add_arg(m.to_symbolic([]))
            .finish();
        let inferred = InterfaceInference::default()
            .infer_validated(open.as_view())
            .unwrap();
        assert_eq!(
            inferred
                .logical_slots()
                .iter()
                .map(IsAbstractSlot::rep)
                .collect::<Vec<_>>(),
            vec![e, m]
        );
        assert_eq!(inferred.open_positions(), vec![0, 1]);
        let repeated = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&open)
            .add_arg(&open)
            .finish();
        let repeated = InterfaceInference::default()
            .infer_validated(repeated.as_view())
            .unwrap();
        assert_eq!(repeated.open_positions(), vec![0, 1, 2, 3]);
        let scalar = FunctionBuilder::new(tensor)
            .add_arg(&compact)
            .add_arg(&compact)
            .finish();
        assert!(
            InterfaceInference::default()
                .infer_validated(scalar.as_view())
                .unwrap()
                .canonical()
                .is_scalar()
        );
    }

    #[test]
    fn compact_bound_ports_check_metadata_without_replaying_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let outer_calls = Arc::clone(&calls);
        let tensor = spenso::tensor_symbol!(
            "bound_port_callback_tensor",
            norm = move |_, _| {
                outer_calls.fetch_add(1, Ordering::Relaxed);
            }
        );
        let inner_calls = Arc::clone(&calls);
        let vector = spenso::vector_symbol!(
            "bound_port_callback_vector",
            norm = move |_, _| {
                inner_calls.fetch_add(1, Ordering::Relaxed);
            }
        );
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let metadata =
            FunctionBuilder::new(symbolica::symbol!("bound_port_scalar_metadata"; Scalar))
                .add_arg(m.to_symbolic([]))
                .finish();
        let compact = FunctionBuilder::new(vector)
            .add_arg(&metadata)
            .add_arg(m.to_symbolic([]))
            .finish();
        let atom = FunctionBuilder::new(tensor)
            .add_arg(&metadata)
            .add_arg(
                m.slot::<AbstractIndex, _>(AbstractIndex::Normal(17))
                    .to_atom(),
            )
            .add_arg(&compact)
            .add_arg(m.to_symbolic([]))
            .finish();
        calls.store(0, Ordering::Relaxed);
        let interface = InterfaceInference::default()
            .infer_validated(atom.as_view())
            .unwrap();
        assert_eq!(interface.canonical().order(), 2);
        assert_eq!(interface.open_positions(), vec![1]);
        SymbolicTensor::<PartialStructure>::validate_interface(&atom, &interface).unwrap();
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        assert!(!InterfaceInference::default().algebra_preserves_leaf_interfaces(atom.as_view()));
        assert!(
            SymbolicTensor::<PartialStructure>::validate_interface(&Atom::one(), &interface)
                .is_err()
        );
        SymbolicTensor::<PartialStructure>::validate_interface(&Atom::Zero, &interface).unwrap();
        let scalar_atom = FunctionBuilder::new(tensor).add_arg(&compact).finish();
        let scalar = InterfaceInference::default()
            .infer_validated(scalar_atom.as_view())
            .unwrap();
        assert!(scalar.canonical().is_scalar());
    }

    #[test]
    fn compact_bound_ports_do_not_admit_tensor_metadata_or_noncompact_vectors() {
        let tensor = spenso::tensor_symbol!("bound_port_invalid_tensor");
        let vector = spenso::vector_symbol!("bound_port_invalid_vector");
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let rep = m.to_symbolic([]);
        let slot = m
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(3))
            .to_atom();
        let rank_two = FunctionBuilder::new(tensor)
            .add_arg(&rep)
            .add_arg(&rep)
            .finish();
        for invalid in [
            rank_two.clone(),
            FunctionBuilder::new(vector).add_arg(&slot).finish(),
            FunctionBuilder::new(vector)
                .add_arg(&rep)
                .add_arg(&rep)
                .finish(),
            FunctionBuilder::new(vector).add_arg(Atom::num(3)).finish(),
            FunctionBuilder::new(vector)
                .add_arg(&rank_two)
                .add_arg(&rep)
                .finish(),
        ] {
            let atom = FunctionBuilder::new(tensor)
                .add_arg(invalid)
                .add_arg(&slot)
                .finish();
            assert!(
                InterfaceInference::default()
                    .infer_validated(atom.as_view())
                    .is_err(),
                "{atom}"
            );
        }
        let scalar =
            FunctionBuilder::new(symbolica::symbol!("bound_port_invalid_scalar_wrapper"; Scalar))
                .add_arg(rank_two)
                .finish();
        let compact = FunctionBuilder::new(vector)
            .add_arg(&scalar)
            .add_arg(rep)
            .finish();
        let accepted = FunctionBuilder::new(tensor)
            .add_arg(scalar)
            .add_arg(slot)
            .add_arg(compact)
            .finish();
        assert_eq!(
            InterfaceInference::default()
                .infer_validated(accepted.as_view())
                .unwrap()
                .canonical()
                .order(),
            1
        );
    }

    #[test]
    fn intrinsic_plain_and_bound_leaf_results_reuse_the_validated_interface() {
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let tensor = spenso::tensor_symbol!("bound_reuse_tensor");
        let vector = spenso::vector_symbol!("bound_reuse_vector");
        let compact = FunctionBuilder::new(vector)
            .add_arg(m.to_symbolic([]))
            .finish();
        let momentum = FunctionBuilder::new(symbolica::symbol!("bound_reuse_momentum"; Scalar))
            .add_arg(&compact)
            .finish();
        let slot = m
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(7))
            .to_atom();
        let leaf = FunctionBuilder::new(tensor)
            .add_arg(&momentum)
            .add_arg(&compact)
            .add_arg(&slot)
            .finish();
        let unbound = FunctionBuilder::new(tensor)
            .add_arg(&momentum)
            .add_arg(&slot)
            .finish();
        let x = Atom::var(symbolica::symbol!("bound_reuse_x"));
        let y = Atom::var(symbolica::symbol!("bound_reuse_y"));
        for leaf in [leaf, unbound] {
            let original = SymbolicTensor::<PartialStructure>::infer(leaf.clone()).unwrap();
            assert!(
                InterfaceInference::default().rewrites_preserve_leaf_interfaces(leaf.as_view())
            );
            let rewritten = Atom::num(2) * &leaf;
            INFERENCE_CALLS.with(|count| count.set(0));
            let result = original
                .with_rewritten_expression(rewritten.clone())
                .unwrap();
            assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
            assert_eq!(result.expression, rewritten);
            assert_eq!(result.structure, original.structure);
            let factored = SymbolicTensor::<PartialStructure>::infer((&x + &y) * &leaf).unwrap();
            let expanded = factored.expression.expand();
            assert_ne!(expanded, factored.expression);
            INFERENCE_CALLS.with(|count| count.set(0));
            let result = factored.with_algebra_result(expanded.clone()).unwrap();
            assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
            assert_eq!(result.expression, expanded);
            assert_eq!(result.structure, factored.structure);
        }
        let unresolved = FunctionBuilder::new(tensor)
            .add_arg(&compact)
            .add_arg(m.to_symbolic([]))
            .finish();
        assert!(
            !InterfaceInference::default().algebra_preserves_leaf_interfaces(unresolved.as_view())
        );
        let symmetric =
            FunctionBuilder::new(spenso::tensor_symbol!("bound_reuse_symmetric"; Symmetric))
                .add_arg(&compact)
                .add_arg(slot)
                .finish();
        assert!(
            !InterfaceInference::default().algebra_preserves_leaf_interfaces(symmetric.as_view())
        );
    }

    #[test]
    fn bound_leaf_proof_reuses_successes_but_rechecks_unsupported_leaves() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let tensor = spenso::tensor_symbol!("bound_proof_cache_tensor");
        let vector = spenso::vector_symbol!("bound_proof_cache_vector");
        let compact = FunctionBuilder::new(vector)
            .add_arg(m.to_symbolic([]))
            .finish();
        let metadata =
            FunctionBuilder::new(symbolica::symbol!("bound_proof_cache_metadata"; Scalar))
                .add_arg(&compact)
                .finish();
        let slot = m
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(7))
            .to_atom();
        let leaf = FunctionBuilder::new(tensor)
            .add_arg(metadata)
            .add_arg(&compact)
            .add_arg(&slot)
            .finish();
        assert!(leaf.as_view().get_byte_size() <= InterfaceInference::CACHE_KEY_BYTES);
        let repeated = Atom::var(symbolica::symbol!("bound_proof_cache_x")) * &leaf
            + Atom::var(symbolica::symbol!("bound_proof_cache_y")) * &leaf;
        assert_eq!(repeated.nterms(), 2);
        let mut inference = InterfaceInference::default();
        LEAF_PROOF_CALLS.with(|count| count.set(0));
        assert!(inference.algebra_preserves_leaf_interfaces(repeated.as_view()));
        assert_eq!(LEAF_PROOF_CALLS.with(|count| count.get()), 1);
        assert!(inference.rewrites_preserve_leaf_interfaces(repeated.as_view()));
        assert_eq!(LEAF_PROOF_CALLS.with(|count| count.get()), 1);

        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let callback = spenso::tensor_symbol!(
            "bound_proof_cache_callback",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let callback = FunctionBuilder::new(callback)
            .add_arg(&compact)
            .add_arg(slot)
            .finish();
        let unresolved = FunctionBuilder::new(tensor)
            .add_arg(&compact)
            .add_arg(m.to_symbolic([]))
            .finish();
        calls.store(0, Ordering::Relaxed);
        LEAF_PROOF_CALLS.with(|count| count.set(0));
        for unsupported in [callback, unresolved] {
            for _ in 0..2 {
                assert!(!inference.algebra_preserves_leaf_interfaces(unsupported.as_view()));
            }
        }
        assert_eq!(LEAF_PROOF_CALLS.with(|count| count.get()), 4);
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn bound_leaf_reuse_rejects_callbacks_before_metadata_inference() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let metadata = symbolica::symbol!("bound_reuse_callback_metadata"; Scalar; norm=move|_,_|{seen.fetch_add(1,Ordering::Relaxed);});
        let seen = Arc::clone(&calls);
        let callback_vector = spenso::vector_symbol!(
            "bound_reuse_callback_operand",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let m = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let tensor = spenso::tensor_symbol!("bound_reuse_callback_container");
        let vector = spenso::vector_symbol!("bound_reuse_plain_operand");
        let compact = FunctionBuilder::new(vector)
            .add_arg(m.to_symbolic([]))
            .finish();
        let callback_compact = FunctionBuilder::new(callback_vector)
            .add_arg(m.to_symbolic([]))
            .finish();
        let meta = FunctionBuilder::new(metadata)
            .add_arg(Atom::num(3))
            .finish();
        let slot = m
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(9))
            .to_atom();
        for leaf in [
            FunctionBuilder::new(tensor)
                .add_arg(&meta)
                .add_arg(&slot)
                .finish(),
            FunctionBuilder::new(tensor)
                .add_arg(&meta)
                .add_arg(&compact)
                .add_arg(&slot)
                .finish(),
            FunctionBuilder::new(tensor)
                .add_arg(&callback_compact)
                .add_arg(&slot)
                .finish(),
        ] {
            calls.store(0, Ordering::Relaxed);
            assert!(
                !InterfaceInference::default().algebra_preserves_leaf_interfaces(leaf.as_view())
            );
            assert_eq!(calls.load(Ordering::Relaxed), 0);
        }
        crate::representations::initialize();
        let directed = ColorFundamental {}.new_rep(Dimension::Concrete(3));
        let directed_compact = FunctionBuilder::new(vector)
            .add_arg(directed.to_symbolic([]))
            .finish();
        let leaf = FunctionBuilder::new(tensor)
            .add_arg(directed_compact)
            .add_arg(slot)
            .finish();
        assert!(!InterfaceInference::default().algebra_preserves_leaf_interfaces(leaf.as_view()));
    }

    #[test]
    fn builtin_signature_errors_remain_structured_through_syntax_validation() {
        let atom = FunctionBuilder::new(AGS.gamma)
            .add_arg(Atom::one())
            .finish();
        assert!(matches!(
            InterfaceInference::default().infer_validated(atom.as_view()),
            Err(TensorInferenceError::InvalidBuiltinSignature {
                factory: "gamma",
                ..
            })
        ));
    }

    #[test]
    fn signature_construction_retains_logical_order_and_allocates_distinct_occurrences() {
        crate::representations::initialize();
        let signature = CS.t_strct(Dimension::Concrete(3), Dimension::Concrete(8));
        let first = SymbolicTensor::<PartialStructure>::from_signature(&signature).unwrap();
        let second = SymbolicTensor::<PartialStructure>::from_signature(&signature).unwrap();
        assert_ne!(first.expression, second.expression);
        assert_eq!(first.structure, second.structure);
        assert_eq!(first.rank(), 3);
        assert_eq!(first.structure.open_positions(), vec![0, 1, 2]);
        assert_eq!(
            first
                .structure
                .logical_slots()
                .iter()
                .map(IsAbstractSlot::rep)
                .collect::<Vec<_>>(),
            signature.layout().canonical_to_logical(
                &signature
                    .canonical()
                    .external_reps_iter()
                    .collect::<Vec<_>>()
            ),
        );

        let strips_ports = spenso::tensor_symbol!(
            "signature_constructor_strips_ports",
            norm = |_, output| {
                **output = Atom::one();
            }
        );
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let invalid = ExplicitKey::from_iter([representation], strips_ports, None);
        assert!(SymbolicTensor::<PartialStructure>::from_signature(&invalid).is_err());
    }

    #[test]
    fn materialized_leaf_uses_spenso_logical_order_through_scalar_metadata() {
        let rep = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let slots = [
            rep.slot(AbstractIndex::from(31)),
            rep.slot(AbstractIndex::from(7)),
        ];
        let bundle = FunctionBuilder::new(spenso::structure::abstract_index::AIND_SYMBOLS.aind)
            .add_args(slots.map(|slot| slot.to_atom()))
            .finish();
        let head = spenso::tensor_symbol!("inference_bundle_layout");
        let invalid = FunctionBuilder::new(head).add_arg(bundle).finish();
        assert!(SymbolicTensor::<PartialStructure>::infer(invalid).is_err());
        // Scalar function metadata sends materializing inference through the
        // shared fallback without admitting a structural metadata bundle.
        let metadata = FunctionBuilder::new(SPENSO_TAG.scalar)
            .add_arg(Atom::num(3))
            .finish();
        assert!(matches!(metadata.as_view(), AtomView::Fun(_)));
        let atom = FunctionBuilder::new(head)
            .add_arg(metadata)
            .add_args(slots.map(|slot| slot.to_atom()))
            .finish();
        let value = SymbolicTensor::<PartialStructure>::infer(atom).unwrap();
        assert_eq!(
            value.structure.logical_slots(),
            slots.map(|slot| { slot.rep().slot(PartialIndex::Explicit(slot.aind())) })
        );
    }

    #[test]
    fn mixed_signature_layout_survives_physical_storage_order_and_a_noop_normalizer() {
        let euclidean = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let plain = spenso::tensor_symbol!("mixed_signature_order");
        let callback = spenso::tensor_symbol!("mixed_signature_order_callback", norm = |_, _| {});
        for name in [plain, callback] {
            let signature = ExplicitKey::from_iter([euclidean, minkowski], name, None);
            let value = SymbolicTensor::<PartialStructure>::from_signature(&signature).unwrap();
            assert_eq!(
                value
                    .structure
                    .logical_slots()
                    .iter()
                    .map(IsAbstractSlot::rep)
                    .collect::<Vec<_>>(),
                vec![euclidean, minkowski],
            );
            assert_eq!(value.structure.open_positions(), vec![0, 1]);
            let dimension = Dimension::Concrete(6);
            let promoted = value.with_lorentz_dimension(dimension).unwrap();
            assert_eq!(
                promoted.structure.logical_slots(),
                vec![
                    euclidean.slot(PartialIndex::open(0)),
                    ExtendibleReps::MINKOWSKI
                        .new_rep(dimension)
                        .slot(PartialIndex::open(1)),
                ],
            );
            assert_eq!(
                promoted.expression,
                value
                    .expression
                    .with_lorentz_dimension(dimension.to_symbolic().as_view()),
            );
        }
    }

    #[test]
    fn lorentz_dimension_preserves_logical_ports_typed_zero_and_dispatch_flags() {
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let euclidean = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let slots = [
            euclidean.slot(PartialIndex::open(0)),
            minkowski.slot(PartialIndex::Explicit(AbstractIndex::Normal(73301))),
            ExtendibleReps::MINKOWSKI
                .new_rep(Dimension::Concrete(3))
                .slot(PartialIndex::open(1)),
        ];
        let atom = FunctionBuilder::new(spenso::tensor_symbol!("dimension_logical_ports"))
            .add_arg(4)
            .add_args(slots.into_iter().rev().map(composition::port_atom))
            .finish();
        let dimension = Dimension::from(symbolica::symbol!("shared_lorentz_dimension"));
        let expected_slots = [
            slots[0],
            ExtendibleReps::MINKOWSKI
                .new_rep(dimension)
                .slot(slots[1].aind),
            slots[2],
        ];
        for expression in [atom, Atom::Zero] {
            let value = SymbolicTensor::<PartialStructure>::new(
                expression,
                PartialStructure::from_logical_slots(slots),
            );
            INFERENCE_CALLS.with(|count| count.set(0));
            let result = value.with_lorentz_dimension(dimension).unwrap();
            assert_eq!(result.structure.logical_slots(), expected_slots);
            assert_eq!(result.structure.open_positions(), vec![0, 2]);
            assert_eq!(result.is_metric, value.is_metric);
            assert_eq!(result.is_composite, value.is_composite);
            assert_eq!(result.expression.is_zero(), value.expression.is_zero());
            assert_eq!(result.with_lorentz_dimension(dimension).unwrap(), result);
            assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        }

        let gamma = SymbolicTensor::<PartialStructure>::from_signature(
            &AGS.gamma_strct::<AbstractIndex>(Dimension::Concrete(4)),
        )
        .unwrap();
        let promoted = gamma.with_lorentz_dimension(dimension).unwrap();
        assert_eq!(
            promoted
                .structure
                .logical_slots()
                .iter()
                .map(IsAbstractSlot::dim)
                .collect::<Vec<_>>(),
            vec![4.into(), 4.into(), dimension],
        );
        assert_eq!(
            promoted.structure.open_positions(),
            gamma.structure.open_positions()
        );

        let metric =
            SymbolicTensor::<PartialStructure>::new(
                FunctionBuilder::new(ETS.metric)
                    .add_args([73303, 73305].map(|index| {
                        minkowski
                            .slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                            .to_atom()
                    }))
                    .finish(),
                PartialStructure::from_logical_slots([73303, 73305].map(|index| {
                    minkowski.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)))
                })),
            );
        let promoted = metric.with_lorentz_dimension(dimension).unwrap();
        assert!(promoted.is_metric);
        assert!(!promoted.is_composite);
    }

    #[test]
    fn identity_dimension_mapping_retains_reduction_state_and_zero_layout() {
        crate::test_support::test_initialize();
        let representation = ExtendibleReps::MINKOWSKI.new_rep(4);
        let ports = [73343, 73341]
            .map(|index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let expression =
            FunctionBuilder::new(spenso::tensor_symbol!("dimension_noop_retained_matrix"))
                .add_args(ports.into_iter().rev().map(composition::port_atom))
                .finish();
        let value = SymbolicTensor::from_declared_parts(
            expression,
            PartialStructure::from_logical_slots(ports),
        )
        .unwrap();
        let d = Atom::var(symbolica::symbol!("dimension_noop_parameter"));
        let dimension = d.pow(2) - 1;
        let value = value
            .map_representation_dimensions(|_, _| dimension.clone())
            .unwrap();
        let zero = value.with_checked_expression(Atom::Zero).unwrap();
        for source in [value, zero] {
            let source = source.contract(Default::default()).unwrap();
            assert!(source.contraction_complete());
            let mut calls = Vec::new();
            let mapped = source
                .map_representation_dimensions(|representation, dimension| {
                    calls.push((representation, dimension.to_owned()));
                    dimension.to_owned()
                })
                .unwrap();
            assert_eq!(calls, vec![(representation.rep, dimension.clone())]);
            assert_eq!(mapped, source);
            assert!(mapped.same_reduction_state(&source));
            assert_eq!(
                mapped.structure.logical_slots(),
                source.structure.logical_slots()
            );
            assert!(
                mapped
                    .contract(Default::default())
                    .unwrap()
                    .same_reduction_state(&source)
            );

            // In particular, a zero's unchanged Atom cannot hide a dimension change.
            let specialized = source
                .map_representation_dimensions(|_, _| Atom::num(6))
                .unwrap();
            assert_eq!(specialized.is_zero(), source.is_zero());
            assert_eq!(
                specialized.structure.logical_slots(),
                ports.map(|slot| ExtendibleReps::MINKOWSKI.new_rep(6).slot(slot.aind))
            );
            assert!(!specialized.same_reduction_state(&source));
        }
    }

    #[test]
    fn identity_dimension_mapping_still_finishes_unchecked_parts() {
        crate::test_support::test_initialize();
        let representation = ExtendibleReps::MINKOWSKI.new_rep(4);
        let slot = representation
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(73345))
            .to_atom();
        let malformed = FunctionBuilder::new(spenso::tensor_symbol!(
            "dimension_noop_invalid_multiplicity"
        ))
        .add_args([&slot, &slot, &slot])
        .finish();
        let scalar = PartialStructure::from_logical_slots([]);
        let expected = SymbolicTensor::checked_parts(malformed.clone(), scalar.clone())
            .unwrap_err()
            .to_string();
        let unchecked = SymbolicTensor::from_normalized_parts(malformed, scalar.clone());
        let mut calls = 0;
        let actual = unchecked
            .map_representation_dimensions(|_, dimension| {
                calls += 1;
                dimension.to_owned()
            })
            .unwrap_err();
        assert_eq!(actual.to_string(), expected);
        assert_eq!(calls, 1);

        // Interface admission can precede product finishing. Preserve that boundary.
        let x = Atom::var(symbolica::symbol!("dimension_noop_unfinished_x"));
        let y = Atom::var(symbolica::symbol!("dimension_noop_unfinished_y"));
        let expression = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&x)
            .add_arg(&y)
            .finish();
        let admitted = SymbolicTensor::from_declared_parts(expression, scalar).unwrap();
        assert_eq!(admitted.proofs.validated.get(), Some(&true));
        let finished = admitted
            .map_representation_dimensions(|_, dimension| dimension.to_owned())
            .unwrap();
        assert_eq!(finished.expression, x * y);
        assert!(finished.is_scalar());
    }

    #[test]
    fn mapped_color_dimensions_keep_encoded_ports_and_ranked_zero() {
        crate::test_support::test_initialize();
        let adjoint = ColorAdjoint {}.new_rep(8);
        let fundamental = ColorFundamental {}.new_rep(3);
        let metadata = symbolica::symbol!("mapped_color_scalar_metadata"; Scalar);
        let coefficient = FunctionBuilder::new(metadata)
            .add_arg(adjoint.to_symbolic([]))
            .finish();
        let expression = coefficient
            * FunctionBuilder::new(spenso::tensor_symbol!("mapped_color_dimensions"))
                .add_arg(fundamental.to_symbolic([]))
                .add_arg(adjoint.to_symbolic([Atom::var(symbolica::symbol!("mapped_color_index"))]))
                .add_arg(adjoint.to_symbolic([]))
                .finish();
        let original = SymbolicTensor::infer(expression).unwrap();
        let zero = original.with_checked_expression(Atom::Zero).unwrap();
        for source in [original, zero] {
            let mut calls = HashMap::<LibraryRep, usize>::new();
            let parametric = source
                .map_representation_dimensions(|rep, dimension| {
                    *calls.entry(rep).or_default() += 1;
                    if rep == (ColorAdjoint {}).into() {
                        Atom::var(CS.nc).pow(2) - 1
                    } else if rep == (ColorFundamental {}).into() {
                        Atom::var(CS.nc)
                    } else {
                        dimension.to_owned()
                    }
                })
                .unwrap();
            assert_eq!(calls[&(ColorAdjoint {}).into()], 1);
            assert_eq!(calls[&(ColorFundamental {}).into()], 1);
            assert_eq!(parametric.rank(), source.rank());
            assert_eq!(
                parametric.structure.open_positions(),
                source.structure.open_positions()
            );
            if !source.is_zero() {
                // Compact representation metadata must follow indexed and AUTO
                // ports alike; the old Atom color helper only matched indexed slots.
                let expected = FunctionBuilder::new(metadata)
                    .add_arg(ColorAdjoint {}.to_symbolic([Atom::var(CS.nc).pow(2) - 1]))
                    .finish();
                let expected = crate::CookSettings::indices()
                    .with_mode(crate::CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true)
                    .try_cook(expected.as_view())
                    .unwrap();
                assert!(parametric.expression.contains(&expected));
            }
            assert!(
                parametric
                    .structure
                    .logical_slots()
                    .iter()
                    .filter(|slot| slot.rep().rep == (ColorAdjoint {}).into())
                    .all(|slot| {
                        crate::CookSettings::dimension_payload(
                            slot.rep().dim.to_symbolic().get_symbol().unwrap(),
                        ) == Some(Atom::var(CS.nc).pow(2) - 1)
                    })
            );
            let concrete = parametric
                .map_representation_dimensions(|_, dimension| dimension.replace(CS.nc).with(3))
                .unwrap();
            assert!(concrete.same_value(&source));
            assert!(
                source
                    .map_representation_dimensions(|_, _| {
                        FunctionBuilder::new(symbolica::symbol!("invalid_dimension_function"))
                            .add_arg(1)
                            .finish()
                    })
                    .is_err()
            );
        }
    }

    #[test]
    fn checked_symbol_renaming_preserves_swaps_zero_and_rejects_collisions() {
        crate::test_support::test_initialize();
        let a = symbolica::symbol!("checked_rename_a");
        let b = symbolica::symbol!("checked_rename_b");
        let dim = symbolica::symbol!("checked_rename_dimension");
        let other_dim = symbolica::symbol!("checked_rename_other_dimension");
        let rep = ExtendibleReps::MINKOWSKI.new_rep(dim);
        let source = SymbolicTensor::infer(
            FunctionBuilder::new(spenso::tensor_symbol!("checked_renaming_tensor"))
                .add_arg(rep.to_symbolic([Atom::var(a)]))
                .add_arg(rep.to_symbolic([Atom::var(b)]))
                .add_arg(rep.to_symbolic([]))
                .finish(),
        )
        .unwrap();
        for value in [
            source.clone(),
            source.with_checked_expression(Atom::Zero).unwrap(),
        ] {
            let renamed = value
                .rename_symbols(&HashMap::from([(a, b), (b, a), (dim, other_dim)]))
                .unwrap();
            let restored = renamed
                .rename_symbols(&HashMap::from([(a, b), (b, a), (other_dim, dim)]))
                .unwrap();
            assert!(restored.same_value(&value));
            assert_eq!(renamed.rank(), value.rank());
            assert_eq!(
                renamed.structure.open_positions(),
                value.structure.open_positions()
            );
            assert!(
                renamed
                    .structure
                    .logical_slots()
                    .iter()
                    .all(|slot| slot.rep().dim == Dimension::from(other_dim))
            );
            assert!(value.rename_symbols(&HashMap::from([(a, b)])).is_err());
            assert!(
                value
                    .rename_symbols(&HashMap::from([(a, b), (b, b)]))
                    .is_err()
            );
        }
    }

    #[test]
    fn checked_symbol_renaming_rejects_callback_port_loss_without_replay() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        crate::test_support::test_initialize();
        let source_index = symbolica::symbol!("rename_callback_source");
        let target_index = symbolica::symbol!("rename_callback_target");
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = spenso::tensor_symbol!(
            "rename_callback_tensor",
            norm = move |node, out| {
                observed.fetch_add(1, Ordering::Relaxed);
                if let AtomView::Fun(function) = node
                    && let Some(AtomView::Fun(slot)) = function.iter().next()
                    && slot.iter().nth(1) == Some(Atom::var(target_index).as_view())
                {
                    **out = Atom::one();
                }
            }
        );
        let source = SymbolicTensor::infer(
            FunctionBuilder::new(head)
                .add_arg(
                    ExtendibleReps::MINKOWSKI
                        .new_rep(4)
                        .to_symbolic([Atom::var(source_index)]),
                )
                .finish(),
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        assert!(
            source
                .rename_symbols(&HashMap::from([(source_index, target_index)]))
                .is_err()
        );
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn lorentz_dimension_merges_new_index_pairs_and_rejects_excess_occurrences() {
        let index = PartialIndex::Explicit(AbstractIndex::Normal(73311));
        let minkowski4 = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let minkowski6 = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(6));
        let remaining = ExtendibleReps::EUCLIDEAN
            .new_rep(Dimension::Concrete(3))
            .slot(PartialIndex::Explicit(AbstractIndex::Normal(73313)));
        let ports = [minkowski4.slot(index), remaining, minkowski6.slot(index)];
        let head = spenso::tensor_symbol!("dimension_collision_tensor");
        let expression = FunctionBuilder::new(head)
            .add_args(ports.map(composition::port_atom))
            .finish();
        let value = SymbolicTensor::<PartialStructure>::checked_parts(
            expression,
            PartialStructure::from_logical_slots(ports.into_iter().rev()),
        )
        .unwrap();
        assert_eq!(value.rank(), 3);
        let result = value
            .with_lorentz_dimension(Dimension::Concrete(6))
            .unwrap();
        assert_eq!(result.structure.logical_slots(), vec![remaining]);
        let ports = [
            minkowski4.slot(index),
            minkowski6.slot(index),
            minkowski6.slot(index),
        ];
        let expression = FunctionBuilder::new(head)
            .add_args(ports.map(composition::port_atom))
            .finish();
        let value = SymbolicTensor::<PartialStructure>::checked_parts(
            expression,
            PartialStructure::from_logical_slots(ports),
        )
        .unwrap();
        assert_eq!(value.rank(), 1);
        assert!(
            value
                .with_lorentz_dimension(Dimension::Concrete(6))
                .is_err()
        );
    }

    #[test]
    fn lorentz_dimension_checks_actual_callback_output_without_replaying_callbacks() {
        use std::sync::{Arc, Mutex};

        let calls = Arc::new(Mutex::new(Vec::new()));
        let observed = Arc::clone(&calls);
        let head = spenso::tensor_symbol!(
            "dimension_result_normalizer",
            norm = move |node, output| {
                observed.lock().unwrap().push(node.to_owned());
                if let AtomView::Fun(function) = node
                    && let Some(AtomView::Fun(slot)) = function.iter().last()
                    && slot.iter().next() == Some(Atom::num(6).as_view())
                {
                    let mode = function.iter().next().unwrap();
                    if mode == Atom::Zero.as_view() || mode == Atom::one().as_view() {
                        **output = mode.to_owned();
                    }
                }
            }
        );
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        for index in [
            PartialIndex::open(0),
            PartialIndex::Explicit(AbstractIndex::Normal(73321)),
        ] {
            for mode in [0, 1, 2] {
                let port = representation.slot(index);
                let expression = FunctionBuilder::new(head)
                    .add_arg(mode)
                    .add_arg(composition::port_atom(port))
                    .finish();
                let value = SymbolicTensor::<PartialStructure>::new(
                    expression,
                    PartialStructure::from_logical_slots([port]),
                );
                calls.lock().unwrap().clear();
                let unchanged = value
                    .expression
                    .with_lorentz_dimension(Atom::num(4).as_view());
                let unchanged_calls = std::mem::take(&mut *calls.lock().unwrap());
                let mut mapped_pairs = Vec::new();
                let actual = value
                    .map_representation_dimensions(|representation, dimension| {
                        mapped_pairs.push((representation, dimension.to_owned()));
                        dimension.to_owned()
                    })
                    .unwrap();
                assert_eq!(actual.expression, unchanged);
                assert_eq!(actual.structure, value.structure);
                assert_eq!(*calls.lock().unwrap(), unchanged_calls);
                assert_eq!(mapped_pairs, vec![(representation.rep, Atom::num(4))]);

                calls.lock().unwrap().clear();
                let expected = value
                    .expression
                    .with_lorentz_dimension(Atom::num(6).as_view());
                let expected_calls = std::mem::take(&mut *calls.lock().unwrap());
                assert!(!expected_calls.is_empty());
                let result = value.with_lorentz_dimension(Dimension::Concrete(6));
                assert_eq!(*calls.lock().unwrap(), expected_calls);
                if mode == 1 {
                    assert_eq!(expected, Atom::one());
                    assert!(
                        result.is_err(),
                        "a scalar callback result cannot retain a tensor port"
                    );
                } else {
                    let result = result.unwrap();
                    assert_eq!(result.expression, expected);
                    assert_eq!(
                        result.structure.logical_slots(),
                        vec![
                            ExtendibleReps::MINKOWSKI
                                .new_rep(Dimension::Concrete(6))
                                .slot(index)
                        ]
                    );
                }
            }
        }

        let tensor = FunctionBuilder::new(spenso::tensor_symbol!("dimension_promoted_tensor"))
            .add_arg(ExtendibleReps::MINKOWSKI.new_rep(6).to_symbolic([]))
            .finish();
        let promoted_tensor = tensor.clone();
        let observed = Arc::clone(&calls);
        let scalar = symbolica::symbol!(
            "dimension_scalar_callback"; Scalar;
            norm = move |node, output| {
                observed.lock().unwrap().push(node.to_owned());
                if let AtomView::Fun(function) = node
                    && let Some(AtomView::Fun(slot)) = function.iter().next()
                    && slot.iter().next() == Some(Atom::num(6).as_view())
                {
                    **output = promoted_tensor.clone();
                }
            }
        );
        let expression = FunctionBuilder::new(scalar)
            .add_arg(representation.to_symbolic([]))
            .finish();
        assert!(!InterfaceInference::has_structured_syntax(
            expression.as_view()
        ));
        let value = SymbolicTensor::<PartialStructure>::new(
            expression,
            PartialStructure::from_logical_slots([]),
        );
        calls.lock().unwrap().clear();
        let expected = value
            .expression
            .with_lorentz_dimension(Atom::num(6).as_view());
        assert_eq!(expected, tensor);
        let expected_calls = std::mem::take(&mut *calls.lock().unwrap());
        assert!(
            value
                .with_lorentz_dimension(Dimension::Concrete(6))
                .is_err()
        );
        assert_eq!(*calls.lock().unwrap(), expected_calls);
    }

    #[test]
    fn cooking_preserves_logical_order_without_reinferring_and_rejects_callback_rank_loss() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let named = symbolica::symbol!("shared_cooking_index", tags = [&SPENSO_TAG.index]);
        let slots = [73101, 73103].map(|owner| {
            representation.slot(PartialIndex::Explicit(AbstractIndex::Named(
                named.into(),
                owner,
                2,
            )))
        });
        let expression = FunctionBuilder::new(spenso::tensor_symbol!("shared_cooking_tensor"))
            .add_args(slots.map(composition::port_atom))
            .finish();
        let original = SymbolicTensor::<PartialStructure>::new(
            expression.clone(),
            PartialStructure::from_logical_slots(slots.into_iter().rev()),
        );
        let settings = crate::CookSettings::indices();
        let expected = slots
            .into_iter()
            .rev()
            .map(|slot| {
                settings
                    .try_cook_indices(composition::port_atom(slot).as_view())
                    .unwrap()
            })
            .collect::<Vec<_>>();
        INFERENCE_CALLS.with(|count| count.set(0));
        let cooked = original.with_cooked_indices(&settings).unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_ne!(cooked.expression, expression);
        assert_eq!(
            cooked
                .structure
                .logical_slots()
                .into_iter()
                .map(composition::port_atom)
                .collect::<Vec<_>>(),
            expected
        );

        let target = expected[0].clone();
        let callback = spenso::tensor_symbol!(
            "cooking_callback_strips_ports",
            norm = move |node, output| {
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| argument == target.as_view())
                {
                    **output = Atom::one();
                }
            }
        );
        let expression = FunctionBuilder::new(callback)
            .add_arg(composition::port_atom(slots[1]))
            .finish();
        let value = SymbolicTensor::<PartialStructure>::new(
            expression,
            PartialStructure::from_logical_slots([slots[1]]),
        );
        assert!(value.with_cooked_indices(&settings).is_err());
    }

    #[test]
    fn typed_scoping_checks_callback_output_and_preserves_zero_ports() {
        let rep = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let scope = symbolica::symbol!("shared_scope_test");
        let index = AbstractIndex::Normal(73201);
        let slot = rep.slot(PartialIndex::Explicit(index));
        let target = rep.slot::<AbstractIndex, _>(index.scoped(scope)).to_atom();
        let callback = spenso::tensor_symbol!(
            "scope_callback_strips_ports",
            norm = move |node, output| {
                if let AtomView::Fun(function) = node
                    && function.iter().any(|arg| arg == target.as_view())
                {
                    **output = Atom::one();
                }
            }
        );
        let value = SymbolicTensor::<PartialStructure>::new(
            FunctionBuilder::new(callback)
                .add_arg(composition::port_atom(slot))
                .finish(),
            PartialStructure::from_logical_slots([slot]),
        );
        assert!(value.wrap_indices(scope, false).is_err());
        assert_eq!(
            value.wrap_indices(scope, true).unwrap().expression(),
            value.expression()
        );
        let zero = SymbolicTensor::<PartialStructure>::new(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot, rep.slot(PartialIndex::open(1))]),
        );
        let scoped = zero.wrap_indices(scope, false).unwrap();
        assert!(scoped.expression().is_zero());
        assert_eq!(
            scoped.structure.logical_slots()[0].aind,
            PartialIndex::Explicit(index.scoped(scope))
        );
        assert_eq!(scoped.structure.open_positions(), vec![1]);
        assert_eq!(
            zero.wrap_indices(scope, true).unwrap().structure,
            zero.structure
        );
    }

    #[test]
    fn checked_addition_preserves_left_order_and_typed_zero_without_reinference() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slots = [73111, 73113]
            .map(|index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let expression = FunctionBuilder::new(spenso::tensor_symbol!("shared_additive_tensor"))
            .add_args(slots.map(composition::port_atom))
            .finish();
        let left = SymbolicTensor::<PartialStructure>::new(
            expression.clone(),
            PartialStructure::from_logical_slots(slots.into_iter().rev()),
        );
        let right = SymbolicTensor::<PartialStructure>::new(
            expression,
            PartialStructure::from_logical_slots(slots),
        );
        INFERENCE_CALLS.with(|count| count.set(0));
        let sum = left.try_add(&right).unwrap();
        let zero = left.try_sub(&right).unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(
            sum.structure.logical_slots(),
            left.structure.logical_slots()
        );
        assert_eq!(
            zero.structure.logical_slots(),
            left.structure.logical_slots()
        );
        assert!(zero.expression.is_zero());
        let scalar = SymbolicTensor::<PartialStructure>::new(
            Atom::one(),
            PartialStructure::from_logical_slots([]),
        );
        assert!(left.try_add(&scalar).is_err());
        assert!(left.try_sub(&scalar).is_err());
    }

    #[test]
    fn checked_bulk_addition_retains_first_interface_and_reuses_validation() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slots = [73121, 73123]
            .map(|index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let expression = FunctionBuilder::new(spenso::tensor_symbol!("checked_bulk_tensor"))
            .add_args(slots.map(composition::port_atom))
            .finish();
        let first = SymbolicTensor::<PartialStructure>::from_declared_parts(
            expression.clone(),
            PartialStructure::from_logical_slots(slots.into_iter().rev()),
        )
        .unwrap();
        let second = SymbolicTensor::<PartialStructure>::from_declared_parts(
            expression.clone(),
            PartialStructure::from_logical_slots(slots),
        )
        .unwrap();
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        let borrowed = SymbolicTensor::try_sum([&first, &second, &second]).unwrap();
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        let owned = SymbolicTensor::sum([first.clone(), second.clone(), second.clone()]);
        for result in [borrowed, owned] {
            assert_eq!(result.expression, &expression * Atom::num(3));
            assert_eq!(
                result.structure.logical_slots(),
                first.structure.logical_slots()
            );
        }
        let opposite = -second;
        let zero = SymbolicTensor::try_sum([&first, &opposite]).unwrap();
        assert!(zero.expression.is_zero());
        assert_eq!(
            zero.structure.logical_slots(),
            first.structure.logical_slots()
        );
        let singleton = SymbolicTensor::try_sum([&zero]).unwrap();
        assert_eq!(singleton, zero);
        assert!(
            SymbolicTensor::<PartialStructure>::try_sum(std::iter::empty::<
                SymbolicTensor<PartialStructure>,
            >())
            .is_err()
        );
        let scalar_zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        assert!(SymbolicTensor::try_sum([&zero, &scalar_zero]).is_err());
    }

    #[test]
    fn checked_bulk_addition_validates_inputs_before_cancellation() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slot = representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(73131)));
        let head = spenso::tensor_symbol!("invalid_bulk_tensor");
        let scalar = PartialStructure::from_logical_slots([]);
        let zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        for expression in [
            FunctionBuilder::new(head)
                .add_arg(composition::port_atom(slot))
                .finish(),
            FunctionBuilder::new(head)
                .add_args([slot; 3].map(composition::port_atom))
                .finish(),
        ] {
            let invalid = SymbolicTensor::new(expression.clone(), scalar.clone());
            let opposite = SymbolicTensor::new(-expression, scalar.clone());
            assert!((&invalid.expression + &opposite.expression).is_zero());
            assert!(SymbolicTensor::try_sum([&zero, &invalid, &opposite]).is_err());
            assert!(SymbolicTensor::try_sum([&invalid, &opposite]).is_err());
            assert!(SymbolicTensor::try_sum([&invalid]).is_err());
        }
    }

    #[test]
    #[should_panic(expected = "cannot sum tensors")]
    fn checked_bulk_addition_sum_panics_on_empty_input() {
        SymbolicTensor::<PartialStructure>::sum(
            std::iter::empty::<SymbolicTensor<PartialStructure>>(),
        );
    }

    #[test]
    #[should_panic(expected = "cannot sum tensors")]
    fn checked_bulk_addition_sum_panics_on_incompatible_interfaces() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let typed_zero = SymbolicTensor::new(
            Atom::Zero,
            explicit_interface(representation, AbstractIndex::Normal(73141)),
        );
        SymbolicTensor::sum([zero, typed_zero]);
    }

    #[test]
    fn checked_addition_propagates_validation_without_payload_scans() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slot = representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(73151)));
        let expression = FunctionBuilder::new(spenso::tensor_symbol!("admitted_additive_tensor"))
            .add_arg(composition::port_atom(slot))
            .finish();
        let source = SymbolicTensor::<PartialStructure>::from_declared_parts(
            expression,
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        INTRINSIC_HEAD_CHECKS.with(|count| count.set(0));
        let mut result = source.clone();
        for _ in 0..16 {
            result = result.try_add(&source).unwrap();
            result = result.try_sub(&source).unwrap();
            result = SymbolicTensor::try_sum([&result, &source]).unwrap();
            result.ensure_validated().unwrap();
        }
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        assert_eq!(INTRINSIC_HEAD_CHECKS.with(|count| count.get()), 0);
        assert_eq!(result.proofs.validated.get(), Some(&true));
        assert_eq!(result.expression, Atom::num(17) * source.expression);
    }

    #[test]
    fn checked_addition_preserves_branch_scopes_without_replaying_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let callback = spenso::tensor_symbol!(
            "additive_callback_tensor",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let plain = spenso::tensor_symbol!("additive_plain_tensor");
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slot = representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(73161)));
        let term = |head| {
            SymbolicTensor::<PartialStructure>::from_declared_parts(
                FunctionBuilder::new(head)
                    .add_args([slot; 2].map(composition::port_atom))
                    .finish(),
                PartialStructure::from_logical_slots([]),
            )
            .unwrap()
        };
        // Both closed branches deliberately reuse the same dummy name.
        let first = term(callback);
        let second = term(plain);
        calls.store(0, Ordering::Relaxed);
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        let sum = SymbolicTensor::try_sum([&first, &second]).unwrap();
        let doubled = sum.try_add(&sum).unwrap();
        let difference = doubled.try_sub(&sum).unwrap();
        difference.ensure_validated().unwrap();
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        assert!(difference.is_scalar());
        SymbolicTensor::validate_interface(&difference.expression, &difference.structure).unwrap();
        SymbolicTensor::validate_atom(&difference.expression).unwrap();
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn checked_addition_checks_dirty_callbacks_before_cancellation() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        let calls = Arc::new(AtomicUsize::new(0));
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slot = representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(73171)));
        let changed =
            FunctionBuilder::new(spenso::tensor_symbol!("dirty_additive_callback_vector"))
                .add_arg(composition::port_atom(slot))
                .finish();
        let observed = Arc::clone(&calls);
        let keep = spenso::tensor_symbol!(
            "dirty_additive_callback_keep",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let observed = Arc::clone(&calls);
        let lose = spenso::tensor_symbol!(
            "dirty_additive_callback_lose",
            norm = move |_, output| {
                observed.fetch_add(1, Ordering::Relaxed);
                **output = changed.clone();
            }
        );
        let structure = PartialStructure::from_logical_slots([]);
        let dirty = |head| {
            let mut expression = Atom::new();
            // The public empty-function constructor leaves normalization pending.
            // These scalar calls are valid before normalization; the invalid
            // callback introduces a vector port and must fail before cancellation.
            expression.to_fun(head);
            assert!(expression.as_view().needs_normalization());
            SymbolicTensor::from_normalized_parts(expression, structure.clone())
        };
        let valid = dirty(keep);
        let invalid = dirty(lose);
        let zero = SymbolicTensor::from_declared_parts(Atom::Zero, structure).unwrap();
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        let normalized = SymbolicTensor::try_sum([&zero, &valid]).unwrap();
        assert!(!normalized.expression.as_view().needs_normalization());
        normalized.try_add(&normalized).unwrap();
        assert_eq!(calls.load(Ordering::Relaxed), 1);
        assert!(invalid.try_add(&zero).is_err());
        assert!(invalid.try_sub(&invalid).is_err());
        assert!(SymbolicTensor::try_sum([&zero, &invalid, &invalid]).is_err());
        assert_eq!(calls.load(Ordering::Relaxed), 4);
    }

    #[test]
    fn checked_addition_rejects_numeric_domain_rank_loss() {
        use symbolica::coefficient::Coefficient;

        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slot = representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(73181)));
        let expression = FunctionBuilder::new(spenso::tensor_symbol!("infinite_additive_tensor"))
            .add_arg(composition::port_atom(slot))
            .finish();
        let infinity = Atom::num(Coefficient::positive_infinity());
        let tensor = SymbolicTensor::<PartialStructure>::from_declared_parts(
            &infinity * expression,
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        assert!(tensor.try_sub(&tensor).is_err());
        let opposite = -tensor.clone();
        // Native bulk addition retains Indeterminate as a tensor coefficient;
        // the open interface survives even though binary subtraction loses it.
        let expected = Atom::add_many([&tensor.expression, &opposite.expression]);
        let sum = SymbolicTensor::try_sum([&tensor, &opposite]).unwrap();
        assert_eq!(sum.expression, expected);
        assert_eq!(
            sum.structure.logical_slots(),
            tensor.structure.logical_slots()
        );
        SymbolicTensor::validate_interface(&sum.expression, &sum.structure).unwrap();
        SymbolicTensor::validate_atom(&sum.expression).unwrap();
        let scalar = SymbolicTensor::infer(infinity).unwrap();
        assert!(scalar.try_sub(&scalar).unwrap().is_scalar());
    }

    #[test]
    fn checked_addition_retains_positional_open_ports() {
        let euclidean = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let slots = [
            minkowski.slot(PartialIndex::open(0)),
            euclidean.slot(PartialIndex::open(1)),
        ];
        let head = spenso::tensor_symbol!("additive_open_port_tensor");
        let make = |slots: [PartialSlot; 2]| {
            SymbolicTensor::<PartialStructure>::from_declared_parts(
                FunctionBuilder::new(head)
                    .add_args(slots.map(composition::port_atom))
                    .finish(),
                PartialStructure::from_logical_slots(slots),
            )
            .unwrap()
        };
        let tensor = make(slots);
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        let sum = SymbolicTensor::try_sum([&tensor, &tensor]).unwrap();
        let zero = sum.try_sub(&sum).unwrap();
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        assert_eq!(sum.structure.logical_slots(), slots);
        assert_eq!(zero.structure.logical_slots(), slots);
        assert!(zero.expression.is_zero());
        let reversed = make([
            euclidean.slot(PartialIndex::open(0)),
            minkowski.slot(PartialIndex::open(1)),
        ]);
        assert!(tensor.try_add(&reversed).is_err());
        assert!(SymbolicTensor::try_sum([&tensor, &reversed]).is_err());
    }

    #[test]
    fn metric_result_validation_rejects_callback_rank_loss_and_retains_typed_zero() {
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let a = representation
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(72001))
            .to_atom();
        let b = representation
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(72003))
            .to_atom();
        let target = b.clone();
        let tensor = spenso::tensor_symbol!(
            "metric_inference_callback_rank_loss",
            norm = move |node, output| {
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| argument == target.as_view())
                {
                    **output = Atom::one();
                }
            }
        );
        let atom = FunctionBuilder::new(ETS.metric)
            .add_arg(&a)
            .add_arg(&b)
            .finish()
            * FunctionBuilder::new(tensor).add_arg(a).finish();
        let value = SymbolicTensor::<PartialStructure>::infer(atom.clone()).unwrap();
        assert_eq!(value.rank(), 1);
        SymbolicTensor::<PartialStructure>::validate_interface(&atom, &value.structure).unwrap();

        let contracted =
            atom.schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors());
        assert_eq!(contracted, Atom::one());
        assert!(
            SymbolicTensor::<PartialStructure>::validate_interface(&contracted, &value.structure)
                .is_err()
        );
        assert!(value.with_checked_expression(contracted.clone()).is_err());
        assert!(value.with_rewritten_expression(contracted).is_err());
        SymbolicTensor::<PartialStructure>::validate_interface(&Atom::Zero, &value.structure)
            .unwrap();
    }

    #[test]
    fn metric_gamma_rewrites_preserve_auto_ports_and_logical_order() {
        // This test selects family prerequisites only, preserving its explicit output scope.

        use crate::shorthands::schoonschip::Schoonschip;

        crate::test_support::test_initialize();
        let mink = LibraryRep::from(Minkowski {}).new_rep(4);
        let [mu, nu] = [74801, 74803].map(AbstractIndex::Normal);
        let metric = SymbolicTensor::<PartialStructure>::infer(
            FunctionBuilder::new(ETS.metric)
                .add_args([mu, nu].map(|index| mink.slot::<AbstractIndex, _>(index).to_atom()))
                .finish(),
        )
        .unwrap();
        for explicit_spin in [false, true] {
            let mut indices = HashMap::from([(2, nu)]);
            if explicit_spin {
                indices.extend([
                    (0, AbstractIndex::Normal(74805)),
                    (1, AbstractIndex::Normal(74807)),
                ]);
            }
            let gamma = SymbolicTensor::<PartialStructure>::from_signature(
                &AGS.gamma_strct::<AbstractIndex>(4),
            )
            .unwrap()
            .reindex_interface_ports(&indices)
            .unwrap();
            let expected = gamma
                .reindex_interface_ports(&HashMap::from([(2, mu)]))
                .unwrap();
            for source in [
                metric.multiply(&gamma).unwrap(),
                gamma.multiply(&metric).unwrap(),
            ] {
                let original = source.expression.clone();
                for (rewritten, expected) in [
                    (
                        source.expression.schoonschip_with_settings(
                            &SchoonschipSettings::default().without_rank1_tensors(),
                        ),
                        expected.expression.clone(),
                    ),
                    (source.expression.schoonschip(), expected.expression.clone()),
                    (
                        crate::tensor::SymbolicTensor::infer(
                            (source.expression).as_atom_view().to_owned(),
                        )
                        .unwrap()
                        .simplify_algebra(&crate::tensor::AlgebraSettings {
                            contract: crate::tensor::AlgebraContraction::None,
                            gamma: Some(crate::dirac::GammaSimplifySettings::default()),
                            epsilon: true,
                            ..Default::default()
                        })
                        .unwrap()
                        .contract(crate::tensor::ContractSettings {
                            collect_chains: false,
                            collect_traces: false,
                            ..Default::default()
                        })
                        .unwrap()
                        .into_expression(),
                        crate::tensor::SymbolicTensor::infer(
                            (expected.expression).as_atom_view().to_owned(),
                        )
                        .unwrap()
                        .simplify_algebra(&crate::tensor::AlgebraSettings {
                            contract: crate::tensor::AlgebraContraction::None,
                            gamma: Some(crate::dirac::GammaSimplifySettings::default()),
                            epsilon: true,
                            ..Default::default()
                        })
                        .unwrap()
                        .contract(crate::tensor::ContractSettings {
                            collect_chains: false,
                            collect_traces: false,
                            ..Default::default()
                        })
                        .unwrap()
                        .into_expression(),
                    ),
                ] {
                    assert_eq!(rewritten, expected);
                    let result = source.with_rewritten_expression(rewritten.clone()).unwrap();
                    assert_eq!(result.expression, rewritten);
                    assert_eq!(
                        result.structure.logical_slots(),
                        source.structure.logical_slots()
                    );
                    assert_eq!(
                        result.structure.open_positions().len(),
                        if explicit_spin { 0 } else { 2 }
                    );
                    assert_eq!(result.with_rewritten_expression(rewritten).unwrap(), result);
                }
                assert_eq!(source.expression, original);
                let zero = source.with_rewritten_expression(Atom::Zero).unwrap();
                assert_eq!(
                    zero.structure.logical_slots(),
                    source.structure.logical_slots()
                );
            }
        }
    }

    #[test]
    fn rewritten_auto_ports_require_the_original_encoded_owner_and_axis() {
        crate::test_support::test_initialize();
        let mink = LibraryRep::from(Minkowski {}).new_rep(4);
        let spin = LibraryRep::from(Bispinor {}).new_rep(4);
        let owner = AbstractIndex::fresh_open_owner();
        let ends = [0, 1].map(|axis| AbstractIndex::Open { owner, axis });
        let mu = AbstractIndex::Normal(74811);
        let nu = AbstractIndex::Normal(74813);
        let gamma = |ends: [AbstractIndex; 2], index| {
            FunctionBuilder::new(AGS.gamma)
                .add_args(ends.map(|index| spin.slot::<AbstractIndex, _>(index).to_atom()))
                .add_arg(mink.slot::<AbstractIndex, _>(index).to_atom())
                .finish()
        };
        let metric = FunctionBuilder::new(ETS.metric)
            .add_args([mu, nu].map(|index| mink.slot::<AbstractIndex, _>(index).to_atom()))
            .finish();
        let logical = PartialStructure::from_logical_slots([
            mink.slot(PartialIndex::Explicit(mu)),
            spin.slot(PartialIndex::open(0)),
            spin.slot(PartialIndex::open(1)),
        ]);
        let source = SymbolicTensor::checked_parts(metric * gamma(ends, nu), logical).unwrap();
        let result = gamma(ends, mu);
        // Both boundaries can retain the public order when encoded owners prove
        // that moving the explicit Lorentz port past AUTO axes is harmless.
        for finish in [
            SymbolicTensor::<PartialStructure>::with_checked_expression,
            SymbolicTensor::<PartialStructure>::with_rewritten_expression,
        ] {
            let accepted = finish(&source, result.clone()).unwrap();
            assert_eq!(accepted.expression, result);
            assert_eq!(
                accepted.structure.logical_slots(),
                source.structure.logical_slots()
            );
        }
        for changed in [
            AbstractIndex::Open {
                owner: owner + 1,
                axis: 0,
            },
            AbstractIndex::Open { owner, axis: 2 },
        ] {
            assert!(
                source
                    .with_rewritten_expression(gamma([changed, ends[1]], mu))
                    .is_err()
            );
            assert!(
                source
                    .with_checked_expression(gamma([changed, ends[1]], mu))
                    .is_err()
            );
        }
        let wrong_branch = gamma(ends, AbstractIndex::Normal(74815));
        assert!(
            source
                .with_rewritten_expression(gamma(ends, mu) + &wrong_branch)
                .is_err()
        );
        assert!(
            source
                .with_checked_expression(gamma(ends, mu) + wrong_branch)
                .is_err()
        );
        let reordered = PartialStructure::from_logical_slots([
            spin.slot(PartialIndex::open(0)),
            spin.slot(PartialIndex::open(1)),
            mink.slot(PartialIndex::Explicit(mu)),
        ]);
        assert!(!InterfaceInference::additive_interfaces_match(
            &source.structure,
            &reordered
        ));
        let anonymous = FunctionBuilder::new(spenso::tensor_symbol!("rewrite_anonymous_ports"))
            .add_arg(spin.to_symbolic([]))
            .add_arg(mink.slot::<AbstractIndex, _>(mu).to_atom())
            .finish();
        let anonymous = SymbolicTensor::new(
            anonymous,
            PartialStructure::from_logical_slots([
                mink.slot(PartialIndex::Explicit(mu)),
                spin.slot(PartialIndex::open(0)),
            ]),
        );
        assert!(
            anonymous
                .with_rewritten_expression(Atom::num(2) * &anonymous.expression)
                .is_err()
        );
    }

    #[test]
    fn encoded_rewrite_observation_rejects_callback_rank_loss_without_replay() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        crate::test_support::test_initialize();
        let mink = LibraryRep::from(Minkowski {}).new_rep(4);
        let spin = LibraryRep::from(Bispinor {}).new_rep(4);
        let [mu, nu] = [74821, 74823].map(|i| {
            mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(i))
                .to_atom()
        });
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let target = mu.clone();
        let head = spenso::tensor_symbol!(
            "auto_metric_callback_rank_loss",
            norm = move |node, out| {
                observed.fetch_add(1, Ordering::Relaxed);
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| argument == target.as_view())
                {
                    **out = Atom::one();
                }
            }
        );
        let owner = AbstractIndex::fresh_open_owner();
        let tensor = SymbolicTensor::<PartialStructure>::infer(
            FunctionBuilder::new(head)
                .add_args([0, 1].map(|axis| {
                    spin.slot::<AbstractIndex, _>(AbstractIndex::Open { owner, axis })
                        .to_atom()
                }))
                .add_arg(&nu)
                .finish(),
        )
        .unwrap();
        let metric = SymbolicTensor::<PartialStructure>::infer(
            FunctionBuilder::new(ETS.metric)
                .add_arg(&mu)
                .add_arg(&nu)
                .finish(),
        )
        .unwrap();
        let source = metric.multiply(&tensor).unwrap();
        let result = source
            .expression
            .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors());
        assert_eq!(result, Atom::one());
        let before = calls.load(Ordering::Relaxed);
        assert!(before > 0);
        assert!(source.with_rewritten_expression(result).is_err());
        assert_eq!(calls.load(Ordering::Relaxed), before);
    }

    #[test]
    fn terminal_trace_rewrites_validate_the_short_source_and_keep_logical_order() {
        crate::test_support::test_initialize();
        let spin = Bispinor {}.new_rep(4).to_symbolic([]);
        let spectator = symbolica::parse_lit!((trace_interface_x + trace_interface_y) ^ 3);
        for dimension in [
            Dimension::Concrete(4),
            Dimension::from(symbolica::symbol!("trace_interface_D")),
        ] {
            let minkowski = Minkowski {}.new_rep(dimension);
            let indices = (0..8)
                .map(|position| {
                    minkowski
                        .slot::<AbstractIndex, _>(if position < 4 {
                            AbstractIndex::Normal(73501 + position)
                        } else {
                            AbstractIndex::Dummy(73501 + position)
                        })
                        .to_atom()
                })
                .collect::<Vec<_>>();
            let vector = spenso::vector_symbol!("trace_interface_vector");
            let compact = FunctionBuilder::new(vector)
                .add_arg(minkowski.to_symbolic([]))
                .finish();
            let distinct_vectors = (0..8)
                .map(|position| {
                    FunctionBuilder::new(vector)
                        .add_arg(position)
                        .add_arg(minkowski.to_symbolic([]))
                        .finish()
                })
                .collect::<Vec<_>>();
            let words = [
                indices.clone(),
                distinct_vectors,
                vec![
                    indices[0].clone(),
                    compact.clone(),
                    indices[0].clone(),
                    compact.clone(),
                ],
                vec![compact.clone(), compact.clone(), compact.clone(), compact],
            ];
            for word in words {
                let ordinary =
                    shadowing::trace(&spin, word.iter().map(|index| crate::gamma!(index)));
                let mut expressions = vec![ordinary.clone(), &spectator * ordinary];
                if dimension == Dimension::Concrete(4) && word == indices {
                    let axial = shadowing::trace(
                        &spin,
                        std::iter::once(crate::gamma5!())
                            .chain(word.iter().map(|index| crate::gamma!(index))),
                    );
                    expressions.extend([axial.clone(), &spectator * axial]);
                }
                for expression in expressions {
                    let mut value = SymbolicTensor::<PartialStructure>::infer(expression).unwrap();
                    value.structure = PartialStructure::from_logical_slots(
                        value.structure.logical_slots().into_iter().rev(),
                    );
                    assert!(
                        !InterfaceInference::default()
                            .algebra_preserves_leaf_interfaces(value.expression.as_view())
                    );
                    assert!(
                        InterfaceInference::default().terminal_trace_preserves_interface(
                            &value.expression,
                            &value.structure
                        )
                    );
                    let expected = crate::tensor::SymbolicTensor::infer(
                        (value.expression).as_atom_view().to_owned(),
                    )
                    .unwrap()
                    .simplify_algebra(&crate::tensor::AlgebraSettings {
                        gamma: Some(crate::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(crate::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression();
                    assert_ne!(expected, value.expression);
                    if word.len() == 8 {
                        assert!(
                            expected.as_view().get_byte_size()
                                > value.expression.as_view().get_byte_size().saturating_mul(2)
                        );
                    }
                    INFERENCE_CALLS.with(|count| count.set(0));
                    SymbolicTensor::<PartialStructure>::validate_interface(
                        &value.expression,
                        &value.structure,
                    )
                    .unwrap();
                    let source_inference_calls = INFERENCE_CALLS.with(|count| count.get());
                    INFERENCE_CALLS.with(|count| count.set(0));
                    let result = value.with_rewritten_expression(expected.clone()).unwrap();
                    assert_eq!(result.expression, expected);
                    assert_eq!(result.structure, value.structure);
                    if word.len() == 8 {
                        assert_eq!(
                            INFERENCE_CALLS.with(|count| count.get()),
                            source_inference_calls,
                            "only the admitted source word needs interface inference"
                        );
                    }
                    SymbolicTensor::<PartialStructure>::validate_interface(
                        &result.expression,
                        &result.structure,
                    )
                    .unwrap();
                }
            }
        }
    }

    #[test]
    fn terminal_trace_interface_proof_rejects_unresolved_malformed_and_powered_words() {
        crate::test_support::test_initialize();
        let minkowski = Minkowski {}.new_rep(4);
        let spin = Bispinor {}.new_rep(4).to_symbolic([]);
        let [a, b] = [73521, 73523].map(|index| {
            minkowski
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let ordinary = shadowing::trace(&spin, [&a, &b].map(|index| crate::gamma!(index)));
        let structure = SymbolicTensor::<PartialStructure>::infer(ordinary.clone())
            .unwrap()
            .structure;
        let malformed_spin = shadowing::trace(
            Bispinor {}.new_rep(3).to_symbolic([]),
            [&a, &b].map(|index| crate::gamma!(index)),
        );
        let mixed_dimension = shadowing::trace(
            &spin,
            [
                crate::gamma!(&a),
                crate::gamma!(
                    Minkowski {}
                        .new_rep(6)
                        .slot::<AbstractIndex, _>(AbstractIndex::Normal(73523))
                        .to_atom()
                ),
            ],
        );
        let powered_factor = shadowing::trace(&spin, [crate::gamma!(&a).pow(2), crate::gamma!(&b)]);
        let chain = spenso::chain!(
            Bispinor {}.new_rep(4).slot::<AbstractIndex, _>(AbstractIndex::Normal(73525)).to_atom(),
            Bispinor {}.new_rep(4).slot::<AbstractIndex, _>(AbstractIndex::Normal(73527)).to_atom();
            [crate::gamma!(&a)]);
        let unresolved = shadowing::trace(
            &spin,
            [crate::gamma!(minkowski.to_symbolic([])), crate::gamma!(&b)],
        );
        let open_index = shadowing::trace(
            &spin,
            [
                crate::gamma!(
                    minkowski
                        .slot::<AbstractIndex, _>(AbstractIndex::Open {
                            owner: 73529,
                            axis: 0
                        })
                        .to_atom()
                ),
                crate::gamma!(&b),
            ],
        );
        for expression in [
            malformed_spin,
            mixed_dimension,
            powered_factor,
            chain,
            unresolved,
            open_index,
            ordinary.pow(2),
        ] {
            assert!(
                !InterfaceInference::default()
                    .terminal_trace_preserves_interface(&expression, &structure),
                "{expression}"
            );
        }
        let nested = shadowing::trace(&spin, std::iter::empty::<Atom>());
        let vector =
            FunctionBuilder::new(spenso::vector_symbol!("trace_interface_nested_metadata"))
                .add_arg(nested)
                .add_arg(minkowski.to_symbolic([]))
                .finish();
        let nested_metadata =
            shadowing::trace(&spin, [&vector, &b].map(|index| crate::gamma!(index)));
        assert!(
            DiracSimplifier::terminal_trace_interface_inputs(nested_metadata.as_view()).is_none()
        );
        assert!(
            !InterfaceInference::default()
                .terminal_trace_preserves_interface(&nested_metadata, &structure)
        );
        let cyclic_metadata =
            FunctionBuilder::new(spenso::vector_symbol!("trace_interface_cyclic_metadata"))
                .add_arg(shadowing::cyclic([Atom::var(symbolica::symbol!(
                    "trace_interface_metadata"
                ))]))
                .add_arg(minkowski.to_symbolic([]))
                .finish();
        let cyclic_metadata = shadowing::trace(
            &spin,
            [&cyclic_metadata, &b].map(|index| crate::gamma!(index)),
        );
        assert!(
            !InterfaceInference::default()
                .terminal_trace_preserves_interface(&cyclic_metadata, &structure)
        );
        let symmetric = FunctionBuilder::new(
            symbolica::symbol!("trace_interface_symmetric_vector"; Symmetric;
                tags = [&SPENSO_TAG.tensor, &SPENSO_TAG.rank1]),
        )
        .add_arg(7)
        .add_arg(minkowski.to_symbolic([]))
        .finish();
        let symmetric = shadowing::trace(&spin, [&symmetric, &b].map(|index| crate::gamma!(index)));
        assert!(
            !InterfaceInference::default()
                .terminal_trace_preserves_interface(&symmetric, &structure)
        );
        let wrong_structure = PartialStructure::from_logical_slots([]);
        assert!(
            !InterfaceInference::default().terminal_trace_preserves_interface(
                &shadowing::trace(&spin, [&a, &b].map(|index| crate::gamma!(index))),
                &wrong_structure
            )
        );
    }

    #[test]
    fn terminal_trace_callback_rank_loss_keeps_output_validation_without_replay() {
        use std::sync::{Arc, Mutex};

        crate::test_support::test_initialize();
        let scalar = Atom::add_many((0..64).map(|index| {
            Atom::var(symbolica::symbol!(format!(
                "trace_interface_callback_scalar_{index}"
            )))
        }));
        let callback_scalar = scalar.clone();
        let calls = Arc::new(Mutex::new(Vec::new()));
        let recorded = Arc::clone(&calls);
        let vector = spenso::vector_symbol!(
            "trace_interface_callback_vector",
            norm = move |node, out| {
                recorded.lock().unwrap().push(node.to_owned());
                if let AtomView::Fun(function) = node
                    && let Some(AtomView::Fun(slot)) = function.iter().last()
                    && slot.get_nargs() == 2
                {
                    **out = callback_scalar.clone();
                }
            }
        );
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(73531);
        let explicit = minkowski.slot::<AbstractIndex, _>(index).to_atom();
        let compact = FunctionBuilder::new(vector)
            .add_arg(minkowski.to_symbolic([]))
            .finish();
        let source = shadowing::trace(
            Bispinor {}.new_rep(4).to_symbolic([]),
            [&explicit, &compact].map(|index| crate::gamma!(index)),
        );
        let value =
            SymbolicTensor::<PartialStructure>::new(source, explicit_interface(minkowski, index));
        calls.lock().unwrap().clear();
        let settings = crate::dirac::GammaSimplifySettings::default();
        let rewritten = crate::dirac::DiracSimplifier::new(&settings)
            .evaluate_terminal_trace::<false>(value.expression.as_view())
            .map(|(expression, _)| expression)
            .unwrap();
        assert_eq!(rewritten, Atom::num(4) * scalar);
        assert!(
            rewritten.as_view().get_byte_size()
                > value.expression.as_view().get_byte_size().saturating_mul(2)
        );
        let before_validation = calls.lock().unwrap().clone();
        assert!(!before_validation.is_empty());
        assert!(value.with_rewritten_expression(rewritten).is_err());
        assert_eq!(*calls.lock().unwrap(), before_validation);
        assert!(
            value
                .simplify_algebra(&crate::tensor::AlgebraSettings {
                    gamma: Some(settings),
                    epsilon: settings.output == crate::dirac::GammaOutput::Reduced,
                    ..Default::default()
                })
                .is_err()
        );
    }

    #[test]
    fn proven_algebra_metric_and_zero_results_retain_interfaces_without_reinference() {
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let [a, b] = [72011, 72013].map(|index| {
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let tensor = spenso::tensor_symbol!("shared_reuse_tensor");
        let vector = |slot: &Atom| FunctionBuilder::new(tensor).add_arg(slot).finish();
        let metric = FunctionBuilder::new(ETS.metric)
            .add_arg(&a)
            .add_arg(&b)
            .finish();
        let original = SymbolicTensor::<PartialStructure>::infer(metric * vector(&a)).unwrap();
        let rewritten = original
            .expression
            .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors());
        INFERENCE_CALLS.with(|count| count.set(0));
        let result = original
            .with_rewritten_expression(rewritten.clone())
            .unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(result.expression, vector(&b));
        assert_eq!(
            result.structure.logical_slots(),
            original.structure.logical_slots()
        );

        let x = Atom::var(symbolica::symbol!("shared_reuse_x"));
        let y = Atom::var(symbolica::symbol!("shared_reuse_y"));
        let algebra = SymbolicTensor::<PartialStructure>::infer((x + y) * vector(&a)).unwrap();
        let expanded = algebra.expression.expand();
        assert_ne!(expanded, algebra.expression);
        INFERENCE_CALLS.with(|count| count.set(0));
        let expanded = algebra.with_algebra_result(expanded).unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(
            expanded.structure.logical_slots(),
            algebra.structure.logical_slots()
        );

        let unresolved = SymbolicTensor::<PartialStructure>::new(
            FunctionBuilder::new(tensor)
                .add_arg(representation.to_symbolic([]))
                .finish(),
            PartialStructure::from_logical_slots([representation.slot(PartialIndex::open(0))]),
        );
        INFERENCE_CALLS.with(|count| count.set(0));
        for result in [
            unresolved.with_algebra_result(Atom::Zero).unwrap(),
            unresolved.with_rewritten_expression(Atom::Zero).unwrap(),
            unresolved
                .with_rewritten_expression(unresolved.expression.clone())
                .unwrap(),
        ] {
            assert_eq!(
                result.structure.logical_slots(),
                unresolved.structure.logical_slots()
            );
        }
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
    }

    #[test]
    fn unchanged_results_preserve_layout_dispatch_flags_and_callback_state() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = spenso::tensor_symbol!(
            "unchanged_result_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let ports = [
            ExtendibleReps::MINKOWSKI
                .new_rep(Dimension::Concrete(4))
                .slot(PartialIndex::Explicit(AbstractIndex::Normal(72017))),
            ExtendibleReps::EUCLIDEAN
                .new_rep(Dimension::Concrete(3))
                .slot(PartialIndex::open(0)),
        ];
        let expression = FunctionBuilder::new(head)
            .add_arg(17)
            .add_args(ports.map(composition::port_atom))
            .finish();
        for expression in [expression, Atom::Zero] {
            for (is_metric, is_composite) in
                [(false, false), (false, true), (true, false), (true, true)]
            {
                let value = SymbolicTensor {
                    proofs: Default::default(),
                    expression: expression.clone(),
                    structure: PartialStructure::from_logical_slots(ports),
                    is_metric,
                    is_composite,
                };
                for finish in [
                    SymbolicTensor::<PartialStructure>::with_checked_expression,
                    SymbolicTensor::<PartialStructure>::with_algebra_result,
                    SymbolicTensor::<PartialStructure>::with_rewritten_expression,
                    |source: &SymbolicTensor<PartialStructure>, result: Atom| {
                        source
                            .with_transformed_expression(result)
                            .map(|(value, contracted)| {
                                assert!(!contracted);
                                value
                            })
                    },
                ] {
                    calls.store(0, Ordering::Relaxed);
                    INFERENCE_CALLS.with(|count| count.set(0));
                    let result = finish(&value, value.expression.clone()).unwrap();
                    assert_eq!(result, value);
                    assert_eq!(calls.load(Ordering::Relaxed), 0);
                    assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
                }
            }
        }
    }

    #[test]
    fn arbitrary_transform_reports_raw_contractions_without_losing_typed_zero() {
        crate::test_support::test_initialize();
        let x = Atom::var(symbolica::symbol!("transform_policy_x"));
        let scalar = SymbolicTensor::checked_parts(
            &x + Atom::one(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        let slot = ExtendibleReps::EUCLIDEAN
            .new_rep(Dimension::Concrete(3))
            .slot(PartialIndex::Explicit(AbstractIndex::Normal(73201)));
        let head = spenso::tensor_symbol!("transform_policy_tensor");
        let diagonal = FunctionBuilder::new(head)
            .add_arg(composition::port_atom(slot))
            .add_arg(composition::port_atom(slot))
            .finish();
        let (value, contracted) = scalar.with_transformed_expression(diagonal).unwrap();
        assert_eq!(value.rank(), scalar.rank());
        assert!(
            contracted,
            "a data descriptor must be discarded even at equal final rank"
        );
        let (value, contracted) = scalar
            .with_transformed_expression(&x + Atom::num(2))
            .unwrap();
        assert_eq!(value.rank(), 0);
        assert!(!contracted);

        let tensor = SymbolicTensor::checked_parts(
            FunctionBuilder::new(head)
                .add_arg(composition::port_atom(slot))
                .finish(),
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        let (zero, contracted) = tensor.with_transformed_expression(Atom::Zero).unwrap();
        assert_eq!(zero.structure, tensor.structure);
        assert!(zero.expression.is_zero());
        assert!(!contracted);
        assert!(tensor.with_transformed_expression(Atom::one()).is_err());
    }

    #[test]
    fn reused_reusable_interfaces_preserve_interface_and_multiplicity_validation() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let [a, b, c] = [71, 73, 79].map(|index| {
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let metric = |left: &Atom, right: &Atom| {
            FunctionBuilder::new(ETS.metric)
                .add_arg(left)
                .add_arg(right)
                .finish()
        };
        let ab = metric(&a, &b);
        let ac = metric(&a, &c);
        let mut inference = InterfaceInference::default();
        let expected = inference.infer(&ab).unwrap();
        assert_eq!(
            inference.infer(&ab).unwrap().logical_slots(),
            expected.logical_slots()
        );
        assert!(
            inference
                .reusable_interfaces
                .contains_key(ab.as_view().get_data())
        );

        let contracted = inference.infer(&(ab.as_ref() * ac.as_ref())).unwrap();
        assert_eq!(contracted.canonical().order(), 2);
        for invalid in [
            ab.as_ref() + ac.as_ref(),
            ab.as_ref() + Atom::num(1),
            ab.as_ref().pow(Atom::num(3)),
        ] {
            assert!(inference.infer(&invalid).is_err());
        }

        // A leaf's own repeated slots must remain visible to enclosing products.
        let diagonal = FunctionBuilder::new(ETS.flat)
            .add_arg(&a)
            .add_arg(&a)
            .finish();
        assert_eq!(inference.infer(&diagonal).unwrap().canonical().order(), 2);
        let vector = FunctionBuilder::new(spenso::vector_symbol!("inference_reuse_vector"))
            .add_arg(&a)
            .finish();
        assert!(inference.infer(&(diagonal * vector)).is_err());

        let flat = FunctionBuilder::new(ETS.flat)
            .add_arg(&a)
            .add_arg(&b)
            .finish();
        let sum = ab.as_ref() * ac.as_ref() + flat * ac.as_ref();
        let actual = InterfaceInference::default()
            .infer_validated(sum.as_view())
            .unwrap();
        assert!(InterfaceInference::additive_interfaces_match(
            &contracted,
            &actual
        ));
    }

    #[test]
    fn interface_reuse_excludes_unresolved_builtin_ports() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let compact = representation.to_symbolic([]);
        let implicit = FunctionBuilder::new(ETS.metric)
            .add_arg(&compact)
            .add_arg(&compact)
            .finish();
        let materialized = FunctionBuilder::new(ETS.metric)
            .add_args((0..2).map(|axis| {
                representation
                    .slot::<AbstractIndex, _>(AbstractIndex::Open { owner: 81, axis })
                    .to_atom()
            }))
            .finish();
        let mut inference = InterfaceInference::default();
        for (atom, rank) in [(implicit, 2), (materialized, 2)] {
            for _ in 0..2 {
                let interface = inference.infer(&atom).unwrap();
                assert_eq!(interface.open_positions(), (0..rank).collect::<Vec<_>>());
                assert!(inference.reusable_interfaces.is_empty());
            }
        }
    }

    #[test]
    fn direct_leaf_inference_preserves_open_occurrences_and_logical_order() {
        let euclidean = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let leaf = FunctionBuilder::new(spenso::tensor_symbol!("direct_open_leaf"))
            .add_arg(7)
            .add_arg(minkowski.to_symbolic([]))
            .add_arg(euclidean.to_symbolic([]))
            .finish();
        let mut inference = InterfaceInference::default();
        let interface = inference.infer_validated(leaf.as_view()).unwrap();
        assert_eq!(
            interface
                .logical_slots()
                .iter()
                .map(IsAbstractSlot::rep)
                .collect::<Vec<_>>(),
            vec![minkowski, euclidean],
        );
        assert!(
            inference
                .reusable_interfaces
                .contains_key(leaf.as_view().get_data())
        );
        let repeated = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&leaf)
            .add_arg(&leaf)
            .finish();
        let interface = inference.infer_validated(repeated.as_view()).unwrap();
        assert_eq!(interface.open_positions(), vec![0, 1, 2, 3]);
        assert_eq!(
            interface
                .logical_slots()
                .into_iter()
                .map(|slot| slot.aind)
                .collect::<Vec<_>>(),
            (0..4).map(PartialIndex::open).collect::<Vec<_>>(),
        );
        let incompatible = FunctionBuilder::new(spenso::tensor_symbol!("direct_other_leaf"))
            .add_arg(euclidean.to_symbolic([]))
            .add_arg(minkowski.to_symbolic([]))
            .finish();
        assert!(
            inference
                .infer_validated((&leaf + incompatible).as_view())
                .is_err()
        );

        let p = FunctionBuilder::new(spenso::vector_symbol!("direct_compact_p"))
            .add_arg(minkowski.to_symbolic([]))
            .finish();
        let q = FunctionBuilder::new(spenso::vector_symbol!("direct_compact_q"))
            .add_arg(minkowski.to_symbolic([]))
            .finish();
        assert!(
            inference
                .infer_validated(ETS.metric(p, q).as_view())
                .unwrap()
                .canonical()
                .is_scalar()
        );
    }

    #[test]
    fn direct_leaf_inference_retains_materialization_callback_semantics() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let callback = spenso::tensor_symbol!(
            "materialized_leaf_callback",
            norm = |node, output| {
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| {
                        Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok()
                    })
                {
                    **output = Atom::Zero;
                }
            }
        );
        let leaf = FunctionBuilder::new(callback)
            .add_arg(representation.to_symbolic([]))
            .finish();
        assert!(matches!(leaf.as_view(), AtomView::Fun(_)));
        let mut inference = InterfaceInference::default();
        assert!(
            inference
                .infer_validated(leaf.as_view())
                .unwrap()
                .canonical()
                .is_scalar()
        );
        assert!(inference.reusable_interfaces.is_empty());
        let value = SymbolicTensor::<PartialStructure>::infer(leaf).unwrap();
        assert!(value.is_scalar());
        assert!(value.proofs.validated.get().is_none());
        assert!(value.proofs.rewrite.get().is_none());
        // Materialization erased a port which still exists in the stored leaf.
        // Constructor success must not turn that into an observation certificate.
        assert!(!value.established_interface_is_valid());
    }

    #[test]
    fn repeated_scalar_dot_inference_preserves_external_ports_and_errors() {
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let p = FunctionBuilder::new(spenso::vector_symbol!("cached_dot_p"))
            .add_arg(representation.to_symbolic([]))
            .finish();
        let q = FunctionBuilder::new(spenso::vector_symbol!("cached_dot_q"))
            .add_arg(representation.to_symbolic([]))
            .finish();
        let incompatible = FunctionBuilder::new(spenso::vector_symbol!("cached_dot_q"))
            .add_arg(ExtendibleReps::EUCLIDEAN.new_rep(4).to_symbolic([]))
            .finish();
        let mut inference = InterfaceInference::default();
        for head in [SPENSO_TAG.dot, ETS.metric] {
            let dot = FunctionBuilder::new(head).add_arg(&p).add_arg(&q).finish();
            for _ in 0..2 {
                assert!(
                    inference
                        .infer_validated(dot.as_view())
                        .unwrap()
                        .canonical()
                        .is_scalar()
                );
            }
            assert!(
                inference
                    .reusable_interfaces
                    .contains_key(dot.as_view().get_data())
            );
            let external = inference.infer_validated((&dot * &p).as_view()).unwrap();
            assert_eq!(
                external.logical_slots(),
                vec![representation.slot(PartialIndex::open(0))]
            );

            let invalid = FunctionBuilder::new(head)
                .add_arg(&p)
                .add_arg(&incompatible)
                .finish();
            assert!(inference.infer_validated(invalid.as_view()).is_err());
            assert!(
                !inference
                    .reusable_interfaces
                    .contains_key(invalid.as_view().get_data())
            );
        }
    }

    #[test]
    fn scalar_dot_inference_retains_operand_materialization_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let callback = spenso::tensor_symbol!(
            "cached_dot_materialization_callback",
            norm = move |node, _| {
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| {
                        Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok()
                    })
                {
                    observed.fetch_add(1, Ordering::Relaxed);
                }
            }
        );
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let p = FunctionBuilder::new(callback)
            .add_arg(representation.to_symbolic([]))
            .finish();
        let q = FunctionBuilder::new(spenso::vector_symbol!("cached_dot_plain_operand"))
            .add_arg(representation.to_symbolic([]))
            .finish();
        let dot = FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(p)
            .add_arg(q)
            .finish();
        let mut inference = InterfaceInference::default();
        calls.store(0, Ordering::Relaxed);
        for _ in 0..2 {
            let previous = calls.load(Ordering::Relaxed);
            assert!(
                inference
                    .infer_validated(dot.as_view())
                    .unwrap()
                    .canonical()
                    .is_scalar()
            );
            assert!(calls.load(Ordering::Relaxed) > previous);
            assert!(
                !inference
                    .reusable_interfaces
                    .contains_key(dot.as_view().get_data())
            );
        }
        let previous = calls.load(Ordering::Relaxed);
        SymbolicTensor::<PartialStructure>::validate_interface(
            &dot,
            &PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        assert_eq!(calls.load(Ordering::Relaxed), previous);
    }

    #[test]
    fn result_observation_keeps_encoded_ports_without_replaying_constructor_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let callback = spenso::tensor_symbol!(
            "observed_result_materialization_changes_rank",
            norm = move |node, output| {
                observed.fetch_add(1, Ordering::Relaxed);
                if let AtomView::Fun(function) = node
                    && function.iter().last().is_some_and(|argument| {
                        Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok()
                    })
                {
                    **output = Atom::Zero;
                }
            }
        );
        let representation = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let metadata = FunctionBuilder::new(symbolica::symbol!(
            "observed_result_scalar_metadata"; Scalar
        ))
        .add_arg(representation.to_symbolic([]))
        .finish();
        let structure =
            PartialStructure::from_logical_slots([representation.slot(PartialIndex::open(0))]);
        for arguments in [vec![], vec![metadata]] {
            let atom = FunctionBuilder::new(callback)
                .add_args(arguments)
                .add_arg(representation.to_symbolic([]))
                .finish();
            calls.store(0, Ordering::Relaxed);
            let inferred = InterfaceInference::default()
                .infer_validated(atom.as_view())
                .unwrap();
            assert!(inferred.canonical().is_scalar());
            assert!(calls.load(Ordering::Relaxed) > 0);

            calls.store(0, Ordering::Relaxed);
            SymbolicTensor::<PartialStructure>::validate_interface(&atom, &structure).unwrap();
            assert_eq!(calls.load(Ordering::Relaxed), 0);

            let x = Atom::var(symbolica::symbol!("observed_result_x"));
            let y = Atom::var(symbolica::symbol!("observed_result_y"));
            let value =
                SymbolicTensor::<PartialStructure>::new((&x + &y) * &atom, structure.clone());
            let expanded = value.expression.expand();
            calls.store(0, Ordering::Relaxed);
            for finish in [
                SymbolicTensor::<PartialStructure>::with_checked_expression,
                SymbolicTensor::<PartialStructure>::with_algebra_result,
            ] {
                let result = finish(&value, expanded.clone()).unwrap();
                assert_eq!(result.expression, expanded);
                assert_eq!(result.structure, structure);
                assert_eq!(calls.load(Ordering::Relaxed), 0);
            }
        }
        // Actual rank loss is still rejected; only zero may retain a typed interface.
        assert!(
            SymbolicTensor::<PartialStructure>::validate_interface(&Atom::one(), &structure)
                .is_err()
        );
        SymbolicTensor::<PartialStructure>::validate_interface(&Atom::Zero, &structure).unwrap();
    }

    #[test]
    fn tensor_power_lowering_preserves_normalizer_calls_on_unchanged_functions() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = symbolica::symbol!(
            "power_lowering_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let atom = FunctionBuilder::new(head).add_arg(3).finish();
        calls.store(0, Ordering::Relaxed);
        assert!(
            InterfaceInference::lower_tensor_powers(atom.as_view())
                .unwrap()
                .is_none()
        );
        assert!(calls.load(Ordering::Relaxed) > 0);
    }

    #[test]
    fn recursive_merging_rejects_three_compatible_explicit_ports() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(11);
        let interfaces = vec![
            explicit_interface(representation, index),
            explicit_interface(representation, index),
            explicit_interface(representation, index),
        ];

        assert!(InterfaceInference::merge_explicit_interface_sequence(&interfaces).is_err());
    }

    #[test]
    fn recursive_merging_contracts_one_explicit_pair() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(13);
        let interfaces = vec![
            explicit_interface(representation, index),
            explicit_interface(representation, index),
        ];

        assert!(
            InterfaceInference::merge_explicit_interface_sequence(&interfaces)
                .unwrap()
                .canonical()
                .is_scalar()
        );
    }

    #[test]
    fn recursive_merging_normalizes_explicit_indices_within_one_interface() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(15);
        let pair = PartialStructure::from_logical_slots([
            representation.slot(PartialIndex::Explicit(index)),
            representation.slot(PartialIndex::Explicit(index)),
        ]);
        let triple = PartialStructure::from_logical_slots([
            representation.slot(PartialIndex::Explicit(index)),
            representation.slot(PartialIndex::Explicit(index)),
            representation.slot(PartialIndex::Explicit(index)),
        ]);

        assert!(
            InterfaceInference::merge_explicit_interface_sequence(&[pair])
                .unwrap()
                .canonical()
                .is_scalar()
        );
        assert!(InterfaceInference::merge_explicit_interface_sequence(&[triple]).is_err());
    }

    #[test]
    fn additive_reinference_compares_canonical_scalar_interfaces() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let diagonal = |name: &str, index| {
            let slot = representation.slot::<AbstractIndex, _>(index).to_atom();
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                .add_arg(&slot)
                .add_arg(&slot)
                .finish()
        };
        let left = diagonal("additive_scalar_left", AbstractIndex::Normal(21));
        let right = diagonal("additive_scalar_right", AbstractIndex::Normal(23));

        assert!(
            InterfaceInference::default()
                .infer(&(left.as_ref() + Atom::num(1)))
                .unwrap()
                .canonical()
                .is_scalar()
        );
        assert!(
            InterfaceInference::default()
                .infer(&(left + right))
                .unwrap()
                .canonical()
                .is_scalar()
        );
    }

    #[test]
    fn powers_reject_more_than_two_explicit_index_occurrences() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(17);
        let tensor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("powered_explicit_index"))
            .add_arg(representation.slot::<AbstractIndex, _>(index).to_atom())
            .finish();

        assert!(
            InterfaceInference::default()
                .infer(&tensor.as_ref().pow(Atom::num(2)))
                .unwrap()
                .canonical()
                .is_scalar()
        );
        assert!(
            InterfaceInference::default()
                .infer(&tensor.as_ref().pow(Atom::num(3)))
                .is_err()
        );
    }

    #[test]
    fn powers_count_repeated_explicit_indices_in_the_base() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(19);
        let slot = representation.slot::<AbstractIndex, _>(index).to_atom();
        let tensor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("powered_repeated_index"))
            .add_arg(&slot)
            .add_arg(&slot)
            .finish();

        assert!(
            InterfaceInference::default()
                .infer(&tensor.as_ref().pow(Atom::num(2)))
                .is_err()
        );
    }

    #[test]
    fn open_ports_retain_power_parity_semantics() {
        let representation = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let tensor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("powered_open_index"))
            .add_arg(representation.to_symbolic([]))
            .finish();

        assert!(
            InterfaceInference::default()
                .infer(&tensor.as_ref().pow(Atom::num(2)))
                .unwrap()
                .canonical()
                .is_scalar()
        );
        assert_eq!(
            InterfaceInference::default()
                .infer(&tensor.as_ref().pow(Atom::num(3)))
                .unwrap()
                .canonical()
                .order(),
            1
        );
    }

    #[test]
    fn leaf_slots_follow_syntactic_argument_order() {
        let euclidean = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4));
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let atom = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(
                euclidean
                    .slot::<AbstractIndex, _>(AbstractIndex::Normal(17))
                    .to_atom(),
            )
            .add_arg(
                minkowski
                    .slot::<AbstractIndex, _>(AbstractIndex::Normal(19))
                    .to_atom(),
            )
            .finish();

        let inferred = atom
            .as_view()
            .infer_structure::<OrderedStructure<LibraryRep, AbstractIndex>>()
            .unwrap();
        assert_eq!(
            inferred
                .layout()
                .canonical_to_logical(&inferred.canonical().external_structure())
                .into_iter()
                .map(|slot| slot.rep())
                .collect::<Vec<_>>(),
            vec![euclidean, minkowski]
        );
    }
    #[test]
    fn typed_power_preserves_zero_and_unresolved_interfaces() {
        let rep = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let p = spenso::vector_symbol!("typed_power_boundary::p");
        let scalar = |atom| {
            SymbolicTensor::checked_parts(atom, PartialStructure::from_logical_slots([])).unwrap()
        };
        let explicit = SymbolicTensor::<PartialStructure>::infer(
            FunctionBuilder::new(p)
                .add_arg(
                    rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(83117))
                        .to_atom(),
                )
                .finish(),
        )
        .unwrap();
        let two = scalar(Atom::num(2));
        let three = scalar(Atom::num(3));
        let squared = explicit.pow(&two).unwrap();
        assert!(squared.is_scalar());
        assert_eq!(squared.expression, explicit.expression.pow(2));
        assert!(explicit.pow(&three).is_err());
        assert!(explicit.pow(&scalar(Atom::num(-1))).is_err());
        assert!(explicit.pow(&scalar(Atom::num((1, 2)))).is_err());
        assert!(explicit.pow(&explicit).is_err());
        assert_eq!(explicit.pow(&scalar(Atom::one())).unwrap(), explicit);
        assert!(explicit.pow(&scalar(Atom::Zero)).unwrap().is_scalar());

        let zero = SymbolicTensor::checked_parts(Atom::Zero, explicit.structure.clone()).unwrap();
        let squared_zero = zero.pow(&two).unwrap();
        assert!(squared_zero.is_zero());
        assert!(squared_zero.is_scalar());
        assert!(zero.pow(&three).is_err());
        let open = SymbolicTensor::<PartialStructure>::infer(
            FunctionBuilder::new(p)
                .add_arg(rep.to_symbolic([]))
                .finish(),
        )
        .unwrap();
        for (power, rank) in [(2, 0), (3, 1)] {
            let result = open.pow(&scalar(Atom::num(power))).unwrap();
            assert_eq!(result.rank(), rank);
            SymbolicTensor::validate_atom(&result.expression).unwrap();
            SymbolicTensor::validate_interface(&result.expression, &result.structure).unwrap();
        }
        let open_zero = SymbolicTensor::checked_parts(Atom::Zero, open.structure.clone()).unwrap();
        let result = open_zero.pow(&three).unwrap();
        assert!(result.is_zero());
        assert_eq!(
            result.structure.logical_slots(),
            open.structure.logical_slots()
        );

        let x = Atom::var(symbolica::symbol!("typed_power_boundary::x"));
        let base = scalar(&x + 1);
        for exponent in [Atom::num(-1), Atom::num((1, 2)), x] {
            assert_eq!(
                base.pow(&scalar(exponent.clone())).unwrap().expression,
                base.expression.pow(&exponent)
            );
        }
    }

    #[test]
    fn typed_division_keeps_scalar_contractions_scoped() {
        crate::test_support::test_initialize();
        let rep = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slot = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(83117))
            .to_atom();
        let p = FunctionBuilder::new(spenso::vector_symbol!("typed_division_p"))
            .add_arg(&slot)
            .finish();
        let q = FunctionBuilder::new(spenso::vector_symbol!("typed_division_q"))
            .add_arg(&slot)
            .finish();
        let denominator = SymbolicTensor::<PartialStructure>::infer(&p * &q)
            .unwrap()
            .finish_parts()
            .unwrap();
        assert!(denominator.is_scalar());
        let numerator = SymbolicTensor::<PartialStructure>::infer(p).unwrap();
        let result = numerator.divide(&denominator).unwrap();
        assert_eq!(
            result.structure.logical_slots(),
            numerator.structure.logical_slots()
        );
        SymbolicTensor::validate_interface(&result.expression, &result.structure).unwrap();
        SymbolicTensor::validate_atom(&result.expression).unwrap();
        let expected =
            &numerator.expression * spenso::bracket!(denominator.expression.clone()).pow(-1);
        assert_eq!(result.expression, expected);
        assert!(denominator.divide(&numerator).is_err());
    }

    #[test]
    fn tensor_value_equality_uses_logical_ports_and_ignores_cached_facts() {
        use std::hash::{DefaultHasher, Hasher};
        let rep = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let slots = [83121, 83123]
            .map(|index| rep.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let atom = FunctionBuilder::new(spenso::tensor_symbol!("tensor_value_boundary"))
            .add_args(slots.map(composition::port_atom))
            .finish();
        let value = SymbolicTensor::new(atom.clone(), PartialStructure::from_logical_slots(slots));
        let mut same = value.clone();
        same.is_metric = !value.is_metric;
        same.is_composite = !value.is_composite;
        assert!(same.rewrites_preserve_interface());
        assert!(value.same_value(&same));
        let hash = |tensor: &SymbolicTensor<PartialStructure>| {
            let mut state = DefaultHasher::new();
            tensor.hash_value(&mut state);
            state.finish()
        };
        assert_eq!(hash(&value), hash(&same));
        let reversed = SymbolicTensor::new(
            atom,
            PartialStructure::from_logical_slots(slots.into_iter().rev()),
        );
        assert!(!value.same_value(&reversed));
        let scalar_zero = SymbolicTensor::new(Atom::Zero, PartialStructure::from_logical_slots([]));
        let tensor_zero = SymbolicTensor::new(Atom::Zero, value.structure.clone());
        assert!(scalar_zero.is_zero() && tensor_zero.is_zero());
        assert!(!scalar_zero.same_value(&tensor_zero));
    }

    #[test]
    fn finishing_inferred_carrier_retains_its_validation() {
        let rep = ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(3));
        let source = SymbolicTensor::<PartialStructure>::infer(
            FunctionBuilder::new(spenso::tensor_symbol!("finished_proof_boundary"))
                .add_arg(
                    rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(83131))
                        .to_atom(),
                )
                .finish(),
        )
        .unwrap();
        assert_eq!(source.proofs.validated.get(), Some(&true));
        INFERENCE_CALLS.with(|count| count.set(0));
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        let result = source.clone().finish_parts().unwrap();
        assert!(result.same_value(&source));
        assert!(result.rewrites_preserve_interface());
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        let detached = SymbolicTensor::from_normalized_parts(
            result.expression,
            PartialStructure::from_logical_slots([]),
        )
        .finish_parts()
        .unwrap();
        assert!(detached.proofs.validated.get().is_none());
        assert!(!detached.rewrites_preserve_interface());
    }
    #[test]
    fn canonical_rank_one_components_have_scalar_interfaces() {
        crate::test_support::test_initialize();
        let vector = spenso::vector_symbol!("typed_component::vector");
        let metadata = Atom::var(symbolica::symbol!("typed_component::edge"));
        for marker in [AIND_SYMBOLS.cind, AIND_SYMBOLS.find] {
            let component = FunctionBuilder::new(vector)
                .add_arg(&metadata)
                .add_arg(symbolica::function!(marker, 0))
                .finish();
            let typed = SymbolicTensor::infer(component.clone()).unwrap();
            assert!(typed.structure().canonical().is_scalar());
            assert_eq!(typed.expression(), &component);
            let factored = (Atom::one() + &metadata) * &component;
            let typed = SymbolicTensor::infer(factored.clone()).unwrap();
            assert!(typed.structure().canonical().is_scalar());
            assert_eq!(typed.expression(), &factored);
        }
    }

    #[test]
    fn delta_component_selector_is_metadata_and_contracts_with_minkowski_signs() {
        crate::test_support::test_initialize();
        let vector = spenso::vector_symbol!("typed_component::delta_momentum");
        let slot = ExtendibleReps::MINKOWSKI
            .new_rep(Dimension::Concrete(4))
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(881924))
            .to_atom();
        for component in 0..4 {
            let selector = symbolica::function!(AIND_SYMBOLS.cind, component);
            let delta = symbolica::function!(ETS.delta, &selector, &slot);
            let typed = SymbolicTensor::infer(delta.clone()).unwrap();
            assert_eq!(typed.structure().canonical().order(), 1);
            assert_eq!(typed.expression(), &delta);
            let contracted = SymbolicTensor::infer(delta * symbolica::function!(vector, &slot))
                .unwrap()
                .contract(Default::default())
                .unwrap()
                .expand_dots()
                .unwrap();
            let sign = if component == 0 { 1 } else { -1 };
            assert_eq!(
                contracted.expression(),
                &(Atom::num(sign) * symbolica::function!(vector, selector))
            );
        }
        let invalid =
            symbolica::function!(ETS.delta, symbolica::function!(AIND_SYMBOLS.cind, -1), slot);
        assert!(SymbolicTensor::infer(invalid).is_err());
    }

    #[test]
    fn nested_fixed_vectors_are_admitted_before_scalar_powers_and_scopes() {
        crate::test_support::test_initialize();
        let momentum = spenso::vector_symbol!("nested_admission::p");
        let metadata = symbolica::function!(
            symbolica::symbol!("nested_admission::provenance"; Scalar),
            6,
            -symbolica::function!(symbolica::symbol!("nested_admission::source"), 2)
        );
        let dimension = Atom::var(symbolica::symbol!("nested_admission::d"));
        let x = Atom::var(symbolica::symbol!("nested_admission::x"; Scalar));
        let y = Atom::var(symbolica::symbol!("nested_admission::y"; Scalar));
        let spectator = (&x + &y).pow(9)
            * symbolica::function!(
                symbolica::symbol!("nested_admission::opaque"; Scalar),
                (&x - &y).pow(11)
            )
            / (&x + Atom::num(3));
        for dimension in [dimension, Atom::num(4)] {
            let rep = Minkowski {}.new_rep(Dimension::try_from(dimension.as_view()).unwrap());
            let compact = rep.to_symbolic([]);
            let slot = rep
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(881925))
                .to_atom();
            let vector = symbolica::function!(momentum, &metadata, &compact);
            let generic = symbolica::function!(momentum, &metadata, &vector);
            assert_eq!(
                SymbolicTensor::infer(generic)
                    .unwrap()
                    .to_dots()
                    .unwrap()
                    .expression(),
                &spenso::dot!(&vector, &vector)
            );
            for component in 0..4 {
                let coordinate = symbolica::function!(AIND_SYMBOLS.cind, component);
                let nested = symbolica::function!(ETS.delta, &coordinate, &vector);
                let expected = spenso::dot!(
                    symbolica::function!(ETS.delta, &coordinate, &compact),
                    &vector
                );
                let admitted = SymbolicTensor::infer(nested.clone()).unwrap();
                assert!(admitted.is_scalar());
                assert_eq!(admitted.to_dots().unwrap().expression(), &expected);

                // Explicit repeated indices independently define the contraction.
                let indexed = SymbolicTensor::infer(
                    symbolica::function!(ETS.delta, &coordinate, &slot)
                        * symbolica::function!(momentum, &metadata, &slot),
                )
                .unwrap()
                .contract(Default::default())
                .unwrap()
                .to_dots()
                .unwrap();
                assert_eq!(indexed.expression(), &expected);
                for basis in 0..4 {
                    let fixed = symbolica::function!(
                        ETS.delta,
                        symbolica::function!(AIND_SYMBOLS.cind, basis),
                        &compact
                    );
                    let actual = admitted
                        .to_dots()
                        .unwrap()
                        .expression()
                        .replace(vector.clone())
                        .with(fixed.clone());
                    let nested_basis =
                        SymbolicTensor::infer(symbolica::function!(ETS.delta, &coordinate, fixed))
                            .unwrap();
                    assert_eq!(nested_basis.expression(), &actual);
                    assert_eq!(
                        actual,
                        Atom::num(if component != basis {
                            0
                        } else if component == 0 {
                            1
                        } else {
                            -1
                        })
                    );
                }
                for power in [-2, 1, 2, 3] {
                    let source = &spectator * (nested.pow(power) + &x);
                    let result = SymbolicTensor::infer(source).unwrap().to_dots().unwrap();
                    assert!(result.is_scalar());
                    assert_eq!(
                        result.expression(),
                        &(&spectator * (expected.pow(power) + &x))
                    );
                    assert_eq!(
                        SymbolicTensor::infer(result.expression().clone()).unwrap(),
                        result
                    );
                }
                let open = symbolica::function!(momentum, &metadata, &slot);
                let product = SymbolicTensor::infer(&spectator * &nested * &open)
                    .unwrap()
                    .to_dots()
                    .unwrap();
                assert_eq!(product.expression(), &(&spectator * &expected * &open));
                assert_eq!(
                    product.structure(),
                    SymbolicTensor::infer(open).unwrap().structure()
                );
            }
        }
    }

    #[test]
    fn nested_vector_admission_retains_callback_and_metadata_guards() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        crate::test_support::test_initialize();
        let vector = spenso::vector_symbol!("nested_admission_guard::p");
        let rep = Minkowski {}.new_rep(4);
        let compact = rep.to_symbolic([]);
        let slot = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(881926))
            .to_atom();
        let coordinate = symbolica::function!(AIND_SYMBOLS.cind, 0);
        let p = symbolica::function!(vector, &compact);
        for invalid in [
            symbolica::function!(vector, &slot),
            symbolica::function!(
                spenso::tensor_symbol!("nested_admission_guard::rank_two"),
                &compact,
                &compact
            ),
            symbolica::function!(vector, &compact, &compact),
            symbolica::function!(vector, symbolica::function!(vector, &slot), &compact),
        ] {
            assert!(
                SymbolicTensor::infer(symbolica::function!(ETS.delta, &coordinate, invalid))
                    .is_err()
            );
        }

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let callback = spenso::vector_symbol!(
            "nested_admission_guard::callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let source = symbolica::function!(callback, &p);
        calls.store(0, Ordering::Relaxed);
        assert!(SymbolicTensor::infer(source).is_err());
        assert_eq!(
            calls.load(Ordering::Relaxed),
            1,
            "only the established power-lowering constructor may replay the callback"
        );

        let observed = Arc::clone(&calls);
        let ancestor = spenso::tensor_symbol!(
            "nested_admission_guard::callback_ancestor",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let source = symbolica::function!(
            ancestor,
            symbolica::function!(ETS.delta, &coordinate, &p),
            &slot
        );
        calls.store(0, Ordering::Relaxed);
        assert!(SymbolicTensor::infer(source).is_err());
        assert_eq!(
            calls.load(Ordering::Relaxed),
            1,
            "admission must not rebuild a callback-bearing ancestor"
        );

        let observed = Arc::clone(&calls);
        let metadata = symbolica::symbol!("nested_admission_guard::metadata"; Scalar;
            norm = move |_, _| { observed.fetch_add(1, Ordering::Relaxed); }
        );
        let source = symbolica::function!(
            ETS.delta,
            &coordinate,
            symbolica::function!(vector, symbolica::function!(metadata, 7), &compact)
        );
        calls.store(0, Ordering::Relaxed);
        assert!(SymbolicTensor::infer(source).is_err());
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "opaque scalar metadata must not be replayed"
        );

        let scalar = symbolica::symbol!("nested_admission_guard::scalar"; Scalar);
        for unchanged in [
            spenso::g!(&p, &p),
            spenso::dot!(&p, &p),
            symbolica::function!(vector, &slot).pow(2),
            symbolica::function!(scalar, symbolica::function!(ETS.delta, coordinate, &p)),
        ] {
            assert_eq!(
                SymbolicTensor::infer(unchanged.clone())
                    .unwrap()
                    .expression(),
                &unchanged
            );
        }
    }

    #[test]
    fn concrete_rank_one_admission_keeps_shape_metadata_and_namespace_checks() {
        crate::test_support::test_initialize();
        let vector = spenso::vector_symbol!("typed_component::shape_vector");
        let rep = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let slot = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(881923))
            .to_atom();
        let fixed = symbolica::function!(AIND_SYMBOLS.cind, 0);
        let make = |args: Vec<Atom>| {
            let mut leaf = FunctionBuilder::new(vector);
            for argument in args {
                leaf = leaf.add_arg(argument);
            }
            leaf.finish()
        };
        for bad in [
            make(vec![]),
            make(vec![Atom::num(0)]),
            make(vec![symbolica::function!(
                symbolica::symbol!("typed_component::cind"),
                0
            )]),
            make(vec![FunctionBuilder::new(AIND_SYMBOLS.cind).finish()]),
            make(vec![symbolica::function!(AIND_SYMBOLS.cind, -1)]),
            make(vec![symbolica::function!(
                AIND_SYMBOLS.cind,
                Atom::num(1) / Atom::num(2)
            )]),
            make(vec![symbolica::function!(AIND_SYMBOLS.cind, 0, 1)]),
            make(vec![fixed.clone(), Atom::num(1)]),
            make(vec![fixed.clone(), fixed.clone()]),
            make(vec![slot.clone(), fixed.clone()]),
            make(vec![fixed.clone(), slot.clone()]),
            make(vec![
                symbolica::function!(
                    spenso::tensor_symbol!("typed_component::open_metadata"),
                    &slot
                ),
                fixed.clone(),
            ]),
        ] {
            assert!(SymbolicTensor::infer(bad.clone()).is_err(), "{bad}");
        }
        let explicit = SymbolicTensor::infer(make(vec![slot])).unwrap();
        assert_eq!(explicit.structure().canonical().order(), 1);
        let compact = SymbolicTensor::infer(make(vec![rep.to_symbolic([])])).unwrap();
        assert_eq!(compact.structure().canonical().order(), 1);
    }

    #[test]
    fn concrete_component_observation_does_not_replay_or_hide_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        crate::test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let vector = spenso::vector_symbol!(
            "typed_component::callback",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let component = symbolica::function!(vector, 7, symbolica::function!(AIND_SYMBOLS.cind, 2));
        calls.store(0, Ordering::Relaxed);
        let mut inference = InterfaceInference {
            leaf_inference: LeafInference::Observe,
            ..Default::default()
        };
        assert!(
            inference
                .infer_validated(component.as_view())
                .unwrap()
                .canonical()
                .is_scalar()
        );
        assert!(!inference.normalization_is_intrinsic_cached(component.as_view()));
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }
}
