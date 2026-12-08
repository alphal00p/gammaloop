//! Reduce Dirac and epsilon contractions inside a typed scalar power.
use super::{AlgebraSettings, EPSILON, GAMMA, ReductionStatus};
use crate::tensor::SymbolicTensor;
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::TensorStructure;
use spenso::structure::partial::PartialStructure;
use symbolica::atom::{AtomCore, AtomView, FunctionBuilder};

impl SymbolicTensor<PartialStructure> {
    /// A reciprocal of a contracted tensor is admitted as bracket(contracted
    /// expression)^(-1). Collection treats that bracket as a scalar spectator.
    /// Run the same planner on its strictly smaller, closed payload before
    /// raising the result. A bounded call spends at most one change here.
    ///
    /// The payload is the admitted region with its retained boundary and leaf
    /// facts; the result publishes the region's reduced facts.
    pub(super) fn reduce_larin_power_scope(
        &self,
        settings: &AlgebraSettings,
        exhausted: bool,
    ) -> Result<(Self, ReductionStatus), TensorInferenceError> {
        let mut changed = false;
        let mut error = None;
        let mut status = ReductionStatus::Complete;
        let mut produced = Vec::new();
        let identities = GAMMA | if settings.epsilon { EPSILON } else { 0 };
        let expression = self.expression.replace_map(|node, context, out| {
            if changed || error.is_some() || context.function_level != 0 {
                // A function's arguments may be opaque metadata. Visit only
                // arithmetic until reaching a power with an explicit bracket.
                return;
            }
            let AtomView::Pow(power) = node else { return };
            let (base, exponent) = power.get_base_exp();
            let AtomView::Fun(bracket) = base else { return };
            if bracket.get_symbol() != SPENSO_TAG.bracket || bracket.get_nargs() != 1 {
                return;
            }
            let payload = bracket.get(0);
            if self
                .reduction_observations()
                .region(payload)
                .is_some_and(|region| region.identity_candidates() & identities == 0)
            {
                return;
            }
            let reduced = (|| {
                let interface = self.admitted_interface(payload).ok_or_else(|| {
                    TensorInferenceError::invalid(format!(
                        "power payload `{payload}` has no retained tensor interface"
                    ))
                })?;
                if !interface.canonical().is_scalar() {
                    return Ok(None);
                }
                let source = self
                    .proofs
                    .region_with_interface(payload, interface)
                    .ok_or_else(|| {
                        TensorInferenceError::invalid(
                            "power payload reduction requires an admitted source",
                        )
                    })?;
                source.observe_replacement(self);
                if source.reduction_observations().identity_candidates() & identities == 0 {
                    return Ok(None);
                }
                let local = AlgebraSettings {
                    max_passes: settings.max_passes.map(|_| usize::from(!exhausted)),
                    ..settings.clone()
                };
                let value = source.simplify_algebra(&local)?;
                let local_status = value.reduction_status();
                if local_status == ReductionStatus::Deferred || value == source {
                    status = status.max(local_status);
                }
                if value == source {
                    return Ok(None);
                }
                let (result, proofs) = (value.expression, value.proofs);
                produced.push(proofs);
                let scalar = if local_status == ReductionStatus::Complete
                    || !InterfaceInference::has_structured_syntax(result.as_view())
                {
                    Self::scalar_power_expression(result, None)
                } else {
                    FunctionBuilder::new(SPENSO_TAG.bracket)
                        .add_arg(result)
                        .finish()
                };
                Ok(Some(scalar.pow(exponent)))
            })();
            match reduced {
                Ok(Some(rewritten)) if rewritten.as_view() != node => {
                    changed = true;
                    **out = rewritten;
                }
                Err(cause) => error = Some(cause),
                _ => {}
            }
        });
        if let Some(error) = error {
            return Err(error);
        }
        if expression == self.expression {
            return Ok((self.clone(), status));
        }
        let mut proofs = self.proofs.clone();
        proofs.publish_interfaces(expression.as_view(), self.structure.clone(), &produced);
        Ok((
            self.with_published_materialization("Larin power reduction", expression, proofs)?,
            status,
        ))
    }
}
