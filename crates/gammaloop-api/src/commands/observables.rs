//! Resolve standalone observable definitions from a selected GammaLoop integrand.

use crate::commands::evaluate_samples;
use crate::state::{ProcessRef, State};
use eyre::Result;
use gammalooprs::observables::{ObservableAccumulatorBundle, ObservableBundleDefinition};

/// Select a configured observable program without coupling its workers or receiver
/// to GammaLoop. Use `definition().worker()` for sparse batches and
/// `instantiate()` for their receiving accumulator.
///
/// ```no_run
/// use gammaloop_api::commands::observables::ObservableBundleRequest;
/// # fn example(state: &mut gammaloop_api::state::State) -> eyre::Result<()> {
/// let request = ObservableBundleRequest::default();
/// let definition = request.definition(state)?;
/// let receiver = definition.accumulator();
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone, Default)]
pub struct ObservableBundleRequest {
    pub process_id: Option<usize>,
    pub integrand_name: Option<String>,
}

impl ObservableBundleRequest {
    /// Resolve model-dependent jet defaults and histogram domains once.
    /// See the type-level example for creating independent workers and receivers.
    ///
    /// # Errors
    /// Propagates ambiguous selection, warmup and definition errors.
    pub fn definition(&self, state: &mut State) -> Result<ObservableBundleDefinition> {
        let process = self.process_id.map(ProcessRef::Id);
        let (process_id, integrand_name) =
            state.find_integrand_ref(process.as_ref(), self.integrand_name.as_ref())?;
        evaluate_samples::with_warmed_integrand(
            state,
            process_id,
            &integrand_name,
            None,
            |integrand, _| Ok(integrand.observable_bundle_definition()?),
        )
    }

    /// Allocate an empty dense receiver, not a copy of the integrand's statistics.
    /// See [`Self::definition`] for the allocation-free definition counterpart.
    ///
    /// # Errors
    /// Propagates errors from [`Self::definition`].
    pub fn instantiate(&self, state: &mut State) -> Result<ObservableAccumulatorBundle> {
        Ok(self.definition(state)?.accumulator())
    }
}
