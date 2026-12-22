//! Observable-sectored threshold subtraction for Local Unitarity (LU).
//!
//! Enabled by `subtraction.observable_sectors.enabled`, the threshold counterterms of every
//! Cutkosky residue `k` of an LU cross section are weighted by the observable sectors of its cut
//! family instead of being applied with unit weight. A sector `I` is the set of family cuts whose
//! events share the residue's key `b`: the global selectors and the bins of the partition
//! observables (`partition_observables`, by default every configured observable). Thresholds
//! that are cuts in the same sector cancel between residues; the others are subtracted in the
//! reduced graph `G^o_{K_b}` of the sector component `K_b` holding `k`, with the multichannel
//! factors of Eq. (5) at scale `multichannel_scale` (`E_cm` when unset).
//!
//! # Pipeline
//!
//! - [`cut_mask`] and [`cut_family`]: cut sets as bit masks, cross-free cut posets, reduced
//!   graphs `G^o_J`, sub-processes and IR connectivity of the cuts of one family.
//! - [`sector_plan`]: per sector, its IR blocks, kept masks, components and remaining thresholds;
//!   [`SectorPlanner`] plans every sector once, behind the read-mostly lock of [`memo_cache`].
//! - [`multichannel`]: the Eq. (5) channel weights, with raised powers `ceil(M / 2)` for LU poles
//!   of order `M`. They and the guard are generic over [`JetScalar`]: values, or the hyper-dual
//!   jets that raised LU and threshold poles differentiate.
//! - [`boundary_guard`]: the smooth sector memberships `u_{i,b} = 1{s_i = b} prod_c u(d_{i,c} /
//!   rho_i)` from the individual boundary distances `d_{i,c}` of each event, a septic `C^3` ramp
//!   over `boundary_guard = [delta_0, delta_1]` (`[0, 0]` is sharp) and a band shrink `rho_i`
//!   near IR neighbours, and the resulting Bernoulli distribution `P^{(k)}_{I,b}` over sectors
//!   `I ∋ k`. The transitional cuts, `0 < u < 1`, branch; more than
//!   [`MAX_TRANSITIONAL_CUTS`] of them fail closed with a NaN evaluation.
//! - [`classification`]: what the guard needs of the events of the family's cuts at a projected
//!   point, implemented by the cross-section integrand: keys and distances, and inside the band
//!   at a raised pole the jets of the distances on the lifted LU root of the cut.
//! - [`threshold_selection`]: for every fragment `K_b` and residue, the generated counterterm of
//!   each threshold, or its multi-channel split over the maximal loop-carrying subsets of the
//!   deleted cuts. A space without a fitting counterterm is an error, also for one split branch.
//! - [`runtime`]: warm-up grouping of orientations into families (one unified family when the
//!   evaluators cannot select orientations), validation of the subtraction space of every
//!   component, and the per-sample counterterm weights
//!   `w^eff_{k,l}(k*) = sum_{I ∋ k} P^{(k)}_I(k*) w^{(I)}_{k,l}(k*)`. An iterated counterterm
//!   carries the joint expectation at its merged point, never a product of single expectations.
//!   [`ObservableSectorRuntime::plan_report`] describes the resolved plan; it is logged at
//!   warm-up under the `subtraction` and `observable_sector` tags.
//! - [`graph_bridge`]: at generation, with `generate_observable_sector_variants`, the
//!   reduced-graph threshold-counterterm variants that the sector components need, next to the
//!   default variant of each threshold. Static subtraction never evaluates them.
//!
//! Every inconsistency fails closed: an ambiguous or missing subtraction space is a typed
//! [`ObservableSectorSetupError`], at warm-up for every sector of a family of at most ten cuts and
//! for the covering sectors of a larger one, whose other fragments are validated when a sample
//! first reaches them. A sample whose sector weight cannot be evaluated is NaN with its reason
//! recorded.

mod boundary_guard;
mod classification;
mod cut_family;
mod cut_mask;
mod graph_bridge;
mod jet_scalar;
mod memo_cache;
mod multichannel;
mod runtime;
mod sector_plan;
mod threshold_selection;

pub use boundary_guard::{BoundaryGuardError, MAX_TRANSITIONAL_CUTS};
pub(crate) use classification::{
    CutBoundary, FamilyBoundaries, FamilyClassifier, SectorClassificationError,
};
pub use cut_family::{CutFamily, CutFamilyError, CutSides, ReducedGraph, SubProcess};
pub use cut_mask::{CutMask, FamilyCutId};
pub(crate) use graph_bridge::ObservableSectorSubtractionSpaces;
pub use jet_scalar::JetScalar;
pub use multichannel::{
    ChannelBranch, ChannelWeightError, ChannelWeights, MultiChannelError, SectorChannelWeights,
};
pub use runtime::ObservableSectorSetupError;
pub(crate) use runtime::{
    CutGroupThresholds, EsurfaceValues, GuardedSectorWeights, ObservableSectorGraph,
    ObservableSectorParameters, ObservableSectorRuntime, SectorWeightError,
};
pub use sector_plan::{
    CutFamilySectorPlan, IrBlockPlan, IrConnectivity, IrConnectivityError, KeptMaskPlan,
    SectorPlanner, SectorPlannerError, SubtractionComponent,
};

#[cfg(test)]
mod tests;
