//! The classification of family cuts that the boundary guard needs at a projected point.

use std::error::Error as StdError;

use symbolica::domains::dual::HyperDual;
use thiserror::Error;
use typed_index_collections::{TiSlice, TiVec};

use crate::momentum::sample::MomentumSample;
use crate::observables::BoundaryQuantity;
use crate::processes::CutId;
use crate::utils::{F, FloatLike};

use super::cut_mask::FamilyCutId;

/// Why the event of a cut cannot be classified at a projected point.
#[derive(Debug, Error)]
pub(crate) enum SectorClassificationError {
    #[error("{identity} has no LU root")]
    LuRoot {
        identity: String,
        #[source]
        source: Box<dyn StdError + Send + Sync>,
    },
    #[error("the event of cut {cut} cannot be built or classified")]
    Event {
        cut: CutId,
        #[source]
        source: eyre::Report,
    },
    #[error("the event of cut {cut} has a selector or observable coordinate that is not finite")]
    NonFiniteCoordinate { cut: CutId },
    #[error("the LU root of cut {cut} has no finite jet")]
    LuRootJet { cut: CutId },
    #[error("the distance of cut {cut} to a boundary of {quantity:?} has no finite jet")]
    DistanceJet {
        cut: CutId,
        quantity: BoundaryQuantity,
    },
}

/// The boundary inputs of the membership of one family cut at a counterterm's projected point.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct CutBoundary<S, G> {
    /// Whether the cut's event has the residue's partition key.
    pub in_key: bool,
    /// The individual dimensionless distances of its event to every sharp boundary.
    pub distances: Vec<S>,
    /// What the classifier keeps of the event to differentiate the distances.
    pub geometry: G,
}

/// The boundary inputs of every cut of a family.
pub(crate) type FamilyBoundaries<T, G> = TiVec<FamilyCutId, CutBoundary<F<T>, G>>;

/// Classifies the events of a family's cuts at a counterterm's projected point against the key
/// of the residue being subtracted.
pub(crate) trait FamilyClassifier<T: FloatLike> {
    /// What [`Self::classify`] resolves once for [`Self::dual_distances`], such as the LU root of
    /// the cut.
    type Geometry;

    /// The boundary inputs of every cut of `cuts` at `point`.
    ///
    /// # Errors
    ///
    /// Returns [`SectorClassificationError`] when a cut cannot be classified numerically.
    fn classify(
        &mut self,
        cuts: &TiSlice<FamilyCutId, CutId>,
        point: &MomentumSample<T>,
    ) -> Result<FamilyBoundaries<T, Self::Geometry>, SectorClassificationError>;

    /// The boundary distances of `cut` at `point` as jets in the dual loop momenta of `point`, for
    /// the subset of [`CutBoundary::distances`] indexed by `active_indices` (those strictly below
    /// the upper guard-band threshold `delta_1`).
    ///
    /// # Errors
    ///
    /// Returns [`SectorClassificationError`] when an active distance has no finite jet.
    fn dual_distances(
        &mut self,
        cut: CutId,
        point: &MomentumSample<T>,
        geometry: &Self::Geometry,
        active_indices: &[usize],
    ) -> Result<Vec<HyperDual<F<T>>>, SectorClassificationError>;
}
