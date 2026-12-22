//! Observable-sector classification of the events of LU cuts.
//!
//! A cut's event is classified by the global selectors and the bins of every partition
//! observable; two events share a sector key when they agree on both. The boundary guard of
//! [`crate::subtraction::observable_sector`] reads, together with the key, every individual
//! dimensionless distance of the event to a sharp selector or bin boundary.

use color_eyre::Result;
use linnet::half_edge::involution::EdgeVec;
use symbolica::domains::dual::HyperDual;
use typed_index_collections::{TiSlice, TiVec};

use crate::cff::esurface::Esurface;
use crate::graph::FinalizedCut;
use crate::integrands::process::SamplingChannelId;
use crate::model::Model;
use crate::momentum::Rotation;
use crate::momentum::sample::{LoopIndex, MomentumSample};
use crate::observables::{
    BoundaryDistanceDescriptor, EventProcessingRuntime, GenericEvent, HistogramBinPosition,
};
use crate::processes::CutId;
use crate::subtraction::lu_counterterm::dualize_external_momenta;
use crate::subtraction::observable_sector::{
    CutBoundary, FamilyBoundaries, FamilyClassifier, FamilyCutId, SectorClassificationError,
};
use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
use crate::utils::{F, FloatLike};

use super::boundary_jets::EventMomentumJets;
use super::{CutEventBuilder, CutEventGenerationContext, CutEventMasses};

/// The sector key of one cut event: `None` when the global selectors reject it, otherwise the
/// sorted bin positions of the event under every partition observable, `None` for an observable
/// whose local selections reject it. Entry weight modifiers carry no partition information and
/// are not part of the key.
pub(super) type SectorKey = Option<Vec<Option<Vec<HistogramBinPosition>>>>;

/// The classification of one cut event by the global selectors and partition observables.
pub(super) struct ClassifiedEvent<T: FloatLike> {
    pub(super) key: SectorKey,
    /// The individual dimensionless distances to every sharp boundary.
    distances: Vec<F<T>>,
    /// What every distance is measured from, in the same order.
    boundaries: Vec<BoundaryDistanceDescriptor>,
    /// Whether a coordinate is not finite, which leaves the key and distances undefined.
    pub(super) has_nonfinite_coordinate: bool,
}

/// Classify `event`. Without an event-processing runtime every event has the same key and no
/// boundary.
///
/// # Errors
///
/// Propagates event conversion errors and unknown partition observables.
pub(super) fn classify_event<T: FloatLike>(
    runtime: Option<&EventProcessingRuntime>,
    event: &GenericEvent<T>,
    partition_observables: &[String],
) -> Result<ClassifiedEvent<T>> {
    let Some(runtime) = runtime else {
        return Ok(ClassifiedEvent {
            key: Some(Vec::new()),
            distances: Vec::new(),
            boundaries: Vec::new(),
            has_nonfinite_coordinate: false,
        });
    };
    let observable_event = event.to_observable_event()?;
    let partition = runtime
        .event_classifier(&observable_event)
        .classify_partition_with_margin(partition_observables)?;
    let bins = partition.entries.into_iter().map(|entries| {
        entries.map(|entries| entries.into_iter().map(|entry| entry.position).collect())
    });
    Ok(ClassifiedEvent {
        key: partition.passes_global_selectors.then(|| bins.collect()),
        distances: partition.boundary_distances,
        boundaries: partition.boundaries,
        has_nonfinite_coordinate: partition.has_nonfinite_coordinate,
    })
}

/// Classifies the events of a family's cuts, each on its own LU root through a counterterm's
/// projected point, against the key of the residue being subtracted.
pub(super) struct SectorEventClassifier<'a, T: FloatLike> {
    pub(super) builder: CutEventBuilder<'a>,
    pub(super) cuts: &'a TiSlice<CutId, FinalizedCut>,
    pub(super) cut_esurfaces: &'a TiSlice<CutId, Esurface>,
    pub(super) masses: &'a EdgeVec<F<T>>,
    pub(super) e_cm: F<T>,
    pub(super) model: &'a Model,
    pub(super) channel_id: Option<SamplingChannelId>,
    pub(super) rotation: &'a Rotation,
    pub(super) runtime: Option<&'a EventProcessingRuntime>,
    pub(super) partition_observables: &'a [String],
    pub(super) residue_key: &'a SectorKey,
}

/// What the classification of a cut event keeps for the jets of its boundary distances.
pub(super) struct CutEventGeometry<T: FloatLike> {
    /// The LU scaling of the projected point that puts it on the cut's E-surface.
    lu_root: F<T>,
    boundaries: Vec<BoundaryDistanceDescriptor>,
}

impl<T: FloatLike> SectorEventClassifier<'_, T> {
    /// The boundary inputs of `cut` from its event on its LU root through `point`, in the
    /// unrotated frame.
    fn boundary(
        &self,
        cut: CutId,
        point: &MomentumSample<T>,
    ) -> Result<CutBoundary<F<T>, CutEventGeometry<T>>, SectorClassificationError> {
        let identity = RadialRootIdentity::new(format!(
            "observable-sector classification of graph '{}' cut {} rotation {}",
            self.builder.graph.name, cut.0, self.rotation.method,
        ));
        let (_, solution) = self.cut_esurfaces[cut]
            .solve_lu_cut(
                point.loop_moms(),
                point.external_moms(),
                self.masses,
                &self.builder.graph.loop_momentum_basis,
                &self.e_cm,
                &mut RadialRootDiagnostics::default(),
                &identity,
            )
            .map_err(|error| SectorClassificationError::LuRoot {
                identity: identity.to_string(),
                source: Box::new(error),
            })?;
        let event_error = |source| SectorClassificationError::Event { cut, source };
        let mut event = self
            .builder
            .build(
                CutEventGenerationContext {
                    model: self.model,
                    channel_id: self.channel_id,
                },
                &solution,
                point,
                cut,
                &self.cuts[cut],
                CutEventMasses::Real(self.masses),
            )
            .map_err(event_error)?;
        event.inverse_rotate(self.rotation);
        let classified = classify_event(self.runtime, &event, self.partition_observables)
            .map_err(event_error)?;
        if classified.has_nonfinite_coordinate {
            return Err(SectorClassificationError::NonFiniteCoordinate { cut });
        }
        Ok(CutBoundary {
            in_key: classified.key == *self.residue_key,
            distances: classified.distances,
            geometry: CutEventGeometry {
                lu_root: solution.solution,
                boundaries: classified.boundaries,
            },
        })
    }
}

impl<T: FloatLike> FamilyClassifier<T> for SectorEventClassifier<'_, T> {
    type Geometry = CutEventGeometry<T>;

    fn classify(
        &mut self,
        cuts: &TiSlice<FamilyCutId, CutId>,
        point: &MomentumSample<T>,
    ) -> Result<FamilyBoundaries<T, Self::Geometry>, SectorClassificationError> {
        cuts.iter()
            .map(|&cut| self.boundary(cut, point))
            .collect::<Result<TiVec<FamilyCutId, _>, _>>()
    }

    fn dual_distances(
        &mut self,
        cut: CutId,
        point: &MomentumSample<T>,
        geometry: &Self::Geometry,
        active_indices: &[usize],
    ) -> Result<Vec<HyperDual<F<T>>>, SectorClassificationError> {
        let loop_momenta = point
            .sample
            .dual_loop_moms
            .as_ref()
            .ok_or(SectorClassificationError::LuRootJet { cut })?;
        let externals =
            dualize_external_momenta(&loop_momenta[LoopIndex::from(0)].px, point.external_moms());
        let lu_root = self.cut_esurfaces[cut]
            .lift_lu_cut_dual(
                &geometry.lu_root,
                loop_momenta,
                &externals,
                self.masses,
                &self.builder.graph.loop_momentum_basis,
            )
            .ok_or(SectorClassificationError::LuRootJet { cut })?;
        let outgoing = self
            .builder
            .outgoing_jets(
                &loop_momenta.rescale(&lu_root, None),
                &externals,
                &self.cuts[cut],
                self.masses,
            )
            .map_err(|source| SectorClassificationError::Event { cut, source })?;
        let mut event = EventMomentumJets {
            incoming: externals.into_iter().collect(),
            outgoing,
        };
        for momentum in event.incoming.iter_mut().chain(&mut event.outgoing) {
            momentum.spatial = self.rotation.inverse_rotate_three_dual(&momentum.spatial);
        }
        active_indices
            .iter()
            .map(|&index| {
                let boundary = &geometry.boundaries[index];
                event
                    .distance(boundary)
                    .ok_or_else(|| SectorClassificationError::DistanceJet {
                        cut,
                        quantity: boundary.quantity.clone(),
                    })
            })
            .collect()
    }
}
