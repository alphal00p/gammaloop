//! Precision-generic quantities, entries, and their compiled evaluation.

use crate::clustering_registry::{ClusteringHandle, CompiledClusteringRegistry};
use crate::events::{Event, PreparedEvent};
use crate::settings::QuantitySourceKind;
use crate::{
    EntrySelection, FilterQuantity, JetQuantitySettings, ObservablePhase, ObservableValueTransform,
    PairQuantity, PairingMode, ParticleQuantitySettings, QuantityOrder, QuantityOrdering,
    QuantitySettings, Result,
};
use feynkit_kinematics::{FourMomentum, KinematicScalar, ThreeMomentum};
use numerica::domains::float::RealLike;
use serde::Serialize;
use smallvec::{SmallVec, smallvec};
use spenso::algebra::complex::Complex;
use std::cmp::Ordering;
use std::ops::Range;

/// A quantity that can be evaluated without histogramming or a physics process.
///
/// ```
/// use feynkit_observables::{Event, EventMetadata, QuantityEvaluator, QuantitySettings};
/// use spenso::algebra::complex::Complex;
/// let quantity = QuantityEvaluator::new(&QuantitySettings::Integral {}, None)?;
/// let event = Event::new(vec![], vec![], vec![], vec![],
///     Complex::new(1.0_f64, 0.0), EventMetadata::default())?;
/// assert_eq!(quantity.evaluate(&event).len(), 1);
/// # Ok::<(), feynkit_observables::ObservableError>(())
/// ```
#[derive(Debug, Clone)]
pub struct QuantityEvaluator {
    definition: ObservableDefinition,
    clustering_registry: CompiledClusteringRegistry,
}

impl QuantityEvaluator {
    /// Compile a quantity, optionally supplying defaults for jet constituent PDGs.
    /// See the type-level example.
    ///
    /// # Errors
    /// Rejects invalid quantities or unresolved jet defaults.
    pub fn new(
        settings: &QuantitySettings,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<Self> {
        let mut clustering_registry = CompiledClusteringRegistry::default();
        let definition = ObservableDefinition::from_settings(
            settings,
            &mut clustering_registry,
            default_clustered_pdgs,
        )?;
        Ok(Self {
            definition,
            clustering_registry,
        })
    }

    /// Evaluate using the event's scalar precision and fresh, definition-scoped clustering.
    /// See the type-level example.
    pub fn evaluate<Scalar: ObservableScalar>(
        &self,
        event: &Event<Scalar>,
    ) -> SmallVec<[ObservableEntry<Scalar>; 8]> {
        let mut prepared = PreparedEvent::new(event, self.clustering_registry.len());
        if let Some(handle) = self.definition.required_clustering_handle() {
            self.clustering_registry
                .prepare_event(&mut prepared, handle);
        }
        self.definition.process_event(&prepared)
    }
}

/// Numeric precision used for quantities, with explicit conversion at histogram boundaries.
/// See [`QuantityEvaluator`] for a binary64 example; generic events preserve their scalar type.
pub trait ObservableScalar: KinematicScalar + RealLike {}
impl<Scalar: KinematicScalar + RealLike> ObservableScalar for Scalar {}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ObservableCoordinateKind {
    Continuous,
    Discrete,
}

/// Continuous value or categorical bin identifier produced by [`QuantityEvaluator`].
#[derive(Debug, Clone, PartialEq)]
pub enum ObservableCoordinate<Scalar: ObservableScalar> {
    Continuous(Scalar),
    Discrete(isize),
}

/// Quantity output and its multiplicative event-weight modifier; see [`QuantityEvaluator`].
#[derive(Debug, Clone, PartialEq)]
pub struct ObservableEntry<Scalar: ObservableScalar> {
    pub coordinate: ObservableCoordinate<Scalar>,
    pub weight_modifier: Complex<Scalar>,
}

impl<Scalar: ObservableScalar> ObservableEntry<Scalar> {
    fn unit_continuous(value: Scalar) -> Self {
        Self {
            weight_modifier: unit_complex(&value),
            coordinate: ObservableCoordinate::Continuous(value),
        }
    }

    fn unit_discrete(bin_id: isize, reference: &Scalar) -> Self {
        Self {
            weight_modifier: unit_complex(reference),
            coordinate: ObservableCoordinate::Discrete(bin_id),
        }
    }
}

pub(crate) type ObservableEntries<Scalar> = SmallVec<[ObservableEntry<Scalar>; 8]>;

#[derive(Debug, Clone, Default, Serialize)]
pub(crate) struct IntegralDefinition;

impl IntegralDefinition {
    fn process_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        let reference = &event.weight().re;
        smallvec![ObservableEntry::unit_discrete(0, reference)]
    }
}

#[derive(Debug, Clone, Serialize)]
pub(crate) enum ResolvedQuantityComputation {
    Scalar {
        quantity: FilterQuantity,
        ordering: QuantityOrdering,
        order: QuantityOrder,
    },
    Count,
    Pair {
        quantity: PairQuantity,
        pairing: PairingMode,
        order: QuantityOrder,
    },
}

impl ResolvedQuantityComputation {
    fn coordinate_kind(&self) -> ObservableCoordinateKind {
        match self {
            ResolvedQuantityComputation::Scalar { .. }
            | ResolvedQuantityComputation::Pair { .. } => ObservableCoordinateKind::Continuous,
            ResolvedQuantityComputation::Count => ObservableCoordinateKind::Discrete,
        }
    }

    fn process_momenta<Scalar: ObservableScalar>(
        &self,
        momenta: &[&FourMomentum<Scalar>],
        incoming_beam: Option<&FourMomentum<Scalar>>,
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        match self {
            ResolvedQuantityComputation::Scalar {
                quantity,
                ordering,
                order,
            } => {
                let mut entries = momenta
                    .iter()
                    .filter_map(|momentum| {
                        quantity
                            .project_momentum(momentum, incoming_beam)
                            .map(|value| SortableObservableEntry {
                                sort_key: ordering.scalar_sort_key(momentum, &value),
                                entry: ObservableEntry::unit_continuous(value),
                            })
                    })
                    .collect::<SmallVec<[SortableObservableEntry<Scalar>; 8]>>();
                sort_observable_entries(&mut entries, *order);
                entries.into_iter().map(|entry| entry.entry).collect()
            }
            ResolvedQuantityComputation::Count => {
                let reference = event_representative_one(event);
                smallvec![ObservableEntry::unit_discrete(
                    momenta.len() as isize,
                    &reference,
                )]
            }
            ResolvedQuantityComputation::Pair {
                quantity,
                pairing,
                order,
            } => match pairing {
                PairingMode::AllPairs => {
                    let mut entries = SmallVec::<[SortableObservableEntry<Scalar>; 8]>::new();
                    for left_index in 0..momenta.len() {
                        for right_index in left_index + 1..momenta.len() {
                            let value =
                                quantity.project_momenta(momenta[left_index], momenta[right_index]);
                            entries.push(SortableObservableEntry {
                                sort_key: value.clone(),
                                entry: ObservableEntry::unit_continuous(value),
                            });
                        }
                    }
                    sort_observable_entries(&mut entries, *order);
                    entries.into_iter().map(|entry| entry.entry).collect()
                }
            },
        }
    }

    fn supports_misbinning_mitigation(&self) -> bool {
        !matches!(self, ResolvedQuantityComputation::Count)
    }
}

#[derive(Debug, Clone, Serialize)]
enum QuantitySourceDefinition {
    Particle { pdgs: Vec<isize> },
    Jet { clustering_handle: ClusteringHandle },
}

impl QuantitySourceDefinition {
    fn required_clustering_handle(&self) -> Option<ClusteringHandle> {
        match self {
            QuantitySourceDefinition::Particle { .. } => None,
            QuantitySourceDefinition::Jet { clustering_handle } => Some(*clustering_handle),
        }
    }

    fn collect_momenta<'a, Scalar: ObservableScalar>(
        &self,
        event: &'a PreparedEvent<'_, Scalar>,
    ) -> SmallVec<[&'a FourMomentum<Scalar>; 8]> {
        match self {
            QuantitySourceDefinition::Particle { pdgs } => event
                .outgoing_pdgs()
                .iter()
                .copied()
                .zip(event.outgoing())
                .filter(|(pdg, _)| pdgs.contains(pdg))
                .map(|(_, momentum)| momentum)
                .collect(),
            QuantitySourceDefinition::Jet { clustering_handle } => event
                .cached_clustering(*clustering_handle)
                .expect("jet quantity requires precomputed clustering")
                .jets
                .iter()
                .map(|jet| &jet.momentum)
                .collect(),
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct ObjectQuantityDefinition {
    source: QuantitySourceDefinition,
    computation: ResolvedQuantityComputation,
}

impl ObjectQuantityDefinition {
    fn particle(settings: &ParticleQuantitySettings) -> Result<Self> {
        Ok(Self {
            source: QuantitySourceDefinition::Particle {
                pdgs: settings.pdgs.clone(),
            },
            computation: settings
                .computation
                .resolve_for_source(QuantitySourceKind::Particle)?,
        })
    }

    fn jet(
        settings: &JetQuantitySettings,
        clustering_registry: &mut CompiledClusteringRegistry,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<Self> {
        Ok(Self {
            source: QuantitySourceDefinition::Jet {
                clustering_handle: clustering_registry
                    .register(&settings.clustering, default_clustered_pdgs)?,
            },
            computation: settings
                .computation
                .resolve_for_source(QuantitySourceKind::Jet)?,
        })
    }

    fn process_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        let incoming_beam = event.incoming().get(1);
        let momenta = self.source.collect_momenta(event);
        self.computation
            .process_momenta(&momenta, incoming_beam, event)
    }

    fn required_clustering_handle(&self) -> Option<ClusteringHandle> {
        self.source.required_clustering_handle()
    }

    fn supports_misbinning_mitigation(&self) -> bool {
        self.computation.supports_misbinning_mitigation()
    }

    fn coordinate_kind(&self) -> ObservableCoordinateKind {
        self.computation.coordinate_kind()
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
enum MetadataQuantityKind {
    #[serde(rename = "GraphId")]
    Graph,
    #[serde(rename = "GraphGroupId")]
    GraphGroup,
    #[serde(rename = "OrientationID")]
    Orientation,
    #[serde(rename = "SamplingChannelId")]
    SamplingChannel,
}

#[derive(Debug, Clone, Copy, Serialize)]
pub(crate) struct MetadataQuantityDefinition {
    kind: MetadataQuantityKind,
}

impl MetadataQuantityDefinition {
    fn process_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        let value = match self.kind {
            MetadataQuantityKind::Graph => event.metadata().graph_id,
            MetadataQuantityKind::GraphGroup => event.metadata().graph_group_id,
            MetadataQuantityKind::Orientation => event.metadata().orientation_id,
            MetadataQuantityKind::SamplingChannel => event.metadata().sampling_channel_id,
        };
        let Some(bin_id) = value else {
            return ObservableEntries::new();
        };
        let reference = event_representative_one(event);
        smallvec![ObservableEntry::unit_discrete(bin_id, &reference)]
    }
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct ForwardBackwardDefinition {
    pdgs: Vec<isize>,
    beam_pdg: isize,
}

impl ForwardBackwardDefinition {
    fn process_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        let Some(beam) = event
            .incoming_pdgs()
            .iter()
            .zip(event.incoming())
            .find_map(|(pdg, momentum)| (*pdg == self.beam_pdg).then_some(momentum))
        else {
            return ObservableEntries::new();
        };
        event
            .outgoing_pdgs()
            .iter()
            .zip(event.outgoing())
            .filter(|(pdg, _)| self.pdgs.binary_search(pdg).is_ok())
            .map(|(_, outgoing)| {
                ObservableEntry::unit_continuous(Self::cosine(&beam.spatial, &outgoing.spatial))
            })
            .collect()
    }

    fn cosine<Scalar: ObservableScalar>(
        beam: &ThreeMomentum<Scalar>,
        outgoing: &ThreeMomentum<Scalar>,
    ) -> Scalar {
        let scaled = |momentum: &ThreeMomentum<Scalar>| {
            let scale =
                momentum
                    .components()
                    .into_iter()
                    .fold(momentum.px.zero(), |maximum, component| {
                        let absolute = component.norm();
                        if absolute > maximum {
                            absolute
                        } else {
                            maximum
                        }
                    });
            momentum.map_ref(|component| component.clone() / scale.clone())
        };
        let beam = scaled(beam);
        let outgoing = scaled(outgoing);
        let cosine = beam.dot(&outgoing) / (beam.norm() * outgoing.norm());
        if !cosine.is_finite() {
            return cosine;
        }
        let one = cosine.one();
        if cosine > one {
            one
        } else if cosine < -one.clone() {
            -one
        } else {
            cosine
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub(crate) enum ObservableDefinition {
    Integral(IntegralDefinition),
    ObjectQuantity(ObjectQuantityDefinition),
    Metadata(MetadataQuantityDefinition),
    ForwardBackward(ForwardBackwardDefinition),
}

impl ObservableDefinition {
    pub(crate) fn from_settings(
        settings: &QuantitySettings,
        clustering_registry: &mut CompiledClusteringRegistry,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<Self> {
        Ok(match settings {
            QuantitySettings::Particle(settings) => {
                ObservableDefinition::ObjectQuantity(ObjectQuantityDefinition::particle(settings)?)
            }
            QuantitySettings::Jet(settings) => {
                ObservableDefinition::ObjectQuantity(ObjectQuantityDefinition::jet(
                    settings,
                    clustering_registry,
                    default_clustered_pdgs,
                )?)
            }
            QuantitySettings::AFB { pdgs, beam_pdg } => {
                let mut pdgs = pdgs.clone();
                pdgs.sort_unstable();
                pdgs.dedup();
                ObservableDefinition::ForwardBackward(ForwardBackwardDefinition {
                    pdgs,
                    beam_pdg: *beam_pdg,
                })
            }
            QuantitySettings::Integral {} => ObservableDefinition::Integral(IntegralDefinition),
            QuantitySettings::GraphId {} => {
                ObservableDefinition::Metadata(MetadataQuantityDefinition {
                    kind: MetadataQuantityKind::Graph,
                })
            }
            QuantitySettings::GraphGroupId {} => {
                ObservableDefinition::Metadata(MetadataQuantityDefinition {
                    kind: MetadataQuantityKind::GraphGroup,
                })
            }
            QuantitySettings::OrientationId {} => {
                ObservableDefinition::Metadata(MetadataQuantityDefinition {
                    kind: MetadataQuantityKind::Orientation,
                })
            }
            QuantitySettings::SamplingChannelId {} => {
                ObservableDefinition::Metadata(MetadataQuantityDefinition {
                    kind: MetadataQuantityKind::SamplingChannel,
                })
            }
        })
    }

    pub(crate) fn process_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        match self {
            ObservableDefinition::Integral(definition) => definition.process_event(event),
            ObservableDefinition::ObjectQuantity(definition) => definition.process_event(event),
            ObservableDefinition::Metadata(definition) => definition.process_event(event),
            ObservableDefinition::ForwardBackward(definition) => definition.process_event(event),
        }
    }

    pub(crate) fn required_clustering_handle(&self) -> Option<ClusteringHandle> {
        match self {
            ObservableDefinition::ObjectQuantity(definition) => {
                definition.required_clustering_handle()
            }
            _ => None,
        }
    }

    pub(crate) fn supports_misbinning_mitigation(&self) -> bool {
        match self {
            ObservableDefinition::ObjectQuantity(definition) => {
                definition.supports_misbinning_mitigation()
            }
            ObservableDefinition::Integral(_) | ObservableDefinition::Metadata(_) => false,
            ObservableDefinition::ForwardBackward(_) => true,
        }
    }

    pub(crate) fn coordinate_kind(&self) -> ObservableCoordinateKind {
        match self {
            ObservableDefinition::Integral(_) | ObservableDefinition::Metadata(_) => {
                ObservableCoordinateKind::Discrete
            }
            ObservableDefinition::ObjectQuantity(definition) => definition.coordinate_kind(),
            ObservableDefinition::ForwardBackward(_) => ObservableCoordinateKind::Continuous,
        }
    }

    pub(crate) fn continuous_closed_upper_endpoint(&self) -> Option<f64> {
        matches!(self, Self::ForwardBackward(_)).then_some(1.0)
    }
}

fn event_representative_one<Scalar: ObservableScalar>(event: &PreparedEvent<'_, Scalar>) -> Scalar {
    event
        .incoming()
        .first()
        .map(|momentum| momentum.temporal.value.one())
        .or_else(|| {
            event
                .outgoing()
                .first()
                .map(|momentum| momentum.temporal.value.one())
        })
        .unwrap_or_else(|| event.weight().re.one())
}

#[derive(Debug, Clone)]
struct SortableObservableEntry<Scalar: ObservableScalar> {
    sort_key: Scalar,
    entry: ObservableEntry<Scalar>,
}

fn sort_observable_entries<Scalar: ObservableScalar>(
    entries: &mut SmallVec<[SortableObservableEntry<Scalar>; 8]>,
    order: QuantityOrder,
) {
    entries.sort_by(|lhs, rhs| compare_sort_keys(&lhs.sort_key, &rhs.sort_key, order));
}

/// Order comparable keys in the requested direction, followed by incomparable
/// (`NaN`) keys in either direction. This total preorder is what `sort_by`
/// requires, so an invalid key never displaces a valid leading entry.
fn compare_sort_keys<Scalar: ObservableScalar>(
    lhs: &Scalar,
    rhs: &Scalar,
    order: QuantityOrder,
) -> Ordering {
    let comparable = |key: &Scalar| key.partial_cmp(key).is_some();
    match lhs.partial_cmp(rhs) {
        Some(base) => match order {
            QuantityOrder::Ascending => base,
            QuantityOrder::Descending => base.reverse(),
        },
        None => comparable(rhs).cmp(&comparable(lhs)),
    }
}

fn unit_complex<Scalar: ObservableScalar>(reference: &Scalar) -> Complex<Scalar> {
    Complex::new(reference.one(), reference.zero())
}

pub(crate) fn apply_entry_selection<Scalar: ObservableScalar>(
    entries: &[ObservableEntry<Scalar>],
    selection: EntrySelection,
    entry_index: usize,
) -> &[ObservableEntry<Scalar>] {
    &entries[entry_selection_range(entries.len(), selection, entry_index)]
}

pub(crate) fn entry_selection_range(
    entry_count: usize,
    selection: EntrySelection,
    entry_index: usize,
) -> Range<usize> {
    match selection {
        EntrySelection::All => 0..entry_count,
        EntrySelection::LeadingOnly => 0..entry_count.min(1),
        EntrySelection::NthOnly if entry_index < entry_count => entry_index..entry_index + 1,
        EntrySelection::NthOnly => 0..0,
    }
}

pub(crate) fn transform_value<Scalar: ObservableScalar>(
    value: &Scalar,
    value_transform: ObservableValueTransform,
) -> Scalar {
    match value_transform {
        ObservableValueTransform::Identity => value.clone(),
        ObservableValueTransform::Log10 => value.log() / value.from_usize(10).log(),
    }
}

pub(crate) fn combined_entry_weight<Scalar: ObservableScalar>(
    event: &PreparedEvent<'_, Scalar>,
    entry: &ObservableEntry<Scalar>,
) -> Complex<Scalar> {
    event.weight().clone() * entry.weight_modifier.clone()
}

impl ObservablePhase {
    pub(crate) fn project<Scalar: ObservableScalar>(&self, weight: &Complex<Scalar>) -> Scalar {
        match self {
            ObservablePhase::Real => weight.re.clone(),
            ObservablePhase::Imag => weight.im.clone(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{QuantityOrder, compare_sort_keys};

    #[test]
    fn incomparable_sort_keys_follow_valid_keys_in_both_orders() {
        for (order, expected) in [
            (QuantityOrder::Ascending, [1.0, 2.0, 3.0]),
            (QuantityOrder::Descending, [3.0, 2.0, 1.0]),
        ] {
            let mut keys = [f64::NAN, 2.0, f64::NAN, 3.0, 1.0];
            keys.sort_by(|lhs, rhs| compare_sort_keys(lhs, rhs, order));
            assert_eq!(keys[..3], expected);
            assert!(keys[3..].iter().all(|key| key.is_nan()));
        }
    }
}
