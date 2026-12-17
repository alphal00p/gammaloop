//! Precision-generic quantities, entries, and their compiled evaluation.

use crate::binning;
use crate::clustering_registry::{ClusteringHandle, CompiledClusteringRegistry};
use crate::events::{Event, PreparedEvent};
use crate::settings::QuantitySourceKind;
use crate::{
    EntrySelection, FilterQuantity, JetQuantitySettings, MomentBasisSettings, ObservableError,
    ObservablePhase, ObservableValueTransform, PairQuantity, PairingMode, ParticleQuantitySettings,
    QuantityOrder, QuantityOrdering, QuantitySettings, Result,
};
use feynkit_kinematics::{FourMomentum, KinematicScalar};
use numerica::domains::float::RealLike;
use numerica::domains::rational::Rational;
use serde::Serialize;
use smallvec::{SmallVec, smallvec};
use spenso::algebra::complex::Complex;
use std::cmp::Ordering;
use std::mem;
use std::ops::Range;
use std::result::Result as StdResult;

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

    /// A real-weighted entry of moment bin `index`, which [`MomentBasis`]
    /// guarantees to be a representable bin identifier.
    fn weighted_discrete(index: usize, weight_modifier: Scalar) -> Self {
        let zero = weight_modifier.zero();
        Self {
            coordinate: ObservableCoordinate::Discrete(
                isize::try_from(index).expect("compiled moment indices fit isize"),
            ),
            weight_modifier: Complex::new(weight_modifier, zero),
        }
    }

    /// Whether the multiplicative modifier can produce a finite fill.
    pub(crate) fn has_finite_weight_modifier(&self) -> bool {
        self.weight_modifier.re.is_finite() && self.weight_modifier.im.is_finite()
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

/// Incoming particle that `CosTheta` is measured against.
/// See [`crate::QuantityComputationSettings::beam_pdg`].
///
/// ```
/// use feynkit_observables::BeamReference;
/// let pdgs = [11, -11];
/// let names = ["electron", "positron"];
/// assert_eq!(BeamReference::Pdg(-11).find_in(&pdgs, &names), Some(&"positron"));
/// assert_eq!(BeamReference::IncomingSlot(0).find_in(&pdgs, &names), Some(&"electron"));
/// assert_eq!(BeamReference::Pdg(13).find_in(&pdgs, &names), None);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
pub enum BeamReference {
    /// Incoming particle at this position, used when no beam PDG is configured.
    IncomingSlot(usize),
    /// First incoming particle with this PDG, independent of the incoming order.
    Pdg(isize),
}

impl BeamReference {
    pub(crate) fn from_pdg(pdg: Option<isize>) -> Self {
        pdg.map_or(Self::IncomingSlot(1), Self::Pdg)
    }

    pub(crate) fn pdg(self) -> Option<isize> {
        match self {
            Self::IncomingSlot(_) => None,
            Self::Pdg(pdg) => Some(pdg),
        }
    }

    /// The referenced particle among the incoming `momenta`, whose identities are
    /// `pdgs` in the same order. See the type-level example.
    pub fn find_in<'a, Momentum>(
        self,
        pdgs: &[isize],
        momenta: &'a [Momentum],
    ) -> Option<&'a Momentum> {
        match self {
            Self::IncomingSlot(slot) => momenta.get(slot),
            Self::Pdg(pdg) => pdgs
                .iter()
                .zip(momenta)
                .find_map(|(candidate, momentum)| (*candidate == pdg).then_some(momentum)),
        }
    }

    fn find<'a, Scalar: ObservableScalar>(
        self,
        event: &'a PreparedEvent<'_, Scalar>,
    ) -> Option<&'a FourMomentum<Scalar>> {
        self.find_in(event.incoming_pdgs(), event.incoming())
    }
}

/// Per-object scalar projection, sorted before entry selection.
#[derive(Debug, Clone, Serialize)]
pub(crate) struct ScalarProjection {
    pub(crate) quantity: FilterQuantity,
    pub(crate) ordering: QuantityOrdering,
    pub(crate) order: QuantityOrder,
    /// Present exactly for `CosTheta`.
    pub(crate) beam: Option<BeamReference>,
}

impl ScalarProjection {
    /// Whether the projected values and the order of selected entries depend only on
    /// the directions of the outgoing spatial momenta. See
    /// [`ObservableDefinition::is_outgoing_scale_invariant`].
    fn is_outgoing_scale_invariant(&self, entry_selection: EntrySelection) -> bool {
        matches!(
            self.quantity,
            FilterQuantity::CosThetaP | FilterQuantity::PseudoRapidity
        ) && (entry_selection == EntrySelection::All
            || matches!(
                self.ordering,
                QuantityOrdering::PT | QuantityOrdering::Quantity
            ))
    }

    fn project<Scalar: ObservableScalar>(
        &self,
        momenta: &[&FourMomentum<Scalar>],
        event: &PreparedEvent<'_, Scalar>,
    ) -> SmallVec<[Scalar; 8]> {
        let incoming_beam = self.beam.and_then(|beam| beam.find(event));
        let mut keyed = momenta
            .iter()
            .filter_map(|momentum| {
                self.quantity
                    .project_momentum(momentum, incoming_beam)
                    .map(|value| (self.ordering.scalar_sort_key(momentum, &value), value))
            })
            .collect::<SmallVec<[(Scalar, Scalar); 8]>>();
        sort_by_keys(&mut keyed, self.order);
        keyed.into_iter().map(|(_, value)| value).collect()
    }
}

/// Compiled polynomials of a moments quantity; polynomial `i` fills discrete bin `i`.
/// Monomials and Legendre polynomials are generated in the event precision.
/// Producers read it from [`crate::ParticleMomentsSpec`].
///
/// ```
/// use feynkit_observables::{MomentBasis, ObservableBundleDefinition, SmoothDualSpec};
/// let settings = serde_json::from_str(r#"{
///   "quantities": {"angle": {"type": "particle", "pdgs": [6], "quantity": "CosTheta",
///     "computation": "moments", "moments": {"basis": "legendre", "degree": 2}}},
///   "observables": {"angle": {"quantity": "angle", "domain": {"type": "moments"}}}
/// }"#)?;
/// let definition = ObservableBundleDefinition::new(&settings)?;
/// let SmoothDualSpec::ParticleMoments(spec) = definition.smooth_dual_spec("angle")? else {
///     unreachable!("moments of a particle quantity are smooth");
/// };
/// assert_eq!(spec.basis, MomentBasis::Legendre { count: 3 });
/// assert_eq!(spec.basis.count(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum MomentBasis {
    /// `x^i` for `i < count`.
    Monomial { count: usize },
    /// Legendre polynomials `P_i(x)` for `i < count`.
    Legendre { count: usize },
    /// Nonempty coefficient lists in ascending powers, exact from finite settings.
    Polynomials(Vec<Vec<Rational>>),
}

impl MomentBasis {
    pub(crate) fn try_new(settings: &MomentBasisSettings) -> Result<Self> {
        // Standalone evaluators have no histogram layout that would reject the count.
        let count = |degree: usize| {
            degree
                .checked_add(1)
                .filter(|&count| binning::validate_bin_count(count).is_ok())
                .ok_or_else(|| {
                    ObservableError::InvalidDefinition(format!(
                        "moment degree {degree} exceeds the supported number of discrete bins"
                    ))
                })
        };
        match settings {
            MomentBasisSettings::Monomial { degree } => Ok(Self::Monomial {
                count: count(*degree)?,
            }),
            MomentBasisSettings::Legendre { degree } => Ok(Self::Legendre {
                count: count(*degree)?,
            }),
            MomentBasisSettings::Polynomials { coefficients } => {
                if coefficients.is_empty() || coefficients.iter().any(Vec::is_empty) {
                    return Err(ObservableError::InvalidDefinition(
                        "moment polynomials must be nonempty lists of coefficients".into(),
                    ));
                }
                coefficients
                    .iter()
                    .map(|polynomial| {
                        polynomial
                            .iter()
                            .map(|&coefficient| Rational::try_from(coefficient))
                            .collect::<StdResult<Vec<_>, _>>()
                    })
                    .collect::<StdResult<Vec<_>, _>>()
                    .map(Self::Polynomials)
                    .map_err(|error| {
                        ObservableError::InvalidDefinition(format!(
                            "moment polynomial coefficients must be finite: {error}"
                        ))
                    })
            }
        }
    }

    /// The number of moments, each filling one discrete bin. See the type-level example.
    pub fn count(&self) -> usize {
        match self {
            MomentBasis::Monomial { count } | MomentBasis::Legendre { count } => *count,
            MomentBasis::Polynomials(polynomials) => polynomials.len(),
        }
    }

    /// Append one discrete entry per moment, weighted by the moment's value at `x`.
    /// A nonfinite `x` makes every modifier nonfinite, including constant moments,
    /// so the object's moments are omitted together rather than partially filled.
    fn push_entries<Scalar: ObservableScalar>(
        &self,
        x: &Scalar,
        entries: &mut ObservableEntries<Scalar>,
    ) {
        if !x.is_finite() {
            entries.extend(
                (0..self.count()).map(|index| ObservableEntry::weighted_discrete(index, x.clone())),
            );
            return;
        }
        match self {
            MomentBasis::Monomial { count } => {
                let mut power = x.one();
                for index in 0..*count {
                    if index > 0 {
                        power *= x;
                    }
                    entries.push(ObservableEntry::weighted_discrete(index, power.clone()));
                }
            }
            MomentBasis::Legendre { count } => {
                // (n + 1) P_{n+1}(x) = (2n + 1) x P_n(x) - n P_{n-1}(x).
                let mut previous = x.zero();
                let mut current = x.one();
                for degree in 0..*count {
                    entries.push(ObservableEntry::weighted_discrete(degree, current.clone()));
                    if degree + 1 < *count {
                        let next = (x.from_usize(2 * degree + 1) * x * &current
                            - x.from_usize(degree) * &previous)
                            / x.from_usize(degree + 1);
                        previous = mem::replace(&mut current, next);
                    }
                }
            }
            MomentBasis::Polynomials(polynomials) => {
                for (index, coefficients) in polynomials.iter().enumerate() {
                    let (leading, lower) = coefficients
                        .split_last()
                        .expect("compiled moment polynomials are nonempty");
                    let value = lower
                        .iter()
                        .rev()
                        .fold(x.from_rational(leading), |value, coefficient| {
                            value * x + x.from_rational(coefficient)
                        });
                    entries.push(ObservableEntry::weighted_discrete(index, value));
                }
            }
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub(crate) enum ResolvedQuantityComputation {
    Scalar(ScalarProjection),
    Count,
    Pair {
        quantity: PairQuantity,
        pairing: PairingMode,
        order: QuantityOrder,
    },
    Moments {
        projection: ScalarProjection,
        basis: MomentBasis,
    },
}

impl ResolvedQuantityComputation {
    fn coordinate_kind(&self) -> ObservableCoordinateKind {
        match self {
            ResolvedQuantityComputation::Scalar(_) | ResolvedQuantityComputation::Pair { .. } => {
                ObservableCoordinateKind::Continuous
            }
            ResolvedQuantityComputation::Count | ResolvedQuantityComputation::Moments { .. } => {
                ObservableCoordinateKind::Discrete
            }
        }
    }

    fn process_momenta<Scalar: ObservableScalar>(
        &self,
        momenta: &[&FourMomentum<Scalar>],
        event: &PreparedEvent<'_, Scalar>,
    ) -> ObservableEntries<Scalar> {
        match self {
            ResolvedQuantityComputation::Scalar(projection) => projection
                .project(momenta, event)
                .into_iter()
                .map(ObservableEntry::unit_continuous)
                .collect(),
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
                    let mut keyed = SmallVec::<[(Scalar, Scalar); 8]>::new();
                    for left_index in 0..momenta.len() {
                        for right_index in left_index + 1..momenta.len() {
                            let value =
                                quantity.project_momenta(momenta[left_index], momenta[right_index]);
                            keyed.push((value.clone(), value));
                        }
                    }
                    sort_by_keys(&mut keyed, *order);
                    keyed
                        .into_iter()
                        .map(|(_, value)| ObservableEntry::unit_continuous(value))
                        .collect()
                }
            },
            ResolvedQuantityComputation::Moments { projection, basis } => {
                let mut entries = ObservableEntries::new();
                for value in projection.project(momenta, event) {
                    basis.push_entries(&value, &mut entries);
                }
                entries
            }
        }
    }

    fn supports_misbinning_mitigation(&self) -> bool {
        matches!(
            self,
            ResolvedQuantityComputation::Scalar(_) | ResolvedQuantityComputation::Pair { .. }
        )
    }

    /// See [`ObservableDefinition::is_outgoing_scale_invariant`]. Counts never read
    /// momenta, and `DeltaR` pairs are sorted by their own direction-only value.
    fn is_outgoing_scale_invariant(&self, entry_selection: EntrySelection) -> bool {
        match self {
            ResolvedQuantityComputation::Count => true,
            ResolvedQuantityComputation::Pair { quantity, .. } => match quantity {
                PairQuantity::DeltaR => true,
            },
            ResolvedQuantityComputation::Scalar(projection)
            | ResolvedQuantityComputation::Moments { projection, .. } => {
                projection.is_outgoing_scale_invariant(entry_selection)
            }
        }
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
        let momenta = self.source.collect_momenta(event);
        self.computation.process_momenta(&momenta, event)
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

    fn smooth_quantity(&self) -> StdResult<SmoothQuantity<'_>, NonSmoothQuantity> {
        let QuantitySourceDefinition::Particle { pdgs } = &self.source else {
            return Err(NonSmoothQuantity::JetSource);
        };
        match &self.computation {
            ResolvedQuantityComputation::Count => Ok(SmoothQuantity::Constant),
            ResolvedQuantityComputation::Moments { projection, basis } => {
                Ok(SmoothQuantity::ParticleMoments {
                    pdgs,
                    projection,
                    basis,
                })
            }
            ResolvedQuantityComputation::Scalar(_) | ResolvedQuantityComputation::Pair { .. } => {
                Err(NonSmoothQuantity::ValueDependentBins)
            }
        }
    }

    /// Jet clustering may apply dimensionful cuts, so jets are never certified.
    fn is_outgoing_scale_invariant(&self, entry_selection: EntrySelection) -> bool {
        match self.source {
            QuantitySourceDefinition::Particle { .. } => self
                .computation
                .is_outgoing_scale_invariant(entry_selection),
            QuantitySourceDefinition::Jet { .. } => false,
        }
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
pub(crate) enum ObservableDefinition {
    Integral(IntegralDefinition),
    ObjectQuantity(ObjectQuantityDefinition),
    Metadata(MetadataQuantityDefinition),
}

/// A quantity as a smooth function of the outgoing momenta, before its histogram
/// layout. See [`crate::SmoothDualSpec`].
pub(crate) enum SmoothQuantity<'a> {
    Constant,
    ParticleMoments {
        pdgs: &'a [isize],
        projection: &'a ScalarProjection,
        basis: &'a MomentBasis,
    },
}

/// Why a quantity is no smooth function of the outgoing momenta.
pub(crate) enum NonSmoothQuantity {
    JetSource,
    ValueDependentBins,
}

impl ObservableDefinition {
    /// See [`crate::ObservableBundleDefinition::smooth_dual_spec`]. Integrals and
    /// metadata do not read momenta, and particle counts are fixed by the identities
    /// of the outgoing particles.
    pub(crate) fn smooth_quantity(&self) -> StdResult<SmoothQuantity<'_>, NonSmoothQuantity> {
        match self {
            ObservableDefinition::Integral(_) | ObservableDefinition::Metadata(_) => {
                Ok(SmoothQuantity::Constant)
            }
            ObservableDefinition::ObjectQuantity(definition) => definition.smooth_quantity(),
        }
    }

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
        }
    }

    pub(crate) fn coordinate_kind(&self) -> ObservableCoordinateKind {
        match self {
            ObservableDefinition::Integral(_) | ObservableDefinition::Metadata(_) => {
                ObservableCoordinateKind::Discrete
            }
            ObservableDefinition::ObjectQuantity(definition) => definition.coordinate_kind(),
        }
    }

    /// Whether every entry, selected with `entry_selection`, is unchanged when all
    /// outgoing spatial momenta are multiplied by one common positive factor, with
    /// on-shell energies and fixed incoming momenta: the quantity is homogeneous of
    /// degree zero in the outgoing spatial momenta. Only direction-only projections
    /// (`CosTheta` against a fixed beam, pseudorapidity, `DeltaR`), counts, integrals
    /// and metadata are certified; energies, transverse momenta, rapidities, masses and
    /// jets are not, since they depend on the scale or on the masses.
    pub(crate) fn is_outgoing_scale_invariant(&self, entry_selection: EntrySelection) -> bool {
        match self {
            ObservableDefinition::Integral(_) | ObservableDefinition::Metadata(_) => true,
            ObservableDefinition::ObjectQuantity(definition) => {
                definition.is_outgoing_scale_invariant(entry_selection)
            }
        }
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

/// Stably sort `(sort key, value)` pairs by their keys; see [`compare_sort_keys`].
fn sort_by_keys<Scalar: ObservableScalar, Value>(
    keyed: &mut [(Scalar, Value)],
    order: QuantityOrder,
) {
    keyed.sort_by(|(lhs, _), (rhs, _)| compare_sort_keys(lhs, rhs, order));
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

impl ObservablePhase {
    /// The projected part of `weight * modifier * coefficient`.
    pub(crate) fn project_product<Scalar: ObservableScalar>(
        self,
        weight: &Complex<Scalar>,
        modifier: &Complex<Scalar>,
        coefficient: &Scalar,
    ) -> Scalar {
        match self {
            ObservablePhase::Real => {
                Self::range_safe_product([&weight.re, &modifier.re, coefficient])
                    - Self::range_safe_product([&weight.im, &modifier.im, coefficient])
            }
            ObservablePhase::Imag => {
                Self::range_safe_product([&weight.re, &modifier.im, coefficient])
                    + Self::range_safe_product([&weight.im, &modifier.re, coefficient])
            }
        }
    }

    /// Multiply the factors of smallest and largest magnitude first. Their product
    /// lies between them, unless all three factors lie on the same side of one and
    /// the last multiplication moves it further from one. With normal factors, the
    /// intermediate product therefore leaves the normal range only if the result does.
    fn range_safe_product<Scalar: ObservableScalar>(factors: [&Scalar; 3]) -> Scalar {
        let [mut smallest, mut middle, mut largest] =
            factors.map(|factor| (factor.absolute_magnitude(), factor));
        // A sorting network leaves the order of incomparable NaN factors arbitrary.
        if middle.0 < smallest.0 {
            mem::swap(&mut smallest, &mut middle);
        }
        if largest.0 < middle.0 {
            mem::swap(&mut middle, &mut largest);
        }
        if middle.0 < smallest.0 {
            mem::swap(&mut smallest, &mut middle);
        }
        smallest.1.clone() * largest.1 * middle.1
    }
}

#[cfg(test)]
mod tests {
    use super::{QuantityOrder, compare_sort_keys};
    use crate::ObservablePhase;
    use spenso::algebra::complex::Complex;

    #[test]
    fn weight_products_avoid_premature_underflow_and_overflow() {
        let power = |exponent: i32| 2.0_f64.powi(exponent);
        for (exponents, expected) in [
            ([-600, -500, 1000], power(-100)),
            ([600, 500, -1000], power(100)),
            // Products outside the binary64 range still leave it.
            ([-600, -500, 10], 0.0),
            ([600, 500, 10], f64::INFINITY),
        ] {
            let [a, b, c] = exponents.map(power);
            for [weight, modifier, coefficient] in [
                [a, b, c],
                [a, c, b],
                [b, a, c],
                [b, c, a],
                [c, a, b],
                [c, b, a],
            ] {
                let real = |value| Complex::new(value, 0.0);
                let imaginary = |value| Complex::new(0.0, value);
                for (phase, weight, modifier, expected) in [
                    (
                        ObservablePhase::Real,
                        real(-weight),
                        real(modifier),
                        -expected,
                    ),
                    (
                        ObservablePhase::Imag,
                        imaginary(weight),
                        real(modifier),
                        expected,
                    ),
                    (
                        ObservablePhase::Imag,
                        real(weight),
                        imaginary(modifier),
                        expected,
                    ),
                    (
                        ObservablePhase::Real,
                        imaginary(weight),
                        imaginary(modifier),
                        -expected,
                    ),
                ] {
                    assert_eq!(
                        phase.project_product(&weight, &modifier, &coefficient),
                        expected,
                        "{phase:?}: {weight:?} * {modifier:?} * {coefficient:e}"
                    );
                }
            }
        }
        assert!(
            ObservablePhase::Real
                .project_product(&Complex::new(f64::NAN, 0.0), &Complex::new(1.0, 0.0), &2.0)
                .is_nan()
        );
    }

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
