//! Physical classification of connected UV components and the auditable
//! resolution of their renormalization scheme.
//!
//! [`SpinneyClass`] is derived once per connected component from its dummy-free
//! boundary, the physical edge masses, the model's particle data and the
//! apparent degree of divergence. A [`SchemeResolver`] maps it to an
//! [`ApproximationType`] and records why.
use std::borrow::Cow;
use std::collections::BTreeSet;
#[cfg(feature = "python")]
use std::convert::Infallible;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::num::NonZeroU32;
use std::str::FromStr;

use bincode_trait_derive::{Decode, Encode};
use idenso::dirac::AGS;
use itertools::Itertools;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, Flow, Hedge};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike, SubSetOps};
#[cfg(feature = "python")]
use pyo3::exceptions::PyValueError;
#[cfg(feature = "python")]
use pyo3::types::PyString;
#[cfg(feature = "python")]
use pyo3::{Borrowed, Bound, FromPyObject, IntoPyObject, PyAny, PyErr, Python};
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomCore, Symbol};
use thiserror::Error;

use crate::graph::{FeynmanGraph, Graph};
use crate::model::{Model, Particle, ParticleId, ParticleIdGammaLoopExt};
use crate::numerator::ufo::UFO;
use crate::uv::settings::{
    CTIdentifier, DuplicateOverrideError, RenormalizationPrescriptionSettings,
    RenormalizationPreset,
};
use crate::uv::uv_graph::UVE;
use crate::uv::{ApproximationType, UVgenerationSettings, UltravioletGraph};

/// How the boundary legs attach to a connected component.
///
/// Settings and diagnostics write it as `vacuum`, `tadpole`, `self_energy` or
/// `vertex(n)`.
///
/// ```
/// use gammalooprs::uv::ComponentTopology;
///
/// assert_eq!("vertex(3)".parse(), Ok(ComponentTopology::Vertex(3)));
/// assert_eq!(ComponentTopology::SelfEnergy.to_string(), "self_energy");
/// assert!("vertex(2)".parse::<ComponentTopology>().is_err());
/// ```
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, Encode, Decode,
)]
#[serde(into = "String", try_from = "String")]
pub enum ComponentTopology {
    /// No boundary leg.
    Vacuum,
    /// Every leg enters at one vertex, so no external momentum flows through
    /// the component. This includes the two-leg seagull.
    Tadpole,
    /// Two legs at distinct vertices.
    SelfEnergy,
    /// This many legs, at least three, not all at one vertex.
    Vertex(usize),
}

impl ComponentTopology {
    fn of(legs: &[BoundaryLeg<'_>]) -> Self {
        match legs {
            [] => Self::Vacuum,
            [first, rest @ ..] if rest.iter().all(|leg| leg.vertex == first.vertex) => {
                Self::Tadpole
            }
            [_, _] => Self::SelfEnergy,
            _ => Self::Vertex(legs.len()),
        }
    }
}

impl Display for ComponentTopology {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            Self::Vacuum => write!(f, "vacuum"),
            Self::Tadpole => write!(f, "tadpole"),
            Self::SelfEnergy => write!(f, "self_energy"),
            Self::Vertex(legs) => write!(f, "vertex({legs})"),
        }
    }
}

/// A component topology that is not one of the accepted names.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error(
    "unknown component topology `{0}`; expected `vacuum`, `tadpole`, `self_energy` or `vertex(n)` with n >= 3"
)]
pub struct ParseComponentTopologyError(String);

impl FromStr for ComponentTopology {
    type Err = ParseComponentTopologyError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "vacuum" => Ok(Self::Vacuum),
            "tadpole" => Ok(Self::Tadpole),
            "self_energy" => Ok(Self::SelfEnergy),
            _ => value
                .strip_prefix("vertex(")
                .and_then(|legs| legs.strip_suffix(')'))
                .and_then(|legs| legs.parse().ok())
                .filter(|legs| *legs >= 3)
                .map(Self::Vertex)
                .filter(|vertex| vertex.to_string() == value)
                .ok_or_else(|| ParseComponentTopologyError(value.to_owned())),
        }
    }
}

impl From<ComponentTopology> for String {
    fn from(topology: ComponentTopology) -> Self {
        topology.to_string()
    }
}

impl TryFrom<String> for ComponentTopology {
    type Error = ParseComponentTopologyError;

    fn try_from(value: String) -> Result<Self, Self::Error> {
        value.parse()
    }
}

/// The fixed names are an enumeration, so completion can offer them.
impl JsonSchema for ComponentTopology {
    fn schema_name() -> Cow<'static, str> {
        "ComponentTopology".into()
    }

    fn json_schema(_: &mut SchemaGenerator) -> Schema {
        json_schema!({
            "description": "How the boundary legs attach to a component: `vacuum` without legs, `tadpole` if all legs enter at one vertex, `self_energy` for two legs at distinct vertices and `vertex(n)` for n >= 3 legs.",
            "anyOf": [
                {
                    "type": "string",
                    "enum": [Self::Vacuum, Self::Tadpole, Self::SelfEnergy],
                },
                {
                    "type": "string",
                    "pattern": r"^vertex\(([3-9]|[1-9][0-9]+)\)$",
                },
            ],
        })
    }
}

/// Python reads and writes the topology as its settings name.
#[cfg(feature = "python")]
impl<'py> IntoPyObject<'py> for ComponentTopology {
    type Target = PyString;
    type Output = Bound<'py, Self::Target>;
    type Error = Infallible;

    fn into_pyobject(self, py: Python<'py>) -> Result<Self::Output, Self::Error> {
        self.to_string().into_pyobject(py)
    }
}

#[cfg(feature = "python")]
impl<'a, 'py> FromPyObject<'a, 'py> for ComponentTopology {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        value
            .extract::<String>()?
            .parse::<Self>()
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }
}

/// The part a component plays in the QCD subtraction operator `T` of
/// [arXiv:2203.11038](https://arxiv.org/abs/2203.11038), Eq. 4.26.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RenormalizationRole {
    /// Apparent degree zero, the generic member of `V_0`.
    Logarithmic,
    /// `ggH` or `c̄cH`: member of `V_0` by its true local degree zero, although
    /// power counting before the Dirac and Lorentz algebra can give one.
    LogarithmicScalarVertex,
    /// Degree-one vertex of three vectors or ghosts, of which at most one is
    /// massive, `V_1`.
    LinearVertex,
    /// Two-point function of massless vectors or ghosts.
    MasslessGaugeSelfEnergy,
    /// Degree-one two-point function diagonal in a massless fermion.
    MasslessFermionSelfEnergy,
    /// Degree-one two-point function the on-shell operator accepts, diagonal
    /// in the massive quark with this PDG code.
    MassiveQuarkSelfEnergy { quark: NonZeroU32 },
    /// Two-point function with a massive boson on its boundary. The on-shell
    /// construction for it is left to future work in the reference.
    MassiveBosonSelfEnergy,
    /// Outside the cases above, including models without spin or colour data.
    Unclassified,
}

impl Display for RenormalizationRole {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.write_str(match self {
            Self::Logarithmic => "logarithmic component",
            Self::LogarithmicScalarVertex => "gauge-gauge-scalar vertex of true degree zero",
            Self::LinearVertex => "linear gauge or ghost vertex",
            Self::MasslessGaugeSelfEnergy => "massless gauge or ghost self-energy",
            Self::MasslessFermionSelfEnergy => "massless fermion self-energy",
            Self::MassiveQuarkSelfEnergy { .. } => "massive quark self-energy",
            Self::MassiveBosonSelfEnergy => "massive boson self-energy",
            Self::Unclassified => "unclassified component",
        })
    }
}

/// Physical masses of a set of lines, including per-edge overrides.
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub struct LineMasses {
    massless: usize,
    // Sorted; `from_iter` is the only writer.
    massive: Vec<Atom>,
}

impl LineMasses {
    /// Number of massless lines.
    pub fn massless(&self) -> usize {
        self.massless
    }

    /// Masses of the massive lines, sorted and with multiplicity.
    pub fn massive(&self) -> &[Atom] {
        &self.massive
    }
}

impl FromIterator<Atom> for LineMasses {
    fn from_iter<I: IntoIterator<Item = Atom>>(masses: I) -> Self {
        let (massless, mut massive): (Vec<_>, Vec<_>) = masses.into_iter().partition(Atom::is_zero);
        massive.sort();
        Self {
            massless: massless.len(),
            massive,
        }
    }
}

/// Physical identity of one connected UV component.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpinneyClass {
    /// Canonical boundary multiset, internal particles and topology.
    pub identifier: CTIdentifier,
    pub role: RenormalizationRole,
    pub loops: usize,
    /// Apparent degree from [`UltravioletGraph::compute_dod`], before the Dirac
    /// and Lorentz algebra of the numerator.
    pub dod: i32,
    pub boundary_masses: LineMasses,
    pub internal_masses: LineMasses,
    /// Whether an edge or vertex numerator of the component contains `gamma5`
    /// or a chiral projector.
    pub chiral: bool,
    /// Highest order in the external momenta that the soft operator of the
    /// `IR` scheme subtracts; negative if it vanishes.
    ///
    /// It is `dod - 1` unless a leg's own vertex factors external momenta out
    /// of the loops. These do not count in `dod` but do count in the soft
    /// expansion. The antighost momentum of a ghost self-energy is such a
    /// factor: its degree is one, yet its leading soft term is linear.
    pub soft_taylor_order: i32,
}

impl SpinneyClass {
    /// Scheme, degree, loops and the unsigned boundary species.
    pub fn label(&self, scheme: ApproximationType) -> String {
        let boundary = self
            .identifier
            .external_pdgs()
            .iter()
            .map(|pdg| pdg.abs())
            .collect::<BTreeSet<_>>();
        format!("{scheme}[d{} L{} {boundary:?}]", self.dod, self.loops)
    }

    /// Quark whose mass the on-shell operator would fix.
    pub fn on_shell_quark(&self) -> Option<NonZeroU32> {
        match self.role {
            RenormalizationRole::MassiveQuarkSelfEnergy { quark } => Some(quark),
            _ => None,
        }
    }
}

/// The degree-and-mass default of [`RenormalizationPrescriptionSettings`] that
/// covers a component.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DivergenceBucket {
    LogDivergent,
    MassivePowerDivergent,
    MasslessPowerDivergent,
}

impl Display for DivergenceBucket {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.write_str(match self {
            Self::LogDivergent => "log_divergent",
            Self::MassivePowerDivergent => "massive_power_divergent",
            Self::MasslessPowerDivergent => "massless_power_divergent",
        })
    }
}

/// The setting that selected a scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SchemeSource {
    /// Entry of `renormalization_prescription.overrides`, by position.
    Override(usize),
    /// The preset assigns this scheme to the role.
    Preset(RenormalizationRole),
    /// The preset leaves the role to a default of the prescription.
    PresetDefault {
        role: RenormalizationRole,
        bucket: DivergenceBucket,
    },
    /// No preset is active.
    Default(DivergenceBucket),
}

impl SchemeSource {
    /// Whether the active preset has no prescription for the component, so a
    /// default applies without support from the reference.
    pub fn is_unsupported(&self) -> bool {
        matches!(
            self,
            Self::PresetDefault {
                role: RenormalizationRole::MassiveBosonSelfEnergy
                    | RenormalizationRole::Unclassified,
                ..
            }
        )
    }
}

impl Display for SchemeSource {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            Self::Override(index) => write!(f, "override {index}"),
            Self::Preset(role) => write!(f, "preset, {role}"),
            Self::PresetDefault { role, bucket } if self.is_unsupported() => {
                write!(f, "{bucket}, {role} unsupported by the preset")
            }
            Self::PresetDefault { role, bucket } => write!(f, "{bucket}, {role}"),
            Self::Default(bucket) => write!(f, "{bucket}"),
        }
    }
}

/// A chosen scheme and the setting that selected it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SchemeResolution {
    pub scheme: ApproximationType,
    pub source: SchemeSource,
}

impl SchemeResolution {
    /// Quark that the preset itself put on shell. An override to `OS` is not
    /// a use of `on_shell_quarks`.
    fn preset_on_shell_quark(&self) -> Option<NonZeroU32> {
        match self.source {
            SchemeSource::Preset(RenormalizationRole::MassiveQuarkSelfEnergy { quark }) => {
                Some(quark)
            }
            _ => None,
        }
    }
}

/// A prescription whose overrides are expressed in the codes of one model.
/// See [`SchemeInventory`] for its effect on a graph.
#[derive(Debug, Clone, PartialEq)]
pub struct SchemeResolver<'a> {
    prescription: &'a RenormalizationPrescriptionSettings,
    /// Canonical identifiers of `prescription.overrides`, by position.
    overrides: Vec<CTIdentifier>,
}

impl RenormalizationPrescriptionSettings {
    /// Prepare the prescription for the components of `model`.
    ///
    /// # Errors
    ///
    /// Two overrides may be spelled differently and still select the same
    /// components, as `[-21, 21]` and `[21, 21]` do. Neither can then take
    /// effect without hiding the other.
    ///
    /// ```
    /// use gammalooprs::utils;
    /// use gammalooprs::uv::{
    ///     ApproximationType, CTIdentifier, CTRenormalizationRule,
    ///     RenormalizationPrescriptionSettings,
    /// };
    ///
    /// let rule = |legs, scheme| CTRenormalizationRule::new(CTIdentifier::new(legs, None), scheme);
    /// let prescription = RenormalizationPrescriptionSettings {
    ///     overrides: vec![
    ///         rule(vec![-21, 21], ApproximationType::IR),
    ///         rule(vec![21, 21], ApproximationType::MUV),
    ///     ],
    ///     ..Default::default()
    /// };
    /// assert!(prescription.bind(&utils::load_generic_model("sm")).is_err());
    /// ```
    pub fn bind(&self, model: &Model) -> Result<SchemeResolver<'_>, DuplicateOverrideError> {
        Ok(SchemeResolver {
            prescription: self,
            overrides: self.canonical_overrides(model)?,
        })
    }
}

impl SchemeResolver<'_> {
    /// Select the scheme of one connected component.
    ///
    /// A matching override wins, then the active preset, then the prescription's
    /// degree-and-mass defaults.
    pub fn resolve(&self, class: &SpinneyClass) -> SchemeResolution {
        if let Some(index) = self.matching_override(&class.identifier) {
            return SchemeResolution {
                scheme: self.prescription.overrides[index].prescription,
                source: SchemeSource::Override(index),
            };
        }

        let bucket = if class.dod == 0 {
            DivergenceBucket::LogDivergent
        } else if class.boundary_masses.massive().is_empty() {
            DivergenceBucket::MasslessPowerDivergent
        } else {
            DivergenceBucket::MassivePowerDivergent
        };
        match self.prescription.preset {
            RenormalizationPreset::Custom => SchemeResolution {
                scheme: self.prescription.default_scheme(bucket),
                source: SchemeSource::Default(bucket),
            },
            RenormalizationPreset::QcdHybrid => self.resolve_qcd_hybrid(class.role, bucket),
        }
    }

    /// Position of the most specific matching override. Fixing the internal
    /// particles is more specific than fixing the topology; among equally
    /// specific rules the first wins.
    fn matching_override(&self, candidate: &CTIdentifier) -> Option<usize> {
        self.overrides
            .iter()
            .enumerate()
            .filter(|(_, pattern)| pattern.matches(candidate))
            .min_by_key(|(_, pattern)| {
                (
                    pattern.internal_pdg_set.is_none(),
                    pattern.topology.is_none(),
                )
            })
            .map(|(index, _)| index)
    }

    fn resolve_qcd_hybrid(
        &self,
        role: RenormalizationRole,
        bucket: DivergenceBucket,
    ) -> SchemeResolution {
        let preset = |scheme| SchemeResolution {
            scheme,
            source: SchemeSource::Preset(role),
        };
        let default = |bucket| SchemeResolution {
            scheme: self.prescription.default_scheme(bucket),
            source: SchemeSource::PresetDefault { role, bucket },
        };
        match role {
            RenormalizationRole::Logarithmic | RenormalizationRole::LogarithmicScalarVertex => {
                default(DivergenceBucket::LogDivergent)
            }
            // The massless limit of the on-shell operator is the soft one.
            RenormalizationRole::LinearVertex
            | RenormalizationRole::MasslessGaugeSelfEnergy
            | RenormalizationRole::MasslessFermionSelfEnergy => preset(ApproximationType::IR),
            RenormalizationRole::MassiveQuarkSelfEnergy { quark }
                if self
                    .prescription
                    .on_shell_quarks
                    .as_ref()
                    .is_none_or(|selected| selected.contains(&quark)) =>
            {
                preset(ApproximationType::OS)
            }
            RenormalizationRole::MassiveQuarkSelfEnergy { .. }
            | RenormalizationRole::MassiveBosonSelfEnergy
            | RenormalizationRole::Unclassified => default(bucket),
        }
    }
}

/// One connected component and the scheme chosen for it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComponentScheme {
    pub graph: String,
    pub edges: Vec<EdgeIndex>,
    pub class: SpinneyClass,
    pub resolution: SchemeResolution,
}

impl Display for ComponentScheme {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        let identifier = &self.class.identifier;
        write!(
            f,
            "{} edges {:?}: {} {} boundary {:?} ({}){}",
            self.graph,
            self.edges.iter().map(|edge| edge.0).collect::<Vec<_>>(),
            self.class.label(self.resolution.scheme),
            identifier
                .topology
                .map_or_else(String::new, |topology| topology.to_string()),
            identifier.external_pdgs(),
            self.resolution.source,
            if self.class.chiral { " [chiral]" } else { "" },
        )
    }
}

/// Every divergent connected component of one or more graphs with its scheme,
/// including the components left unsubtracted.
///
/// The inventory classifies components one by one. It does not say whether
/// their nested and disjoint combinations can be subtracted together: graph
/// generation checks each wood and can still refuse it.
///
/// An override or on-shell species usually occurs in only some graphs of a
/// process. [`merge`](Self::merge) the inventories of all its graphs before
/// treating an unused one as a mistake.
///
/// ```
/// use gammalooprs::graph::Graph;
/// use gammalooprs::uv::{ApproximationType, RenormalizationPreset, UVgenerationSettings};
/// use gammalooprs::{initialisation, utils};
///
/// # fn main() -> color_eyre::Result<()> {
/// initialisation::initialise()?;
/// let graph = Graph::from_dot(
///     r#"digraph top_self_energy {
///         ext [style=invis]
///         ext -> v1:0 [id=0 particle=t]
///         v2:1 -> ext [id=1 particle=t]
///         v1 -> v2 [id=2 particle=t lmb_id=0]
///         v1 -> v2 [id=3 particle=g]
///     }"#,
///     &utils::load_generic_model("sm"),
/// )?
/// .remove(0);
/// let mut settings = UVgenerationSettings::default();
/// settings.renormalization_prescription.preset = RenormalizationPreset::QcdHybrid;
///
/// let inventory = graph.uv_scheme_inventory(&graph.full_filter(), &settings)?;
/// let [component] = inventory.components.as_slice() else {
///     panic!("one divergent component");
/// };
/// assert_eq!(component.resolution.scheme, ApproximationType::OS);
/// assert_eq!(component.class.on_shell_quark().map(|quark| quark.get()), Some(6));
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SchemeInventory {
    pub components: Vec<ComponentScheme>,
}

impl SchemeInventory {
    pub fn merge(&mut self, other: Self) {
        self.components.extend(other.components);
    }

    /// Positions of the overrides that selected no component, either because
    /// none matched or because a more specific rule won everywhere.
    pub fn unused_overrides(
        &self,
        prescription: &RenormalizationPrescriptionSettings,
    ) -> Vec<usize> {
        let used = self
            .components
            .iter()
            .filter_map(|component| match component.resolution.source {
                SchemeSource::Override(index) => Some(index),
                _ => None,
            })
            .collect::<BTreeSet<_>>();
        (0..prescription.overrides.len())
            .filter(|index| !used.contains(index))
            .collect()
    }

    /// Entries of `on_shell_quarks` that put no component on shell: the quark
    /// has no eligible self-energy, an override decided all of them, or no
    /// preset is active.
    pub fn unused_on_shell_quarks(
        &self,
        prescription: &RenormalizationPrescriptionSettings,
    ) -> BTreeSet<NonZeroU32> {
        let used = self
            .components
            .iter()
            .filter_map(|component| component.resolution.preset_on_shell_quark())
            .collect::<BTreeSet<_>>();
        prescription
            .on_shell_quarks
            .iter()
            .flatten()
            .filter(|quark| !used.contains(quark))
            .copied()
            .collect()
    }

    /// Components for which the active preset has no prescription.
    pub fn unsupported(&self) -> impl Iterator<Item = &ComponentScheme> {
        self.components
            .iter()
            .filter(|component| component.resolution.source.is_unsupported())
    }
}

impl Display for SchemeInventory {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{}", self.components.iter().format("\n"))
    }
}

/// One leg of the dummy-free boundary of a component.
struct BoundaryLeg<'a> {
    hedge: Hedge,
    vertex: NodeIndex,
    flow: Flow,
    /// Particle entering the component: an outgoing one counts as its antiparticle.
    incoming: ParticleId,
    particle: &'a Particle,
    /// Physical mass of the edge, which can differ from that of the particle.
    mass: Atom,
}

impl BoundaryLeg<'_> {
    /// Whether the same particle enters through one leg and leaves through the other.
    fn is_conjugate_to(&self, other: &Self) -> bool {
        self.particle.antiparticle == other.incoming
    }

    fn is_gauge(&self) -> bool {
        self.particle.is_vector() || self.particle.is_ghost()
    }
}

/// Boundary spinor ports of a component accepted by the on-shell operator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct OnShellQuarkPorts {
    pub(crate) outgoing: Hedge,
    pub(crate) incoming: Hedge,
    /// PDG code of the quark that runs through the component.
    quark: NonZeroU32,
}

impl TryFrom<&[BoundaryLeg<'_>]> for OnShellQuarkPorts {
    type Error = OnShellPortError;

    /// The domain check shared by the on-shell operator and the classifier.
    /// Massless quarks pass: both subtraction points then vanish.
    fn try_from(legs: &[BoundaryLeg<'_>]) -> Result<Self, Self::Error> {
        let [left, right] = legs else {
            return Err(OnShellPortError::NotAQuarkTwoPointFunction);
        };
        if [left, right]
            .iter()
            .any(|leg| !leg.particle.is_spinor() || leg.particle.color.abs() != 3)
        {
            return Err(OnShellPortError::NotAQuarkTwoPointFunction);
        }
        let port = |flow| legs.iter().find(|leg| leg.flow == flow);
        let outgoing = port(Flow::Source).ok_or(OnShellPortError::NoOutgoingPort)?;
        let incoming = port(Flow::Sink).ok_or(OnShellPortError::NoIncomingPort)?;
        let quark = u32::try_from(left.particle.pdg_code.max(right.particle.pdg_code))
            .ok()
            .and_then(NonZeroU32::new)
            .filter(|_| left.is_conjugate_to(right))
            .ok_or(OnShellPortError::FlavourChanging)?;
        if incoming.mass != outgoing.mass {
            return Err(OnShellPortError::UnequalMasses);
        }
        Ok(Self {
            outgoing: outgoing.hedge,
            incoming: incoming.hedge,
            quark,
        })
    }
}

/// Why a component is outside the domain of the on-shell operator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub(crate) enum OnShellPortError {
    #[error("OS requires a quark two-point component")]
    NotAQuarkTwoPointFunction,
    #[error("OS requires an outgoing fermion spinor port")]
    NoOutgoingPort,
    #[error("OS requires an incoming fermion spinor port")]
    NoIncomingPort,
    #[error("OS requires a quark and its antiquark on the component boundary")]
    FlavourChanging,
    #[error("OS component boundary fermions must have the same physical mass")]
    UnequalMasses,
}

/// The first numerator of a component that contains `gamma5` or a chiral projector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ChiralNumerator {
    kind: &'static str,
    index: usize,
    symbol: Symbol,
}

impl Display for ChiralNumerator {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{} {} contains {}", self.kind, self.index, self.symbol)
    }
}

impl Graph {
    /// Search the original factors of the component for `gamma5`, before
    /// multiplication, zero-sector pruning or Dirac simplification can hide a
    /// pair. Chiral projectors contain it implicitly. Cograph factors and
    /// external-state projectors are outside the component.
    pub(crate) fn chiral_numerator(&self, component: &SuBitGraph) -> Option<ChiralNumerator> {
        let chiral = [
            AGS.gamma5, AGS.projm, AGS.projp, UFO.gamma5, UFO.projm, UFO.projp,
        ];
        let edges = self
            .underlying
            .iter_edges_of(component)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, data)| ("edge", edge.0, &data.data.num.value));
        let vertices = self
            .underlying
            .iter_nodes_of(component)
            .map(|(vertex, _, data)| ("vertex", vertex.0, &data.num.value));
        edges.chain(vertices).find_map(|(kind, index, numerator)| {
            chiral
                .into_iter()
                .find(|symbol| numerator.expression().contains_symbol(*symbol))
                .map(|symbol| ChiralNumerator {
                    kind,
                    index,
                    symbol,
                })
        })
    }

    pub(crate) fn on_shell_quark_ports(
        &self,
        model: &Model,
        component: &SuBitGraph,
    ) -> Result<OnShellQuarkPorts, OnShellPortError> {
        self.boundary_legs(component, model).as_slice().try_into()
    }

    fn boundary_legs<'m>(&self, component: &SuBitGraph, model: &'m Model) -> Vec<BoundaryLeg<'m>> {
        self.dummy_less_full_crown(component)
            .included_iter()
            .map(|hedge| {
                let edge = &self[self[&hedge]];
                let flow = self.underlying.flow(hedge);
                let incoming = match flow {
                    Flow::Source => edge.particle().antiparticle(model),
                    Flow::Sink => edge.particle(),
                };
                BoundaryLeg {
                    hedge,
                    vertex: self.underlying.node_id(hedge),
                    flow,
                    incoming,
                    particle: incoming.resolve(model),
                    mass: edge.mass_atom(model),
                }
            })
            .collect()
    }

    fn identify(
        &self,
        component: &SuBitGraph,
        legs: &[BoundaryLeg<'_>],
        model: &Model,
    ) -> CTIdentifier {
        let external_pdgs = legs
            .iter()
            .map(|leg| {
                leg.particle
                    .pdg_code
                    .try_into()
                    .expect("validated particle PDG codes must fit in isize")
            })
            .collect();
        CTIdentifier::new(external_pdgs, Some(self.internal_pdg_set(component, model)))
            .with_topology(ComponentTopology::of(legs))
    }

    pub(super) fn component_identifier(
        &self,
        component: &SuBitGraph,
        model: &Model,
    ) -> CTIdentifier {
        self.identify(component, &self.boundary_legs(component, model), model)
    }

    pub(super) fn component_class(
        &self,
        component: &SuBitGraph,
        model: &Model,
        dod: i32,
    ) -> SpinneyClass {
        let legs = self.boundary_legs(component, model);
        let is_ghost_self_energy =
            legs.len() == 2 && legs.iter().all(|leg| leg.particle.is_ghost());
        SpinneyClass {
            identifier: self.identify(component, &legs, model),
            role: RenormalizationRole::of(&legs, dod),
            loops: self.n_loops(component),
            dod,
            internal_masses: self
                .paired_edges(component)
                .into_iter()
                .map(|edge| self[edge].mass_atom(model))
                .collect(),
            chiral: self.chiral_numerator(component).is_some(),
            soft_taylor_order: if is_ghost_self_energy && dod == 1 {
                1
            } else {
                dod - 1
            },
            boundary_masses: legs.into_iter().map(|leg| leg.mass).collect(),
        }
    }

    /// Classify every divergent connected component of `subgraph` with the
    /// graph's model and record the scheme that `settings` assign to it. The
    /// inventory is empty when UV subtraction is disabled. The dummy lines of
    /// `subgraph` are in no component.
    ///
    /// # Errors
    ///
    /// Fails if two overrides select the same components of the model.
    pub fn uv_scheme_inventory(
        &self,
        subgraph: &SuBitGraph,
        settings: &UVgenerationSettings,
    ) -> Result<SchemeInventory, DuplicateOverrideError> {
        if !settings.subtract_uv {
            return Ok(SchemeInventory::default());
        }
        let resolver = settings.renormalization_prescription.bind(&self.model)?;
        let mut components = self
            .spinneys(&subgraph.intersection(&self.no_dummy()))
            .into_iter()
            .filter(|spinney| self.underlying.connected_components(spinney).len() == 1)
            .filter_map(|spinney| {
                let dod = self.compute_dod(&spinney.filter);
                (dod >= 0).then(|| {
                    let class = self.component_class(&spinney.filter, &self.model, dod);
                    ComponentScheme {
                        graph: self.name.clone(),
                        edges: self.paired_edges(&spinney.filter).into_iter().collect(),
                        resolution: resolver.resolve(&class),
                        class,
                    }
                })
            })
            .collect::<Vec<_>>();
        components.sort_by(|left, right| left.edges.cmp(&right.edges));
        Ok(SchemeInventory { components })
    }
}

impl RenormalizationRole {
    /// Role of a component from its boundary and apparent degree.
    fn of(legs: &[BoundaryLeg<'_>], dod: i32) -> Self {
        if dod == 0 {
            return Self::Logarithmic;
        }
        let massless = legs.iter().all(|leg| leg.mass.is_zero());
        let massless_gauge_legs = legs
            .iter()
            .filter(|leg| leg.is_gauge() && leg.mass.is_zero())
            .count();

        match legs {
            [left, right] if left.particle.is_spinor() && right.particle.is_spinor() => {
                if dod != 1 || left.flow == right.flow || !left.is_conjugate_to(right) {
                    Self::Unclassified
                } else if massless {
                    Self::MasslessFermionSelfEnergy
                } else {
                    OnShellQuarkPorts::try_from(legs).map_or(Self::Unclassified, |ports| {
                        Self::MassiveQuarkSelfEnergy { quark: ports.quark }
                    })
                }
            }
            [left, right] if massless && dod <= 2 && left.is_gauge() && right.is_gauge() => {
                Self::MasslessGaugeSelfEnergy
            }
            [left, right]
                if !massless && !left.particle.is_fermion() && !right.particle.is_fermion() =>
            {
                Self::MassiveBosonSelfEnergy
            }
            [_, _, _]
                if dod == 1
                    && massless_gauge_legs >= 2
                    && legs.iter().all(BoundaryLeg::is_gauge) =>
            {
                Self::LinearVertex
            }
            [_, _, _]
                if dod == 1
                    && massless_gauge_legs == 2
                    && legs.iter().any(|leg| {
                        leg.particle.is_scalar()
                            && !leg.particle.is_ghost()
                            && leg.particle.color == 1
                    }) =>
            {
                Self::LogarithmicScalarVertex
            }
            _ => Self::Unclassified,
        }
    }
}
