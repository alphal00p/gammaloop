use std::{
    collections::{BTreeMap, BTreeSet},
    fmt,
    ops::RangeInclusive,
    str::FromStr,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

use feynkit_graph::{DiagramId, EdgeId, FeynmanDiagram};
use feynkit_model::{Model, VertexRole};
use serde::{Deserialize, Serialize};
use symbolica::{
    atom::{Atom, AtomCore},
    graph::Graph,
    parser::ParseSettings,
};
use thiserror::Error;

use crate::{EdgeColor, NodeColor, ParticleSelector, SelectorError, VertexSelector};

#[derive(
    Debug,
    Clone,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct GraphGroupingOptions {
    pub numerical_sample_seed: u16,
    pub number_of_numerical_samples: usize,
    pub differentiate_particle_masses_only: bool,
    pub fully_numerical_substitution: bool,
    pub check_canonical_numerator: bool,
    /// Reuse external wavefunction samples for the two sides of a sewn state.
    pub symmetric_polarizations: bool,
}

impl Default for GraphGroupingOptions {
    fn default() -> Self {
        Self {
            numerical_sample_seed: 3,
            number_of_numerical_samples: 5,
            differentiate_particle_masses_only: true,
            fully_numerical_substitution: false,
            check_canonical_numerator: false,
            symmetric_polarizations: false,
        }
    }
}

#[derive(
    Debug,
    Clone,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum NumeratorGrouping {
    #[default]
    None,
    Identical(GraphGroupingOptions),
    UpToSign(GraphGroupingOptions),
    UpToScalar(GraphGroupingOptions),
}

/// How the Grassmann sign of an amplitude diagram enters its overall factor.
///
/// The *chain* convention is the one FeynKit always used: a factor
/// `InternalFermionLoopSign(-1)` for an odd number of closed fermion and ghost
/// loops, and `ExternalFermionOrderingSign(±1)`, the parity of the external
/// legs relative to the pairs (antiparticle, particle) of the open chains. It
/// reads the two odd legs of a vertex in the order antiparticle,
/// self-conjugate, particle, and so does the Wick sign for a rule that
/// declares no order; each vertex whose rule declares the other order gives
/// one more `-1` in the first factor. It is defined only when the
/// Grassmann-odd lines form non-branching chains whose open ends are a
/// particle and an antiparticle. For a rule with two self-conjugate legs the
/// chain factors take the order of the legs in the file as the direction of
/// the line: put the row of the Lorentz structure on the first of the two and
/// declare no order, or the chain sign is refused.
///
/// The *Wick* convention is one global sign `GrassmannSign(±1)` (report
/// `eq:m-Gamma`): the parity of the permutation that takes the odd fields of
/// every vertex, in its declared monomial order
/// (`feynkit_model::VertexRule::odd_leg_order`), to the propagator pairs
/// `(φ, φ̄)` followed by the external odd legs in the order of
/// [`GenerationOptions::grassmann_leg_order`]. It is defined for any vertex,
/// including vertices with three odd legs and BRST-source vertices, and
/// equals the chain sign wherever that is defined.
///
/// # Examples
///
/// ```
/// use feynkit_generator::{GenerationOptions, GrassmannSignMode};
///
/// let mode: GrassmannSignMode = "wick".parse()?;
/// assert_eq!(mode, GrassmannSignMode::Wick);
/// assert_eq!(GrassmannSignMode::default().to_string(), "auto");
/// let options = GenerationOptions::default().grassmann_signs(mode);
/// assert_eq!(options.grassmann_sign_mode(), GrassmannSignMode::Wick);
/// # Ok::<(), feynkit_generator::UnknownGrassmannSignMode>(())
/// ```
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum GrassmannSignMode {
    /// The chain factors where they are defined and agree with the Wick sign
    /// (so version-1 models keep their output), the Wick sign otherwise and
    /// whenever an external leg order is given.
    #[default]
    Auto,
    /// Always the global Wick sign.
    Wick,
    /// Always the chain factors; generation fails where they are undefined.
    Chain,
}

impl GrassmannSignMode {
    const NAMES: [(Self, &'static str); 3] = [
        (Self::Auto, "auto"),
        (Self::Wick, "wick"),
        (Self::Chain, "chain"),
    ];

    fn is_auto(&self) -> bool {
        *self == Self::Auto
    }
}

impl fmt::Display for GrassmannSignMode {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (_, name) = Self::NAMES
            .iter()
            .find(|(mode, _)| mode == self)
            .expect("every mode has a name");
        formatter.write_str(name)
    }
}

/// A name that is not one of `auto`, `wick` or `chain`.
///
/// # Examples
///
/// ```
/// use feynkit_generator::GrassmannSignMode;
///
/// let error = "global".parse::<GrassmannSignMode>().unwrap_err();
/// assert!(error.to_string().contains("global"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("unknown Grassmann sign mode '{0}'; expected 'auto', 'wick' or 'chain'")]
pub struct UnknownGrassmannSignMode(pub String);

impl FromStr for GrassmannSignMode {
    type Err = UnknownGrassmannSignMode;

    fn from_str(name: &str) -> Result<Self, Self::Err> {
        Self::NAMES
            .iter()
            .find(|(_, known)| *known == name)
            .map(|(mode, _)| *mode)
            .ok_or_else(|| UnknownGrassmannSignMode(name.to_owned()))
    }
}

/// How the Lorentz indices of the model's structures are lowered to Spenso
/// representations.
///
/// A version-2 model declares the space of a vertex index with the wrappers
/// `Bar(i)` (four-dimensional) and `Hat(i)` (`d - 4`-dimensional); an
/// unwrapped index is full (`d`-dimensional). This option chooses the
/// representations:
///
/// | space | `four_dimensional` (default) | `split` |
/// |---|---|---|
/// | full (unwrapped) | `mink(4)` | `mink(d)` |
/// | `Bar(i)` | `mink(4)` | `mink(4)` |
/// | `Hat(i)` | error | `mink(dh)` |
///
/// `d` and `dh` are the `dimension` and `hat_dimension` symbols of the model's
/// `regularization` block; `split` needs a version-2 model that declares
/// `dimension`, and a hatted slot needs `hat_dimension`. Version-1 models keep
/// their lowering in the default mode (wrappers are opaque functions there).
///
/// In the split mode a wrapped *leg* index, which a propagator or an external
/// state contracts in the full space, is embedded through a projector:
/// `Bar(idx(1,k))` becomes `spenso::PiBar(mink(d, leg), mink(4, x))` times the
/// structure with the vertex dummy `x`, and `Hat` uses
/// `spenso::PiHat(mink(d, leg), mink(dh, y))` (Idenso's
/// [`BMHV`](idenso::dirac::BMHV) embeddings). A wrapped vertex dummy is
/// lowered directly. Propagators, the slash of `PSlash` and external
/// polarisation vectors are full. The lowered numerator is the faithful
/// representation of the structures; it is not promoted to `d` dimensions
/// afterwards, and it is evaluated by Idenso's BMHV scheme
/// ([`GammaScheme::Bmhv`](idenso::dirac::GammaScheme::Bmhv)).
///
/// # Examples
///
/// ```
/// use feynkit_generator::{GenerationOptions, LorentzSpaces};
///
/// let spaces: LorentzSpaces = "split".parse()?;
/// assert_eq!(spaces, LorentzSpaces::Split);
/// assert_eq!(LorentzSpaces::default().to_string(), "four_dimensional");
/// let options = GenerationOptions::default().lorentz_spaces(spaces);
/// assert_eq!(options.lorentz_space_mode(), LorentzSpaces::Split);
/// # Ok::<(), feynkit_generator::UnknownLorentzSpaces>(())
/// ```
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum LorentzSpaces {
    /// Every Lorentz slot is four-dimensional; hatted slots are rejected.
    #[default]
    FourDimensional,
    /// Full slots in `d`, barred slots in 4 and hatted slots in `d - 4`
    /// dimensions.
    Split,
}

impl LorentzSpaces {
    const NAMES: [(Self, &'static str); 2] = [
        (Self::FourDimensional, "four_dimensional"),
        (Self::Split, "split"),
    ];

    fn is_four_dimensional(&self) -> bool {
        *self == Self::FourDimensional
    }
}

impl fmt::Display for LorentzSpaces {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (_, name) = Self::NAMES
            .iter()
            .find(|(mode, _)| mode == self)
            .expect("every mode has a name");
        formatter.write_str(name)
    }
}

/// A name that is not one of `four_dimensional` or `split`.
///
/// # Examples
///
/// ```
/// use feynkit_generator::LorentzSpaces;
///
/// let error = "bmhv".parse::<LorentzSpaces>().unwrap_err();
/// assert!(error.to_string().contains("bmhv"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("unknown Lorentz index spaces '{0}'; expected 'four_dimensional' or 'split'")]
pub struct UnknownLorentzSpaces(pub String);

impl FromStr for LorentzSpaces {
    type Err = UnknownLorentzSpaces;

    fn from_str(name: &str) -> Result<Self, Self::Err> {
        Self::NAMES
            .iter()
            .find(|(_, known)| *known == name)
            .map(|(mode, _)| *mode)
            .ok_or_else(|| UnknownLorentzSpaces(name.to_owned()))
    }
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct SelfEnergyFilterOptions {
    pub veto_massive: bool,
    pub veto_massless: bool,
    pub only_scaleless: bool,
}

impl Default for SelfEnergyFilterOptions {
    fn default() -> Self {
        Self {
            veto_massive: true,
            veto_massless: true,
            only_scaleless: false,
        }
    }
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct SnailFilterOptions {
    pub veto_attached_to_massive: bool,
    pub veto_attached_to_massless: bool,
    pub only_scaleless: bool,
}

impl Default for SnailFilterOptions {
    fn default() -> Self {
        Self {
            veto_attached_to_massive: false,
            veto_attached_to_massless: true,
            only_scaleless: false,
        }
    }
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct TadpoleFilterOptions {
    pub veto_attached_to_massive: bool,
    pub veto_attached_to_massless: bool,
    pub only_scaleless: bool,
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
pub struct SewnFilterOptions {
    pub filter_tadpoles: bool,
}

impl Default for SewnFilterOptions {
    fn default() -> Self {
        Self {
            filter_tadpoles: true,
        }
    }
}

impl Default for TadpoleFilterOptions {
    fn default() -> Self {
        Self {
            veto_attached_to_massive: true,
            veto_attached_to_massless: true,
            only_scaleless: false,
        }
    }
}

#[derive(
    Debug,
    Clone,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
#[serde(rename_all = "snake_case")]
pub enum GenerationFilter {
    SelfEnergy(SelfEnergyFilterOptions),
    Tadpoles(TadpoleFilterOptions),
    ZeroSnails(SnailFilterOptions),
    Sewn(SewnFilterOptions),
    ParticleVeto(Vec<ParticleSelector>),
    VertexAllow(Vec<VertexSelector>),
    VertexVeto(Vec<VertexSelector>),
    MaxNumberOfBridges(usize),
    CouplingOrders(BTreeMap<String, (usize, Option<usize>)>),
    LoopCountRange((usize, usize)),
    BlobRange(RangeInclusive<usize>),
    SpectatorRange(RangeInclusive<usize>),
    PerturbativeOrders(BTreeMap<String, usize>),
    FermionLoopCountRange((usize, usize)),
    FactorizedLoopTopologiesCountRange((usize, usize)),
    /// Require positive-loop diagrams to be one-particle irreducible. Tree
    /// exchange diagrams are retained; external legs never count as bridges.
    LoopOneParticleIrreducible,
    /// Keep diagrams whose total loop order, the number of loops plus the
    /// declared `loop_order` of every vertex, lies in the inclusive range.
    /// Vertex rules of a higher loop order than the range allows are removed
    /// before enumeration, and graphs with more loops than its maximum are not
    /// enumerated. The loop range itself is the separate `LoopCountRange`:
    /// include lower loop counts there to keep counterterm insertions.
    TotalLoopOrderRange((usize, usize)),
    /// Bound the number of vertices of each declared role, as inclusive
    /// `(minimum, maximum)` ranges; roles not listed are unrestricted. Rules of
    /// a role with maximum zero are removed before enumeration.
    RoleCounts(BTreeMap<VertexRole, (usize, Option<usize>)>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FilterScope {
    Graph,
    CutAmplitude,
}

impl fmt::Display for FilterScope {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Graph => "graph",
            Self::CutAmplitude => "cut amplitude",
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GenerationFilterKind {
    SelfEnergy,
    Tadpoles,
    ZeroSnails,
    Sewn,
    ParticleVeto,
    VertexAllow,
    VertexVeto,
    MaxNumberOfBridges,
    CouplingOrders,
    LoopCountRange,
    BlobRange,
    SpectatorRange,
    PerturbativeOrders,
    FermionLoopCountRange,
    FactorizedLoopTopologiesCountRange,
    LoopOneParticleIrreducible,
    TotalLoopOrderRange,
    RoleCounts,
}

impl fmt::Display for GenerationFilterKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::SelfEnergy => "self_energy",
            Self::Tadpoles => "tadpoles",
            Self::ZeroSnails => "zero_snails",
            Self::Sewn => "sewn",
            Self::ParticleVeto => "particle_veto",
            Self::VertexAllow => "vertex_allow",
            Self::VertexVeto => "vertex_veto",
            Self::MaxNumberOfBridges => "max_number_of_bridges",
            Self::LoopOneParticleIrreducible => "loop_one_particle_irreducible",
            Self::CouplingOrders => "coupling_orders",
            Self::LoopCountRange => "loop_count_range",
            Self::BlobRange => "blob_range",
            Self::SpectatorRange => "spectator_range",
            Self::PerturbativeOrders => "perturbative_orders",
            Self::FermionLoopCountRange => "fermion_loop_count_range",
            Self::FactorizedLoopTopologiesCountRange => "factorized_loop_topologies_count_range",
            Self::TotalLoopOrderRange => "total_loop_order_range",
            Self::RoleCounts => "role_counts",
        })
    }
}

impl GenerationFilter {
    pub const fn kind(&self) -> GenerationFilterKind {
        match self {
            Self::SelfEnergy(_) => GenerationFilterKind::SelfEnergy,
            Self::Tadpoles(_) => GenerationFilterKind::Tadpoles,
            Self::ZeroSnails(_) => GenerationFilterKind::ZeroSnails,
            Self::Sewn(_) => GenerationFilterKind::Sewn,
            Self::ParticleVeto(_) => GenerationFilterKind::ParticleVeto,
            Self::VertexAllow(_) => GenerationFilterKind::VertexAllow,
            Self::VertexVeto(_) => GenerationFilterKind::VertexVeto,
            Self::MaxNumberOfBridges(_) => GenerationFilterKind::MaxNumberOfBridges,
            Self::LoopOneParticleIrreducible => GenerationFilterKind::LoopOneParticleIrreducible,
            Self::CouplingOrders(_) => GenerationFilterKind::CouplingOrders,
            Self::LoopCountRange(_) => GenerationFilterKind::LoopCountRange,
            Self::BlobRange(_) => GenerationFilterKind::BlobRange,
            Self::SpectatorRange(_) => GenerationFilterKind::SpectatorRange,
            Self::PerturbativeOrders(_) => GenerationFilterKind::PerturbativeOrders,
            Self::FermionLoopCountRange(_) => GenerationFilterKind::FermionLoopCountRange,
            Self::FactorizedLoopTopologiesCountRange(_) => {
                GenerationFilterKind::FactorizedLoopTopologiesCountRange
            }
            Self::TotalLoopOrderRange(_) => GenerationFilterKind::TotalLoopOrderRange,
            Self::RoleCounts(_) => GenerationFilterKind::RoleCounts,
        }
    }
}

impl fmt::Display for GenerationFilter {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{self:?}")
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GenerationProgress {
    /// Stable pipeline stage; counts restart at each stage.
    pub stage: &'static str,
    /// Work items processed in this stage, not the number retained.
    pub completed: usize,
    /// Unknown while enumerating topologies or merging diagram groups;
    /// numerator preparation, sampling, and comparison count input diagrams.
    pub total: Option<usize>,
    /// Cumulative zero numerators removed so far in this generation run.
    pub zero_numerator_count: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenerationControl {
    Continue,
    Cancel,
}

/// Cloneable cancellation state that can be shared with another thread.
#[derive(Debug, Clone, Default)]
pub struct CancellationToken(Arc<AtomicBool>);

impl CancellationToken {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn cancel(&self) {
        self.0.store(true, Ordering::Release);
    }

    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Acquire)
    }
}

type ProgressCallback =
    Arc<dyn Fn(GenerationProgress) -> GenerationControl + Send + Sync + 'static>;
type TopologyFilter =
    Arc<dyn Fn(&Graph<NodeColor, EdgeColor>, usize) -> bool + Send + Sync + 'static>;
type CancellationCheck = Arc<dyn Fn() -> bool + Send + Sync + 'static>;
/// Receives every constructed diagram with its construction index, see
/// [`GenerationOptions::diagram_sink`].
type DiagramSink = Arc<dyn Fn(usize, FeynmanDiagram) -> Result<(), String> + Send + Sync + 'static>;

#[derive(Clone)]
pub struct GenerationOptions {
    pub(crate) threads: Option<usize>,
    pub(crate) max_vertices: Option<usize>,
    symmetrize_initial: bool,
    symmetrize_final: bool,
    symmetrize_left_right: bool,
    symmetrize_external_fermions: bool,

    pub(crate) allow_self_loops: bool,
    pub(crate) allow_zero_flow_edges: bool,
    pub(crate) graph_filters: Vec<GenerationFilter>,
    pub(crate) cut_amplitude_filters: Vec<GenerationFilter>,
    pub(crate) numerator_grouping: NumeratorGrouping,
    pub(crate) filter_zero_color: bool,
    /// Runtime-only: never serialized, so saved process definitions keep
    /// their encoding. See [`GenerationOptions::cancel_closed_loop_orientations`].
    pub(crate) cancel_closed_loop_orientations: bool,
    pub(crate) graph_prefix: String,
    pub(crate) selected_diagram_ids: Option<BTreeSet<DiagramId>>,
    pub(crate) selected_diagram_names: Option<BTreeSet<String>>,
    pub(crate) vetoed_diagram_ids: BTreeSet<DiagramId>,
    pub(crate) vetoed_diagram_names: BTreeSet<String>,
    pub(crate) loop_momentum_bases: BTreeMap<DiagramId, Vec<EdgeId>>,
    pub(crate) named_loop_momentum_bases: BTreeMap<String, Vec<EdgeId>>,
    pub(crate) forced_cuts: Vec<BTreeSet<EdgeId>>,
    pub(crate) numerator_prefactor: Atom,
    pub(crate) projector: Option<Atom>,
    pub(crate) grassmann_signs: GrassmannSignMode,
    pub(crate) grassmann_leg_order: Option<Vec<usize>>,
    pub(crate) lorentz_spaces: LorentzSpaces,
    pub(crate) cancellation: CancellationToken,
    pub(crate) cancellation_check: Option<CancellationCheck>,
    pub(crate) progress: Option<ProgressCallback>,
    pub(crate) filter: Option<TopologyFilter>,
    pub(crate) diagram_sink: Option<DiagramSink>,
    /// Runtime-only; see [`GenerationOptions::stream_canonical_names()`].
    pub(crate) stream_canonical_names: bool,
    /// Runtime-only; see [`GenerationOptions::numerator_cache_capacity()`].
    pub(crate) numerator_cache_capacity: usize,
}

/// Stable persistent portion of [`GenerationOptions`]. Callbacks and
/// cancellation state are deliberately runtime-only and are restored to their
/// defaults after deserialization.
#[derive(
    Serialize,
    Deserialize,
    PartialEq,
    Eq,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
)]
struct GenerationOptionsPersistent {
    threads: Option<usize>,
    max_vertices: Option<usize>,
    symmetrize_initial: bool,
    symmetrize_final: bool,
    symmetrize_left_right: bool,
    symmetrize_external_fermions: bool,

    allow_self_loops: bool,
    allow_zero_flow_edges: bool,
    graph_filters: Vec<GenerationFilter>,
    cut_amplitude_filters: Vec<GenerationFilter>,
    numerator_grouping: NumeratorGrouping,
    #[serde(default)]
    filter_zero_color: bool,
    graph_prefix: String,
    selected_diagram_ids: Option<BTreeSet<u128>>,
    selected_diagram_names: Option<BTreeSet<String>>,
    vetoed_diagram_ids: BTreeSet<u128>,
    vetoed_diagram_names: BTreeSet<String>,
    loop_momentum_bases: BTreeMap<u128, Vec<usize>>,
    named_loop_momentum_bases: BTreeMap<String, Vec<usize>>,
    forced_cuts: Vec<BTreeSet<usize>>,
    numerator_prefactor: String,
    projector: Option<String>,
    // Omitted from JSON at their defaults, so earlier option files and their
    // JSON stay unchanged; bincode encodes them after the earlier fields.
    #[serde(default, skip_serializing_if = "GrassmannSignMode::is_auto")]
    grassmann_signs: GrassmannSignMode,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    grassmann_leg_order: Option<Vec<usize>>,
    #[serde(default, skip_serializing_if = "LorentzSpaces::is_four_dimensional")]
    lorentz_spaces: LorentzSpaces,
}

impl From<&GenerationOptions> for GenerationOptionsPersistent {
    fn from(options: &GenerationOptions) -> Self {
        Self {
            threads: options.threads,
            max_vertices: options.max_vertices,
            symmetrize_initial: options.symmetrize_initial,
            symmetrize_final: options.symmetrize_final,
            symmetrize_left_right: options.symmetrize_left_right,
            symmetrize_external_fermions: options.symmetrize_external_fermions,

            allow_self_loops: options.allow_self_loops,
            allow_zero_flow_edges: options.allow_zero_flow_edges,
            graph_filters: options.graph_filters.clone(),
            cut_amplitude_filters: options.cut_amplitude_filters.clone(),
            numerator_grouping: options.numerator_grouping.clone(),
            filter_zero_color: options.filter_zero_color,
            graph_prefix: options.graph_prefix.clone(),
            selected_diagram_ids: options
                .selected_diagram_ids
                .as_ref()
                .map(|ids| ids.iter().map(|id| id.0).collect()),
            selected_diagram_names: options.selected_diagram_names.clone(),
            vetoed_diagram_ids: options.vetoed_diagram_ids.iter().map(|id| id.0).collect(),
            vetoed_diagram_names: options.vetoed_diagram_names.clone(),
            loop_momentum_bases: options
                .loop_momentum_bases
                .iter()
                .map(|(id, edges)| (id.0, edges.iter().map(|edge| edge.0).collect()))
                .collect(),
            named_loop_momentum_bases: options
                .named_loop_momentum_bases
                .iter()
                .map(|(name, edges)| {
                    (
                        name.clone(),
                        edges.iter().map(|edge| edge.0).collect::<Vec<_>>(),
                    )
                })
                .collect(),
            forced_cuts: options
                .forced_cuts
                .iter()
                .map(|cut| cut.iter().map(|edge| edge.0).collect())
                .collect(),
            numerator_prefactor: options.numerator_prefactor.to_canonical_string(),
            projector: options
                .projector
                .as_ref()
                .map(AtomCore::to_canonical_string),
            grassmann_signs: options.grassmann_signs,
            grassmann_leg_order: options.grassmann_leg_order.clone(),
            lorentz_spaces: options.lorentz_spaces,
        }
    }
}

impl Serialize for GenerationOptions {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        GenerationOptionsPersistent::from(self).serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for GenerationOptions {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        Self::from_persistent(GenerationOptionsPersistent::deserialize(deserializer)?)
            .map_err(serde::de::Error::custom)
    }
}

impl bincode::Encode for GenerationOptions {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        encoder: &mut E,
    ) -> Result<(), bincode::error::EncodeError> {
        bincode::Encode::encode(&GenerationOptionsPersistent::from(self), encoder)
    }
}

impl<Context> bincode::Decode<Context> for GenerationOptions {
    fn decode<D: bincode::de::Decoder<Context = Context>>(
        decoder: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        Self::from_persistent(bincode::Decode::decode(decoder)?)
            .map_err(bincode::error::DecodeError::OtherString)
    }
}

bincode::impl_borrow_decode!(GenerationOptions);

impl PartialEq for GenerationOptions {
    fn eq(&self, other: &Self) -> bool {
        GenerationOptionsPersistent::from(self) == GenerationOptionsPersistent::from(other)
    }
}

impl Eq for GenerationOptions {}

impl Default for GenerationOptions {
    fn default() -> Self {
        Self {
            threads: None,
            max_vertices: None,
            symmetrize_initial: false,
            symmetrize_final: false,
            symmetrize_left_right: false,
            symmetrize_external_fermions: false,

            allow_self_loops: false,
            allow_zero_flow_edges: false,
            graph_filters: Vec::new(),
            cut_amplitude_filters: Vec::new(),
            numerator_grouping: NumeratorGrouping::None,
            filter_zero_color: false,
            cancel_closed_loop_orientations: false,
            graph_prefix: "D".to_owned(),
            selected_diagram_ids: None,
            selected_diagram_names: None,
            vetoed_diagram_ids: BTreeSet::new(),
            vetoed_diagram_names: BTreeSet::new(),
            loop_momentum_bases: BTreeMap::new(),
            named_loop_momentum_bases: BTreeMap::new(),
            forced_cuts: Vec::new(),
            numerator_prefactor: Atom::one(),
            projector: None,
            grassmann_signs: GrassmannSignMode::Auto,
            grassmann_leg_order: None,
            lorentz_spaces: LorentzSpaces::FourDimensional,
            cancellation: CancellationToken::new(),
            cancellation_check: None,
            progress: None,
            filter: None,
            diagram_sink: None,
            stream_canonical_names: false,
            numerator_cache_capacity: Self::DEFAULT_NUMERATOR_CACHE_CAPACITY,
        }
    }
}

impl GenerationOptions {
    pub fn with_loop_count(
        mut self,
        minimum: usize,
        maximum: usize,
    ) -> Result<Self, crate::ProcessError> {
        if minimum > maximum {
            return Err(crate::ProcessError::InvalidLoopRange { minimum, maximum });
        }
        self.graph_filters
            .retain(|filter| !matches!(filter, GenerationFilter::LoopCountRange(_)));
        self.graph_filters
            .push(GenerationFilter::LoopCountRange((minimum, maximum)));
        Ok(self)
    }

    pub fn symmetrize_initial(mut self, enabled: bool) -> Self {
        self.symmetrize_initial = enabled;
        self
    }

    pub fn symmetrize_final(mut self, enabled: bool) -> Self {
        self.symmetrize_final = enabled;
        self
    }

    pub fn symmetrize_left_right(mut self, enabled: bool) -> Self {
        self.symmetrize_left_right = enabled;
        self
    }

    /// Include amplitude fermions in enabled external-state symmetry classes.
    ///
    /// This is disabled by default. Cross-section symmetry is unchanged by
    /// this amplitude-specific policy switch.
    pub fn symmetrize_external_fermions(mut self, enabled: bool) -> Self {
        self.symmetrize_external_fermions = enabled;
        self
    }

    pub fn loop_count(&self) -> RangeInclusive<usize> {
        self.graph_filters
            .iter()
            .find_map(|filter| match filter {
                GenerationFilter::LoopCountRange((minimum, maximum)) => Some(*minimum..=*maximum),
                _ => None,
            })
            .unwrap_or(0..=0)
    }

    pub fn symmetrizes_initial(&self) -> bool {
        self.symmetrize_initial
    }

    pub fn symmetrizes_final(&self) -> bool {
        self.symmetrize_final
    }

    pub fn symmetrizes_left_right(&self) -> bool {
        self.symmetrize_left_right
    }

    pub fn symmetrizes_external_fermions(&self) -> bool {
        self.symmetrize_external_fermions
    }

    fn from_persistent(persistent: GenerationOptionsPersistent) -> Result<Self, String> {
        let parse = |expression: String, field: &str| {
            Atom::parse(
                &expression,
                "feynkit_generation_options",
                ParseSettings::default(),
            )
            .map_err(|message| format!("failed to parse {field} '{expression}': {message}"))
        };
        Ok(Self {
            threads: persistent.threads,
            max_vertices: persistent.max_vertices,
            symmetrize_initial: persistent.symmetrize_initial,
            symmetrize_final: persistent.symmetrize_final,
            symmetrize_left_right: persistent.symmetrize_left_right,
            symmetrize_external_fermions: persistent.symmetrize_external_fermions,

            allow_self_loops: persistent.allow_self_loops,
            allow_zero_flow_edges: persistent.allow_zero_flow_edges,
            graph_filters: persistent.graph_filters,
            cut_amplitude_filters: persistent.cut_amplitude_filters,
            numerator_grouping: persistent.numerator_grouping,
            filter_zero_color: persistent.filter_zero_color,
            cancel_closed_loop_orientations: false,
            graph_prefix: persistent.graph_prefix,
            selected_diagram_ids: persistent
                .selected_diagram_ids
                .map(|ids| ids.into_iter().map(DiagramId).collect()),
            selected_diagram_names: persistent.selected_diagram_names,
            vetoed_diagram_ids: persistent
                .vetoed_diagram_ids
                .into_iter()
                .map(DiagramId)
                .collect(),
            vetoed_diagram_names: persistent.vetoed_diagram_names,
            loop_momentum_bases: persistent
                .loop_momentum_bases
                .into_iter()
                .map(|(id, edges)| {
                    (
                        DiagramId(id),
                        edges.into_iter().map(EdgeId).collect::<Vec<_>>(),
                    )
                })
                .collect(),
            named_loop_momentum_bases: persistent
                .named_loop_momentum_bases
                .into_iter()
                .map(|(name, edges)| (name, edges.into_iter().map(EdgeId).collect()))
                .collect(),
            forced_cuts: persistent
                .forced_cuts
                .into_iter()
                .map(|cut| cut.into_iter().map(EdgeId).collect())
                .collect(),
            numerator_prefactor: parse(persistent.numerator_prefactor, "numerator prefactor")?,
            projector: persistent
                .projector
                .map(|projector| parse(projector, "projector"))
                .transpose()?,
            grassmann_signs: persistent.grassmann_signs,
            grassmann_leg_order: persistent.grassmann_leg_order,
            lorentz_spaces: persistent.lorentz_spaces,
            cancellation: CancellationToken::new(),
            cancellation_check: None,
            progress: None,
            filter: None,
            diagram_sink: None,
            stream_canonical_names: false,
            numerator_cache_capacity: Self::DEFAULT_NUMERATOR_CACHE_CAPACITY,
        })
    }

    /// Resolve all boundary selectors to stable model IDs exactly once.
    pub(crate) fn resolve_selectors(&self, model: &Model) -> Result<Self, SelectorError> {
        fn resolve_filter(
            filter: &GenerationFilter,
            model: &Model,
        ) -> Result<GenerationFilter, SelectorError> {
            Ok(match filter {
                GenerationFilter::ParticleVeto(selectors) => GenerationFilter::ParticleVeto(
                    selectors
                        .iter()
                        .map(|selector| ParticleSelector::by_id(model, selector.resolve(model)?))
                        .collect::<Result<_, _>>()?,
                ),
                GenerationFilter::VertexAllow(selectors) => GenerationFilter::VertexAllow(
                    selectors
                        .iter()
                        .map(|selector| VertexSelector::by_id(model, selector.resolve(model)?))
                        .collect::<Result<_, _>>()?,
                ),
                GenerationFilter::VertexVeto(selectors) => GenerationFilter::VertexVeto(
                    selectors
                        .iter()
                        .map(|selector| VertexSelector::by_id(model, selector.resolve(model)?))
                        .collect::<Result<_, _>>()?,
                ),
                other => other.clone(),
            })
        }

        let mut resolved = self.clone();
        resolved.graph_filters = self
            .graph_filters
            .iter()
            .map(|filter| resolve_filter(filter, model))
            .collect::<Result<_, _>>()?;
        resolved.cut_amplitude_filters = self
            .cut_amplitude_filters
            .iter()
            .map(|filter| resolve_filter(filter, model))
            .collect::<Result<_, _>>()?;
        Ok(resolved)
    }
}

impl fmt::Debug for GenerationOptions {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("GenerationOptions")
            .field("threads", &self.threads)
            .field("max_vertices", &self.max_vertices)
            .field("allow_self_loops", &self.allow_self_loops)
            .field("allow_zero_flow_edges", &self.allow_zero_flow_edges)
            .field("graph_filters", &self.graph_filters)
            .field("cut_amplitude_filters", &self.cut_amplitude_filters)
            .field("numerator_grouping", &self.numerator_grouping)
            .field("filter_zero_color", &self.filter_zero_color)
            .field(
                "cancel_closed_loop_orientations",
                &self.cancel_closed_loop_orientations,
            )
            .field("graph_prefix", &self.graph_prefix)
            .field("selected_diagram_ids", &self.selected_diagram_ids)
            .field("selected_diagram_names", &self.selected_diagram_names)
            .field("vetoed_diagram_ids", &self.vetoed_diagram_ids)
            .field("vetoed_diagram_names", &self.vetoed_diagram_names)
            .field("loop_momentum_bases", &self.loop_momentum_bases)
            .field("named_loop_momentum_bases", &self.named_loop_momentum_bases)
            .field("forced_cuts", &self.forced_cuts)
            .field("numerator_prefactor", &self.numerator_prefactor)
            .field("projector", &self.projector)
            .field("grassmann_signs", &self.grassmann_signs)
            .field("grassmann_leg_order", &self.grassmann_leg_order)
            .field("lorentz_spaces", &self.lorentz_spaces)
            .field("cancelled", &self.cancellation.is_cancelled())
            .field("cancellation_check", &self.cancellation_check.is_some())
            .field("progress", &self.progress.is_some())
            .field("filter", &self.filter.is_some())
            .field("diagram_sink", &self.diagram_sink.is_some())
            .field("stream_canonical_names", &self.stream_canonical_names)
            .field("numerator_cache_capacity", &self.numerator_cache_capacity)
            .finish()
    }
}

impl GenerationOptions {
    /// Set the generation thread count. One runs serially on the calling thread,
    /// including numerator preparation and grouping, without creating a Rayon pool.
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads);
        self
    }

    pub fn max_vertices(mut self, max_vertices: usize) -> Self {
        self.max_vertices = Some(max_vertices);
        self
    }

    pub fn allow_self_loops(mut self, allow: bool) -> Self {
        self.allow_self_loops = allow;
        self
    }

    pub fn allow_zero_flow_edges(mut self, allow: bool) -> Self {
        self.allow_zero_flow_edges = allow;
        self
    }

    pub fn with_graph_filter(mut self, filter: GenerationFilter) -> Self {
        self.graph_filters.push(filter);
        self
    }

    pub fn with_cut_amplitude_filter(mut self, filter: GenerationFilter) -> Self {
        self.cut_amplitude_filters.push(filter);
        self
    }

    pub fn with_scoped_filter(self, scope: FilterScope, filter: GenerationFilter) -> Self {
        match scope {
            FilterScope::Graph => self.with_graph_filter(filter),
            FilterScope::CutAmplitude => self.with_cut_amplitude_filter(filter),
        }
    }

    pub fn filters(&self, scope: FilterScope) -> &[GenerationFilter] {
        match scope {
            FilterScope::Graph => &self.graph_filters,
            FilterScope::CutAmplitude => &self.cut_amplitude_filters,
        }
    }

    /// Whether selection can remove diagrams within a complete covariant sector.
    /// Complete loop and coupling orders preserve the partner sum; selecting
    /// particular diagrams or restricting their particle content need not.
    pub fn may_filter_covariant_partners(&self) -> bool {
        self.selected_diagram_ids.is_some()
            || self.selected_diagram_names.is_some()
            || !self.vetoed_diagram_ids.is_empty()
            || !self.vetoed_diagram_names.is_empty()
            || self.max_vertices.is_some()
            || self.filter.is_some()
            || !self.forced_cuts.is_empty()
            || self
                .graph_filters
                .iter()
                .chain(&self.cut_amplitude_filters)
                .any(|filter| match filter {
                    GenerationFilter::CouplingOrders(_)
                    | GenerationFilter::LoopCountRange(_)
                    | GenerationFilter::PerturbativeOrders(_) => false,
                    GenerationFilter::VertexAllow(_)
                    | GenerationFilter::LoopOneParticleIrreducible
                    | GenerationFilter::TotalLoopOrderRange(_)
                    | GenerationFilter::RoleCounts(_) => true,
                    GenerationFilter::VertexVeto(vertices) => !vertices.is_empty(),
                    GenerationFilter::ParticleVeto(particles) => !particles.is_empty(),
                    GenerationFilter::FermionLoopCountRange((minimum, maximum))
                    | GenerationFilter::FactorizedLoopTopologiesCountRange((minimum, maximum)) => {
                        *minimum != 0 || *maximum != usize::MAX
                    }
                    GenerationFilter::BlobRange(range)
                    | GenerationFilter::SpectatorRange(range) => {
                        *range.start() != 0 || *range.end() != usize::MAX
                    }
                    GenerationFilter::MaxNumberOfBridges(maximum) => *maximum != usize::MAX,
                    GenerationFilter::SelfEnergy(options) => {
                        options.veto_massive || options.veto_massless
                    }
                    GenerationFilter::Tadpoles(options) => {
                        options.veto_attached_to_massive || options.veto_attached_to_massless
                    }
                    GenerationFilter::ZeroSnails(options) => {
                        options.veto_attached_to_massive || options.veto_attached_to_massless
                    }
                    GenerationFilter::Sewn(options) => options.filter_tadpoles,
                })
    }

    pub fn numerator_grouping(mut self, grouping: NumeratorGrouping) -> Self {
        self.numerator_grouping = grouping;
        self
    }

    /// Remove diagrams whose numerators vanish under color algebra.
    /// Disabled by default; unproved zeros are retained.
    pub fn filter_zero_color(mut self, enabled: bool) -> Self {
        self.filter_zero_color = enabled;
        self
    }

    /// Remove diagrams whose closed fermion loops cancel against their own
    /// reversed orientations: the numerator summed over all 2^k orientations
    /// of the k closed non-ghost fermion loops, built in the diagram's own
    /// frame, vanishes (Furry's theorem in QED, the C-merged color zeros in
    /// QCD, and diagrams that cancel through an automorphism).
    ///
    /// A zero of a colourless loop is group-independent. A zero of a coloured
    /// loop is certified at the model's numeric representation dimensions
    /// (SU(3) for QCD; colour-zero tier Z3) by the color algebra of
    /// `exact_color_zero`, whose local rules, including Fierz, hold only for
    /// SU(N). It is not claimed for other groups or other N.
    ///
    /// Disabled by default. Only certified zeros are removed, never sampled
    /// ones; survivors keep their names and overall factors. Diagrams the test
    /// cannot certify, such as loops whose species has no propagator at all,
    /// are retained and counted in
    /// [`crate::GenerationReport::orientation_test_skipped`].
    /// This option is runtime-only and is not serialized.
    pub fn cancel_closed_loop_orientations(mut self, enabled: bool) -> Self {
        self.cancel_closed_loop_orientations = enabled;
        self
    }

    pub fn cancels_closed_loop_orientations(&self) -> bool {
        self.cancel_closed_loop_orientations
    }

    pub fn graph_prefix(mut self, prefix: impl Into<String>) -> Self {
        self.graph_prefix = prefix.into();
        self
    }

    /// Retain only diagrams with one of the finalized deterministic names.
    pub fn select_diagrams<I, S>(mut self, names: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.selected_diagram_names = Some(names.into_iter().map(Into::into).collect());
        self
    }

    /// Retain only diagrams with one of the stable content-derived IDs.
    pub fn select_diagram_ids<I>(mut self, ids: I) -> Self
    where
        I: IntoIterator<Item = DiagramId>,
    {
        self.selected_diagram_ids = Some(ids.into_iter().collect());
        self
    }

    /// Remove diagrams with one of the finalized deterministic names.
    pub fn veto_diagrams<I, S>(mut self, names: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.vetoed_diagram_names = names.into_iter().map(Into::into).collect();
        self
    }

    /// Remove diagrams with one of the stable content-derived IDs.
    pub fn veto_diagram_ids<I>(mut self, ids: I) -> Self
    where
        I: IntoIterator<Item = DiagramId>,
    {
        self.vetoed_diagram_ids = ids.into_iter().collect();
        self
    }

    /// Select the ordered independent edges for one finalized diagram.
    pub fn with_loop_momentum_basis<I>(mut self, diagram: DiagramId, edges: I) -> Self
    where
        I: IntoIterator<Item = EdgeId>,
    {
        self.loop_momentum_bases
            .insert(diagram, edges.into_iter().collect());
        self
    }

    /// Select a routing using the display name convenience key.
    pub fn with_named_loop_momentum_basis<I>(mut self, diagram: impl Into<String>, edges: I) -> Self
    where
        I: IntoIterator<Item = EdgeId>,
    {
        self.named_loop_momentum_bases
            .insert(diagram.into(), edges.into_iter().collect());
        self
    }

    /// Retain only the listed physical cut-edge sets before diagram grouping.
    pub fn forced_cuts<I, C>(mut self, cuts: I) -> Self
    where
        I: IntoIterator<Item = C>,
        C: IntoIterator<Item = EdgeId>,
    {
        self.forced_cuts = cuts
            .into_iter()
            .map(|cut| cut.into_iter().collect())
            .collect();
        self
    }

    /// Multiply every generated numerator by an application-independent factor.
    pub fn numerator_prefactor(mut self, prefactor: Atom) -> Self {
        self.numerator_prefactor = prefactor;
        self
    }

    /// Override the automatically generated external-state projector.
    ///
    /// Passing `1` explicitly disables external wavefunctions; leaving the
    /// option unset generates the physical wavefunction for every external leg.
    /// Wavefunction, momentum and represented index owners refer to process
    /// external-leg labels; local tensor slots use the native one-based UFO frame.
    pub fn projector(mut self, projector: Atom) -> Self {
        self.projector = Some(projector);
        self
    }

    /// Select how Grassmann signs enter the overall factors; see
    /// [`GrassmannSignMode`]. The default is [`GrassmannSignMode::Auto`].
    ///
    /// # Examples
    ///
    /// See [`GrassmannSignMode`].
    ///
    /// ```
    /// use feynkit_generator::{GenerationOptions, GrassmannSignMode};
    ///
    /// let options = GenerationOptions::default().grassmann_signs(GrassmannSignMode::Chain);
    /// assert_eq!(options.grassmann_sign_mode(), GrassmannSignMode::Chain);
    /// ```
    pub fn grassmann_signs(mut self, mode: GrassmannSignMode) -> Self {
        self.grassmann_signs = mode;
        self
    }

    /// The selected Grassmann sign convention.
    ///
    /// # Examples
    ///
    /// See [`GenerationOptions::grassmann_signs`].
    ///
    /// ```
    /// use feynkit_generator::{GenerationOptions, GrassmannSignMode};
    ///
    /// assert_eq!(GenerationOptions::default().grassmann_sign_mode(), GrassmannSignMode::Auto);
    /// ```
    pub fn grassmann_sign_mode(&self) -> GrassmannSignMode {
        self.grassmann_signs
    }

    /// The order `Φ_1 … Φ_n` of the external legs in the Wick sign, as process
    /// leg indices (incoming legs first, then outgoing, from zero); it must be
    /// a permutation of all legs. Only the Grassmann-odd legs matter. Without
    /// it the process order is used. Giving an order selects the Wick sign
    /// under [`GrassmannSignMode::Auto`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_generator::GenerationOptions;
    ///
    /// // Gamma_{omega Psibar Psi} for the process (omega, Psi) -> Psi:
    /// // the outgoing leg 2 is Psibar and comes second.
    /// let options = GenerationOptions::default().grassmann_leg_order([0, 2, 1]);
    /// assert_eq!(options.grassmann_legs(), Some(&[0, 2, 1][..]));
    /// ```
    pub fn grassmann_leg_order(mut self, legs: impl IntoIterator<Item = usize>) -> Self {
        self.grassmann_leg_order = Some(legs.into_iter().collect());
        self
    }

    /// The explicit external leg order of the Wick sign, if one was given.
    ///
    /// # Examples
    ///
    /// See [`GenerationOptions::grassmann_leg_order`].
    ///
    /// ```
    /// use feynkit_generator::GenerationOptions;
    ///
    /// assert_eq!(GenerationOptions::default().grassmann_legs(), None);
    /// ```
    pub fn grassmann_legs(&self) -> Option<&[usize]> {
        self.grassmann_leg_order.as_deref()
    }

    /// Select the representations of the Lorentz index spaces; see
    /// [`LorentzSpaces`]. The default is [`LorentzSpaces::FourDimensional`].
    ///
    /// # Examples
    ///
    /// See [`LorentzSpaces`].
    ///
    /// ```
    /// use feynkit_generator::{GenerationOptions, LorentzSpaces};
    ///
    /// let options = GenerationOptions::default().lorentz_spaces(LorentzSpaces::Split);
    /// assert_eq!(options.lorentz_space_mode(), LorentzSpaces::Split);
    /// ```
    pub fn lorentz_spaces(mut self, spaces: LorentzSpaces) -> Self {
        self.lorentz_spaces = spaces;
        self
    }

    /// The selected representations of the Lorentz index spaces.
    ///
    /// # Examples
    ///
    /// See [`GenerationOptions::lorentz_spaces`].
    ///
    /// ```
    /// use feynkit_generator::{GenerationOptions, LorentzSpaces};
    ///
    /// assert_eq!(
    ///     GenerationOptions::default().lorentz_space_mode(),
    ///     LorentzSpaces::FourDimensional
    /// );
    /// ```
    pub fn lorentz_space_mode(&self) -> LorentzSpaces {
        self.lorentz_spaces
    }

    /// The inclusive range of the total loop order, loops plus the vertex
    /// loop orders, if a [`GenerationFilter::TotalLoopOrderRange`] is set.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_generator::{GenerationFilter, GenerationOptions};
    ///
    /// let options = GenerationOptions::default()
    ///     .with_graph_filter(GenerationFilter::TotalLoopOrderRange((1, 1)));
    /// assert_eq!(options.total_loop_order(), Some(1..=1));
    /// assert_eq!(GenerationOptions::default().total_loop_order(), None);
    /// ```
    pub fn total_loop_order(&self) -> Option<RangeInclusive<usize>> {
        self.graph_filters.iter().find_map(|filter| match filter {
            GenerationFilter::TotalLoopOrderRange((minimum, maximum)) => Some(*minimum..=*maximum),
            _ => None,
        })
    }

    /// The largest loop count worth enumerating: the end of the loop range,
    /// lowered to the end of the total-loop-order range, since vertex loop
    /// orders are not negative and a graph with more loops cannot pass.
    pub(crate) fn maximum_enumerated_loops(&self) -> usize {
        let maximum = *self.loop_count().end();
        self.total_loop_order()
            .map_or(maximum, |total| maximum.min(*total.end()))
    }

    /// The role-count bounds of a [`GenerationFilter::RoleCounts`] filter, if
    /// one is set.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_generator::{GenerationFilter, GenerationOptions};
    /// use feynkit_model::VertexRole;
    ///
    /// let options = GenerationOptions::default().with_graph_filter(GenerationFilter::RoleCounts(
    ///     [(VertexRole::Breaking, (1, Some(1)))].into(),
    /// ));
    /// assert_eq!(options.role_counts().unwrap()[&VertexRole::Breaking], (1, Some(1)));
    /// ```
    pub fn role_counts(&self) -> Option<&BTreeMap<VertexRole, (usize, Option<usize>)>> {
        self.graph_filters.iter().find_map(|filter| match filter {
            GenerationFilter::RoleCounts(counts) => Some(counts),
            _ => None,
        })
    }

    pub fn cancellation_token(mut self, token: CancellationToken) -> Self {
        self.cancellation = token;
        self
    }

    /// Poll an application-owned cancellation source during every generation stage.
    pub fn cancellation_check(mut self, check: impl Fn() -> bool + Send + Sync + 'static) -> Self {
        self.cancellation_check = Some(Arc::new(check));
        self
    }

    pub fn progress(
        mut self,
        callback: impl Fn(GenerationProgress) -> GenerationControl + Send + Sync + 'static,
    ) -> Self {
        self.progress = Some(Arc::new(callback));
        self
    }

    /// Prune partial topologies during enumeration. The first `completed_vertices`
    /// nodes have all their incident edges assigned; the rest may still grow.
    pub fn filter(
        mut self,
        callback: impl Fn(&Graph<NodeColor, EdgeColor>, usize) -> bool + Send + Sync + 'static,
    ) -> Self {
        self.filter = Some(Arc::new(callback));
        self
    }

    /// Stream the diagrams instead of collecting them: every diagram is handed to
    /// `sink` with its construction index as soon as its numerator is built and
    /// dropped afterwards, so the peak memory is that of the topology and
    /// interaction stages. The result then holds no diagrams and no groups; its
    /// report's `retained_count` is the number of streamed diagrams.
    ///
    /// The diagram is the one the collecting generation returns, except for its
    /// name: `graph_prefix` + the zero-padded construction index (deterministic,
    /// independent of the thread count), not the index in the final canonical
    /// order; [`Self::stream_canonical_names()`] makes the index and the name those
    /// of the collecting generation. With `threads(1)` the sink is called on the
    /// caller's thread in index order. Otherwise it is called concurrently from
    /// the pool's workers, in no particular order; the workers share one memo of
    /// numerators (see [`Self::numerator_cache_capacity()`]).
    /// An error of the sink, or of the construction of a diagram, stops the
    /// generation; a sink error is returned as
    /// [`crate::GenerationError::DiagramSink`]. With `threads(1)` it is the
    /// error of the first failing index; with a pool, the workers stop taking
    /// new diagrams and one of the errors is returned.
    ///
    /// Only plain amplitude generation streams: cross sections, numerator
    /// grouping, the zero-colour filter, closed-loop orientation cancellation,
    /// forced cuts, diagram selection or vetoes and explicit loop-momentum bases
    /// are refused with [`crate::GenerationError::UnsupportedStreaming`].
    /// This option is runtime-only and is not serialized.
    pub fn diagram_sink(
        mut self,
        sink: impl Fn(usize, FeynmanDiagram) -> Result<(), String> + Send + Sync + 'static,
    ) -> Self {
        self.diagram_sink = Some(Arc::new(sink));
        self
    }

    pub fn streams_diagrams(&self) -> bool {
        self.diagram_sink.is_some()
    }

    /// Name the streamed diagrams as the collecting generation names them:
    /// before any numerator is built, every diagram is assembled once without
    /// numerators for its canonical order key, the inputs are put in the
    /// collecting path's final order (a stable sort by that key), and the sink
    /// receives the index in that order with the name `graph_prefix` + that
    /// zero-padded index. A streamed diagram is then equal to the collected
    /// diagram of the same index, name included, so its DOT is too; with
    /// `threads(1)` the sink is called in the collected order.
    ///
    /// The order costs one numerator-free assembly per diagram and holds one
    /// order key per diagram until the sort (no numerator). Disabled by
    /// default, and without effect unless [`Self::diagram_sink()`] is set.
    /// This option is runtime-only and is not serialized.
    pub fn stream_canonical_names(mut self, enabled: bool) -> Self {
        self.stream_canonical_names = enabled;
        self
    }

    pub fn streams_canonical_names(&self) -> bool {
        self.stream_canonical_names
    }

    /// Entries each numerator map of a generation's cache holds by default; see
    /// [`Self::numerator_cache_capacity()`].
    pub const DEFAULT_NUMERATOR_CACHE_CAPACITY: usize = 65_536;

    /// Bound the memo of localized vertex and propagator numerators that one
    /// generation keeps: each of its two maps holds at most `entries`
    /// numerators; zero disables the memo. A map is split into up to 64 parts,
    /// and a part keeps two generations: when the newer one is full, it takes
    /// the place of the older one, whose numerators are dropped. Default:
    /// [`Self::DEFAULT_NUMERATOR_CACHE_CAPACITY`].
    ///
    /// A memoized numerator is the one its key determines, so the capacity
    /// changes memory and time only, never a diagram. The threads of a generation
    /// share one memo, whether it collects its diagrams or streams them.
    /// This option is runtime-only and is not serialized.
    pub fn numerator_cache_capacity(mut self, entries: usize) -> Self {
        self.numerator_cache_capacity = entries;
        self
    }

    /// The first option the streaming path cannot honour, if any.
    pub(crate) fn streaming_conflict(
        &self,
        generation_type: crate::GenerationType,
    ) -> Option<&'static str> {
        if generation_type != crate::GenerationType::Amplitude {
            Some("cross-section generation")
        } else {
            self.diagram_input_conflict()
        }
    }

    /// The first option that acts on the diagrams after their construction,
    /// if any: it merges, removes, selects or re-routes diagrams, or can fail
    /// only on a built diagram. Without one, every diagram input of the
    /// interaction stage becomes exactly one diagram of the result; streaming
    /// and counting without construction rely on that.
    pub(crate) fn diagram_input_conflict(&self) -> Option<&'static str> {
        if !matches!(self.numerator_grouping, NumeratorGrouping::None) {
            Some("numerator grouping other than None")
        } else if self.filter_zero_color {
            Some("filter_zero_color")
        } else if self.cancel_closed_loop_orientations {
            Some("cancel_closed_loop_orientations")
        } else if !self.forced_cuts.is_empty() {
            Some("forced cuts")
        } else if self.selected_diagram_ids.is_some() || self.selected_diagram_names.is_some() {
            Some("diagram selection")
        } else if !self.vetoed_diagram_ids.is_empty() || !self.vetoed_diagram_names.is_empty() {
            Some("diagram vetoes")
        } else if !self.loop_momentum_bases.is_empty() || !self.named_loop_momentum_bases.is_empty()
        {
            Some("explicit loop-momentum bases")
        } else {
            None
        }
    }

    pub(crate) fn report_progress(
        &self,
        stage: &'static str,
        completed: usize,
        total: Option<usize>,
    ) {
        self.report_progress_with_zero_count(stage, completed, total, 0);
    }

    pub(crate) fn report_progress_with_zero_count(
        &self,
        stage: &'static str,
        completed: usize,
        total: Option<usize>,
        zero_numerator_count: usize,
    ) {
        if self.progress.as_ref().is_some_and(|callback| {
            callback(GenerationProgress {
                stage,
                completed,
                total,
                zero_numerator_count,
            }) == GenerationControl::Cancel
        }) {
            self.cancellation.cancel();
        }
    }

    pub(crate) fn max_bridges(&self, minimum_loops: usize) -> Option<usize> {
        // Early enumeration pruning is safe only if the requested range excludes
        // trees. Mixed ranges apply the loop-only policy to each finished graph.
        self.graph_filters
            .iter()
            .filter_map(|filter| match filter {
                GenerationFilter::MaxNumberOfBridges(maximum) => Some(*maximum),
                GenerationFilter::LoopOneParticleIrreducible if minimum_loops > 0 => Some(0),
                _ => None,
            })
            .min()
    }

    pub(crate) fn cancellation_requested(&self) -> bool {
        if !self.cancellation.is_cancelled()
            && self
                .cancellation_check
                .as_ref()
                .is_some_and(|check| check())
        {
            // Work skipped after a transient application signal must never be
            // treated as completed if a later poll clears that signal.
            self.cancellation.cancel();
        }
        self.cancellation.is_cancelled()
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn application_cancellation_remains_latched_after_the_signal_clears() {
        use std::sync::{
            Arc,
            atomic::{AtomicBool, Ordering},
        };

        let signal = Arc::new(AtomicBool::new(true));
        let checked = signal.clone();
        let options = GenerationOptions::default()
            .cancellation_check(move || checked.swap(false, Ordering::AcqRel));
        assert!(options.cancellation_requested());
        assert!(!signal.load(Ordering::Acquire));
        assert!(options.cancellation_requested());
    }

    #[test]
    fn cp_symmetrization_is_an_explicit_serialized_opt_in() {
        let options = GenerationOptions::default();
        assert!(!options.symmetrizes_left_right());
        for enabled in [false, true] {
            let options = options.clone().symmetrize_left_right(enabled);
            let definition = serde_json::to_value(&options).unwrap();
            assert_eq!(definition["symmetrize_left_right"], enabled);
            let decoded: GenerationOptions = serde_json::from_value(definition).unwrap();
            assert_eq!(decoded.symmetrizes_left_right(), enabled);
        }
    }

    use symbolica::atom::Atom;

    use super::{GenerationFilter, GenerationOptions, GraphGroupingOptions, NumeratorGrouping};
    use crate::{ParticleSelector, VertexSelector};
    use feynkit_graph::{DiagramId, EdgeId};

    #[test]
    fn covariant_partner_diagnostic_distinguishes_orders_from_subsets() {
        use super::{FilterScope, SelfEnergyFilterOptions};

        let complete = GenerationOptions::default().with_loop_count(0, 2).unwrap();
        for scope in [FilterScope::Graph, FilterScope::CutAmplitude] {
            let complete = complete
                .clone()
                .with_scoped_filter(scope, GenerationFilter::CouplingOrders(Default::default()))
                .with_scoped_filter(scope, GenerationFilter::ParticleVeto(Vec::new()))
                .with_scoped_filter(
                    scope,
                    GenerationFilter::SelfEnergy(SelfEnergyFilterOptions {
                        veto_massive: false,
                        veto_massless: false,
                        only_scaleless: true,
                    }),
                );
            assert!(!complete.may_filter_covariant_partners());
            assert!(
                complete
                    .clone()
                    .with_scoped_filter(scope, GenerationFilter::VertexAllow(Vec::new()))
                    .may_filter_covariant_partners()
            );
            assert!(
                complete
                    .with_scoped_filter(
                        scope,
                        GenerationFilter::SelfEnergy(SelfEnergyFilterOptions::default())
                    )
                    .may_filter_covariant_partners()
            );
        }
        assert!(
            complete
                .clone()
                .select_diagram_ids([DiagramId(0)])
                .may_filter_covariant_partners()
        );
        assert!(
            complete
                .clone()
                .max_vertices(3)
                .may_filter_covariant_partners()
        );
        assert!(complete.filter(|_, _| true).may_filter_covariant_partners());
    }

    #[test]
    fn zero_color_filter_is_an_explicit_serialized_opt_in() {
        let defaults = GenerationOptions::default();
        assert!(!defaults.filter_zero_color);
        let enabled = defaults.clone().filter_zero_color(true);
        assert_ne!(defaults, enabled);
        assert!(format!("{enabled:?}").contains("filter_zero_color: true"));
        for enabled in [false, true] {
            let options = defaults.clone().filter_zero_color(enabled);
            let definition = serde_json::to_value(&options).unwrap();
            assert_eq!(definition["filter_zero_color"], enabled);
            let decoded: GenerationOptions = serde_json::from_value(definition).unwrap();
            assert_eq!(decoded, options);
        }
        let mut definition = serde_json::to_value(&enabled).unwrap();
        definition
            .as_object_mut()
            .unwrap()
            .remove("filter_zero_color");
        let decoded: GenerationOptions = serde_json::from_value(definition).unwrap();
        assert_eq!(decoded, defaults);
    }

    #[test]
    fn zero_count_progress_preserves_callback_cancellation() {
        use std::sync::{Arc, Mutex};

        let updates = Arc::new(Mutex::new(Vec::new()));
        let captured = Arc::clone(&updates);
        let options = GenerationOptions::default().progress(move |progress| {
            captured.lock().unwrap().push(progress);
            if progress.zero_numerator_count == 2 {
                super::GenerationControl::Cancel
            } else {
                super::GenerationControl::Continue
            }
        });
        options.report_progress("numerators", 4, Some(4));
        options.report_progress_with_zero_count("filter_zero_color", 1, Some(4), 1);
        assert!(!options.cancellation_requested());
        options.report_progress_with_zero_count("filter_zero_color", 3, Some(4), 2);
        assert!(options.cancellation_requested());
        let updates = updates.lock().unwrap();
        assert_eq!(updates[0].zero_numerator_count, 0);
        assert_eq!(updates[1].zero_numerator_count, 1);
        assert_eq!(updates[2].zero_numerator_count, 2);
        assert_eq!(updates[2].completed, 3);
        assert_eq!(updates[2].total, Some(4));
    }

    #[test]
    fn runtime_callbacks_are_not_serialized() {
        let options = GenerationOptions::default()
            .filter(|_, _| false)
            .progress(|_| super::GenerationControl::Cancel);
        let encoded = bincode::encode_to_vec(&options, bincode::config::standard()).unwrap();
        let (decoded, _): (GenerationOptions, usize) =
            bincode::decode_from_slice(&encoded, bincode::config::standard()).unwrap();
        assert_eq!(decoded, options);
        assert!(decoded.filter.is_none());
        assert!(decoded.progress.is_none());
    }

    #[test]
    fn options_flag_not_persisted() {
        let defaults = GenerationOptions::default();
        assert!(!defaults.cancels_closed_loop_orientations());
        let enabled = defaults.clone().cancel_closed_loop_orientations(true);
        assert!(enabled.cancels_closed_loop_orientations());
        let config = bincode::config::standard();
        let encoded_default = bincode::encode_to_vec(&defaults, config).unwrap();
        let encoded_enabled = bincode::encode_to_vec(&enabled, config).unwrap();
        assert_eq!(encoded_default, encoded_enabled);
        let (decoded, _): (GenerationOptions, usize) =
            bincode::decode_from_slice(&encoded_enabled, config).unwrap();
        assert!(!decoded.cancels_closed_loop_orientations());
        assert_eq!(
            serde_json::to_string(&defaults).unwrap(),
            serde_json::to_string(&enabled).unwrap()
        );
        assert!(
            !serde_json::to_string(&enabled)
                .unwrap()
                .contains("orientation")
        );
    }

    #[test]
    fn projector_serde_distinguishes_automatic_from_explicit_one() {
        let automatic = GenerationOptions::default();
        let automatic_json = serde_json::to_string(&automatic).unwrap();
        assert!(automatic_json.contains(r#""projector":null"#));
        let automatic_roundtrip: GenerationOptions = serde_json::from_str(&automatic_json).unwrap();
        assert!(automatic_roundtrip.projector.is_none());

        let explicit = GenerationOptions::default().projector(Atom::one());
        let explicit_json = serde_json::to_string(&explicit).unwrap();
        assert!(explicit_json.contains(r#""projector":"1""#));
        let explicit_roundtrip: GenerationOptions = serde_json::from_str(&explicit_json).unwrap();
        assert_eq!(explicit_roundtrip.projector, Some(Atom::one()));
    }

    #[test]
    fn bincode_roundtrip_uses_native_enum_encoding() {
        let options = GenerationOptions::default()
            .threads(3)
            .filter_zero_color(true)
            .with_graph_filter(GenerationFilter::ParticleVeto(vec![
                ParticleSelector::from("g"),
                ParticleSelector::from(5_i64),
            ]))
            .with_cut_amplitude_filter(GenerationFilter::VertexAllow(vec![VertexSelector::from(
                "V_42",
            )]))
            .numerator_grouping(NumeratorGrouping::UpToScalar(
                GraphGroupingOptions::default(),
            ))
            .select_diagram_ids([DiagramId(17)])
            .veto_diagram_ids([DiagramId(23)])
            .with_loop_momentum_basis(DiagramId(17), [EdgeId(2), EdgeId(7)])
            .with_named_loop_momentum_basis("D0", [EdgeId(3), EdgeId(5)])
            .forced_cuts([[EdgeId(1), EdgeId(4)]])
            .projector(Atom::one());

        let encoded = bincode::encode_to_vec(&options, bincode::config::standard()).unwrap();
        let (decoded, consumed): (GenerationOptions, usize) =
            bincode::decode_from_slice(&encoded, bincode::config::standard()).unwrap();

        assert_eq!(consumed, encoded.len());
        assert_eq!(decoded, options);
        assert!(!decoded.cancellation.is_cancelled());
        assert!(decoded.cancellation_check.is_none());
        assert!(decoded.progress.is_none());
    }
}
