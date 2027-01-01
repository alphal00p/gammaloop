#[cfg(test)]
use crate::generation::cp_merge_diagnostic;
use feynkit_kinematics::symbols as kinematics_symbols;
#[cfg(test)]
use serde_json::json;
use std::cell::{Ref, RefCell};
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt;
use std::hash::Hash;
use std::ops::Neg;
#[cfg(test)]
use std::slice;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, LazyLock, Mutex, OnceLock};

use feynkit_graph::expressions;
#[cfg(test)]
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_graph::symbols;
use feynkit_graph::{
    DiagramEdge, DiagramEndpoint, DiagramError, DiagramFactor, DiagramHalfEdge,
    DiagramSpectatorCut, EdgeEndpoints, EdgeId, ExternalLeg, ExternalState, FeynmanDiagram,
    NumeratorInterface, VertexId,
};
use feynkit_model::{
    LineForm, Model, ModelError, ParameterId, ParameterNature, Particle, ParticleId,
};
use idenso::color::{CS, ColorSimplifySettings};
use idenso::dirac;
use idenso::dirac::AGS;
use idenso::rep_symbols::RS;
use idenso::representations::{Bispinor, ColorAdjoint, ColorFundamental, ColorSextet};
use idenso::tensor::inference::{InterfaceInference, TensorInferenceError};
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor};
use idenso::{CookMode, CookSettings, cof, color_idx};
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::canon::{CanonicalForm, ignore};
use linnet::half_edge::involution::{Flow, Orientation};
use linnet::half_edge::{HedgeGraph, NoData, NodeIndex};
use spenso::algebra::algebraic_traits::IsZero;
use spenso::algebra::complex::Complex;
use spenso::algebra::prime_field::Mersenne61;
use spenso::network::graph::{NetworkNode, NetworkOp};
use spenso::network::library::LibraryTensor;
use spenso::network::library::function_lib::{INBUILTS, Panic, SymbolLib};
use spenso::network::library::symbolic::{ExplicitKey, MapExplicitError, TensorLibrary};
use spenso::network::parsing::{
    ParseSettings as TensorParseSettings, ShadowedStructure, ShorthandParsing,
};
use spenso::network::store::{NetworkStore, TensorScalarStoreMapping};
use spenso::network::tags::SPENSO_TAG;
use spenso::network::{
    ExecutionPlan, MinIntermediateCost, MinResultRankWith, Network, PAIR_SCORE_ENTRY_AWARE,
    TensorNetworkError,
};
use spenso::shadowing::{Collectable, TensorCollectFilter};
use spenso::structure::Canonicalized;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex, ScopedIndex};
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use spenso::structure::slot::{AbsInd, DummyAind, IsAbstractSlot, ParseableAind, SlotError};
use spenso::symbolica_init::SymbolicaInitLazy;
use spenso::tensors::data::{DataTensor, StorageTensor};
use spenso::tensors::parametric::ParamTensor;
use spenso_hep_lib::{
    CHARGE_CONJUGATION_WEYL_COMPONENTS, gamma_data_weyl, gamma5_weyl_data, proj_m_data_weyl,
    proj_p_data_weyl,
};
use symbolica::atom::representation::FunView;
use symbolica::atom::{
    Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol, ZeroTestSettings,
};
use symbolica::coefficient::CoefficientView;
use symbolica::id::Replacement;
#[cfg(test)]
use symbolica::parser::ParseSettings;
use symbolica::poly::PolyVariable;
use symbolica::{function, symbol};
use thiserror::Error;

use crate::generation::{DiagramPair, FACTOR_HEADS};
use crate::{
    DiagramGroup, GenerationError, GraphGroupingOptions, GroupMember, Grouping, Run, Stage,
};
use canonical_scalar::{ExactScalar, SampleDomain};

mod canonical_scalar;

#[derive(Debug, Error)]
pub enum GroupingError {
    #[error(transparent)]
    Model(#[from] ModelError),
    /// A numerator without numerical samples; see [`FeynmanDiagram::refuse_split_indices`] and
    /// [`FeynmanDiagram::refuse_split_couplings`].
    #[error(transparent)]
    Diagram(#[from] Box<DiagramError>),
    #[error("failed to construct a topology grouping key: {0}")]
    TopologyConstruction(String),
    #[error("source diagram index {0} does not fit in a symbolic integer")]
    SourceDiagramIndexOverflow(usize),
    #[error(
        "failed to transport grouped partition from member diagram {member:?} to master diagram {master:?}: {message}"
    )]
    PartitionTransport {
        member: Option<String>,
        master: Option<String>,
        message: String,
    },
    #[error("failed to compare numerators of diagrams {candidate:?} and {master:?}: {source}")]
    NumeratorComparison {
        candidate: Option<String>,
        master: Option<String>,
        #[source]
        source: Box<TensorInferenceError>,
    },
    #[error("failed to simplify numerator color for diagram {diagram:?}: {message}")]
    ColorSimplification {
        diagram: Option<String>,
        message: String,
    },
    #[error(
        "failed to evaluate numerator tensors for diagram {diagram:?}, sample {sample}: {message}"
    )]
    TensorEvaluation {
        diagram: Option<String>,
        sample: usize,
        message: String,
    },
    #[error(
        "failed to evaluate modular numerator tensors for diagram {diagram:?}, sample {sample} ({operation}): {source}"
    )]
    ModularTensorEvaluation {
        diagram: Option<String>,
        sample: usize,
        operation: &'static str,
        #[source]
        source: Box<dyn std::error::Error + Send + Sync>,
    },
}

/// Typed abstract indices used while comparing finalized FeynKit numerators.
///
/// FeynKit deliberately keeps endpoint and owner identity in public
/// expressions.  Spenso's tensor canonicalizer needs to parse those atoms in
/// order to alpha-rename *contracted* indices while leaving dangling endpoint
/// indices untouched.  Keeping this type here makes numerator normalization a
/// FeynKit operation instead of reintroducing GammaLoop's historical `Aind`
/// adapter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum GroupingIndex {
    Normal(usize),
    Symbol(Symbol),
    Hedge(usize, usize),
    Vertex(usize, usize),
    Edge(usize, usize),
    Dummy(usize),
    /// A contraction closed by one numerator piece, owned by its scope; see
    /// [`symbols::vertex_numerator_scope`].
    Scoped(ScopedIndex),
}

static GROUPING_DUMMY_COUNTER: AtomicUsize = AtomicUsize::new(0);

impl AbsInd for GroupingIndex {}

impl DummyAind for GroupingIndex {
    fn new_dummy() -> Self {
        Self::Dummy(GROUPING_DUMMY_COUNTER.fetch_add(1, Ordering::Relaxed))
    }

    fn new_dummy_at(index: usize) -> Self {
        Self::Dummy(index)
    }

    /// Scoped indices are the private contractions of their owner.
    fn is_dummy(&self) -> bool {
        matches!(self, Self::Dummy(_) | Self::Scoped(_))
    }
}

impl fmt::Display for GroupingIndex {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Normal(index) => index.fmt(formatter),
            Self::Symbol(symbol) => symbol.fmt(formatter),
            Self::Hedge(owner, local) => write!(formatter, "hedge({owner},{local})"),
            Self::Vertex(owner, local) => write!(formatter, "vertex({owner},{local})"),
            Self::Edge(owner, local) => write!(formatter, "edge({owner},{local})"),
            Self::Dummy(index) => write!(formatter, "dummy({index})"),
            Self::Scoped(scoped) => AbstractIndex::Scoped(*scoped).fmt(formatter),
        }
    }
}

#[derive(Debug, Error)]
enum GroupingIndexError {
    #[error("index must be a non-negative integer, got {0}")]
    NotNatural(String),
    #[error("unsupported FeynKit index {0}")]
    Unsupported(String),
    #[error("{name} has an unsupported number of non-negative integer arguments: {actual}")]
    InvalidArity { name: &'static str, actual: usize },
}

impl From<GroupingIndexError> for SlotError {
    fn from(error: GroupingIndexError) -> Self {
        SlotError::Any(error.into())
    }
}

fn natural_index(view: AtomView<'_>) -> Result<usize, GroupingIndexError> {
    i64::try_from(view)
        .ok()
        .and_then(|value| usize::try_from(value).ok())
        .ok_or_else(|| GroupingIndexError::NotNatural(view.to_string()))
}

fn owned_index(
    function: FunView<'_>,
    name: &'static str,
    constructor: impl FnOnce(usize, usize) -> GroupingIndex,
) -> Result<GroupingIndex, GroupingIndexError> {
    if !(1..=2).contains(&function.get_nargs()) {
        return Err(GroupingIndexError::InvalidArity {
            name,
            actual: function.get_nargs(),
        });
    }
    let mut arguments = function.iter();
    let owner = natural_index(arguments.next().expect("arity checked"))?;
    let local = arguments
        .next()
        .map(natural_index)
        .transpose()?
        .unwrap_or(0);
    Ok(constructor(owner, local))
}

fn dummy_index_symbol() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| symbol!("FeynKit::DummyIndex"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

fn ufo_zero_symbol() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| symbol!("UFO::ZERO"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

#[cfg(test)]
fn component_wildcard() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| symbol!("feynkit_generator::component_"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

impl ParseableAind for GroupingIndex {
    type Error = GroupingIndexError;

    fn from_view(view: AtomView<'_>) -> Result<Self, Self::Error> {
        match view {
            AtomView::Num(_) => natural_index(view).map(Self::Normal),
            AtomView::Var(variable) => Ok(Self::Symbol(variable.get_symbol())),
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                if head == symbols::hedge_index() {
                    owned_index(function, "gammalooprs::hedge", Self::Hedge)
                } else if head == symbols::vertex_index() {
                    owned_index(function, "gammalooprs::vertex", Self::Vertex)
                } else if head == symbols::edge_index() {
                    owned_index(function, "gammalooprs::edge", Self::Edge)
                } else if head == AbstractIndex::scope_symbol() {
                    match AbstractIndex::try_from(view) {
                        Ok(AbstractIndex::Scoped(scoped)) => Ok(Self::Scoped(scoped)),
                        _ => Err(GroupingIndexError::Unsupported(view.to_string())),
                    }
                } else if head == dummy_index_symbol() {
                    if function.get_nargs() != 1 {
                        return Err(GroupingIndexError::InvalidArity {
                            name: "FeynKit::DummyIndex",
                            actual: function.get_nargs(),
                        });
                    }
                    let index = natural_index(function.iter().next().expect("arity checked"))?;
                    GROUPING_DUMMY_COUNTER.fetch_max(index + 1, Ordering::Relaxed);
                    Ok(Self::Dummy(index))
                } else {
                    Err(GroupingIndexError::Unsupported(view.to_string()))
                }
            }
            _ => Err(GroupingIndexError::Unsupported(view.to_string())),
        }
    }

    fn to_atom(&self) -> Atom {
        (*self).into()
    }
}

impl From<GroupingIndex> for Atom {
    fn from(index: GroupingIndex) -> Self {
        match index {
            GroupingIndex::Normal(index) => Atom::num(index as i64),
            GroupingIndex::Symbol(symbol) => Atom::var(symbol),
            GroupingIndex::Hedge(owner, local) => {
                AbstractIndex::Named(symbols::hedge_index().into(), owner, local).to_atom()
            }
            GroupingIndex::Vertex(owner, local) => {
                AbstractIndex::Named(symbols::vertex_index().into(), owner, local).to_atom()
            }
            GroupingIndex::Edge(owner, local) => {
                AbstractIndex::Named(symbols::edge_index().into(), owner, local).to_atom()
            }
            GroupingIndex::Dummy(index) => {
                function!(dummy_index_symbol(), index as i64)
            }
            GroupingIndex::Scoped(scoped) => AbstractIndex::Scoped(scoped).to_atom(),
        }
    }
}

impl From<GroupingIndex> for AtomOrView<'_> {
    fn from(index: GroupingIndex) -> Self {
        Self::Atom(index.into())
    }
}

pub(crate) struct GroupingOutcome {
    pub diagrams: Vec<FeynmanDiagram>,
    pub groups: Vec<DiagramGroup>,
    pub zero_numerator_count: usize,
}

impl GroupingOutcome {
    /// Singleton groups that move each physical owner to the output.
    fn ungrouped(
        diagrams: Vec<DiagramPair>,
        source_diagrams: &[usize],
        zero_numerator_count: usize,
    ) -> Result<Self, GenerationError> {
        let mut masters = Vec::with_capacity(diagrams.len());
        let mut groups = Vec::with_capacity(diagrams.len());
        for (index, (pair, &source_diagram)) in
            diagrams.into_iter().zip(source_diagrams).enumerate()
        {
            groups.push(DiagramGroup::singleton(
                index,
                source_diagram,
                None,
                pair.comparison().overall_factor().clone(),
            ));
            masters.push(pair.into_representative()?);
        }
        Ok(Self {
            diagrams: masters,
            groups,
            zero_numerator_count,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum InternalParticleColor {
    MassAndSpin {
        mass: ParameterId,
        spin: i64,
        propagator: PropagatorClass,
    },
    /// Propagator class, spin (statistics), and canonical expanded chemical
    /// potential, used when `identify_equal_denominators` is disabled while
    /// `differentiate_particle_masses_only` remains enabled (e.g. non-vacuum
    /// media).
    MediumLine {
        propagator: PropagatorClass,
        spin: i64,
        chemical_potential: Option<String>,
    },
    Exact(ParticleId),
    /// The denominator class alone, for diagrams without cut partitions (see
    /// [`topology_key_variant`]).
    Denominator(PropagatorClass),
}

/// Canonical expanded chemical potential of `data`, or `None` when absent or
/// identically zero after expanding internal parameters and substituting `ZERO`.
fn canonical_chemical_potential(
    model: &Model,
    data: &Particle,
) -> Result<Option<String>, ModelError> {
    let Some(mu) = data.chemical_potential else {
        return Ok(None);
    };
    let parameter = model.parameter_by_id(mu)?;
    if parameter.name == "ZERO"
        || (parameter.nature == ParameterNature::Internal
            && parameter.expression.as_ref().is_some_and(Atom::is_zero))
    {
        return Ok(None);
    }
    let atom = Atom::var(model.parameter_symbol(mu)?);
    let expanded = model
        .expand_parameters(&atom)?
        .replace(Atom::var(ufo_zero_symbol()))
        .with(Atom::Zero)
        .expand();
    Ok((!expanded.is_zero()).then(|| expanded.to_canonical_string()))
}

/// Whether `edge` must preserve its physical direction in topology canonicalization
/// and loop-momentum relabelling.
///
/// When `identify_equal_denominators` is disabled (as in non-vacuum media), a
/// directed line carrying a non-zero chemical potential has shifted on-shell energy
/// `E - sigma * mu`, so reversing the line changes `mu` to `-mu`.
fn preserves_line_orientation(
    model: &Model,
    edge: &DiagramEdge,
    options: &GraphGroupingOptions,
) -> Result<bool, ModelError> {
    if options.identify_equal_denominators || !edge.directed {
        return Ok(false);
    }
    let data = model.particle_by_id(edge.particle)?;
    Ok(canonical_chemical_potential(model, data)?.is_some())
}

impl InternalParticleColor {
    /// The colour of an internal line of `diagram` carrying `particle` in its topology key:
    /// the denominator class when lines of equal denominators are identified (see
    /// [`topology_key_variant`] and [`GraphGroupingOptions::identify_equal_denominators`]),
    /// the particle colour of [`Self::of`] otherwise.
    fn of_line(
        model: &Model,
        particle: ParticleId,
        options: &GraphGroupingOptions,
        diagram: &FeynmanDiagram,
    ) -> Result<Self, ModelError> {
        if options.identify_equal_denominators
            && options.differentiate_particle_masses_only
            && diagram.cuts().is_empty()
            && !is_sewn(diagram)
        {
            Ok(Self::Denominator(PropagatorClass::of(model, particle)?))
        } else {
            Self::of(model, particle, options)
        }
    }

    /// The propagator class of an internal edge carrying `particle`.
    fn of(
        model: &Model,
        particle: ParticleId,
        options: &GraphGroupingOptions,
    ) -> Result<Self, ModelError> {
        // Spin remains part of the reduced internal color so massless
        // fermions and vectors cannot be interchanged by canonicalization.
        Ok(if options.differentiate_particle_masses_only {
            let data = model.particle_by_id(particle)?;
            if options.identify_equal_denominators {
                Self::MassAndSpin {
                    mass: data.mass,
                    spin: data.spin,
                    propagator: PropagatorClass::of(model, particle)?,
                }
            } else {
                Self::MediumLine {
                    propagator: PropagatorClass::of(model, particle)?,
                    spin: data.spin,
                    chemical_potential: canonical_chemical_potential(model, data)?,
                }
            }
        } else {
            Self::Exact(particle)
        })
    }
}

/// The denominator class of an internal propagator, independent of its spin and numerator.
///
/// Lines with equal model denominators, such as a W boson and its Goldstone boson in
/// Feynman gauge or massless gluons, ghosts and quarks, are routed alike; only the
/// numerator comparison tells them apart. Lines of one class have equal denominators and the
/// same form of [`Model::line_form`], also for the antiparticle, which the physical graph can
/// contain instead: a program that refuses the line of one member of a group refuses it in
/// every other. A standard pole `P^2 - m^2` is keyed by its mass (`None` when massless).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum PropagatorClass {
    Pole(Option<ParameterId>),
    /// `P^2 - m^2` with the width of the particle.
    Width(Option<ParameterId>, ParameterId),
    Missing(Option<ParameterId>),
    /// Any other model denominator, as the file writes it, with the mass and the width of the
    /// particle, which it may call `Mass(id)` and `Width(id)`.
    Denominator(String, Option<ParameterId>, ParameterId),
    /// The two entries of the pair are not one denominator that is even in the momentum: this
    /// particle only, in its own direction.
    Particle(ParticleId),
}

impl PropagatorClass {
    fn of(model: &Model, particle: ParticleId) -> Result<Self, ModelError> {
        let data = model.particle_by_id(particle)?;
        let mass = (!data.is_massless(model)).then_some(data.mass);
        let class = match model.line_form(data)? {
            LineForm::Mass => return Ok(Self::Pole(mass)),
            LineForm::Missing => return Ok(Self::Missing(mass)),
            LineForm::MassAndWidth { .. } => Self::Width(mass, data.width),
            LineForm::Other { denominator, .. } => Self::Denominator(denominator, mass, data.width),
        };
        let entry = |line| -> Result<_, ModelError> {
            let id = model.particle_propagator(line)?;
            id.map(|(id, _)| model.propagator_by_id(id)).transpose()
        };
        let antiparticle = model.antiparticle(data)?;
        // A denominator that is odd somewhere in its momentum, such as an eikonal or a
        // linear term, is a different propagator for the opposite momentum.
        let is_one_line = (entry(data)?.zip(entry(antiparticle)?)).is_some_and(|(own, other)| {
            own.denominator == other.denominator
                && data.width == antiparticle.width
                && own.is_even_in_momentum()
        });
        Ok(if is_one_line {
            class
        } else {
            Self::Particle(particle)
        })
    }

    /// Whether a denominator of this class is invariant under reversing its momentum.
    fn is_even(&self) -> bool {
        !matches!(self, Self::Particle(_))
    }
}

/// The matching key of one routed internal propagator: its grouping line colour,
/// propagator denominator class, and whether reversing its momentum leaves the
/// line weight unchanged.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct PropagatorKey {
    color: InternalParticleColor,
    propagator: PropagatorClass,
    even: bool,
}

impl PropagatorKey {
    fn of_edge(
        model: &Model,
        edge: &DiagramEdge,
        options: &GraphGroupingOptions,
        diagram: &FeynmanDiagram,
    ) -> Result<Self, ModelError> {
        let propagator = PropagatorClass::of(model, edge.particle)?;
        let color = InternalParticleColor::of_line(model, edge.particle, options, diagram)?;
        let even = propagator.is_even() && !preserves_line_orientation(model, edge, options)?;
        Ok(Self {
            color,
            propagator,
            even,
        })
    }

    /// The coefficients by which a propagator of this key is matched: up to their overall
    /// sign when the line weight is even in its momentum, as they are otherwise.
    fn matched(&self, loops: Vec<isize>, external: Vec<isize>) -> (Vec<isize>, Vec<isize>) {
        if self.even {
            sign_fixed(loops, external)
        } else {
            (loops, external)
        }
    }
}

/// One propagator of a comparison diagram: its matching key with the loop and external
/// coefficients of its momentum, external momenta in connection order.
type RoutedPropagator = (PropagatorKey, Vec<isize>, Vec<isize>);

/// The propagators of a comparison diagram with the overall sign of each momentum
/// fixed, sorted.
type RoutedDenominators = Vec<RoutedPropagator>;

/// The propagators of a comparison diagram, routed through its own loop basis.
struct RoutedPropagators {
    edges: Vec<RoutedPropagator>,
    /// The position in `edges` of the edge carrying each loop momentum.
    loop_edges: Vec<usize>,
    /// The physical connection of each external column, as labelled in the numerator.
    connections: Vec<Option<usize>>,
}

/// A propagator-preserving change of loop momenta,
/// `k_candidate[i] = sum_j loops[i][j] k_master[j] + sum_c shifts[i][c] p[c]`, with
/// `|det loops| = 1` and every external momentum `p` fixed.
#[derive(Debug, Clone, PartialEq)]
struct LoopRelabelling {
    loops: Vec<Vec<isize>>,
    /// External coefficients in the external columns of [`RoutedPropagators`].
    shifts: Vec<Vec<isize>>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum TopologyEdge {
    Internal(InternalParticleColor),
    External {
        particle: ParticleId,
        directed: bool,
        external: ExternalLeg,
    },
}

type TopologyKey = CanonicalForm<NoData, TopologyEdge, NoData>;

/// An edge's color, direction and canonical endpoints; undirected endpoints are sorted.
type CanonicalEdgeKey = (TopologyEdge, bool, [Option<usize>; 2]);

#[derive(Debug)]
struct SamplingProgress {
    state: Mutex<SamplingProgressState>,
}

#[derive(Debug)]
struct SamplingProgressState {
    completed: usize,
    zero_count: usize,
    ready: Vec<Option<bool>>,
    publishing: bool,
}

impl SamplingProgress {
    fn new(total: usize, zero_count: usize) -> Self {
        Self {
            state: Mutex::new(SamplingProgressState {
                completed: 0,
                zero_count,
                ready: vec![None; total],
                publishing: false,
            }),
        }
    }

    fn complete(&self, index: usize, zero: bool, run: &Run) {
        let total = {
            let mut state = self.state.lock().expect("sampling progress lock poisoned");
            state.ready[index] = Some(zero);
            if state.publishing {
                return;
            }
            state.publishing = true;
            state.ready.len()
        };
        loop {
            let update = {
                let mut state = self.state.lock().expect("sampling progress lock poisoned");
                if let Some(Some(zero)) = state.ready.get(state.completed).copied() {
                    state.zero_count += usize::from(zero);
                    state.completed += 1;
                    Some((state.completed, state.zero_count))
                } else {
                    state.publishing = false;
                    None
                }
            };
            let Some((completed, zero_count)) = update else {
                break;
            };
            // Reentrant Rayon work may finish another sample during this callback.
            // It records readiness without waiting for the sole publisher to return.
            run.report_progress_with_zero_count(
                Stage::GroupingSamples,
                completed,
                Some(total),
                zero_count,
            );
        }
    }
}

struct PreparedNumerator {
    exact: SymbolicTensor<PartialStructure>,
    sample_source: SymbolicTensor<PartialStructure>,
    // The leading samples that zero detection evaluated ([`NativeSamples`] extends them).
    // Lorentz components have been evaluated, but color ports can remain open.
    samples: Vec<EvaluatedSample>,
    /// The evaluator of `sample_source`, shared with the numerators sampled alike.
    evaluator: SharedEvaluator,
}

/// The native samples of a prepared numerator: those that zero detection evaluated, extended
/// in order when a comparison reads more. Every decision reads the same samples in the same
/// order as when all are evaluated beforehand, and only as many as decide it.
struct NativeSamples<'a> {
    numerator: &'a PreparedNumerator,
    diagram: &'a FeynmanDiagram,
    options: &'a GraphGroupingOptions,
    evaluated: RefCell<Vec<EvaluatedSample>>,
    /// The leading samples at one point of the model parameters, which refute most pairs.
    point: ParameterPointSamples,
}

impl<'a> NativeSamples<'a> {
    fn new(
        numerator: &'a PreparedNumerator,
        diagram: &'a FeynmanDiagram,
        options: &'a GraphGroupingOptions,
        evaluated: Vec<EvaluatedSample>,
    ) -> Self {
        Self {
            numerator,
            diagram,
            options,
            evaluated: RefCell::new(evaluated),
            point: ParameterPointSamples::default(),
        }
    }

    /// These samples with their values at the parameter point.
    fn with_point(mut self, point: ParameterPointSamples) -> Self {
        self.point = point;
        self
    }

    /// The first `count` samples, or all of them if there are fewer.
    fn first(&self, count: usize) -> Result<Ref<'_, [EvaluatedSample]>, GroupingError> {
        let count = count.min(self.options.number_of_numerical_samples);
        {
            let mut evaluated = self.evaluated.borrow_mut();
            for sample in evaluated.len()..count {
                evaluated.push(self.numerator.evaluator.sample(
                    &self.numerator.sample_source,
                    self.diagram,
                    self.options,
                    sample,
                    None,
                )?);
            }
        }
        Ok(Ref::map(self.evaluated.borrow(), |evaluated| {
            &evaluated[..count]
        }))
    }
}

/// The leading samples of a numerator at one point of the model parameters in a prime field, or
/// no values when the numerator has none there (see [`Self::of`]). All values are defined.
///
/// A sample is a rational function of the model parameters, which are independent variables to
/// its exact comparisons. Substituting residues for them and reducing the numbers modulo the
/// prime ([`ModularScalar::reduce_atom`]) is a ring homomorphism, so it keeps every polynomial
/// identity between samples: a sample whose value at the point is nonzero is nonzero, and
/// numerators whose values at the point are not proportional are not proportional. These are
/// proofs, not statistical tests. The converse does not hold, so a vanishing value or
/// proportional values decide nothing and leave the decision, and every recorded ratio, to the
/// exact samples. A value is a pair of machine integers instead of an expression in the
/// couplings, and so is every entry of the tensors that are contracted for it, so it costs a
/// fraction of the exact sample.
#[derive(Clone, Debug, Default)]
struct ParameterPointSamples(Vec<ModularScalar>);

impl ParameterPointSamples {
    /// The first `count` samples of `numerator` at the parameter point, through its
    /// `evaluator`. There are none if the samples already substitute numbers for the
    /// parameters, if the numerator has open color ports or symbolic momentum components, or if
    /// a value has no residue, such as with a decimal coupling, a vanishing denominator or a
    /// root outside the field.
    fn of(
        numerator: &SymbolicTensor<PartialStructure>,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        run: &Run,
        count: usize,
        evaluator: &SharedEvaluator,
    ) -> Result<Self, GroupingError> {
        let count = count.min(options.number_of_numerical_samples);
        if count == 0
            || options.fully_numerical_substitution
            || numerator.is_zero()
            || !numerator.structure().logical_slots().is_empty()
            || has_momentum_components(numerator, true)
        {
            return Ok(Self::default());
        }
        let used = numerator.expression().get_all_symbols(true);
        let point = diagram
            .model()
            .parameters()
            .iter()
            .map(|parameter| format!("UFO::{}", parameter.name))
            .filter_map(|name| {
                let symbol = symbol!(&name);
                used.contains(&symbol).then(|| {
                    let value = parameter_point_value(&name, options.numerical_sample_seed);
                    (symbol, Mersenne61::new(value))
                })
            })
            .collect::<HashMap<_, _>>();
        // Every sample is taken at the same parameter point, so it is substituted once.
        let Some(evaluator) = evaluator
            .lowered(numerator, diagram, options, 0)?
            .modular_at_parameters(&point)
        else {
            return Ok(Self::default());
        };
        let values = run
            .map_ordered((0..count).collect(), |sample| {
                evaluator.evaluate_at(diagram, options, sample)
            })
            .into_iter()
            .collect::<Result<Option<Vec<_>>, _>>()?;
        Ok(Self(values.unwrap_or_default()))
    }

    /// Whether the value of `sample` proves that the sample does not vanish.
    fn proves_nonzero(&self, sample: usize) -> bool {
        self.0.get(sample).is_some_and(|value| !value.is_zero())
    }

    /// Whether the values prove that no ratio of `mode` relates the two numerators.
    fn refutes(&self, master: &Self, mode: ComparisonMode) -> bool {
        let pairs = || self.0.iter().zip(&master.0);
        let unequal = || pairs().any(|(candidate, master)| candidate != master);
        match mode {
            ComparisonMode::Identical => unequal(),
            ComparisonMode::UpToSign => {
                unequal() && pairs().any(|(candidate, master)| !(candidate + master).is_zero())
            }
            // One ratio relates every pair of samples exactly when all cross products agree.
            ComparisonMode::UpToScalar => {
                pairs().enumerate().any(|(index, (candidate, master))| {
                    pairs()
                        .skip(index + 1)
                        .any(|(next_candidate, next_master)| {
                            candidate * next_master != next_candidate * master
                        })
                })
            }
        }
    }

    /// Whether both numerators have values and these leave open that a ratio of `mode` relates
    /// them.
    fn admits(&self, master: &Self, mode: ComparisonMode) -> bool {
        !self.0.is_empty() && !master.0.is_empty() && !self.refutes(master, mode)
    }
}

impl PreparedNumerator {
    // This bounds a complete interpolation certificate, not a statistical
    // zero test. Unsupported syntax or a larger grid stays unproved.
    const MAX_COEFFICIENT_PROBES: usize = 256;

    fn sample_degrees(value: AtomView<'_>) -> Option<BTreeMap<Symbol, usize>> {
        let (product, parts) = match value {
            AtomView::Num(number) => {
                return matches!(
                    number.get_coeff_view(),
                    symbolica::coefficient::CoefficientView::Natural(..)
                        | symbolica::coefficient::CoefficientView::Large(..)
                )
                .then(BTreeMap::new);
            }
            AtomView::Var(variable) => return Some(BTreeMap::from([(variable.get_symbol(), 1)])),
            AtomView::Pow(power) => {
                let exponent = usize::try_from(power.get_exp()).ok()?;
                let mut degrees = Self::sample_degrees(power.get_base())?;
                for degree in degrees.values_mut() {
                    *degree = degree.checked_mul(exponent)?;
                }
                return degrees
                    .values()
                    .try_fold(1usize, |size, degree| {
                        size.checked_mul(degree.checked_add(1)?)
                    })
                    .filter(|size| *size <= Self::MAX_COEFFICIENT_PROBES)
                    .map(|_| degrees);
            }
            AtomView::Add(sum) => (false, sum.iter().collect::<Vec<_>>()),
            AtomView::Mul(factors) => (true, factors.iter().collect::<Vec<_>>()),
            _ => return None,
        };
        let mut degrees = BTreeMap::<Symbol, usize>::new();
        for part in parts {
            for (symbol, degree) in Self::sample_degrees(part)? {
                let current = degrees.entry(symbol).or_default();
                *current = if product {
                    current.checked_add(degree)?
                } else {
                    (*current).max(degree)
                };
            }
            let size = degrees.values().try_fold(1usize, |size, degree| {
                size.checked_mul(degree.checked_add(1)?)
            })?;
            if size > Self::MAX_COEFFICIENT_PROBES {
                return None;
            }
        }
        Some(degrees)
    }

    /// Every sample: those that zero detection evaluated and the missing ones, evaluated
    /// through one evaluator.
    fn all_samples(
        &self,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        run: &Run,
    ) -> Result<Vec<EvaluatedSample>, GroupingError> {
        let mut samples = self.samples.clone();
        if samples.len() < options.number_of_numerical_samples {
            let evaluator =
                self.evaluator
                    .lowered(&self.sample_source, diagram, options, samples.len())?;
            let missing = (samples.len()..options.number_of_numerical_samples).collect();
            for sample in run.map_ordered(missing, |sample| {
                evaluator.evaluate(diagram, options, sample, None)
            }) {
                samples.push(sample?);
            }
        }
        Ok(samples)
    }

    fn finite_samples_equal(left: &Atom, right: &Atom) -> bool {
        let difference = (left - right).collect_factors();
        if difference.is_zero() {
            return true;
        }
        let factors = match difference.as_view() {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            other => vec![other],
        };
        factors.into_iter().any(|factor| {
            let Some(degrees) = Self::sample_degrees(factor) else {
                return false;
            };
            if degrees.is_empty() {
                return factor.is_zero();
            }
            let count = degrees.values().map(|degree| degree + 1).product::<usize>();
            // Degree d in each variable requires every point of the Cartesian
            // (d+1)-grid. Exact Gaussian-rational arithmetic certifies zero;
            // substituting coordinates never distributes the factored body.
            (0..count).all(|mut point| {
                let values = degrees
                    .iter()
                    .map(|(symbol, degree)| {
                        let coordinate = point % (degree + 1);
                        point /= degree + 1;
                        (*symbol, Atom::num(coordinate))
                    })
                    .collect::<ScalarValues>();
                substitute_scalars(factor, &values).is_zero()
            })
        })
    }
}

/// Results that depend on their key alone, shared between the diagrams of a run. Diagrams that
/// differ by the flavour of a quark line with equal couplings and mass have equal numerators,
/// so most expensive results are needed several times.
///
/// Workers never wait for each other, which could deadlock a work-stealing pool: two of them
/// may compute the same result at once, and the first stored one is kept.
struct SharedResults<K, V>(Mutex<HashMap<K, V>>);

impl<K, V> Default for SharedResults<K, V> {
    fn default() -> Self {
        Self(Mutex::default())
    }
}

impl<K: Eq + Hash, V: Clone> SharedResults<K, V> {
    fn get_or_compute<E>(&self, key: K, compute: impl FnOnce(&K) -> Result<V, E>) -> Result<V, E> {
        let known = self
            .0
            .lock()
            .expect("shared results lock poisoned")
            .get(&key)
            .cloned();
        if let Some(known) = known {
            return Ok(known);
        }
        let value = compute(&key)?;
        Ok(self
            .0
            .lock()
            .expect("shared results lock poisoned")
            .entry(key)
            .or_insert(value)
            .clone())
    }
}

/// Everything that the samples of a numerator depend on within one run: the numerator and
/// what its sample library holds, the number of loop momenta and the external momenta and
/// wavefunctions.
#[derive(Clone, PartialEq, Eq, Hash)]
struct SampledNumerator {
    numerator: SymbolicTensor<PartialStructure>,
    loops: usize,
    /// The connection, state and particle of every external edge, and whether it has a source
    /// and a target.
    externals: Vec<(usize, ExternalState, ParticleId, [bool; 2])>,
}

impl SampledNumerator {
    fn of(numerator: &SymbolicTensor<PartialStructure>, diagram: &FeynmanDiagram) -> Self {
        let mut externals = diagram
            .edges()
            .filter_map(|(_, endpoints, edge)| {
                let leg = edge.external.as_ref()?;
                let ends = [endpoints.source.is_some(), endpoints.target.is_some()];
                Some((leg.connection, leg.state, edge.particle, ends))
            })
            .collect::<Vec<_>>();
        externals.sort_unstable();
        Self {
            numerator: numerator.clone(),
            loops: diagram.loop_momentum_basis().loop_edges.len(),
            externals,
        }
    }
}

/// What zero detection reads of the samples of a numerator.
#[derive(Clone)]
struct LeadingSamples {
    /// The exact samples that were needed, from the first.
    exact: Vec<EvaluatedSample>,
    point: ParameterPointSamples,
    /// Whether every sample vanishes.
    vanish: bool,
    /// The evaluator of the numerator, lowered if a sample was evaluated.
    evaluator: SharedEvaluator,
}

impl LeadingSamples {
    /// Read the samples of `numerator`, compared in `mode`, in order up to the first that does
    /// not vanish; comparisons evaluate the others when they read them ([`NativeSamples`]). A
    /// nonzero value at the parameter point proves that a sample does not vanish without
    /// evaluating it exactly.
    fn of(
        numerator: &SymbolicTensor<PartialStructure>,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        run: &Run,
        mode: ComparisonMode,
        domain: &SampleDomain,
    ) -> Result<Self, GroupingError> {
        let evaluator = SharedEvaluator::in_domain(domain);
        let point = ParameterPointSamples::of(
            numerator,
            diagram,
            options,
            run,
            deciding_samples(mode),
            &evaluator,
        )?;
        let mut exact = Vec::new();
        let mut vanish = options.number_of_numerical_samples > 0;
        for sample in 0..options.number_of_numerical_samples {
            if point.proves_nonzero(sample) {
                vanish = false;
                break;
            }
            let value = evaluator.sample(numerator, diagram, options, sample, None)?;
            let vanishes = sample_vanishes(&value)
                .map_err(|error| tensor_evaluation_error(diagram, sample, error))?;
            exact.push(value);
            if !vanishes {
                vanish = false;
                break;
            }
        }
        Ok(Self {
            exact,
            point,
            vanish,
            evaluator,
        })
    }
}

type GroupingTensorLibrary = TensorLibrary<ParamTensor<ExplicitKey<GroupingIndex>>, GroupingIndex>;
type GroupingTensorStore = NetworkStore<ParamTensor<ShadowedStructure<GroupingIndex>>, Atom>;
type GroupingFunctionLibrary = SymbolLib<ParamTensor<ShadowedStructure<GroupingIndex>>, Panic>;
type GroupingTensorNetwork =
    Network<GroupingTensorStore, ExplicitKey<GroupingIndex>, Symbol, GroupingIndex>;

/// A number of the samples at the parameter point ([`ParameterPointSamples`]).
type ModularScalar = Complex<Mersenne61>;
type ModularTensor = DataTensor<ModularScalar, ShadowedStructure<GroupingIndex>>;
type ModularLibrary =
    TensorLibrary<DataTensor<ModularScalar, ExplicitKey<GroupingIndex>>, GroupingIndex>;
type ModularStore = NetworkStore<ModularTensor, ModularScalar>;
type ModularFunctionLibrary = SymbolLib<ModularTensor, Panic, ModularScalar>;
type ModularNetwork = Network<ModularStore, ExplicitKey<GroupingIndex>, Symbol, GroupingIndex>;

#[derive(Clone)]
struct CanonicalTopology {
    key: TopologyKey,
    /// Mapping from this diagram's input vertex IDs into `key`'s canonical IDs.
    vertex_map: Vec<usize>,
    /// Every edge with its color, direction and canonical endpoints in `key`.
    /// Edges of two diagrams in one group correspond exactly when these agree.
    edge_keys: Vec<(EdgeId, CanonicalEdgeKey)>,
    /// Whether the canonical key was obtained through the global incoming/outgoing swap.
    left_right_swapped: bool,
}

#[derive(Clone, Copy)]
enum ComparisonMode {
    Identical,
    UpToSign,
    UpToScalar,
}

/// What the caller knows about each input diagram of [`group_diagrams`]: its interference
/// class (groups never mix classes) and its index in the caller's diagram list. Without them,
/// all diagrams share one class and keep their input positions.
#[derive(Clone, Copy, Default)]
pub(crate) struct DiagramLabels<'a> {
    pub(crate) classes: Option<&'a [usize]>,
    pub(crate) source_indices: Option<&'a [usize]>,
}

pub(crate) fn group_diagrams(
    diagrams: Vec<DiagramPair>,
    model: &Model,
    grouping: &Grouping,
    symmetrize_left_right: bool,
    generation_options: &Run,
    filter_zero_color: bool,
    labels: DiagramLabels<'_>,
) -> Result<GroupingOutcome, GenerationError> {
    group_diagrams_with_beam_images(
        diagrams.into_iter().map(|pair| (pair, None)).collect(),
        model,
        grouping,
        symmetrize_left_right,
        generation_options,
        filter_zero_color,
        labels,
    )
}

/// The step that [`FeynmanDiagram::refuse_split_indices`] names for numerical samples.
const SAMPLE_STEP: &str = "a numerical sample in grouping";

/// The prepared bucket of a comparison diagram: its interference class, canonical topology
/// and routed propagators. Only diagrams of one bucket are compared.
type BucketKey = (Option<usize>, TopologyKey, RoutedDenominators);

/// [`group_diagrams`] where each input diagram of a cross section with two identical beams can
/// carry its beam-exchanged image: the same source prepared in the other frame of its beam
/// orbit.
///
/// Exchanging the beams is a rotation of a `2 -> X` cross section, which already lets
/// preparation merge each beam orbit into one source. A diagram that matches no group in its
/// own frame is therefore compared through its image with the masters of the image's bucket,
/// and joins a matching group with the ratio of its image. Its cut partitions are then
/// transported through the image frame. Without images the grouping is unchanged.
pub(crate) fn group_diagrams_with_beam_images(
    diagrams: Vec<(DiagramPair, Option<DiagramPair>)>,
    model: &Model,
    grouping: &Grouping,
    symmetrize_left_right: bool,
    generation_options: &Run,
    filter_zero_color: bool,
    labels: DiagramLabels<'_>,
) -> Result<GroupingOutcome, GenerationError> {
    let (diagrams, mut beam_images): (Vec<_>, Vec<_>) = diagrams.into_iter().unzip();
    let DiagramLabels {
        classes,
        source_indices,
    } = labels;
    let source_index = |index: usize| source_indices.map_or(index, |indices| indices[index]);
    if generation_options.cancellation_requested()
        || (matches!(grouping, Grouping::None) && !filter_zero_color)
    {
        let source_diagrams = (0..diagrams.len()).map(source_index).collect::<Vec<_>>();
        return GroupingOutcome::ungrouped(diagrams, &source_diagrams, 0);
    }

    let total = diagrams.len();
    // Numerator comparisons reuse the same color reduction; enabling the
    // standalone filter never adds a second color-algebra pass.
    let preparation_stage = if filter_zero_color {
        crate::Stage::ZeroColor
    } else {
        crate::Stage::GroupingPreparation
    };
    generation_options.report_progress(preparation_stage, 0usize, Some(total));
    let grouping_options = match grouping {
        Grouping::Identical(options)
        | Grouping::UpToSign(options)
        | Grouping::UpToScalar(options) => Some(options),
        Grouping::None => None,
    };
    let compares_numerators = grouping_options.is_some();
    let samples_numerators =
        grouping_options.is_some_and(|options| options.number_of_numerical_samples > 0);
    let (compares_canonical_numerators, concrete_canonical_color) = match grouping {
        Grouping::Identical(options)
        | Grouping::UpToSign(options)
        | Grouping::UpToScalar(options) => (
            options.check_canonical_numerator,
            options.fully_numerical_substitution,
        ),
        Grouping::None => (false, false),
    };
    let symmetric_polarizations = match grouping {
        Grouping::Identical(options)
        | Grouping::UpToSign(options)
        | Grouping::UpToScalar(options) => options.symmetric_polarizations,
        Grouping::None => false,
    };
    let progress = Mutex::new((0usize, 0usize));
    // The simplified numerator of each complete one, or `None` if it vanishes.
    let simplified_numerators = SharedResults::default();
    let prepare = |(source_diagram, pair): (usize, DiagramPair)| {
        if generation_options.cancellation_requested() {
            // Keep unchecked inputs on cancellation. Their preparation is
            // unused: the incomplete result below contains singleton groups.
            return Ok(Some((
                pair,
                source_diagram,
                PreparedNumerator {
                    exact: SymbolicTensor::from_produced_parts(
                        Atom::one(),
                        PartialStructure::from_logical_slots([]),
                    )
                    .expect("literal scalar one"),
                    sample_source: SymbolicTensor::from_produced_parts(
                        Atom::one(),
                        PartialStructure::from_logical_slots([]),
                    )
                    .expect("literal scalar one"),
                    samples: Vec::new(),
                    evaluator: SharedEvaluator::default(),
                },
            )));
        }
        let diagram = pair.comparison();
        if samples_numerators {
            // Samples have four Lorentz components. The overall factor is a weight here.
            diagram
                .refuse_split_indices(SAMPLE_STEP, Some(DiagramFactor::Overall))
                .map_err(Box::new)?;
        }
        #[cfg(test)]
        cp_merge_diagnostic::record(|| {
            json!({
                "stage": "comparison_source", "source": source_index(source_diagram),
                "diagram": cp_merge_diagnostic::operator(diagram),
            })
        });
        let color_error = |error: TensorInferenceError| GroupingError::ColorSimplification {
            diagram: diagram.name().map(str::to_owned),
            message: error.to_string(),
        };
        // The prefactor and projector are written independently of the
        // numerator fragments and of each other.
        let prefactor = diagram
            .numerator_prefactor()
            .claim_private_indices(symbols::numerator_prefactor_scope())
            .map_err(&color_error)?;
        let projector = diagram
            .projector()
            .claim_private_indices(symbols::projector_scope())
            .map_err(&color_error)?;
        let complete = diagram
            .numerator()
            .map_err(|error| GroupingError::ColorSimplification {
                diagram: diagram.name().map(str::to_owned),
                message: error.to_string(),
            })?
            .try_mul(&prefactor)
            .map_err(&color_error)?
            .try_mul(&projector)
            .map_err(&color_error)?;
        let complete = complete
            .with_checked_expression(model.expand_couplings(complete.expression()))
            .map_err(&color_error)?;
        if samples_numerators {
            diagram
                .refuse_split_couplings(&complete, SAMPLE_STEP)
                .map_err(Box::new)?;
        }
        let color_reps = [
            ColorAdjoint {}.into(),
            ColorFundamental {}.into(),
            ColorSextet {}.into(),
        ];
        // Color algebra sums the index of a generator over the whole representation, and the
        // comparison below writes the full dimension of every color slot.
        if NumeratorInterface::has_slice(&complete, |rep| color_reps.contains(&rep.base()))
            .map_err(Box::new)?
        {
            return Err(GroupingError::ColorSimplification {
                diagram: diagram.name().map(str::to_owned),
                message: "an index in a subspace of a color representation".to_owned(),
            });
        }
        let complete = if compares_numerators {
            complete
                .map_representation_dimensions(|rep, dimension| {
                    if rep.base() == (ColorAdjoint {}).into() {
                        Atom::var(CS.nc).pow(2) - 1
                    } else if rep.base() == (ColorFundamental {}).into() {
                        Atom::var(CS.nc)
                    } else {
                        dimension.to_owned()
                    }
                })
                .map_err(&color_error)?
        } else {
            complete
        };
        let algebra = AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            contract: if compares_canonical_numerators {
                AlgebraContraction::Fully
            } else if compares_numerators {
                // Numerical Lorentz contraction belongs after momentum sampling.
                AlgebraContraction::Selected(color_reps.to_vec())
            } else {
                AlgebraContraction::None
            },
            ..Default::default()
        };
        let simplify = |complete: &SymbolicTensor<PartialStructure>| {
            let simplified = complete.simplify_algebra(&algebra).map_err(&color_error)?;
            let is_zero = if compares_numerators {
                simplified
                    .coefficients_are_zero(TensorCollectFilter::Reps(color_reps))
                    .map_err(&color_error)?
                    .is_true()
            } else {
                // Retain the existing conservative exact-zero policy. Color-only
                // algebra keeps unselected tensor factors in their native owner.
                simplified
                    .expression()
                    .collect_factors()
                    .check_zero_with(
                        &ZeroTestSettings::default()
                            .finite_field_samples(0)
                            .numerical_samples(0)
                            .exact_fallback(false),
                    )
                    .is_true()
            };
            Ok::<_, GroupingError>((!is_zero).then_some(simplified))
        };
        let simplified = simplified_numerators.get_or_compute(complete, simplify)?;
        #[cfg(test)]
        cp_merge_diagnostic::record(|| {
            json!({
                "stage": "numerator_admission", "source": source_index(source_diagram), "zero": simplified.is_none(),
            })
        });
        let Some(simplified) = simplified else {
            return Ok(None);
        };
        let sample_source = if let Some(options) = grouping_options {
            let routed = normalize_momentum_routing(diagram, &simplified).map_err(&color_error)?;
            // A sewn diagram keyed by its loop inversion is compared at -k, in the frame of
            // that key; exact and sampled comparisons both start from here.
            if routed_denominator_frame(diagram, model, options, symmetrize_left_right)?.1 {
                LoopRelabelling::inversion(diagram.loop_momentum_basis().loop_edges.len())
                    .apply(&routed, &[])
                    .map_err(&color_error)?
            } else {
                routed
            }
        } else {
            SymbolicTensor::from_produced_parts(
                Atom::one(),
                PartialStructure::from_logical_slots([]),
            )
            .expect("literal scalar one")
        };
        // Canonical comparison and numerical sampling retain separate typed
        // values, preserving the existing optional canonicalization policy.
        let exact = if compares_canonical_numerators {
            let exact_source = if symmetric_polarizations {
                normalize_symmetric_polarizations(&sample_source).map_err(&color_error)?
            } else {
                sample_source.clone()
            };
            let exact_source = if concrete_canonical_color {
                let mut has_nc_dimension = false;
                if exact_source.expression().contains_symbol(CS.nc) {
                    exact_source.expression().as_view().visitor(&mut |atom| {
                        if has_nc_dimension {
                            return false;
                        }
                        if let AtomView::Fun(function) = atom
                            && matches!(function.get_nargs(), 1 | 2)
                            && function.get_symbol().has_tag(&SPENSO_TAG.representation)
                            && let Some(dim) = function.iter().next()
                            && dim.contains_symbol(CS.nc)
                        {
                            has_nc_dimension = true;
                            return false;
                        }
                        true
                    });
                }
                let concrete = if has_nc_dimension {
                    exact_source
                        .map_representation_dimensions(|_, dimension| {
                            dimension.replace(CS.nc).with(3)
                        })
                        .map_err(&color_error)?
                } else {
                    exact_source
                };
                if concrete.expression().contains_symbol(CS.nc)
                    || concrete.expression().contains_symbol(CS.idx)
                {
                    let mapped = concrete
                        .expression()
                        .replace(CS.nc)
                        .with(3)
                        .replace(color_idx!(2, cof!(RS.d_)))
                        .with(Atom::num(1) / Atom::num(2));
                    concrete
                        .with_produced_expression(mapped)
                        .map_err(&color_error)?
                } else {
                    concrete
                }
            } else {
                exact_source
            };
            // Factoring can change which tensor sum anchors the dummy frame.
            // Finish scalar normalization before assigning canonical indices.
            let exact_source = exact_source
                .with_produced_expression(collect_nested_numeric_content(exact_source.expression()))
                .map_err(&color_error)?;
            let exact_source = if matches!(grouping, Grouping::UpToScalar(_)) {
                exact_source
                    .with_checked_expression(exact_source.expression().collect_factors())
                    .map_err(|error| tensor_evaluation_error(diagram, 0, error))?
            } else {
                exact_source
            };
            exact_source.canonize().map_err(|error| {
                tensor_evaluation_error(diagram, 0, format!("exact canonicalization: {error}"))
            })?
        } else {
            SymbolicTensor::from_produced_parts(
                Atom::one(),
                PartialStructure::from_logical_slots([]),
            )
            .expect("literal scalar one")
        };
        #[cfg(test)]
        cp_merge_diagnostic::record(|| {
            json!({
                "stage": "canonical_numerator", "source": source_index(source_diagram),
                "exact": exact.expression().to_canonical_string(),
            })
        });
        Ok(Some((
            pair,
            source_diagram,
            PreparedNumerator {
                exact,
                sample_source,
                samples: Vec::new(),
                evaluator: SharedEvaluator::default(),
            },
        )))
    };
    let preparations = generation_options
        .map_ordered(diagrams.into_iter().enumerate().collect(), |input| {
            let result = prepare(input);
            // Serialize progress callbacks while preserving input order in the
            // indexed collection, independently of worker completion order.
            let mut progress = progress.lock().unwrap();
            progress.0 += 1;
            progress.1 += usize::from(matches!(result, Ok(None)));
            generation_options.report_progress_with_zero_count(
                preparation_stage,
                progress.0,
                Some(total),
                progress.1,
            );
            result
        })
        .into_iter()
        .collect::<Result<Vec<_>, GroupingError>>()?;
    let mut retained = Vec::with_capacity(total);
    let mut source_diagrams = Vec::with_capacity(total);
    let mut prepared = Vec::with_capacity(total);
    for (diagram, source_diagram, numerator) in preparations.into_iter().flatten() {
        retained.push(diagram);
        source_diagrams.push(source_diagram);
        prepared.push(numerator);
    }
    let mut zero_numerator_count = total - retained.len();

    let grouping = if generation_options.cancellation_requested() {
        &Grouping::None
    } else {
        grouping
    };
    let (options, mode) = match grouping {
        Grouping::Identical(options) => (options, ComparisonMode::Identical),
        Grouping::UpToSign(options) => (options, ComparisonMode::UpToSign),
        Grouping::UpToScalar(options) => (options, ComparisonMode::UpToScalar),
        Grouping::None => {
            return GroupingOutcome::ungrouped(
                retained,
                &source_diagrams
                    .iter()
                    .copied()
                    .map(source_index)
                    .collect::<Vec<_>>(),
                zero_numerator_count,
            );
        }
    };
    let scalar_names = scalar_names(model);
    // Beam images of the retained diagrams, prepared exactly like their sources.
    let mut images = generation_options
        .map_ordered(
            source_diagrams
                .iter()
                .map(|&input| (input, beam_images.get_mut(input).and_then(Option::take)))
                .collect(),
            |(input, image)| {
                image
                    .map(|pair| prepare((input, pair)))
                    .transpose()
                    .map(Option::flatten)
            },
        )
        .into_iter()
        .map(|image| image.map(|image| image.map(|(pair, _, numerator)| (pair, numerator))))
        .collect::<Result<Vec<_>, GroupingError>>()?;
    drop(simplified_numerators);
    // An image prepared after cancellation holds the placeholder numerator of `prepare` and
    // could match, and then cancel, a real group. Cancellation is never withdrawn, so no
    // placeholder exists unless it is still requested; the interrupted result then keeps
    // the retained sources ungrouped, as above.
    if images.iter().any(Option::is_some) && generation_options.cancellation_requested() {
        return GroupingOutcome::ungrouped(
            retained,
            &source_diagrams
                .iter()
                .copied()
                .map(source_index)
                .collect::<Vec<_>>(),
            zero_numerator_count,
        );
    }
    let total = retained.len();
    generation_options.report_progress_with_zero_count(
        crate::Stage::GroupingSamples,
        0usize,
        Some(total),
        zero_numerator_count,
    );
    // Publish only the completed input prefix, including its zero count. Workers
    // may finish out of order, but callbacks and the first error retain serial
    // input order. An error leaves its slot empty, stopping further progress.
    let sampling_progress = SamplingProgress::new(total, zero_numerator_count);
    let framing = Framing {
        model,
        options,
        mode,
        symmetrize_left_right,
        run: generation_options,
        leading: SharedResults::default(),
        domain: sample_domain(
            prepared
                .iter()
                .chain(images.iter().flatten().map(|(_, numerator)| numerator))
                .map(|numerator| &numerator.sample_source),
            options,
            &scalar_names,
        ),
    };
    let samples = generation_options.map_ordered(
        retained.iter().zip(&mut prepared).enumerate().collect(),
        |(index, (pair, numerator))| {
            let diagram = pair.comparison();
            let frame = framing.frame(diagram, numerator)?;
            #[cfg(test)]
            cp_merge_diagnostic::record(|| {
                json!({
                    "stage": "group_frame", "source": source_index(source_diagrams[index]),
                    "vertices": frame.topology.vertex_map,
                    "swapped": frame.topology.left_right_swapped,
                })
            });
            sampling_progress.complete(index, frame.zero_samples, generation_options);
            Ok::<_, GroupingError>(frame)
        },
    );
    let image_samples = generation_options.map_ordered(images.iter_mut().collect(), |image| {
        image
            .as_mut()
            .map(|(pair, numerator)| framing.frame(pair.comparison(), numerator))
            .transpose()
    });
    drop(framing);
    let mut buckets = BTreeMap::<BucketKey, Vec<usize>>::new();
    let mut canonical_frames = Vec::with_capacity(retained.len());
    let mut points = Vec::with_capacity(retained.len());
    for (index, frame) in samples.into_iter().enumerate() {
        let ComparisonFrame {
            topology,
            denominators,
            zero_samples,
            point,
        } = frame?;
        if zero_samples {
            zero_numerator_count += 1;
            prepared[index].evaluator = SharedEvaluator::default();
        } else {
            buckets
                .entry((
                    classes.map(|classes| classes[source_diagrams[index]]),
                    topology.key.clone(),
                    denominators,
                ))
                .or_default()
                .push(index);
        }
        canonical_frames.push(topology);
        points.push(point);
    }
    // An image with vanishing samples cannot join a group of nonzero numerators.
    let mut image_frames = Vec::with_capacity(images.len());
    let mut image_points = Vec::with_capacity(images.len());
    for (index, frame) in image_samples.into_iter().enumerate() {
        let (frame, point) = match frame? {
            Some(frame) if !frame.zero_samples => {
                let key = (
                    classes.map(|classes| classes[source_diagrams[index]]),
                    frame.topology.key.clone(),
                    frame.denominators,
                );
                (Some((key, frame.topology)), frame.point)
            }
            _ => {
                if let Some((_, numerator)) = &mut images[index] {
                    numerator.evaluator = SharedEvaluator::default();
                }
                (None, ParameterPointSamples::default())
            }
        };
        image_frames.push(frame);
        image_points.push(point);
    }
    // Numerators that their values at the parameter point do not tell apart are compared, and
    // almost always merged, at every exact sample. These are the expensive samples, so they are
    // evaluated in parallel here; the comparisons below, whose order fixes the masters, run
    // serially and evaluate only what is still missing.
    let mut compared_exactly = vec![false; retained.len()];
    for indices in buckets.values() {
        for (position, &candidate) in indices.iter().enumerate() {
            for &master in &indices[..position] {
                if points[candidate].admits(&points[master], mode) {
                    compared_exactly[candidate] = true;
                    compared_exactly[master] = true;
                }
            }
        }
    }
    let mut exactly_sampled = Vec::<(usize, Vec<usize>)>::new();
    #[allow(
        clippy::mutable_key_type,
        reason = "SymbolicTensor equality and hashing exclude its mutable proof caches"
    )]
    let mut known = HashMap::<SampledNumerator, usize>::new();
    for index in (0..retained.len()).filter(|&index| compared_exactly[index]) {
        let sampled =
            SampledNumerator::of(&prepared[index].sample_source, retained[index].comparison());
        match known.entry(sampled) {
            Entry::Occupied(entry) => exactly_sampled[*entry.get()].1.push(index),
            Entry::Vacant(entry) => {
                entry.insert(exactly_sampled.len());
                exactly_sampled.push((index, Vec::new()));
            }
        }
    }
    drop(known);
    let completed = generation_options.map_ordered(exactly_sampled, |(index, copies)| {
        let samples = prepared[index].all_samples(
            retained[index].comparison(),
            options,
            generation_options,
        )?;
        Ok::<_, GroupingError>((index, copies, samples))
    });
    for samples in completed {
        let (index, copies, samples) = samples?;
        for copy in copies {
            prepared[copy].samples.clone_from(&samples);
        }
        prepared[index].samples = samples;
    }
    // The native samples of every compared numerator and beam image, from those zero
    // detection evaluated.
    let evaluated = prepared
        .iter_mut()
        .map(|numerator| std::mem::take(&mut numerator.samples))
        .collect::<Vec<_>>();
    let native = prepared
        .iter()
        .zip(&retained)
        .zip(evaluated.into_iter().zip(points))
        .map(|((numerator, pair), (evaluated, point))| {
            NativeSamples::new(numerator, pair.comparison(), options, evaluated).with_point(point)
        })
        .collect::<Vec<_>>();
    let image_evaluated = images
        .iter_mut()
        .map(|image| {
            image
                .as_mut()
                .map(|(_, numerator)| std::mem::take(&mut numerator.samples))
        })
        .collect::<Vec<_>>();
    let image_native = images
        .iter()
        .zip(image_evaluated.into_iter().zip(image_points))
        .map(|(image, (evaluated, point))| {
            image
                .as_ref()
                .zip(evaluated)
                .map(|((pair, numerator), evaluated)| {
                    NativeSamples::new(numerator, pair.comparison(), options, evaluated)
                        .with_point(point)
                })
        })
        .collect::<Vec<_>>();
    let total = buckets.values().map(Vec::len).sum();
    let mut completed = 0usize;
    generation_options.report_progress_with_zero_count(
        crate::Stage::GroupingComparison,
        completed,
        Some(total),
        zero_numerator_count,
    );
    // The first group in `groups` whose master `numerator` matches, with its ratio, and
    // whose cut records the candidate, compared through `candidate`, also carries.
    let find = |groups: &[DiagramGroup],
                numerator: &NativeSamples<'_>,
                diagram: usize,
                candidate: (&FeynmanDiagram, &CanonicalTopology)| {
        for (group_index, group) in groups.iter().enumerate() {
            if let Some(ratio) = compare(
                numerator,
                &native[group.master],
                mode,
                options,
                &scalar_names,
                |source| GroupingError::NumeratorComparison {
                    candidate: retained[diagram].comparison().name().map(str::to_owned),
                    master: retained[group.master]
                        .comparison()
                        .name()
                        .map(str::to_owned),
                    source: Box::new(source),
                },
            )? && records_agree(
                candidate,
                (
                    retained[group.master].comparison(),
                    &canonical_frames[group.master],
                ),
                model,
            )? {
                return Ok::<_, GroupingError>(Some((group_index, ratio)));
            }
        }
        Ok(None)
    };
    // A vacuum or amplitude diagram can also join a group of the same topology whose master
    // routes the same propagators only after a change of loop momenta, which may shift them
    // by external momenta; every external leg keeps its momentum and wavefunction. The
    // candidate's routed numerator is then relabelled exactly and sampled again in the
    // master's frame. Cross sections keep the frame-aligned comparison (with the left/right
    // inversion and the beam images above): their cut partitions move through vertex frames,
    // which need not follow the relabelling.
    let propagators = retained
        .iter()
        .map(|pair| {
            let diagram = pair.comparison();
            (options.number_of_numerical_samples > 0
                && diagram.cuts().is_empty()
                && !is_sewn(diagram))
            .then(|| RoutedPropagators::of(diagram, model, options))
            .transpose()
        })
        .collect::<Result<Vec<_>, GroupingError>>()?;
    let find_relabelled =
        |formed: &BTreeMap<BucketKey, Vec<DiagramGroup>>, key: &BucketKey, diagram: usize| {
            let Some(candidate) = &propagators[diagram] else {
                return Ok(None);
            };
            let comparison_error = |master: usize, source| GroupingError::NumeratorComparison {
                candidate: retained[diagram].comparison().name().map(str::to_owned),
                master: retained[master].comparison().name().map(str::to_owned),
                source: Box::new(source),
            };
            let topology = (key.0, key.1.clone(), RoutedDenominators::new());
            for (group_key, groups) in formed
                .range(topology..)
                .take_while(|(group_key, _)| group_key.0 == key.0 && group_key.1 == key.1)
            {
                // All masters of a bucket route the same propagators, so the relabellings onto
                // its first master, and the samples they give, serve every group in it.
                let Some(target) = groups
                    .first()
                    .and_then(|group| propagators[group.master].as_ref())
                else {
                    continue;
                };
                for relabelling in candidate.relabellings_onto(target) {
                    // The frame-aligned comparison has already been made.
                    if group_key == key && relabelling.is_identity() {
                        continue;
                    }
                    let mut samples = LazySamples::new(
                        &prepared[diagram].sample_source,
                        retained[diagram].comparison(),
                        options,
                    )
                    .relabelled(relabelling, candidate.connections.clone())
                    .sharing(&prepared[diagram].evaluator);
                    for (group_index, group) in groups.iter().enumerate() {
                        if propagators[group.master].is_none() {
                            continue;
                        }
                        if let Some(ratio) = samples.compare_native(
                            &native[group.master],
                            mode,
                            None,
                            &scalar_names,
                            |error| comparison_error(group.master, error),
                        )? {
                            return Ok::<_, GroupingError>(Some((
                                group_key.clone(),
                                group_index,
                                ratio,
                            )));
                        }
                    }
                }
            }
            Ok(None)
        };
    // The diagrams that `find_relabelled` compares across routings are compared instead in the
    // canonical frame of their topology: each master at the shared canonical sample points,
    // and the candidate at the points moved by every self-map g of the canonical routing,
    // `C o g`. The maps tried between a candidate C and a master M are then `F_C g F_M^-1` for
    // g in the self-maps, the maps the per-pair search enumerates; the candidate's samples are
    // evaluated once for all masters, and each master's once for all candidates, so only
    // the candidate is evaluated at moved points, as in that search. A new master's odd test
    // reads the same relabelled samples. Like the per-pair search, a comparison needs equal external
    // charts (the connections of the external basis columns). A topology keeps the per-pair
    // search when one of its compared diagrams has no canonical frame, or when two diagrams
    // of one chart route their canonical frames differently, so the frames cover every map
    // that search would try. A diagram whose samples keep momentum components as symbols has
    // no frame: its samples are expressions, compared as they are written, and the per-pair
    // search keeps writing them as it did. Zero detection and admission and the comparison
    // within a routing (with its exact path) stay at the diagrams' own sample points. In a
    // topology with frames, a new master's odd test is read at the canonical points, from the
    // relabelled samples of its own search; a topology that keeps the per-pair search tests at
    // the own points.
    let frames = propagators
        .iter()
        .zip(&canonical_frames)
        .zip(retained.iter().zip(&prepared))
        .map(|((own, topology), (pair, prepared))| {
            own.as_ref()
                .filter(|_| !has_momentum_components(&prepared.sample_source, true))
                .map(|own| CanonicalFrame::of(pair.comparison(), model, options, topology, own))
                .transpose()
                .map(Option::flatten)
        })
        .collect::<Result<Vec<_>, GroupingError>>()?;
    let canonical_keys = frames
        .iter()
        .map(|frame| {
            frame.as_ref().map(|frame| {
                (
                    frame.propagators.denominators(),
                    frame.propagators.connections.clone(),
                )
            })
        })
        .collect::<Vec<_>>();
    #[cfg(test)]
    let per_pair_search = search_trace::per_pair_search();
    #[cfg(not(test))]
    let per_pair_search = false;
    let mut chart_routings = BTreeMap::<
        (Option<usize>, TopologyKey),
        Option<BTreeMap<&Vec<Option<usize>>, &RoutedDenominators>>,
    >::new();
    for (key, indices) in &buckets {
        for &index in indices {
            if propagators[index].is_none() {
                continue;
            }
            let routings = chart_routings
                .entry((key.0, key.1.clone()))
                .or_insert_with(|| (!per_pair_search).then(BTreeMap::new));
            let aligned = match (&canonical_keys[index], routings.as_mut()) {
                (Some((denominators, connections)), Some(routings)) => {
                    *routings.entry(connections).or_insert(denominators) == denominators
                }
                _ => false,
            };
            if !aligned {
                *routings = None;
            }
        }
    }
    let framed_topologies = chart_routings
        .into_iter()
        .map(|(topology, routings)| (topology, routings.is_some()))
        .collect::<BTreeMap<_, _>>();
    #[cfg(test)]
    search_trace::record(|trace| {
        trace.per_pair_topologies += framed_topologies
            .values()
            .filter(|&&framed| !framed)
            .count();
    });
    // The self-maps and the masters' canonical samples serve the candidates of one topology;
    // buckets are formed in key order, so they are dropped when the next topology starts. A
    // master's verdict of the odd test, read from its own relabelled samples, is kept.
    let mut self_maps =
        BTreeMap::<(RoutedDenominators, Vec<Option<usize>>), Vec<LoopRelabelling>>::new();
    let mut canonical_samples = BTreeMap::<usize, LazySamples<'_>>::new();
    let mut odd_masters = BTreeMap::<usize, bool>::new();
    let mut current_topology = None;
    let mut formed = BTreeMap::<BucketKey, Vec<DiagramGroup>>::new();
    for (key, indices) in buckets {
        if current_topology
            .as_ref()
            .is_none_or(|(class, topology)| *class != key.0 || *topology != key.1)
        {
            self_maps.clear();
            canonical_samples.clear();
            current_topology = Some((key.0, key.1.clone()));
        }
        let framed = framed_topologies
            .get(&(key.0, key.1.clone()))
            .copied()
            .unwrap_or(false);
        formed.entry(key.clone()).or_default();
        for diagram in indices {
            let own = (retained[diagram].comparison(), &canonical_frames[diagram]);
            let mut matching_group = find(&formed[&key], &native[diagram], diagram, own)?
                .map(|(group_index, ratio)| (key.clone(), group_index, ratio));
            if matching_group.is_none()
                && let (Some(image), Some((image_key, image_frame)), Some((image_pair, _))) = (
                    &image_native[diagram],
                    &image_frames[diagram],
                    &images[diagram],
                )
                && let Some(groups) = formed.get(image_key)
                && let Some((group_index, ratio)) = find(
                    groups,
                    image,
                    diagram,
                    (image_pair.comparison(), image_frame),
                )?
            {
                matching_group = Some((image_key.clone(), group_index, ratio));
            }
            if matching_group.is_none()
                && framed
                && let (Some(frame), Some(canonical_key)) =
                    (&frames[diagram], &canonical_keys[diagram])
            {
                let maps = self_maps.entry(canonical_key.clone()).or_insert_with(|| {
                    let mut maps = frame.propagators.relabellings_onto(&frame.propagators);
                    if let Some(identity) = maps.iter().position(LoopRelabelling::is_identity) {
                        let identity = maps.remove(identity);
                        maps.insert(0, identity);
                    }
                    maps
                });
                let connections = &frame.propagators.connections;
                let externals = connections.len();
                let comparison_error = |master: usize, source| GroupingError::NumeratorComparison {
                    candidate: retained[diagram].comparison().name().map(str::to_owned),
                    master: retained[master].comparison().name().map(str::to_owned),
                    source: Box::new(source),
                };
                // The candidate's samples at the canonical points moved by each self-map g,
                // `C o F_C o g`, shared by every master it is compared with; a master is
                // compared at its canonical points, `M o F_M`. The maps between their own
                // routings are `F_C g F_M^-1`, the maps of the per-pair search.
                let relabelled = |to_candidate: LoopRelabelling| {
                    LazySamples::new(
                        &prepared[diagram].sample_source,
                        retained[diagram].comparison(),
                        options,
                    )
                    .relabelled(to_candidate, connections.clone())
                    .sharing(&prepared[diagram].evaluator)
                };
                let mut orbit = maps
                    .iter()
                    .map(|_| None)
                    .collect::<Vec<Option<LazySamples>>>();
                let topology = (key.0, key.1.clone(), RoutedDenominators::new());
                'search: for (group_key, groups) in formed
                    .range(topology..)
                    .take_while(|(group_key, _)| group_key.0 == key.0 && group_key.1 == key.1)
                {
                    for (map_index, map) in maps.iter().enumerate() {
                        for (group_index, group) in groups.iter().enumerate() {
                            let (Some(master), Some(master_key)) =
                                (&frames[group.master], &canonical_keys[group.master])
                            else {
                                continue;
                            };
                            if master_key != canonical_key {
                                continue;
                            }
                            let to_candidate = frame.to_own.compose(map, externals);
                            // Within its own routing the candidate was compared directly.
                            if group_key == &key && to_candidate.same_map(&master.to_own, externals)
                            {
                                continue;
                            }
                            let candidate = orbit[map_index].get_or_insert_with(|| {
                                #[cfg(test)]
                                search_trace::record(|trace| trace.orbits += 1);
                                relabelled(to_candidate)
                            });
                            #[cfg(test)]
                            let held = canonical_samples.len();
                            let master_samples =
                                canonical_samples.entry(group.master).or_insert_with(|| {
                                    #[cfg(test)]
                                    search_trace::record(|trace| {
                                        trace.largest_cache = trace.largest_cache.max(held + 1);
                                    });
                                    LazySamples::new(
                                        &prepared[group.master].sample_source,
                                        retained[group.master].comparison(),
                                        options,
                                    )
                                    .relabelled(master.to_own.clone(), connections.clone())
                                    .sharing(&prepared[group.master].evaluator)
                                });
                            #[cfg(test)]
                            search_trace::record(|trace| trace.comparisons += 1);
                            if let Some(ratio) = compare_lazily(
                                candidate,
                                master_samples,
                                mode,
                                None,
                                &scalar_names,
                                |source| comparison_error(group.master, source),
                            )? {
                                matching_group = Some((group_key.clone(), group_index, ratio));
                                break 'search;
                            }
                        }
                    }
                }
                if matching_group.is_none() {
                    // A new master. Its canonical samples are its own relabelling by the
                    // identity, and it is odd when `M o F_M o g = -M o F_M` for a self-map
                    // g other than the identity: the odd test of its own routing, whose
                    // self-maps are `F_M g F_M^-1`, read at the canonical points from the
                    // relabelled samples its search already evaluated.
                    let identity = maps
                        .iter()
                        .position(LoopRelabelling::is_identity)
                        .expect("the identity is a self-map");
                    let mut own = orbit[identity]
                        .take()
                        .unwrap_or_else(|| relabelled(frame.to_own.clone()));
                    let odd = -Atom::one();
                    let mut is_odd = false;
                    for (map_index, map) in maps.iter().enumerate() {
                        if map_index == identity {
                            continue;
                        }
                        let image = orbit[map_index].get_or_insert_with(|| {
                            relabelled(frame.to_own.compose(map, externals))
                        });
                        if compare_lazily(
                            image,
                            &mut own,
                            ComparisonMode::UpToSign,
                            Some(&odd),
                            &scalar_names,
                            |source| comparison_error(diagram, source),
                        )?
                        .is_some_and(|ratio| ratio == odd)
                        {
                            is_odd = true;
                            break;
                        }
                    }
                    odd_masters.insert(diagram, is_odd);
                    canonical_samples.insert(diagram, own);
                    #[cfg(test)]
                    search_trace::record(|trace| {
                        trace.odd_tests += 1;
                        trace.largest_cache = trace.largest_cache.max(canonical_samples.len());
                    });
                }
            } else if matching_group.is_none() {
                matching_group = find_relabelled(&formed, &key, diagram)?;
            }
            let member = |ratio| GroupMember {
                source_diagram: source_index(source_diagrams[diagram]),
                source_identity: None,
                diagram,
                ratio,
                overall_factor: retained[diagram].comparison().overall_factor().clone(),
            };
            if let Some((group_key, group_index, ratio)) = matching_group {
                formed
                    .get_mut(&group_key)
                    .expect("a matched bucket is formed")[group_index]
                    .members
                    .push(member(ratio));
            } else {
                formed
                    .get_mut(&key)
                    .expect("the current bucket is formed")
                    .push(DiagramGroup {
                        master: diagram,
                        members: vec![member(Atom::one())],
                    });
            }
            completed += 1;
            generation_options.report_progress_with_zero_count(
                crate::Stage::GroupingComparison,
                completed,
                Some(total),
                zero_numerator_count,
            );
        }
    }
    let mut groups = formed.into_values().flatten().collect::<Vec<_>>();
    // A group integrates to zero when its master's integrand is odd under a propagator-
    // preserving relabelling of its own loop momenta: the members are proportional to the
    // master, so the group vanishes after integration, as a cancelling group does.
    let vanishing = groups
        .iter()
        .map(|group| {
            if let Some(&odd) = odd_masters.get(&group.master) {
                return Ok(odd);
            }
            let Some(own) = &propagators[group.master] else {
                return Ok(false);
            };
            for relabelling in own.relabellings_onto(own) {
                if relabelling.is_identity() {
                    continue;
                }
                let comparison_error = |source| GroupingError::NumeratorComparison {
                    candidate: retained[group.master]
                        .comparison()
                        .name()
                        .map(str::to_owned),
                    master: retained[group.master]
                        .comparison()
                        .name()
                        .map(str::to_owned),
                    source: Box::new(source),
                };
                let odd = -Atom::one();
                if LazySamples::new(
                    &prepared[group.master].sample_source,
                    retained[group.master].comparison(),
                    options,
                )
                .relabelled(relabelling, own.connections.clone())
                .sharing(&prepared[group.master].evaluator)
                .compare_native(
                    &native[group.master],
                    ComparisonMode::UpToSign,
                    Some(&odd),
                    &scalar_names,
                    comparison_error,
                )?
                .is_some_and(|ratio| ratio == odd)
                {
                    return Ok(true);
                }
            }
            Ok::<_, GroupingError>(false)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut vanishing = vanishing.into_iter();
    groups.retain(|_| !vanishing.next().expect("one flag per group"));
    // Compare complete scalar weights after numerator ratios have been proved.
    // Opposite members can cancel even though neither numerator is zero. Keep
    // the graph numerators and retained provenance of surviving groups intact.
    groups.retain(|group| {
        let weight = Atom::sum(group.members.iter().map(|member| {
            &member.ratio * expressions::evaluate_overall_factor(member.overall_factor.as_view())
        }));
        // These are scalar normalization weights, not graph numerators.
        // Exact rescaling can leave distinct denominators or algebraic
        // constants such as sqrt(1/2)*sqrt(2). No sampled zero is accepted.
        let exact_fallback = canonical_scalar::within_together_budget(weight.as_view());
        let keep = !weight
            .check_zero_with(
                &ZeroTestSettings::default()
                    .finite_field_samples(0)
                    .numerical_samples(0)
                    .exact_fallback(exact_fallback),
            )
            .is_true();
        #[cfg(test)]
        cp_merge_diagnostic::record(|| {
            json!({
                "stage": "group_component", "keep": keep,
                "master_source": source_index(source_diagrams[group.master]),
                "weight": weight.to_canonical_string(),
                "members": group.members.iter().map(|member| json!({
                    "source": member.source_diagram, "ratio": member.ratio.to_canonical_string(),
                    "factor": member.overall_factor.to_canonical_string(),
                })).collect::<Vec<_>>(),
            })
        });
        keep
    });
    groups.sort_by_key(|group| group.master);

    generation_options.report_progress_with_zero_count(
        crate::Stage::Grouping,
        0usize,
        None,
        zero_numerator_count,
    );
    let (diagrams, groups) = collapse_groups(retained, groups)?;
    Ok(GroupingOutcome {
        diagrams,
        groups,
        zero_numerator_count,
    })
}

/// The bucketing frame of one prepared comparison diagram.
struct ComparisonFrame {
    topology: CanonicalTopology,
    denominators: RoutedDenominators,
    /// Whether every numerical sample vanishes.
    zero_samples: bool,
    point: ParameterPointSamples,
}

/// What the frames of one grouping share.
struct Framing<'a> {
    model: &'a Model,
    options: &'a GraphGroupingOptions,
    mode: ComparisonMode,
    symmetrize_left_right: bool,
    run: &'a Run,
    leading: SharedResults<SampledNumerator, LeadingSamples>,
    /// The domain of the exact coefficients of every sample of the run.
    domain: SampleDomain,
}

impl Framing<'_> {
    /// The frame of one prepared comparison diagram. The exact samples that zero detection
    /// reads are stored in `numerator`, with the evaluator that the other samples reuse.
    fn frame(
        &self,
        diagram: &FeynmanDiagram,
        numerator: &mut PreparedNumerator,
    ) -> Result<ComparisonFrame, GroupingError> {
        let (model, options, symmetrize) = (self.model, self.options, self.symmetrize_left_right);
        let topology = canonical_topology(diagram, model, options, symmetrize)?;
        let LeadingSamples {
            exact,
            point,
            vanish,
            evaluator,
        } = self.leading.get_or_compute(
            SampledNumerator::of(&numerator.sample_source, diagram),
            |sampled| {
                LeadingSamples::of(
                    &sampled.numerator,
                    diagram,
                    options,
                    self.run,
                    self.mode,
                    &self.domain,
                )
            },
        )?;
        numerator.samples = exact;
        numerator.evaluator = evaluator;
        let denominators = routed_denominators(diagram, model, options, symmetrize)?;
        Ok(ComparisonFrame {
            topology,
            denominators,
            zero_samples: vanish,
            point,
        })
    }
}

/// Test hooks of the cross-routing search on the calling thread: force the per-pair search,
/// and count what the canonical frames evaluate.
#[cfg(test)]
mod search_trace {
    use std::cell::{Cell, RefCell};

    #[derive(Debug, Default, Clone, PartialEq)]
    pub(super) struct Trace {
        /// Topologies that kept the per-pair search.
        pub(super) per_pair_topologies: usize,
        /// Relabelled candidate samples `C o g` created.
        pub(super) orbits: usize,
        /// Comparisons of relabelled candidate samples with a master's canonical samples.
        pub(super) comparisons: usize,
        /// The largest number of masters' canonical samples held at once.
        pub(super) largest_cache: usize,
        /// Odd tests of new masters read in the canonical frame.
        pub(super) odd_tests: usize,
    }

    thread_local! {
        static PER_PAIR: Cell<bool> = const { Cell::new(false) };
        static TRACE: RefCell<Trace> = RefCell::new(Trace::default());
    }

    pub(super) fn per_pair_search() -> bool {
        PER_PAIR.with(Cell::get)
    }

    pub(super) fn record(update: impl FnOnce(&mut Trace)) {
        TRACE.with(|trace| update(&mut trace.borrow_mut()));
    }

    /// Run `body` with or without the per-pair search and return what it traced.
    pub(super) fn traced<T>(per_pair: bool, body: impl FnOnce() -> T) -> (T, Trace) {
        PER_PAIR.with(|flag| flag.set(per_pair));
        TRACE.with(|trace| trace.take());
        let result = body();
        PER_PAIR.with(|flag| flag.set(false));
        (result, TRACE.with(|trace| trace.take()))
    }
}

/// Test hook of [`SampleEvaluator`] on the calling thread: lower the Lorentz parts as
/// written, without collecting their common factors first.
#[cfg(test)]
mod sample_lowering {
    use std::cell::Cell;

    thread_local! {
        static AS_WRITTEN: Cell<bool> = const { Cell::new(false) };
    }

    pub(super) fn as_written() -> bool {
        AS_WRITTEN.with(Cell::get)
    }

    /// Run `body` with the Lorentz parts lowered as written.
    pub(super) fn written<T>(body: impl FnOnce() -> T) -> T {
        AS_WRITTEN.with(|flag| flag.set(true));
        let result = body();
        AS_WRITTEN.with(|flag| flag.set(false));
        result
    }
}

/// The canonical routed frame of a diagram's topology, which compares diagrams routed
/// differently through shared sample points.
///
/// Every internal line is ordered by the canonical labels of its endpoints and its colour, as in
/// the topology key; lines equal in both are parallel lines of one colour and are
/// interchangeable. A spanning forest grown in that order fixes the loop lines, whose momenta
/// flow from the lower to the higher canonical label; the external momenta keep the diagram's
/// own chart. All diagrams of one topology then route their propagators alike, up to a
/// self-map of that routing, which comparisons try explicitly.
struct CanonicalFrame {
    /// The propagators in the canonical loop momenta.
    propagators: RoutedPropagators,
    /// The diagram's own loop momenta in the canonical ones, `k_own = M k + B p`.
    to_own: LoopRelabelling,
}

impl CanonicalFrame {
    /// The canonical frame of `diagram`, whose own routing is `own`; `None` for a line that
    /// cannot be ordered by its canonical endpoints (a dummy or dangling line) or a frame
    /// whose external chart is not the diagram's own, so that the own routing is not the
    /// canonical one under a change of loop momenta alone.
    fn of(
        diagram: &FeynmanDiagram,
        model: &Model,
        options: &GraphGroupingOptions,
        topology: &CanonicalTopology,
        own: &RoutedPropagators,
    ) -> Result<Option<Self>, GroupingError> {
        let mut lines = Vec::new();
        for (id, endpoints, edge) in diagram.edges() {
            if edge.external.is_some() {
                continue;
            }
            let label =
                |vertex: Option<VertexId>| vertex.map(|vertex| topology.vertex_map[vertex.0]);
            let (Some(source), Some(target), false) = (
                label(endpoints.source),
                label(endpoints.target),
                edge.is_dummy,
            ) else {
                return Ok(None);
            };
            let color = InternalParticleColor::of_line(model, edge.particle, options, diagram)?;
            let reversed_directed =
                preserves_line_orientation(model, edge, options)? && source > target;
            lines.push((
                (
                    source.min(target),
                    source.max(target),
                    reversed_directed,
                    color,
                ),
                id,
                source,
                target,
            ));
        }
        lines.sort_by(|left, right| (&left.0, left.1).cmp(&(&right.0, right.1)));
        let mut parent = (0..topology.vertex_map.len()).collect::<Vec<_>>();
        let root = |parent: &mut Vec<usize>, mut node: usize| {
            while parent[node] != node {
                parent[node] = parent[parent[node]];
                node = parent[node];
            }
            node
        };
        let (mut loop_lines, mut directions) = (Vec::new(), Vec::new());
        for (_, id, source, target) in lines {
            let (a, b) = (root(&mut parent, source), root(&mut parent, target));
            if a == b {
                loop_lines.push(id);
                directions.push(if source > target { -1 } else { 1 });
            } else {
                parent[a] = b;
            }
        }
        let framed = diagram
            .clone()
            .with_loop_momentum_edges(&loop_lines)
            .map_err(|error| GroupingError::TopologyConstruction(error.to_string()))?;
        let routed = RoutedPropagators::of(&framed, model, options)?;
        // Each canonical momentum flows along its line, from the lower canonical label.
        let signs = routed
            .loop_edges
            .iter()
            .zip(directions)
            .enumerate()
            .map(|(position, (&line, direction))| direction * routed.edges[line].1[position])
            .collect::<Vec<_>>();
        let propagators = routed.with_loop_signs(&signs);
        if propagators.connections != own.connections || propagators.edges.len() != own.edges.len()
        {
            return Ok(None);
        }
        let externals = propagators.connections.len();
        // The own loop momentum i is its loop line's momentum up to that line's sign, and the
        // canonical routing gives the line's momentum in the canonical loop momenta.
        let (loops, shifts) = own
            .loop_edges
            .iter()
            .enumerate()
            .map(|(position, &line)| {
                let sign = own.edges[line].1[position];
                let (_, loops, external) = &propagators.edges[line];
                (
                    loops.iter().map(|c| sign * c).collect::<Vec<_>>(),
                    external.iter().map(|c| sign * c).collect::<Vec<_>>(),
                )
            })
            .unzip();
        let to_own = LoopRelabelling { loops, shifts };
        // The frame is exact: every propagator momentum of the own routing, written through
        // `to_own`, is its canonical one. This fails when the own basis takes another external
        // momentum as dependent than the canonical basis does (an explicit basis).
        let line = |loops: &[isize], external: &[isize]| LoopRelabelling {
            loops: vec![loops.to_vec()],
            shifts: vec![external.to_vec()],
        };
        let exact = own.edges.iter().zip(&propagators.edges).all(
            |((_, own_loops, own_external), (_, loops, external))| {
                line(own_loops, own_external)
                    .compose(&to_own, externals)
                    .same_map(&line(loops, external), externals)
            },
        );
        Ok(exact.then_some(Self {
            propagators,
            to_own,
        }))
    }
}

/// Whether `numerator` holds a concrete loop-momentum component `K(i, cind(..))`, or, with
/// `external`, an external one `P(c, cind(..))`. A sample does not evaluate components: they
/// stay symbols, and the samples of such a numerator are expressions in them (polynomials, or
/// rational functions for a projector that divides by one).
fn has_momentum_components(numerator: &SymbolicTensor<PartialStructure>, external: bool) -> bool {
    let mut found = false;
    numerator.expression().visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && (function.get_symbol() == kinematics_symbols::loop_momentum()
                || external && function.get_symbol() == kinematics_symbols::external_momentum())
            && function.iter().nth(1).is_some_and(|slot| {
                matches!(slot, AtomView::Fun(index) if index.get_symbol() == AIND_SYMBOLS.cind)
            })
        {
            found = true;
        }
        !found
    });
    found
}

/// GammaLoop's spatial edge momentum `Q3(e, x)`, the spatial part of `Q(e, x)`.
const SPATIAL_MOMENTUM: &str = "gammalooprs::Q3";

/// The time direction `n(0, x) = (1, 0, 0, 0)` in the sampled components of a four-vector.
fn time_direction() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        symbol!(
            "feynkit_generator::time_direction",
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        )
    });
    *SymbolicaInitLazy::new(&SYMBOL)
}

/// Express every edge momentum in a diagram-independent loop/external basis.
///
/// Public diagram numerators intentionally use stable edge IDs. Those IDs are
/// ideal for inspecting one diagram, but isomorphic diagrams can route the
/// same momentum through different edges. Grouping instead labels independent
/// loop momenta by basis position and external momenta by physical connection,
/// matching the normalization that historically preceded numerator
/// comparison.
fn routing_args_wildcard() -> Symbol {
    static SYMBOL: LazyLock<Symbol> =
        LazyLock::new(|| symbol!("feynkit_generator::routing_args___"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

fn external_momentum_tag() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| symbol!("FeynKit::ExternalMomentum"));
    *SymbolicaInitLazy::new(&SYMBOL)
}

fn normalize_momentum_routing(
    diagram: &FeynmanDiagram,
    source: &SymbolicTensor<PartialStructure>,
) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
    let basis = diagram.loop_momentum_basis();
    let external_connections = diagram
        .edges()
        .filter_map(|(id, _, edge)| edge.external.as_ref().map(|leg| (id, leg.connection)))
        .collect::<BTreeMap<_, _>>();
    // The spatial part Q3(e, x) = (0, q_e) of an edge momentum is routed and relabelled with
    // it: Q3(e, x) = Q(e, x) - Q(e, cind(0)) n(x), with n the time direction of the sampled
    // components. GammaLoop owns the Q3 symbol, so it is recognised by name.
    let mut has_spatial_momentum = false;
    source.expression().as_view().visitor(&mut |atom| {
        if has_spatial_momentum {
            return false;
        }
        if let AtomView::Fun(function) = atom
            && function.get_nargs() == 2
            && function.get_symbol().get_name() == SPATIAL_MOMENTUM
        {
            has_spatial_momentum = true;
            return false;
        }
        true
    });
    let source = if has_spatial_momentum {
        source.map_produced_expression(&HashMap::new(), |term| {
            let AtomView::Fun(function) = term else {
                return Ok(None);
            };
            if function.get_symbol().get_name() != SPATIAL_MOMENTUM || function.get_nargs() != 2 {
                return Ok(None);
            }
            let mut arguments = function.iter();
            let (edge, slot) = (arguments.next(), arguments.next());
            let (Some(edge), Some(slot)) = (edge, slot) else {
                return Ok(None);
            };
            let momentum = |slot: AtomView<'_>| {
                FunctionBuilder::new(kinematics_symbols::momentum())
                    .add_arg(edge)
                    .add_arg(slot)
                    .finish()
            };
            let time = AIND_SYMBOLS.cind.call_args([0_i64]);
            let direction = FunctionBuilder::new(time_direction())
                .add_arg(Atom::Zero)
                .add_arg(slot)
                .finish();
            Ok::<_, TensorInferenceError>(Some(
                momentum(slot) - momentum(time.as_view()) * direction,
            ))
        })?
    } else {
        source.clone()
    };
    let numerator = basis.route_tensor(&source)?;
    let args = routing_args_wildcard();
    let external_momentum_symbol = kinematics_symbols::external_momentum();
    let replacements = basis
        .external_edges
        .iter()
        .enumerate()
        .filter_map(|(slot, edge)| {
            external_connections.get(edge).map(|connection| {
                Replacement::new(
                    function!(external_momentum_symbol, slot, args).to_pattern(),
                    function!(external_momentum_symbol, *connection, args).to_pattern(),
                )
            })
        })
        .collect::<Vec<_>>();
    let polarization_symbols = [
        symbols::u(),
        symbols::ubar(),
        symbols::v(),
        symbols::vbar(),
        symbols::epsilon(),
        symbols::epsilonbar(),
    ];
    let external_tag = external_momentum_tag();

    numerator.map_produced_expression(&HashMap::new(), |term| {
        let AtomView::Fun(function) = term else {
            return Ok(None);
        };
        let head = function.get_symbol();
        if head == external_momentum_symbol && !replacements.is_empty() {
            let mapped = term.replace_multiple(&replacements);
            return Ok::<_, TensorInferenceError>((mapped.as_view() != term).then_some(mapped));
        }
        if polarization_symbols.contains(&head) && function.get_nargs() == 2 {
            let mut arguments = function.iter();
            let Some(edge) = arguments.next().and_then(momentum_edge) else {
                return Ok(None);
            };
            let Some(connection) = external_connections.get(&edge) else {
                return Ok(None);
            };
            let index = arguments.next().expect("polarization arity checked");
            return Ok(Some(
                FunctionBuilder::new(head)
                    .add_arg(external_tag.call(*connection as i64))
                    .add_arg(index)
                    .finish(),
            ));
        }
        Ok(None)
    })
}
/// The propagators that [`normalize_momentum_routing`] pairs with the routed
/// numerator, in the same loop-basis and external-connection labels.
///
/// Numerator samples identify loop momenta by basis position. Equal samples
/// imply equal integrands only if the same routed momenta also flow through
/// propagators of the same class. Equal topology keys do not ensure this: the
/// loop basis and edge directions follow each diagram's own comparison frame.
/// The global left/right exchange of a sewn diagram reverses every external
/// flow, so its partners are compared up to that common sign.
fn routed_denominators(
    diagram: &FeynmanDiagram,
    model: &Model,
    options: &GraphGroupingOptions,
    symmetrize_left_right: bool,
) -> Result<RoutedDenominators, GroupingError> {
    Ok(routed_denominator_frame(diagram, model, options, symmetrize_left_right)?.0)
}

/// The [`routed_denominators`] key of a diagram, and whether it is the loop inversion of the
/// diagram's own routing.
///
/// The global left/right exchange of a sewn diagram reverses every external flow. Up to the
/// sign of each propagator momentum, which an even denominator ignores, that reversal is the
/// loop inversion k -> -k. A diagram keyed by its inversion is compared through its routed
/// numerator at -k, so the key is the inversion itself: every loop coefficient negated, then
/// the sign rule of each propagator class applied. Even classes are keyed alike either way;
/// an oriented class keeps the sign that the inversion gives it. Equal samples then imply
/// equal integrands, and the ratio is unchanged by the unit-Jacobian inversion of the
/// diagram's own integral.
fn routed_denominator_frame(
    diagram: &FeynmanDiagram,
    model: &Model,
    options: &GraphGroupingOptions,
    symmetrize_left_right: bool,
) -> Result<(RoutedDenominators, bool), GroupingError> {
    let propagators = RoutedPropagators::of(diagram, model, options)?;
    // Each momentum under the sign rule of its propagator class.
    let keyed = |edges: Vec<RoutedPropagator>| {
        let mut keyed = edges
            .into_iter()
            .map(|(color, loops, external)| {
                let (loops, external) = color.matched(loops, external);
                (color, loops, external)
            })
            .collect::<RoutedDenominators>();
        keyed.sort();
        keyed
    };
    let routed = keyed(propagators.edges.clone());
    if !(symmetrize_left_right && is_sewn(diagram)) {
        return Ok((routed, false));
    }
    let reversed = keyed(
        propagators
            .edges
            .into_iter()
            .map(|(color, loops, external)| {
                (color, loops.into_iter().map(Neg::neg).collect(), external)
            })
            .collect(),
    );
    Ok(if reversed < routed {
        (reversed, true)
    } else {
        (routed, false)
    })
}

/// A momentum's coefficients up to their overall sign: the first nonzero one is positive.
fn sign_fixed(loops: Vec<isize>, external: Vec<isize>) -> (Vec<isize>, Vec<isize>) {
    if loops
        .iter()
        .chain(&external)
        .find(|&&c| c != 0)
        .is_some_and(|&c| c < 0)
    {
        (
            loops.into_iter().map(Neg::neg).collect(),
            external.into_iter().map(Neg::neg).collect(),
        )
    } else {
        (loops, external)
    }
}

impl RoutedPropagators {
    fn of(
        diagram: &FeynmanDiagram,
        model: &Model,
        options: &GraphGroupingOptions,
    ) -> Result<Self, GroupingError> {
        let basis = diagram.loop_momentum_basis();
        let external_connections = diagram
            .edges()
            .filter_map(|(id, _, edge)| edge.external.as_ref().map(|leg| (id, leg.connection)))
            .collect::<BTreeMap<_, _>>();
        // External basis slots in physical-connection order, as in the numerator.
        let mut external_order = (0..basis.external_edges.len()).collect::<Vec<_>>();
        external_order.sort_by_key(|&slot| {
            (
                external_connections
                    .get(&basis.external_edges[slot])
                    .copied(),
                slot,
            )
        });
        let connections = external_order
            .iter()
            .map(|&slot| {
                external_connections
                    .get(&basis.external_edges[slot])
                    .copied()
            })
            .collect();
        let mut edges = Vec::new();
        let mut positions = BTreeMap::new();
        for (id, _, edge) in diagram.edges() {
            if edge.external.is_some() || edge.is_dummy {
                continue;
            }
            let signature = basis.edge_signatures.get(&id).ok_or_else(|| {
                GroupingError::TopologyConstruction(format!("edge {id:?} has no routed momentum"))
            })?;
            let (loops, slots) = signature.integer_coefficients();
            let external = external_order
                .iter()
                .map(|&slot| slots.get(slot).copied().unwrap_or(0))
                .collect();
            positions.insert(id, edges.len());
            edges.push((
                PropagatorKey::of_edge(model, edge, options, diagram)?,
                loops,
                external,
            ));
        }
        let loop_edges = basis
            .loop_edges
            .iter()
            .map(|edge| {
                positions.get(edge).copied().ok_or_else(|| {
                    GroupingError::TopologyConstruction(format!(
                        "loop momentum edge {edge:?} is not an internal propagator"
                    ))
                })
            })
            .collect::<Result<_, _>>()?;
        Ok(Self {
            edges,
            loop_edges,
            connections,
        })
    }

    /// The propagators in the loop momenta `signs[i] k_i`.
    fn with_loop_signs(mut self, signs: &[isize]) -> Self {
        for (_, loops, _) in &mut self.edges {
            for (coefficient, sign) in loops.iter_mut().zip(signs) {
                *coefficient *= sign;
            }
        }
        self
    }

    /// The propagators as a bucket key: sorted, each momentum as its class matches it.
    fn denominators(&self) -> RoutedDenominators {
        let mut denominators = self
            .edges
            .iter()
            .map(|(color, loops, external)| {
                let (loops, external) = color.matched(loops.clone(), external.clone());
                (color.clone(), loops, external)
            })
            .collect::<RoutedDenominators>();
        denominators.sort();
        denominators
    }

    /// Every change of loop momenta that maps the propagators of this diagram one to one onto
    /// the `master`'s, preserving each propagator class and its momentum up to sign, with
    /// every external momentum fixed.
    ///
    /// Each loop-basis propagator is assigned a master propagator of its class; this fixes
    /// the change of variables, an affine map of the loop momenta whose linear part must be
    /// unimodular and which must map every other propagator too. A shift by an external
    /// momentum without a physical connection could not be transported into the numerator.
    fn relabellings_onto(&self, master: &Self) -> Vec<LoopRelabelling> {
        let mut found = Vec::new();
        if self.loop_edges.len() == master.loop_edges.len()
            && self.edges.len() == master.edges.len()
            && self.connections == master.connections
        {
            let images = master
                .edges
                .iter()
                .map(|(color, loops, external)| {
                    let (loops, external) = color.matched(loops.clone(), external.clone());
                    (color.clone(), loops, external)
                })
                .collect::<BTreeSet<_>>();
            let mut targets = Vec::with_capacity(self.loop_edges.len());
            self.assign_loop_edges(master, &images, &mut targets, &mut found);
        }
        // Parallel master propagators with equal momenta yield the same map more than once.
        let mut distinct = Vec::with_capacity(found.len());
        for relabelling in found {
            if !distinct.contains(&relabelling)
                && relabelling.shifts.iter().all(|row| {
                    row.iter()
                        .zip(&self.connections)
                        .all(|(&c, connection)| c == 0 || connection.is_some())
                })
            {
                distinct.push(relabelling);
            }
        }
        distinct
    }

    fn assign_loop_edges(
        &self,
        master: &Self,
        images: &BTreeSet<RoutedPropagator>,
        targets: &mut Vec<(usize, isize)>,
        found: &mut Vec<LoopRelabelling>,
    ) {
        let position = targets.len();
        if position == self.loop_edges.len() {
            let signed = |coefficients: &[isize], sign: isize| {
                coefficients.iter().map(|c| sign * c).collect::<Vec<_>>()
            };
            let relabelling = LoopRelabelling {
                loops: targets
                    .iter()
                    .map(|&(edge, sign)| signed(&master.edges[edge].1, sign))
                    .collect(),
                shifts: targets
                    .iter()
                    .map(|&(edge, sign)| signed(&master.edges[edge].2, sign))
                    .collect(),
            };
            if relabelling.is_unimodular() && self.maps_onto(master, &relabelling) {
                found.push(relabelling);
            }
            return;
        }
        let color = &self.edges[self.loop_edges[position]].0;
        for (edge, (target_color, _, _)) in master.edges.iter().enumerate() {
            if target_color != color || targets.iter().any(|&(used, _)| used == edge) {
                continue;
            }
            for sign in [1, -1] {
                targets.push((edge, sign));
                if self.partially_maps_onto(master, images, targets) {
                    self.assign_loop_edges(master, images, targets, found);
                }
                targets.pop();
            }
        }
    }

    /// Whether every propagator whose momentum involves only the loop momenta assigned in
    /// `targets` has an image among the master's sign-fixed `images` of its class. This is
    /// necessary for [`Self::maps_onto`], so pruning by it keeps every relabelling and its order.
    fn partially_maps_onto(
        &self,
        master: &Self,
        images: &BTreeSet<RoutedPropagator>,
        targets: &[(usize, isize)],
    ) -> bool {
        let assigned = targets.len();
        let signed = |coefficients: &[isize], sign: isize| {
            coefficients.iter().map(|c| sign * c).collect::<Vec<_>>()
        };
        let partial = LoopRelabelling {
            loops: targets
                .iter()
                .map(|&(edge, sign)| signed(&master.edges[edge].1, sign))
                .collect(),
            shifts: targets
                .iter()
                .map(|&(edge, sign)| signed(&master.edges[edge].2, sign))
                .collect(),
        };
        self.edges.iter().all(|(color, loops, external)| {
            if loops[assigned..].iter().any(|&c| c != 0) {
                return true;
            }
            let (loops, external) = partial.image(&loops[..assigned], external);
            let (loops, external) = color.matched(loops, external);
            images.contains(&(color.clone(), loops, external))
        })
    }

    /// Whether `relabelling` maps every propagator onto a distinct master propagator.
    fn maps_onto(&self, master: &Self, relabelling: &LoopRelabelling) -> bool {
        let mut used = vec![false; master.edges.len()];
        self.edges.iter().all(|(color, loops, external)| {
            let (loops, external) = relabelling.image(loops, external);
            let image = color.matched(loops, external);
            let target = master
                .edges
                .iter()
                .enumerate()
                .position(|(edge, (c, l, e))| {
                    !used[edge] && c == color && c.matched(l.clone(), e.clone()) == image
                });
            target.inspect(|&edge| used[edge] = true).is_some()
        })
    }
}

impl LoopRelabelling {
    /// The master-frame loop and external coefficients of a candidate momentum.
    fn image(&self, loops: &[isize], external: &[isize]) -> (Vec<isize>, Vec<isize>) {
        let mut loop_image = vec![0; self.loops.first().map_or(0, Vec::len)];
        let mut external_image = external.to_vec();
        for ((&coefficient, row), shift) in loops.iter().zip(&self.loops).zip(&self.shifts) {
            for (target, value) in loop_image.iter_mut().zip(row) {
                *target += coefficient * value;
            }
            for (target, value) in external_image.iter_mut().zip(shift) {
                *target += coefficient * value;
            }
        }
        (loop_image, external_image)
    }

    /// Whether the loop part is an integer matrix of determinant +-1 (unit Jacobian).
    fn is_unimodular(&self) -> bool {
        // Fraction-free Gaussian elimination (Bareiss) is exact on integer matrices.
        let mut matrix = self.loops.clone();
        let size = matrix.len();
        let mut previous = 1;
        let mut sign = 1;
        for pivot in 0..size {
            let Some(row) = (pivot..size).find(|&row| matrix[row][pivot] != 0) else {
                return false;
            };
            if row != pivot {
                matrix.swap(row, pivot);
                sign = -sign;
            }
            for row in pivot + 1..size {
                for column in pivot + 1..size {
                    matrix[row][column] = (matrix[row][column] * matrix[pivot][pivot]
                        - matrix[row][pivot] * matrix[pivot][column])
                        / previous;
                }
            }
            previous = matrix[pivot][pivot];
        }
        size == 0 || (sign * matrix[size - 1][size - 1]).abs() == 1
    }

    /// The loop inversion k -> -k of `loops` loop momenta.
    fn inversion(loops: usize) -> Self {
        Self::signs(&vec![-1; loops])
    }

    /// The change of sign `k_i -> signs[i] k_i` of each loop momentum.
    fn signs(signs: &[isize]) -> Self {
        Self {
            loops: (0..signs.len())
                .map(|row| {
                    (0..signs.len())
                        .map(|column| if row == column { signs[row] } else { 0 })
                        .collect()
                })
                .collect(),
            shifts: vec![Vec::new(); signs.len()],
        }
    }

    /// The relabelling `self o inner`: the loop momenta of `self` written through `inner`,
    /// `k = M (M' k'' + B' p) + B p`, with `externals` external columns.
    fn compose(&self, inner: &Self, externals: usize) -> Self {
        let shift = |row: &[isize], column: usize| row.get(column).copied().unwrap_or(0);
        let loops = self
            .loops
            .iter()
            .map(|row| {
                (0..inner.loops.first().map_or(0, Vec::len))
                    .map(|column| {
                        row.iter()
                            .zip(&inner.loops)
                            .map(|(&c, inner_row)| c * inner_row[column])
                            .sum()
                    })
                    .collect()
            })
            .collect();
        let shifts = self
            .loops
            .iter()
            .zip(&self.shifts)
            .map(|(row, own)| {
                (0..externals)
                    .map(|column| {
                        shift(own, column)
                            + row
                                .iter()
                                .zip(&inner.shifts)
                                .map(|(&c, inner_row)| c * shift(inner_row, column))
                                .sum::<isize>()
                    })
                    .collect()
            })
            .collect();
        Self { loops, shifts }
    }

    /// Whether `self` and `other` are the same affine map on `externals` external columns.
    fn same_map(&self, other: &Self, externals: usize) -> bool {
        let shift = |row: &[isize], column: usize| row.get(column).copied().unwrap_or(0);
        self.loops == other.loops
            && self.shifts.iter().zip(&other.shifts).all(|(left, right)| {
                (0..externals).all(|column| shift(left, column) == shift(right, column))
            })
    }

    fn is_identity(&self) -> bool {
        self.shifts.iter().flatten().all(|&c| c == 0)
            && self.loops.iter().enumerate().all(|(i, row)| {
                row.iter()
                    .enumerate()
                    .all(|(j, &c)| c == isize::from(i == j))
            })
    }

    /// The routed numerator of a candidate in the master's loop momenta. External momenta are
    /// labelled by `connections`, the physical connection of each external column, exactly as
    /// [`normalize_momentum_routing`] labels them.
    fn apply(
        &self,
        numerator: &SymbolicTensor<PartialStructure>,
        connections: &[Option<usize>],
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let args = Atom::var(routing_args_wildcard());
        self.substitute(numerator, connections, &args)
    }

    /// [`Self::apply`] to the concrete components `K(i, cind(..))` only. A sample does not
    /// evaluate components (they stay symbols): with this, a sample at a moved point relabels
    /// a numerator's components in the expression and its vectors through the moved loop
    /// momenta, which the tests compare with the full substitution. Grouping relabels such a
    /// numerator in the expression only ([`LazySamples::relabelled`]).
    #[cfg(test)]
    fn apply_to_components(
        &self,
        numerator: &SymbolicTensor<PartialStructure>,
        connections: &[Option<usize>],
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        if !has_momentum_components(numerator, false) {
            return Ok(numerator.clone());
        }
        let component = AIND_SYMBOLS
            .cind
            .call_args([Atom::var(component_wildcard())]);
        self.substitute(numerator, connections, &component)
    }

    /// Replace each loop momentum `K(i, slot)` by its image, for the slot pattern `slot`.
    fn substitute(
        &self,
        numerator: &SymbolicTensor<PartialStructure>,
        connections: &[Option<usize>],
        args: &Atom,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let momentum =
            |index: usize| function!(kinematics_symbols::loop_momentum(), index as i64, args);
        let replacements = self
            .loops
            .iter()
            .zip(&self.shifts)
            .enumerate()
            .map(|(index, (row, shift))| {
                let image = row.iter().enumerate().fold(Atom::Zero, |sum, (j, &c)| {
                    sum + Atom::num(c as i64) * momentum(j)
                });
                let image = shift
                    .iter()
                    .zip(connections)
                    .filter(|(c, _)| **c != 0)
                    .fold(image, |sum, (&c, connection)| {
                        let connection = connection.expect("shifted columns have a connection");
                        sum + Atom::num(c as i64)
                            * function!(
                                kinematics_symbols::external_momentum(),
                                connection as i64,
                                args
                            )
                    });
                Replacement::new(momentum(index).to_pattern(), image.to_pattern())
            })
            .collect::<Vec<_>>();
        numerator.with_checked_expression(
            numerator
                .expression()
                .replace_multiple(&replacements)
                .expand_num(),
        )
    }
}
/// Give left/right partners the same symbolic polarization tensor for exact
/// numerator comparisons, matching the shared numerical samples selected by
/// `symmetric_polarizations`.
fn normalize_symmetric_polarizations(
    numerator: &SymbolicTensor<PartialStructure>,
) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
    numerator.map_produced_expression(&HashMap::new(), |term| {
        let AtomView::Fun(function) = term else {
            return Ok(None);
        };
        let normalized_head =
            if [symbols::epsilon(), symbols::epsilonbar()].contains(&function.get_symbol()) {
                symbols::epsilon()
            } else if [symbols::u(), symbols::ubar(), symbols::v(), symbols::vbar()]
                .contains(&function.get_symbol())
            {
                symbols::u()
            } else {
                return Ok(None);
            };
        if normalized_head == function.get_symbol() {
            return Ok(None);
        }
        Ok(Some(
            FunctionBuilder::new(normalized_head)
                .add_args(function.iter())
                .finish(),
        ))
    })
}

fn momentum_edge(argument: AtomView<'_>) -> Option<EdgeId> {
    i64::try_from(argument)
        .ok()
        .and_then(|edge| usize::try_from(edge).ok())
        .map(EdgeId)
}

fn partition_vertices(
    diagram: &FeynmanDiagram,
    half_edges: &[DiagramHalfEdge],
    master: &FeynmanDiagram,
) -> Result<BTreeSet<VertexId>, GroupingError> {
    let endpoints = diagram
        .edges()
        .map(|(edge, endpoints, _)| (edge, endpoints))
        .collect::<BTreeMap<_, _>>();
    half_edges
        .iter()
        .map(|half_edge| {
            let endpoints = endpoints.get(&half_edge.edge).ok_or_else(|| {
                GroupingError::PartitionTransport {
                    member: diagram.name().map(str::to_owned),
                    master: master.name().map(str::to_owned),
                    message: format!("unknown source edge {}", half_edge.edge.0),
                }
            })?;
            match half_edge.endpoint {
                DiagramEndpoint::Source => endpoints.source,
                DiagramEndpoint::Target => endpoints.target,
            }
            .ok_or_else(|| GroupingError::PartitionTransport {
                member: diagram.name().map(str::to_owned),
                master: master.name().map(str::to_owned),
                message: format!("half-edge {:?} is absent", half_edge),
            })
        })
        .collect()
}

/// Map every member vertex to its master vertex through the canonical topology frame.
fn member_to_master_vertices(
    member: &FeynmanDiagram,
    member_frame: &CanonicalTopology,
    master: &FeynmanDiagram,
    master_frame: &CanonicalTopology,
) -> Result<BTreeMap<VertexId, VertexId>, GroupingError> {
    let error = |message: String| GroupingError::PartitionTransport {
        member: member.name().map(str::to_owned),
        master: master.name().map(str::to_owned),
        message,
    };
    if member_frame.vertex_map.len() != member.vertices().count()
        || master_frame.vertex_map.len() != master.vertices().count()
    {
        return Err(error(
            "canonical vertex map does not cover the diagram".to_owned(),
        ));
    }

    let mut canonical_to_master = BTreeMap::new();
    for (vertex, canonical) in master_frame.vertex_map.iter().copied().enumerate() {
        if canonical_to_master
            .insert(canonical, VertexId(vertex))
            .is_some()
        {
            return Err(error(format!(
                "canonical master vertex {canonical} is not unique"
            )));
        }
    }
    member_frame
        .vertex_map
        .iter()
        .enumerate()
        .map(|(vertex, canonical)| {
            canonical_to_master
                .get(canonical)
                .map(|master_vertex| (VertexId(vertex), *master_vertex))
                .ok_or_else(|| {
                    error(format!(
                        "canonical vertex {canonical} has no master preimage"
                    ))
                })
        })
        .collect()
}

/// Grouping compares denominator topologies, but half-edge IDs belong to each input graph.
/// Transport the member's vertex partition through the canonical topology frame before
/// rebuilding its half-edges on the master.
fn remap_partition(
    member: &FeynmanDiagram,
    member_frame: &CanonicalTopology,
    master: &FeynmanDiagram,
    master_frame: &CanonicalTopology,
    half_edges: &[DiagramHalfEdge],
) -> Result<Vec<DiagramHalfEdge>, GroupingError> {
    let vertex_map = member_to_master_vertices(member, member_frame, master, master_frame)?;
    let mapped_vertices = partition_vertices(member, half_edges, master)?
        .into_iter()
        .map(|vertex| vertex_map[&vertex])
        .collect::<BTreeSet<_>>();

    Ok(master
        .edges()
        .flat_map(|(edge, endpoints, _)| {
            [
                endpoints
                    .source
                    .is_some_and(|vertex| mapped_vertices.contains(&vertex))
                    .then_some(DiagramHalfEdge {
                        edge,
                        endpoint: DiagramEndpoint::Source,
                    }),
                endpoints
                    .target
                    .is_some_and(|vertex| mapped_vertices.contains(&vertex))
                    .then_some(DiagramHalfEdge {
                        edge,
                        endpoint: DiagramEndpoint::Target,
                    }),
            ]
        })
        .flatten()
        .collect())
}

/// Map every member edge to the master edge with the same canonical key: its grouping
/// color, direction and canonical endpoints, which for a sewn initial-state edge include its
/// external leg and hence its connection. Edges sharing a key are interchangeable under the
/// canonical labeling and pair in ascending edge order, so the map is deterministic and
/// one-to-one.
fn member_to_master_edges(
    member: &FeynmanDiagram,
    member_frame: &CanonicalTopology,
    master: &FeynmanDiagram,
    master_frame: &CanonicalTopology,
) -> Result<BTreeMap<EdgeId, EdgeId>, GroupingError> {
    let mut master_edges = BTreeMap::<_, Vec<EdgeId>>::new();
    for (edge, key) in &master_frame.edge_keys {
        master_edges.entry(key).or_default().push(*edge);
    }
    let mut used = BTreeMap::<_, usize>::new();
    member_frame
        .edge_keys
        .iter()
        .map(|(edge, key)| {
            let next = used.entry(key).or_default();
            let image = master_edges
                .get(key)
                .and_then(|edges| edges.get(*next))
                .copied();
            *next += 1;
            image
                .map(|image| (*edge, image))
                .ok_or_else(|| GroupingError::PartitionTransport {
                    member: member.name().map(str::to_owned),
                    master: master.name().map(str::to_owned),
                    message: format!("edge {} has no master edge with its canonical key", edge.0),
                })
        })
        .collect()
}

/// One edge as cut records see it: its endpoints, the external connection of a carrier, and
/// its particle.
#[derive(Clone, Copy)]
struct RecordEdge {
    endpoints: EdgeEndpoints,
    connection: Option<usize>,
    particle: ParticleId,
}

fn record_edges(diagram: &FeynmanDiagram) -> BTreeMap<EdgeId, RecordEdge> {
    diagram
        .edges()
        .map(|(edge, endpoints, data)| {
            (
                edge,
                RecordEdge {
                    endpoints,
                    connection: data.external.as_ref().map(|leg| leg.connection),
                    particle: data.particle,
                },
            )
        })
        .collect()
}

/// The maps that carry a member's cut records onto its group master. One vertex map and one
/// edge map, built once, serve every record of the member, so a member edge always has the
/// same image and a connection named on both sides maps to the same master connection. A
/// global left/right swap exchanges the spectator sides and moves each crossed half-edge to
/// its opposite endpoint.
struct RecordTransport<'a> {
    member: &'a FeynmanDiagram,
    master: &'a FeynmanDiagram,
    vertex_map: BTreeMap<VertexId, VertexId>,
    edge_map: BTreeMap<EdgeId, EdgeId>,
    member_edges: BTreeMap<EdgeId, RecordEdge>,
    master_edges: BTreeMap<EdgeId, RecordEdge>,
    swapped: bool,
}

impl<'a> RecordTransport<'a> {
    fn new(
        member: &'a FeynmanDiagram,
        member_frame: &CanonicalTopology,
        master: &'a FeynmanDiagram,
        master_frame: &CanonicalTopology,
    ) -> Result<Self, GroupingError> {
        Ok(Self {
            member,
            master,
            vertex_map: member_to_master_vertices(member, member_frame, master, master_frame)?,
            edge_map: member_to_master_edges(member, member_frame, master, master_frame)?,
            member_edges: record_edges(member),
            master_edges: record_edges(master),
            swapped: member_frame.left_right_swapped != master_frame.left_right_swapped,
        })
    }

    fn error(&self, message: String) -> GroupingError {
        GroupingError::PartitionTransport {
            member: self.member.name().map(str::to_owned),
            master: self.master.name().map(str::to_owned),
            message,
        }
    }

    /// The master image of a member edge, with its master data.
    fn image(&self, edge: EdgeId) -> Result<(EdgeId, RecordEdge), GroupingError> {
        self.edge_map
            .get(&edge)
            .and_then(|image| self.master_edges.get(image).map(|data| (*image, *data)))
            .ok_or_else(|| self.error(format!("edge {} has no master image", edge.0)))
    }

    /// The left half-edges of crossed member edges carried to the master, each with the
    /// particle of its member edge.
    fn crossings(
        &self,
        half_edges: &[DiagramHalfEdge],
    ) -> Result<Vec<(DiagramHalfEdge, ParticleId)>, GroupingError> {
        half_edges
            .iter()
            .map(|half_edge| {
                let member = self.member_edges.get(&half_edge.edge).ok_or_else(|| {
                    self.error(format!("unknown source edge {}", half_edge.edge.0))
                })?;
                let (near, far) = match half_edge.endpoint {
                    DiagramEndpoint::Source => (member.endpoints.source, member.endpoints.target),
                    DiagramEndpoint::Target => (member.endpoints.target, member.endpoints.source),
                };
                let anchor =
                    (if self.swapped { far } else { near }).map(|vertex| self.vertex_map[&vertex]);
                let (edge, master) = self.image(half_edge.edge)?;
                let endpoint = if master.endpoints.source == anchor {
                    DiagramEndpoint::Source
                } else {
                    DiagramEndpoint::Target
                };
                Ok((DiagramHalfEdge { edge, endpoint }, member.particle))
            })
            .collect()
    }

    fn spectator_cut(
        &self,
        spectator_cut: &DiagramSpectatorCut,
    ) -> Result<DiagramSpectatorCut, GroupingError> {
        let cut = self
            .crossings(&spectator_cut.cut)?
            .into_iter()
            .map(|(half_edge, _)| half_edge)
            .collect();
        let carriers = self
            .member_edges
            .iter()
            .filter_map(|(edge, data)| data.connection.map(|connection| (connection, *edge)))
            .collect::<BTreeMap<_, _>>();
        let transport_side = |connections: &[usize]| {
            connections
                .iter()
                .map(|connection| {
                    let carrier = carriers.get(connection).ok_or_else(|| {
                        self.error(format!("unknown source connection {connection}"))
                    })?;
                    let (_, master) = self.image(*carrier)?;
                    master.connection.ok_or_else(|| {
                        self.error(format!("connection {connection} has no master image"))
                    })
                })
                .collect::<Result<Vec<_>, _>>()
        };
        let left = transport_side(&spectator_cut.left_spectators)?;
        let right = transport_side(&spectator_cut.right_spectators)?;
        let (left_spectators, right_spectators) = if self.swapped {
            (right, left)
        } else {
            (left, right)
        };
        Ok(DiagramSpectatorCut {
            cut,
            left_spectators,
            right_spectators,
        })
    }
}

/// A physical cut carried to the group master: its partition, and the particles it crosses,
/// each on its master edge and oriented from the left to the right side.
#[derive(Debug, PartialEq, Eq, PartialOrd, Ord)]
struct TransportedCut {
    left: Vec<DiagramHalfEdge>,
    right: Vec<DiagramHalfEdge>,
    final_state: Vec<(EdgeId, ParticleId)>,
}

/// The cut records of a diagram carried to its group master, each kind sorted.
#[derive(Debug, PartialEq, Eq)]
struct TransportedRecords {
    cuts: Vec<TransportedCut>,
    thresholds: Vec<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>)>,
    spectators: Vec<DiagramSpectatorCut>,
}

impl TransportedRecords {
    fn of(
        source: &FeynmanDiagram,
        source_frame: &CanonicalTopology,
        master: &FeynmanDiagram,
        master_frame: &CanonicalTopology,
        model: &Model,
    ) -> Result<Self, GroupingError> {
        let transport = RecordTransport::new(source, source_frame, master, master_frame)?;
        let partition = |left: &[DiagramHalfEdge], right: &[DiagramHalfEdge]| {
            let (mut left, mut right) =
                remap_partitions(source, source_frame, master, master_frame, left, right)?;
            left.sort();
            right.sort();
            Ok::<_, GroupingError>((left, right))
        };
        let mut cuts = source
            .cuts()
            .iter()
            .map(|cut| {
                let (left, right) = partition(&cut.left.half_edges, &cut.right.half_edges)?;
                let mut final_state = transport
                    .crossings(&cut.cut)?
                    .into_iter()
                    .map(|(half_edge, particle)| {
                        let particle = match half_edge.endpoint {
                            DiagramEndpoint::Source => particle,
                            DiagramEndpoint::Target => model.particle_by_id(particle)?.antiparticle,
                        };
                        Ok::<_, GroupingError>((half_edge.edge, particle))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                final_state.sort();
                Ok(TransportedCut {
                    left,
                    right,
                    final_state,
                })
            })
            .collect::<Result<Vec<_>, GroupingError>>()?;
        cuts.sort();
        let mut thresholds = source
            .topology_threshold_candidates()
            .iter()
            .map(|candidate| partition(&candidate.left, &candidate.right))
            .collect::<Result<Vec<_>, _>>()?;
        thresholds.sort();
        let mut spectators = source
            .spectator_cuts()
            .iter()
            .map(|spectator_cut| {
                transport
                    .spectator_cut(spectator_cut)
                    .map(|mut transported| {
                        transported.cut.sort();
                        transported.left_spectators.sort();
                        transported.right_spectators.sort();
                        transported
                    })
            })
            .collect::<Result<Vec<_>, _>>()?;
        spectators.sort();
        Ok(Self {
            cuts,
            thresholds,
            spectators,
        })
    }
}

/// Whether a candidate whose numerator matches a group master also carries the master's cut
/// records: physical cuts with the same partitions and final states, the same threshold
/// partitions and the same spectator cuts, each carried to the master frame through the frame
/// in which the numerators matched. The group weight multiplies every record of the master,
/// so a member with other records would change the sum the group stands for. Left/right
/// images and loop inversions take part through those frames; only the records must agree.
fn records_agree(
    candidate: (&FeynmanDiagram, &CanonicalTopology),
    master: (&FeynmanDiagram, &CanonicalTopology),
    model: &Model,
) -> Result<bool, GroupingError> {
    let has_records = |diagram: &FeynmanDiagram| {
        !diagram.cuts().is_empty()
            || !diagram.spectator_cuts().is_empty()
            || !diagram.topology_threshold_candidates().is_empty()
    };
    match (has_records(candidate.0), has_records(master.0)) {
        (false, false) => return Ok(true),
        (true, true) => {}
        _ => return Ok(false),
    }
    let member = TransportedRecords::of(candidate.0, candidate.1, master.0, master.1, model)?;
    let own = TransportedRecords::of(master.0, master.1, master.0, master.1, model)?;
    if member.thresholds != own.thresholds
        || member.spectators != own.spectators
        || member.cuts.len() != own.cuts.len()
    {
        return Ok(false);
    }
    for (member_cut, own_cut) in member.cuts.iter().zip(&own.cuts) {
        if (&member_cut.left, &member_cut.right) != (&own_cut.left, &own_cut.right)
            || !final_states_agree(model, &member_cut.final_state, &own_cut.final_state)?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether two cuts with one partition cross the same particles, as main decides (#351):
/// line by line, or with the same particle multiset and the same charge family on every
/// line, so that they differ only by exchanging particles and antiparticles. The two flows of
/// a closed fermion loop crossed by a cut differ in this way.
///
/// The exception is charge-blind: the exchanges on different lines are independent. The group
/// evaluates the representative's event `F` with the summed weight, so a member whose event
/// is the relabeling `F'` and whose weight is the same `a` contributes `2 a O(F)` instead of
/// `a (O(F) + O(F'))`, and one with the opposite weight cancels `a (O(F) - O(F'))`. Such a
/// group equals its members for every observable and selector that the relabeling leaves
/// unchanged, the inclusive rate and every charge-blind quantity among them.
fn final_states_agree(
    model: &Model,
    member: &[(EdgeId, ParticleId)],
    master: &[(EdgeId, ParticleId)],
) -> Result<bool, ModelError> {
    if member == master {
        return Ok(true);
    }
    let charge_blind = |final_state: &[(EdgeId, ParticleId)]| {
        let mut particles = Vec::with_capacity(final_state.len());
        let mut families = Vec::with_capacity(final_state.len());
        for &(edge, particle) in final_state {
            particles.push(particle);
            families.push((
                edge,
                particle.min(model.particle_by_id(particle)?.antiparticle),
            ));
        }
        particles.sort();
        families.sort();
        Ok::<_, ModelError>((particles, families))
    };
    Ok(charge_blind(member)? == charge_blind(master)?)
}

fn remap_partitions(
    member: &FeynmanDiagram,
    member_frame: &CanonicalTopology,
    master: &FeynmanDiagram,
    master_frame: &CanonicalTopology,
    left: &[DiagramHalfEdge],
    right: &[DiagramHalfEdge],
) -> Result<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>), GroupingError> {
    let mut left = remap_partition(member, member_frame, master, master_frame, left)?;
    let mut right = remap_partition(member, member_frame, master, master_frame, right)?;
    if member_frame.left_right_swapped != master_frame.left_right_swapped {
        std::mem::swap(&mut left, &mut right);
    }
    Ok((left, right))
}

/// Collapse every group onto its master with the summed weight of its members. Each member
/// carries its master's cut records, as [`records_agree`] requires, so the master keeps its
/// own records.
fn collapse_groups(
    diagrams: Vec<DiagramPair>,
    groups: Vec<DiagramGroup>,
) -> Result<(Vec<FeynmanDiagram>, Vec<DiagramGroup>), GenerationError> {
    // Compute the weights while all inputs are borrowed. Afterwards each sorted master has
    // one consumer; nonmasters can be dropped.
    let plans = groups
        .into_iter()
        .map(|group| {
            let factor = if group.members.len() == 1 {
                diagrams[group.master].comparison().overall_factor().clone()
            } else {
                let mut factor = Atom::Zero;
                for member in &group.members {
                    let source_diagram = i64::try_from(member.source_diagram).map_err(|_| {
                        GroupingError::SourceDiagramIndexOverflow(member.source_diagram)
                    })?;
                    factor += function!(
                        FACTOR_HEADS.numerator_dependent_grouping,
                        Atom::num(source_diagram),
                        member.ratio.clone(),
                        member.overall_factor.clone()
                    );
                }
                factor
            };
            Ok::<_, GenerationError>((group, factor))
        })
        .collect::<Result<Vec<_>, _>>()?;

    let mut masters = Vec::with_capacity(plans.len());
    let mut collapsed_groups = Vec::with_capacity(plans.len());
    let mut inputs = diagrams.into_iter().enumerate();
    for (group, factor) in plans {
        let (_, pair) = inputs
            .find(|(index, _)| *index == group.master)
            .expect("group masters are unique and sorted by input index");
        let pair = match pair {
            DiagramPair::Shared(master) => DiagramPair::Shared(master.with_overall_factor(factor)),
            DiagramPair::Distinct {
                comparison,
                representative,
                reversed_edges,
            } => DiagramPair::Distinct {
                comparison: comparison.with_overall_factor(factor),
                representative,
                reversed_edges,
            },
        };
        let output_index = masters.len();
        masters.push(pair.into_representative()?);
        collapsed_groups.push(DiagramGroup {
            master: output_index,
            members: group
                .members
                .into_iter()
                .map(|mut member| {
                    member.diagram = output_index;
                    member
                })
                .collect(),
        });
    }
    Ok((masters, collapsed_groups))
}

/// The domain of the exact samples of one run, whose shared variables are the model scalars
/// that the sampled `numerators` contain, and the scalar functions of them such as conjugate
/// couplings ([`expression_is_scalar`]). Tensor heads, indices, momentum components and the
/// color constants that a sample substitutes are left out, as is every variable when the
/// samples substitute numbers for the model parameters. A sample with other variables is still
/// exact, converted with the shared variables extended by its own ([`SampleDomain`]).
fn sample_domain<'a>(
    numerators: impl IntoIterator<Item = &'a SymbolicTensor<PartialStructure>>,
    options: &GraphGroupingOptions,
    scalar_names: &BTreeSet<String>,
) -> SampleDomain {
    if options.fully_numerical_substitution {
        return SampleDomain::default();
    }
    let mut variables = BTreeSet::new();
    for numerator in numerators {
        numerator.expression().visitor(&mut |part| {
            match part {
                AtomView::Var(variable) => {
                    let symbol = variable.get_symbol();
                    if symbol != CS.nc && is_model_scalar_symbol(symbol, scalar_names) {
                        variables.insert(PolyVariable::Symbol(symbol));
                    }
                }
                AtomView::Fun(function) => {
                    let symbol = function.get_symbol();
                    if [Symbol::CONJ, INBUILTS.conj].contains(&symbol)
                        || is_model_scalar_symbol(symbol, scalar_names)
                    {
                        let function = part.to_owned();
                        if expression_is_scalar(&function, scalar_names) {
                            variables.insert(PolyVariable::Function(symbol, function));
                        }
                    }
                }
                _ => {}
            }
            true
        });
    }
    SampleDomain::new(variables)
}

fn scalar_names(model: &Model) -> BTreeSet<String> {
    model
        .parameters()
        .iter()
        .map(|parameter| parameter.name.clone())
        .chain(
            model
                .couplings()
                .iter()
                .map(|coupling| coupling.name.clone()),
        )
        .chain(
            model
                .functions()
                .iter()
                .map(|function| function.name.clone()),
        )
        .chain(
            model
                .form_factors()
                .iter()
                .map(|form_factor| form_factor.name.clone()),
        )
        .collect()
}

#[cfg(test)]
fn numerical_tensor_samples(
    numerator: &SymbolicTensor<PartialStructure>,
    diagram: &FeynmanDiagram,
    options: &GraphGroupingOptions,
) -> Result<Vec<EvaluatedSample>, GroupingError> {
    let evaluator = SharedEvaluator::default();
    (0..options.number_of_numerical_samples)
        .map(|sample| evaluator.sample(numerator, diagram, options, sample, None))
        .collect()
}

/// The samples of a relabelled numerator, evaluated in order and only as far as a
/// comparison reads them. [`compare_samples`] reads the samples in order and rejects at the
/// first one that disagrees, so a master rejected by the leading samples is rejected by all
/// of them; most candidates of a relabelling search are rejected this way.
struct LazySamples<'a> {
    numerator: &'a SymbolicTensor<PartialStructure>,
    diagram: &'a FeynmanDiagram,
    options: &'a GraphGroupingOptions,
    /// Where the samples are taken: the sample points, or the points moved by a relabelling
    /// with the physical connections of its external columns.
    moved: Option<(LoopRelabelling, Vec<Option<usize>>)>,
    /// Whether the numerator's samples keep momentum components as symbols
    /// ([`has_momentum_components`]), and its relabelling once substituted for them.
    symbolic: bool,
    substituted: Option<SymbolicTensor<PartialStructure>>,
    substituted_evaluator: Option<SharedEvaluator>,
    /// The evaluator of the numerator. It serves every point, as a numerator without
    /// momentum components is not relabelled in its expression.
    evaluator: SharedEvaluator,
    evaluated: Vec<EvaluatedSample>,
}

impl<'a> LazySamples<'a> {
    fn new(
        numerator: &'a SymbolicTensor<PartialStructure>,
        diagram: &'a FeynmanDiagram,
        options: &'a GraphGroupingOptions,
    ) -> Self {
        Self {
            numerator,
            diagram,
            options,
            moved: None,
            symbolic: false,
            substituted: None,
            substituted_evaluator: None,
            evaluator: SharedEvaluator::default(),
            evaluated: Vec::new(),
        }
    }

    /// The samples evaluated through `evaluator`, shared with the other samples of the same
    /// numerator, so that its point-independent part is done once.
    fn sharing(mut self, evaluator: &SharedEvaluator) -> Self {
        self.evaluator = evaluator.clone();
        self
    }

    /// The samples of `numerator` relabelled by `relabelling`, taken at the moved points. A
    /// numerator whose samples keep momentum components as symbols is relabelled in the
    /// expression instead and sampled at the sample points: its samples are expressions, and
    /// their comparison depends on how they are written, which this keeps as it was.
    fn relabelled(mut self, relabelling: LoopRelabelling, connections: Vec<Option<usize>>) -> Self {
        self.symbolic = has_momentum_components(self.numerator, true);
        self.moved = Some((relabelling, connections));
        self
    }

    /// The first `count` samples, or all of them if there are fewer.
    fn first(&mut self, count: usize) -> Result<&[EvaluatedSample], GroupingError> {
        let count = count.min(self.options.number_of_numerical_samples);
        for sample in self.evaluated.len()..count {
            let value = match &self.moved {
                Some((relabelling, connections)) if self.symbolic => {
                    if self.substituted.is_none() {
                        self.substituted =
                            Some(relabelling.apply(self.numerator, connections).map_err(
                                |error| tensor_evaluation_error(self.diagram, sample, error),
                            )?);
                    }
                    let substituted = self.substituted.as_ref().expect("substituted above");
                    let evaluator = self
                        .substituted_evaluator
                        .get_or_insert_with(|| SharedEvaluator::in_domain(&self.evaluator.domain));
                    evaluator.sample(substituted, self.diagram, self.options, sample, None)?
                }
                moved => {
                    let moved = moved.as_ref().map(|(relabelling, connections)| MovedPoint {
                        relabelling,
                        connections,
                    });
                    self.evaluator.sample(
                        self.numerator,
                        self.diagram,
                        self.options,
                        sample,
                        moved,
                    )?
                }
            };
            self.evaluated.push(value);
        }
        Ok(&self.evaluated[..count])
    }

    /// [`Self::compare`] against native samples, reading only as many of them as decide it.
    fn compare_native(
        &mut self,
        master: &NativeSamples<'_>,
        mode: ComparisonMode,
        fixed: Option<&Atom>,
        scalar_names: &BTreeSet<String>,
        comparison_error: impl Fn(TensorInferenceError) -> GroupingError,
    ) -> Result<Option<Atom>, GroupingError> {
        if compare_samples(
            self.first(deciding_samples(mode))?,
            &master.first(deciding_samples(mode))?,
            mode,
            scalar_names,
        )
        .map_err(&comparison_error)?
        .refuses(fixed)
        {
            return Ok(None);
        }
        compare_samples(
            self.first(usize::MAX)?,
            &master.first(usize::MAX)?,
            mode,
            scalar_names,
        )
        .map(SampleEvidence::into_ratio)
        .map_err(comparison_error)
    }

    /// [`compare_samples`] against `master`, reading only the samples that decide it: the
    /// first sample fixes the ratio, and a scalar ratio needs a second one to confirm it.
    /// `fixed` is the ratio the caller accepts, if only one: a different first ratio is not
    /// confirmed further. The searches compare against [`NativeSamples`]
    /// ([`Self::compare_native`]); this is the reference of the tests.
    #[cfg(test)]
    fn compare(
        &mut self,
        master: &[EvaluatedSample],
        mode: ComparisonMode,
        fixed: Option<&Atom>,
        scalar_names: &BTreeSet<String>,
        comparison_error: impl Fn(TensorInferenceError) -> GroupingError,
    ) -> Result<Option<Atom>, GroupingError> {
        if compare_samples(
            self.first(deciding_samples(mode))?,
            master,
            mode,
            scalar_names,
        )
        .map_err(&comparison_error)?
        .refuses(fixed)
        {
            return Ok(None);
        }
        compare_samples(self.first(usize::MAX)?, master, mode, scalar_names)
            .map(SampleEvidence::into_ratio)
            .map_err(comparison_error)
    }
}

/// The sample `sample` of `numerator`, written as a tensor.
#[cfg(test)]
fn evaluate_tensor_sample(
    numerator: &SymbolicTensor<PartialStructure>,
    diagram: &FeynmanDiagram,
    options: &GraphGroupingOptions,
    sample: usize,
) -> Result<SymbolicTensor<PartialStructure>, GroupingError> {
    evaluate_tensor_sample_at(numerator, diagram, options, sample, None)
}

/// A sample point moved by a change of loop momenta. The numerator relabelled by
/// `relabelling` (`k_i -> sum_j loops[i][j] k_j + sum_c shifts[i][c] p[connections[c]]`) takes
/// at a sample exactly the value of the numerator itself at the point whose loop momenta are
/// those combinations of the sample's vectors: both make the same linear substitution, in the
/// expression or in its arguments. Evaluating at the moved point keeps the numerator as it
/// is, so a relabelled sample costs what an ordinary one does.
#[derive(Clone, Copy)]
struct MovedPoint<'a> {
    relabelling: &'a LoopRelabelling,
    /// The physical connection of each external column of `relabelling`.
    connections: &'a [Option<usize>],
}

impl MovedPoint<'_> {
    /// The components of moved loop momentum `index`, from those of the sample's loop and
    /// external momenta.
    fn loop_momentum(
        &self,
        index: usize,
        loop_vector: &dyn Fn(usize) -> Vec<Atom>,
        external_vector: impl Fn(usize) -> Vec<Atom>,
    ) -> Result<Vec<Atom>, GroupingError> {
        let mut components = vec![Atom::Zero; 4];
        let mut add = |coefficient: isize, vector: Vec<Atom>| {
            for (component, value) in components.iter_mut().zip(vector) {
                *component = &*component + Atom::num(coefficient as i64) * value;
            }
        };
        for (column, &coefficient) in self.relabelling.loops[index].iter().enumerate() {
            if coefficient != 0 {
                add(coefficient, loop_vector(column));
            }
        }
        for (column, &coefficient) in self.relabelling.shifts[index].iter().enumerate() {
            if coefficient == 0 {
                continue;
            }
            let connection = self
                .connections
                .get(column)
                .copied()
                .flatten()
                .ok_or_else(|| {
                    GroupingError::TopologyConstruction(format!(
                        "relabelling shifts by the unconnected external column {column}"
                    ))
                })?;
            add(coefficient, external_vector(connection));
        }
        Ok(components)
    }
}

/// [`evaluate_tensor_sample`] at the sample point moved by `moved`.
#[cfg(test)]
fn evaluate_tensor_sample_at(
    numerator: &SymbolicTensor<PartialStructure>,
    diagram: &FeynmanDiagram,
    options: &GraphGroupingOptions,
    sample: usize,
    moved: Option<MovedPoint<'_>>,
) -> Result<SymbolicTensor<PartialStructure>, GroupingError> {
    SharedEvaluator::default()
        .sample(numerator, diagram, options, sample, moved)?
        .to_symbolic()
        .cloned()
        .map_err(|error| tensor_evaluation_error(diagram, sample, error))
}

/// The evaluator of one numerator, lowered when a sample first needs it and shared by every
/// later sample: the values at the parameter point, the exact samples and the relabelled ones.
/// Only numerators that agree as [`SampledNumerator`]s may share one.
///
/// Workers never wait for each other, as in [`SharedResults`]: two of them may lower the same
/// numerator at once, and either result is kept.
#[derive(Clone, Default)]
struct SharedEvaluator {
    evaluator: Arc<OnceLock<SampleEvaluator>>,
    /// The domain of the exact coefficients of the samples.
    domain: SampleDomain,
}

impl SharedEvaluator {
    /// An evaluator whose samples write their exact coefficients in `domain`.
    fn in_domain(domain: &SampleDomain) -> Self {
        Self {
            evaluator: Arc::default(),
            domain: domain.clone(),
        }
    }

    /// The evaluator of `numerator`, a numerator of `diagram`, whose lowering errors are
    /// reported for `sample`.
    fn lowered(
        &self,
        numerator: &SymbolicTensor<PartialStructure>,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
    ) -> Result<&SampleEvaluator, GroupingError> {
        if let Some(evaluator) = self.evaluator.get() {
            return Ok(evaluator);
        }
        let evaluator = SampleEvaluator::new(numerator, diagram, options, sample, &self.domain)?;
        Ok(self.evaluator.get_or_init(|| evaluator))
    }

    /// The sample `sample` of `numerator` at the point moved by `moved`.
    fn sample(
        &self,
        numerator: &SymbolicTensor<PartialStructure>,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
        moved: Option<MovedPoint<'_>>,
    ) -> Result<EvaluatedSample, GroupingError> {
        if numerator.is_zero() {
            let color_reps = [
                ColorAdjoint {}.into(),
                ColorFundamental {}.into(),
                ColorSextet {}.into(),
            ];
            if numerator
                .structure()
                .logical_slots()
                .iter()
                .any(|slot| !color_reps.contains(&slot.rep().rep.base()))
            {
                return Err(tensor_evaluation_error(
                    diagram,
                    sample,
                    "Lorentz sampling retained open tensor ports",
                ));
            }
            let zero = numerator
                .map_representation_dimensions(|_, dimension| dimension.replace(CS.nc).with(3))
                .map_err(|error| tensor_evaluation_error(diagram, sample, error))?;
            return Ok(EvaluatedSample::Exact(ExactSample::new(
                Arc::new(zero),
                Vec::new(),
            )));
        }
        // A moved point moves the loop vectors of the sample library. Components are not
        // sampled, so a numerator with components is relabelled in its expression instead
        // ([`LazySamples::relabelled`]) and never reaches a moved point.
        if moved.is_some() && has_momentum_components(numerator, true) {
            return Err(tensor_evaluation_error(
                diagram,
                sample,
                "a numerator with momentum components reached a moved sample point",
            ));
        }
        self.lowered(numerator, diagram, options, sample)?
            .evaluate(diagram, options, sample, moved)
    }
}

/// Values of scalar variables, such as model parameters.
type ScalarValues = HashMap<Symbol, Atom>;

/// `expression` with `values` in place of their variables. Only variables that are equal to a
/// key are replaced: unlike in a pattern, a name that ends in `_` is no wildcard.
fn substitute_scalars(expression: AtomView<'_>, values: &ScalarValues) -> Atom {
    expression.replace_map(|part, _, output| {
        if let AtomView::Var(variable) = part
            && let Some(value) = values.get(&variable.get_symbol())
        {
            output.set_from_view(&value.as_view());
        }
    })
}

/// How a sample's tensor networks are contracted, which changes its cost but not its value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SampleExecutionMode {
    /// The model parameters have numerical values, so tensor entries stay small and the rank
    /// and number of entries of an intermediate measure its cost ([`PointContraction`]).
    Point,
    /// The model parameters are symbols, so an intermediate costs what its expressions do
    /// ([`MinIntermediateCost`]).
    Exact,
}

/// The contraction order of [`SampleExecutionMode::Point`] and [`ModularSector`], which ranks
/// pairs by result rank, stored-entry work, atom work, and contraction degree without
/// sparse-join estimation.
type PointContraction = MinResultRankWith<PAIR_SCORE_ENTRY_AWARE>;

/// One color sector of a [`SampleEvaluator`]: its contracted, canonical color factor and its
/// Lorentz part lowered to a tensor network, with the contraction order of that network in
/// each [`SampleExecutionMode`].
///
/// An order is recorded by the first sample that contracts the network in its mode and
/// replayed by every later one, which skips the search for an order. The network's structure
/// is the same at every point, so a replayed order contracts it exactly; only the cost of
/// the order, which the first sample's entries determined, may differ at another point.
/// Workers that contract the network at once may each record an order, and either is kept.
struct SampleSector {
    /// Shared with the exact samples, which write their sectors through it.
    color: Arc<SymbolicTensor<PartialStructure>>,
    network: GroupingTensorNetwork,
    point_plan: OnceLock<ExecutionPlan<Symbol>>,
    exact_plan: OnceLock<ExecutionPlan<Symbol>>,
}

impl SampleSector {
    fn new(color: SymbolicTensor<PartialStructure>, mut network: GroupingTensorNetwork) -> Self {
        // Pre-merge nested operations on the template once so the per-sample `merge_ops()` pass
        // inside `begin_execution` sees an already-merged graph.
        network.merge_ops();
        Self {
            color: Arc::new(color),
            network,
            point_plan: OnceLock::new(),
            exact_plan: OnceLock::new(),
        }
    }

    /// Contracts `network`, a copy of this sector's network, as `mode` says.
    fn execute(
        &self,
        network: &mut GroupingTensorNetwork,
        mode: SampleExecutionMode,
        library: &GroupingTensorLibrary,
        functions: &GroupingFunctionLibrary,
    ) -> Result<(), TensorNetworkError<ExplicitKey<GroupingIndex>, Symbol>> {
        match mode {
            SampleExecutionMode::Point => network.execute_planned::<PointContraction, _, _, _>(
                &self.point_plan,
                library,
                functions,
            ),
            SampleExecutionMode::Exact => network.execute_planned::<MinIntermediateCost, _, _, _>(
                &self.exact_plan,
                library,
                functions,
            ),
        }
    }
}

/// The parts of the samples of one numerator that do not depend on the sample point: its
/// color sectors, each with its contracted, canonical color factor and its Lorentz part
/// lowered to a tensor network. A network refers to the momenta of the sample library by
/// key, so it is executed at any point by cloning it and supplying that point's library.
/// The samples of one numerator share one across their points ([`SharedEvaluator`]).
struct SampleEvaluator {
    sectors: Vec<SampleSector>,
    /// The vanishing sample, which carries the open color ports: that of the first sector, or
    /// the sample of a numerator without color sectors.
    zero: Arc<SymbolicTensor<PartialStructure>>,
    /// The domain of the exact coefficients of the samples.
    domain: SampleDomain,
}

impl SampleEvaluator {
    fn functions() -> GroupingFunctionLibrary {
        let mut functions = Panic::new_lib();
        functions.insert(
            INBUILTS.conj,
            |tensor: ParamTensor<ShadowedStructure<GroupingIndex>>| {
                tensor.map_data_self(|value| value.conj())
            },
        );
        functions
    }

    /// The evaluator of `numerator`, a numerator of `diagram`, whose samples write their exact
    /// coefficients in `domain`; its errors are reported for `sample`.
    fn new(
        numerator: &SymbolicTensor<PartialStructure>,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
        domain: &SampleDomain,
    ) -> Result<Self, GroupingError> {
        // Lowering reads only the keys and structures of the library's tensors.
        let library = tensor_sample_library_at(diagram, options, sample, None)?;
        let settings = TensorParseSettings {
            shorthand_parsing: ShorthandParsing::expand_schoonschip_only(),
            ..TensorParseSettings::default()
        };
        let functions = Self::functions();
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let sectors = numerator
            .coefficient_list(TensorCollectFilter::Reps([
                ColorAdjoint {}.into(),
                ColorFundamental {}.into(),
                ColorSextet {}.into(),
            ]))
            .map_err(|error| {
                tensor_evaluation_error(
                    diagram,
                    sample,
                    format!("color-sector separation: {error}"),
                )
            })?;
        let sectors = sectors
            .into_iter()
            .map(|(color, lorentz)| {
                // Separating a color coefficient can expose a closed metric loop
                // that the mixed tensor expression retained. Complete that isolated
                // contraction before comparing it with a colorless scalar sample.
                let color = color
                    .contract(ContractSettings::default())
                    .map_err(|error| {
                        tensor_evaluation_error(
                            diagram,
                            sample,
                            format!("color contraction: {error}"),
                        )
                    })?;
                // Admission leaves the Lorentz part distributed over its couplings, so the
                // same vertex factors recur in many terms of nested sums whose tensors share
                // no index. Lowered as written, the contraction must form exterior products
                // inside every such sum. Collecting the common factors first restores the
                // product of vertex sums and propagators, which contracts pairwise; the
                // value is unchanged.
                #[cfg(test)]
                let collect = !sample_lowering::as_written();
                #[cfg(not(test))]
                let collect = true;
                let lorentz = if collect {
                    lorentz
                        .with_checked_expression(lorentz.expression().collect_factors())
                        .map_err(|error| tensor_evaluation_error(diagram, sample, error))?
                } else {
                    lorentz
                };
                let lowered: Canonicalized<GroupingTensorNetwork> = lorentz
                    .into_network(&library, &functions, &settings, Some(&cooking))
                    .map_err(|error| {
                        tensor_evaluation_error(
                            diagram,
                            sample,
                            format!("Lorentz parsing: {error}"),
                        )
                    })?;
                let (network, layout) = lowered.into_parts();
                if layout.order() != 0 {
                    return Err(tensor_evaluation_error(
                        diagram,
                        sample,
                        "Lorentz sampling retained open tensor ports",
                    ));
                }
                let color = color.canonize().map_err(|error| {
                    tensor_evaluation_error(
                        diagram,
                        sample,
                        format!("color canonicalization: {error}"),
                    )
                })?;
                let color = color
                    .map_representation_dimensions(|_, dimension| dimension.replace(CS.nc).with(3))
                    .map_err(|error| tensor_evaluation_error(diagram, sample, error))?;
                Ok(SampleSector::new(color, network))
            })
            .collect::<Result<Vec<_>, GroupingError>>()?;
        let zero = sectors
            .first()
            .map_or(numerator, |sector| &sector.color)
            .with_checked_expression(Atom::Zero)
            .map_err(|error| tensor_evaluation_error(diagram, sample, error))?;
        Ok(Self {
            sectors,
            zero: Arc::new(zero),
            domain: domain.clone(),
        })
    }

    /// The sample `sample` of the numerator at the point moved by `moved`.
    fn evaluate(
        &self,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
        moved: Option<MovedPoint<'_>>,
    ) -> Result<EvaluatedSample, GroupingError> {
        if !options.fully_numerical_substitution {
            return self.evaluate_at(diagram, options, sample, moved, SampleExecutionMode::Exact);
        }
        let model = diagram.model();
        let values = model
            .parameters()
            .iter()
            .enumerate()
            .filter(|(_, parameter)| parameter.value.is_some())
            .map(|(index, parameter)| {
                let value = complex_sample_value(
                    &format!("model:UFO::{}", parameter.name),
                    options.numerical_sample_seed,
                    sample,
                );
                Ok((
                    model.parameter_symbol(ParameterId::from_index(index))?,
                    value,
                ))
            })
            .collect::<Result<ScalarValues, ModelError>>()?;
        self.evaluate_with_scalars(
            diagram,
            options,
            sample,
            moved,
            Some(&values),
            SampleExecutionMode::Point,
        )
    }

    /// The evaluator of the samples at the parameter point `point`, or `None` if a color factor
    /// or a coefficient of the networks has no residue there or a network applies a function
    /// that has none.
    fn modular_at_parameters(
        &self,
        point: &HashMap<Symbol, Mersenne61>,
    ) -> Option<ModularEvaluator> {
        let functions = ModularEvaluator::functions();
        let half = ModularScalar::new_re(Mersenne61::new(2).inverse());
        let color_index = color_idx!(2, cof!(RS.d_));
        let variable = |symbol| {
            if symbol == CS.nc {
                Some(Mersenne61::new(3))
            } else {
                point.get(&symbol).copied()
            }
        };
        let color_constant =
            |function: FunView<'_>| (function.as_view() == color_index.as_view()).then_some(half);
        let reduce = |value: &Atom| {
            ModularScalar::reduce_atom_with(value.as_view(), &variable, &color_constant)
                .ok_or(NoResidue)
        };
        let sectors = self
            .sectors
            .iter()
            .map(|sector| {
                let network = &sector.network;
                if network.graph.graph.iter_nodes().any(|(_, _, node)| {
                    matches!(node, NetworkNode::Op(NetworkOp::Function(function))
                        if !functions.functions.contains_key(function))
                }) {
                    return Err(NoResidue);
                }
                Ok(ModularSector {
                    color: reduce(sector.color.expression())?,
                    network: network
                        .map_ref_result(reduce, |tensor| tensor.map_data_ref_result(reduce))?,
                    plan: OnceLock::new(),
                })
            })
            .collect::<Result<_, NoResidue>>()
            .ok()?;
        Some(ModularEvaluator { sectors, functions })
    }

    /// [`Self::evaluate`] with the model parameters as they stand in the networks, which are
    /// contracted as `mode` says.
    fn evaluate_at(
        &self,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
        moved: Option<MovedPoint<'_>>,
        mode: SampleExecutionMode,
    ) -> Result<EvaluatedSample, GroupingError> {
        self.evaluate_with_scalars(diagram, options, sample, moved, None, mode)
    }

    fn evaluate_with_scalars(
        &self,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
        moved: Option<MovedPoint<'_>>,
        substitutions: Option<&ScalarValues>,
        mode: SampleExecutionMode,
    ) -> Result<EvaluatedSample, GroupingError> {
        if self.sectors.is_empty() {
            return Ok(EvaluatedSample::Exact(ExactSample::new(
                self.zero.clone(),
                Vec::new(),
            )));
        }
        let domain = &self.domain;
        let library = tensor_sample_library_at(diagram, options, sample, moved)?;
        let functions = Self::functions();
        // Substituted only after the contraction: substituting them first was measured to make
        // exact contractions 12 to 100 times slower.
        let color_replacements = color_replacements();
        // The scalar of every color structure: sectors whose contracted color factors differ
        // by a number contribute to one scalar, which is written canonically once, so the
        // sample is a function of its value whatever the sectors and their contractions.
        let mut structures = Vec::<(&Arc<SymbolicTensor<PartialStructure>>, Atom, Atom)>::new();
        for sector in &self.sectors {
            let color = &sector.color;
            let mut network = sector.network.clone();
            if let Some(values) = substitutions {
                for scalar in &mut network.store.scalar {
                    *scalar = substitute_scalars(scalar.as_view(), values);
                }
            }
            sector
                .execute(&mut network, mode, &library, &functions)
                .map_err(|error| {
                    tensor_evaluation_error(diagram, sample, format!("Lorentz execution: {error}"))
                })?;
            let scalar: Atom = network
                .result_scalar()
                .map_err(|error| {
                    tensor_evaluation_error(diagram, sample, format!("scalar extraction: {error}"))
                })?
                .into();
            let (number, structure) =
                numerical_factor(&color.expression().replace_multiple(&color_replacements));
            let scalar = scalar.replace_multiple(&color_replacements) * number;
            match structures
                .iter_mut()
                .find(|(_, known, _)| *known == structure)
            {
                Some((_, _, sum)) => *sum += scalar,
                None => structures.push((color, structure, scalar)),
            }
        }
        let exact = structures
            .iter()
            .map(|(_, _, scalar)| domain.try_from_atom(scalar))
            .collect::<Vec<_>>();
        if exact.iter().all(Option::is_some) {
            let sectors = structures
                .into_iter()
                .zip(exact)
                .filter_map(|((color, structure, _), coefficient)| {
                    let coefficient = coefficient.expect("every sector is exact");
                    (!coefficient.is_zero()).then(|| ExactSector {
                        color: color.clone(),
                        structure,
                        coefficient,
                    })
                })
                .collect();
            return Ok(EvaluatedSample::Exact(ExactSample::new(
                self.zero.clone(),
                sectors,
            )));
        }
        let mut sum: Option<SymbolicTensor<PartialStructure>> = None;
        for ((color, structure, scalar), exact) in structures.into_iter().zip(exact) {
            // Outside the canonical domain (a decimal coupling) the scalar is expanded when
            // within the expansion budget, so its ratios cancel as cheaply as distributed samples
            // without risking unbounded expansion on pathological powers.
            let scalar = match exact {
                Some(exact) => SampleDomain::to_canonical_atom(&exact),
                None if canonical_scalar::within_expansion_budget(scalar.as_view()) => {
                    scalar.expand()
                }
                None => scalar,
            };
            let contribution = color
                .with_algebra_result(structure * scalar)
                .map_err(|error| tensor_evaluation_error(diagram, sample, error))?;
            sum = Some(match sum {
                Some(sum) => sum
                    .try_add(&contribution)
                    .map_err(|error| tensor_evaluation_error(diagram, sample, error))?,
                None => contribution,
            });
        }
        Ok(EvaluatedSample::from(sum.expect(
            "an evaluator without sectors returns its empty sample",
        )))
    }
}

/// A completed sample of a numerator: its Lorentz components are evaluated, while open color
/// ports remain.
#[derive(Clone)]
enum EvaluatedSample {
    /// Every color coefficient is an exact scalar of the run's [`SampleDomain`].
    Exact(ExactSample),
    /// A color coefficient is outside the exact domain, such as with a decimal coupling, an
    /// `abs`, an antisymmetric function or more than eight radicands: the sample is a tensor
    /// whose coefficients are written canonically where they can be.
    Symbolic(Box<SymbolicTensor<PartialStructure>>),
}

/// A sample whose color coefficients are exact scalars ([`EvaluatedSample::Exact`]).
#[derive(Clone)]
struct ExactSample {
    /// The vanishing sample, which carries the open color ports, shared by the samples of one
    /// evaluator.
    zero: Arc<SymbolicTensor<PartialStructure>>,
    /// The nonzero color sectors, each with a distinct color structure, in evaluation order.
    sectors: Vec<ExactSector>,
    /// The nonvanishing sample written as a tensor, once a comparison with a symbolic sample
    /// needs it.
    symbolic: OnceLock<Box<SymbolicTensor<PartialStructure>>>,
}

/// One color sector of an [`ExactSample`].
#[derive(Clone)]
struct ExactSector {
    /// The contracted, canonical color factor whose interface writes the sector.
    color: Arc<SymbolicTensor<PartialStructure>>,
    /// The color structure of the sector, the color factor without its numerical factor.
    structure: Atom,
    /// The nonzero scalar coefficient of `structure`.
    coefficient: ExactScalar,
}

impl EvaluatedSample {
    /// Whether the sample is finite; an exact sample always is.
    fn is_finite(&self) -> bool {
        match self {
            Self::Exact(_) => true,
            Self::Symbolic(tensor) => tensor.expression().is_finite(),
        }
    }

    /// The sample written as a tensor, with every exact coefficient written canonically
    /// ([`SampleDomain::to_canonical_atom`]).
    fn to_symbolic(&self) -> Result<&SymbolicTensor<PartialStructure>, TensorInferenceError> {
        match self {
            Self::Exact(sample) => sample.to_symbolic(),
            Self::Symbolic(tensor) => Ok(tensor),
        }
    }
}

impl From<SymbolicTensor<PartialStructure>> for EvaluatedSample {
    fn from(tensor: SymbolicTensor<PartialStructure>) -> Self {
        Self::Symbolic(Box::new(tensor))
    }
}

/// Test views of a sample as the tensor that [`EvaluatedSample::to_symbolic`] writes.
#[cfg(test)]
impl EvaluatedSample {
    fn expression(&self) -> &Atom {
        self.to_symbolic()
            .expect("a test sample is written as a tensor")
            .expression()
    }

    fn structure(&self) -> &PartialStructure {
        self.to_symbolic()
            .expect("a test sample is written as a tensor")
            .structure()
    }

    fn tensor(&self) -> SymbolicTensor<PartialStructure> {
        self.to_symbolic()
            .expect("a test sample is written as a tensor")
            .clone()
    }

    fn with_checked_expression(&self, expression: Atom) -> Result<Self, TensorInferenceError> {
        self.tensor()
            .with_checked_expression(expression)
            .map(Self::from)
    }

    fn with_algebra_result(&self, expression: Atom) -> Result<Self, TensorInferenceError> {
        self.tensor()
            .with_algebra_result(expression)
            .map(Self::from)
    }
}

impl ExactSample {
    fn new(zero: Arc<SymbolicTensor<PartialStructure>>, sectors: Vec<ExactSector>) -> Self {
        Self {
            zero,
            sectors,
            symbolic: OnceLock::new(),
        }
    }

    /// The sample as a tensor: the sum of its sectors' color factors times their canonical
    /// coefficients, written once.
    fn to_symbolic(&self) -> Result<&SymbolicTensor<PartialStructure>, TensorInferenceError> {
        if self.sectors.is_empty() {
            return Ok(&self.zero);
        }
        if let Some(symbolic) = self.symbolic.get() {
            return Ok(symbolic);
        }
        let mut sum: Option<SymbolicTensor<PartialStructure>> = None;
        for sector in &self.sectors {
            let contribution = sector.color.with_algebra_result(
                &sector.structure * SampleDomain::to_canonical_atom(&sector.coefficient),
            )?;
            sum = Some(match sum {
                Some(sum) => sum.try_add(&contribution)?,
                None => contribution,
            });
        }
        let sum = sum.expect("a nonvanishing sample has a sector");
        Ok(self.symbolic.get_or_init(|| Box::new(sum)))
    }

    /// The ratio of `self`, a candidate's sample, to the master's sample `master` at the same
    /// point, or `None` if the exact samples cannot decide it: their sectors do not have equal
    /// color structures, which only the tensor comparison of [`compare_samples`] relates; or
    /// their coefficients lie in different fields, or their quotient leaves the exact domain.
    ///
    /// Each coefficient is the canonical form of its value, so the samples are proportional
    /// exactly when every coefficient of the candidate is one scalar times the master's
    /// coefficient of the same structure. A scalar ratio must depend on model scalars alone
    /// ([`expression_is_scalar`]): one that retains a momentum component rejects the pair.
    fn compare(
        &self,
        master: &Self,
        mode: ComparisonMode,
        scalar_names: &BTreeSet<String>,
    ) -> Option<SampleComparison<ExactScalar>> {
        if !InterfaceInference::additive_interfaces_match(
            self.zero.structure(),
            master.zero.structure(),
        ) {
            return Some(SampleComparison::Rejected);
        }
        if self.sectors.is_empty() && master.sectors.is_empty() {
            return Some(SampleComparison::Vanishing);
        }
        // Only empty or single pure-tensor-monomial sectors are guaranteed nonzero and free of
        // cross-sector cancellation; multi-sector or scalar-weighted open-color structures defer
        // to the symbolic tensor comparison.
        if !self.is_single_pure_sector() || !master.is_single_pure_sector() {
            return None;
        }
        if self.sectors.is_empty() || master.sectors.is_empty() {
            return Some(SampleComparison::Rejected);
        }
        if self.sectors[0].structure != master.sectors[0].structure {
            return None;
        }
        let candidate = &self.sectors[0].coefficient;
        let master = &master.sectors[0].coefficient;
        if candidate.numerator.ring() != master.numerator.ring() {
            return None;
        }
        let one = || ExactScalar {
            numerator: candidate.numerator.one(),
            denominator: candidate.denominator.one(),
        };
        match mode {
            ComparisonMode::Identical | ComparisonMode::UpToSign
                if SampleDomain::exact_equal(candidate, master) =>
            {
                Some(SampleComparison::Ratio(one()))
            }
            ComparisonMode::UpToSign if SampleDomain::exact_neg_equal(candidate, master) => {
                Some(SampleComparison::Ratio(-one()))
            }
            ComparisonMode::Identical | ComparisonMode::UpToSign => {
                Some(SampleComparison::Rejected)
            }
            ComparisonMode::UpToScalar => {
                let ratio = SampleDomain::exact_div(candidate, master)?;
                if !exact_ratio_is_scalar(&ratio, scalar_names) {
                    return Some(SampleComparison::Rejected);
                }
                Some(SampleComparison::Ratio(ratio))
            }
        }
    }

    /// Whether this sample is either zero or a single sector whose structure is a pure tensor
    /// monomial (or `1`), so it is guaranteed nonzero and cannot cancel across sectors.
    fn is_single_pure_sector(&self) -> bool {
        self.sectors.len() <= 1
            && self
                .sectors
                .iter()
                .all(|sector| is_pure_tensor_monomial(sector.structure.as_view()))
    }
}

/// Whether `view` is `1` or a product of positive-integer powers of non-scalar tagged tensor
/// functions (with no sums or attached scalar factors). A single sector with such a structure
/// and a nonzero exact scalar coefficient is guaranteed nonzero.
fn is_pure_tensor_monomial(view: AtomView<'_>) -> bool {
    let is_tensor_factor = |factor: AtomView<'_>| match factor {
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            symbol.has_tag(&SPENSO_TAG.tensor) && !symbol.is_scalar()
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            matches!(
                base,
                AtomView::Fun(function)
                    if function.get_symbol().has_tag(&SPENSO_TAG.tensor)
                        && !function.get_symbol().is_scalar()
            ) && matches!(
                exponent,
                AtomView::Num(number)
                    if matches!(
                        number.get_coeff_view(),
                        CoefficientView::Natural(exp, 1, 0, _) if exp > 0
                    )
            )
        }
        _ => false,
    };
    match view {
        AtomView::Num(number) => number.as_view().is_one(),
        AtomView::Mul(product) => product.iter().all(is_tensor_factor),
        other => is_tensor_factor(other),
    }
}

/// Whether the exact ratio `ratio` depends on model scalars alone, as [`expression_is_scalar`]
/// decides for each variable on which it depends.
fn exact_ratio_is_scalar(ratio: &ExactScalar, scalar_names: &BTreeSet<String>) -> bool {
    SampleDomain::active_variables(ratio)
        .all(|variable| expression_is_scalar(&Atom::from(variable.clone()), scalar_names))
}

/// The values of the color invariants that a sample substitutes.
fn color_replacements() -> [Replacement; 2] {
    [
        Replacement::new(Atom::var(CS.nc), Atom::num(3)),
        Replacement::new(color_idx!(2, cof!(RS.d_)), Atom::num(1) / Atom::num(2)),
    ]
}

/// A number or function without a residue at the parameter point, which leaves every decision
/// to the exact samples.
#[derive(Clone, Copy, Debug, Error)]
#[error("the sample has no residue at the parameter point")]
struct NoResidue;

/// A [`SampleSector`] at the parameter point, with the contraction order that its first sample
/// records. Entries that are nonzero in the symbolic network can vanish here, which changes the
/// cost of an order, so the two do not share theirs.
struct ModularSector {
    color: ModularScalar,
    network: ModularNetwork,
    plan: OnceLock<ExecutionPlan<Symbol>>,
}

/// A [`SampleEvaluator`] at the parameter point, whose samples are residues
/// ([`SampleEvaluator::modular_at_parameters`]).
struct ModularEvaluator {
    sectors: Vec<ModularSector>,
    functions: ModularFunctionLibrary,
}

impl ModularEvaluator {
    fn functions() -> ModularFunctionLibrary {
        let mut functions = SymbolLib::new(Panic);
        for conj in [INBUILTS.conj, Symbol::CONJ] {
            functions.insert(conj, |tensor: ModularTensor| {
                tensor.map_data_self(|value| value.conj())
            });
            functions.insert_scalar(conj, |value: ModularScalar| value.conj());
        }
        functions
    }

    /// The sample `sample`, or `None` if it has no residue, such as with a vanishing
    /// denominator.
    fn evaluate_at(
        &self,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
    ) -> Result<Option<ModularScalar>, GroupingError> {
        let mut sum = ModularScalar::default();
        if self.sectors.is_empty() {
            return Ok(Some(sum));
        }
        let library =
            tensor_sample_library_at(diagram, options, sample, None)?.try_map_explicit(|tensor| {
                tensor.map_data_ref_result(|entry| {
                    ModularScalar::reduce_atom(entry.as_view(), &|_| None).ok_or(NoResidue)
                })
            });
        let mut library: ModularLibrary = match library {
            Ok(library) => library,
            Err(MapExplicitError::Map(NoResidue)) => return Ok(None),
            Err(error @ MapExplicitError::StructureMismatch { .. }) => {
                return Err(modular_tensor_evaluation_error(
                    diagram,
                    sample,
                    "modular library mapping",
                    error,
                ));
            }
        };
        library.update_ids();
        for sector in &self.sectors {
            let mut network = sector.network.clone();
            network
                .execute_planned::<PointContraction, _, _, _>(
                    &sector.plan,
                    &library,
                    &self.functions,
                )
                .map_err(|error| {
                    modular_tensor_evaluation_error(diagram, sample, "modular execution", error)
                })?;
            // Sparse tensors drop entries that cancel, so a contraction can lose the product of
            // such an entry and an undefined scalar. The scalars of a network are kept, and only
            // its negative powers, which are scalars, divide: they show every division by zero.
            if !network.iter_scalars().all(ModularScalar::is_defined) {
                return Ok(None);
            }
            let value: ModularScalar = network
                .result_scalar()
                .map_err(|error| {
                    modular_tensor_evaluation_error(
                        diagram,
                        sample,
                        "modular scalar extraction",
                        error,
                    )
                })?
                .into();
            sum += value * sector.color;
        }
        Ok(sum.is_defined().then_some(sum))
    }
}

/// The numerical factor of `expression` and the rest of it.
fn numerical_factor(expression: &Atom) -> (Atom, Atom) {
    match expression.as_view() {
        AtomView::Num(_) => (expression.clone(), Atom::one()),
        AtomView::Mul(product) => {
            product
                .iter()
                .fold((Atom::one(), Atom::one()), |(number, rest), factor| {
                    if matches!(factor, AtomView::Num(_)) {
                        (number * factor.to_owned(), rest)
                    } else {
                        (number, rest * factor.to_owned())
                    }
                })
        }
        _ => (Atom::one(), expression.clone()),
    }
}

#[cfg(test)]
fn tensor_sample_library(
    diagram: &FeynmanDiagram,
    options: &GraphGroupingOptions,
    sample: usize,
) -> Result<GroupingTensorLibrary, GroupingError> {
    tensor_sample_library_at(diagram, options, sample, None)
}

/// The tensor library of a sample, at the sample point moved by `moved`: the loop momenta of
/// the library are the moved ones, every other vector (external momenta, wavefunctions, the
/// time direction of `Q3`) is the sample's.
fn tensor_sample_library_at(
    diagram: &FeynmanDiagram,
    options: &GraphGroupingOptions,
    sample: usize,
    moved: Option<MovedPoint<'_>>,
) -> Result<GroupingTensorLibrary, GroupingError> {
    let mut library = constant_tensor_library();

    let loop_vector =
        |index: usize| sample_vector(&format!("loop-momentum:{index}"), false, options, sample);
    for loop_index in 0..diagram.loop_momentum_basis().loop_edges.len() {
        let data = match moved {
            None => loop_vector(loop_index),
            Some(moved) => moved.loop_momentum(loop_index, &loop_vector, |connection| {
                sample_vector(
                    &format!("external-momentum:{connection}"),
                    false,
                    options,
                    sample,
                )
            })?,
        };
        insert_vector(
            &mut library,
            kinematics_symbols::loop_momentum(),
            Atom::num(loop_index),
            data,
            sample,
        )?;
    }

    let mut external_legs = diagram
        .edges()
        .filter_map(|(_, endpoints, edge)| {
            edge.external
                .as_ref()
                .map(|leg| (leg.clone(), edge.particle, endpoints))
        })
        .collect::<Vec<_>>();
    external_legs.sort_by_key(|(external, particle, _)| {
        (external.connection, external.state, particle.index())
    });

    let mut inserted_momenta = BTreeSet::new();
    for (external, particle_id, endpoints) in external_legs {
        if inserted_momenta.insert(external.connection) {
            insert_sample_vector(
                &mut library,
                kinematics_symbols::external_momentum(),
                Atom::num(external.connection),
                &format!("external-momentum:{}", external.connection),
                false,
                options,
                sample,
            )?;
        }

        let particle = diagram.model().particle_by_id(particle_id)?;
        // A sewn carrier owns both endpoint wavefunctions, just as in the
        // finalized projector; an unsewn leg retains its declared state.
        for (vertex, state) in [
            (endpoints.source, ExternalState::Outgoing),
            (endpoints.target, ExternalState::Incoming),
        ] {
            if vertex.is_none() {
                continue;
            }
            let state = if endpoints.source.is_some() && endpoints.target.is_some() {
                state
            } else {
                external.state
            };
            let head = match (particle.spin, state, particle.is_antiparticle()) {
                (2, ExternalState::Incoming, false) => symbols::u(),
                (2, ExternalState::Incoming, true) => symbols::vbar(),
                (2, ExternalState::Outgoing, false) => symbols::ubar(),
                (2, ExternalState::Outgoing, true) => symbols::v(),
                (3, ExternalState::Incoming, _) => symbols::epsilon(),
                (3, ExternalState::Outgoing, _) => symbols::epsilonbar(),
                _ => continue,
            };
            let label = if options.symmetric_polarizations {
                format!("polarization:{}", external.connection)
            } else {
                format!("polarization:{head}:{}", external.connection)
            };
            insert_sample_wavefunction(
                &mut library,
                head,
                external_momentum_tag().call(external.connection as i64),
                &label,
                particle.spin,
                options,
                sample,
            )?;
        }
    }
    Ok(library)
}

/// A library of the tensors that do not depend on the sample: the identities and metrics, the
/// Dirac matrices and the time direction.
fn constant_tensor_library() -> GroupingTensorLibrary {
    static LIBRARY: LazyLock<GroupingTensorLibrary> = LazyLock::new(|| {
        let mut library = GroupingTensorLibrary::new();
        insert_dirac_tensors(&mut library);
        // The time direction that separates a spatial momentum from its edge momentum.
        insert_vector(
            &mut library,
            time_direction(),
            Atom::Zero,
            [1, 0, 0, 0].map(Atom::num).to_vec(),
            0,
        )
        .expect("the time direction has four components");
        library
    });
    let mut library = (*SymbolicaInitLazy::new(&LIBRARY)).clone();
    // Representations can be registered at any time, so their identities are not cached.
    library.update_ids();
    library
}

fn insert_dirac_tensors(library: &mut GroupingTensorLibrary) {
    let gamma = gamma_data_weyl(
        AGS.gamma_strct::<GroupingIndex>(4),
        Atom::num(1),
        Atom::num(0),
    )
    .map_canonical(|tensor| {
        ParamTensor::composite(DataTensor::Sparse(
            tensor.map_data(|value| value.re + Atom::i() * value.im),
        ))
    });
    library.insert_explicit(gamma);
    let gamma5 = gamma5_weyl_data(
        AGS.gamma5_strct::<GroupingIndex>(4),
        Atom::num(1),
        Atom::num(0),
    )
    .map_canonical(|tensor| {
        ParamTensor::composite(DataTensor::Sparse(
            tensor.map_data(|value| value.re + Atom::i() * value.im),
        ))
    });
    library.insert_explicit(gamma5);
    let projm = proj_m_data_weyl(
        AGS.projm_strct::<GroupingIndex>(4),
        Atom::num(1),
        Atom::num(0),
    )
    .map_canonical(|tensor| {
        ParamTensor::composite(DataTensor::Sparse(
            tensor.map_data(|value| value.re + Atom::i() * value.im),
        ))
    });
    library.insert_explicit(projm);
    let projp = proj_p_data_weyl(
        AGS.projp_strct::<GroupingIndex>(4),
        Atom::num(1),
        Atom::num(0),
    )
    .map_canonical(|tensor| {
        ParamTensor::composite(DataTensor::Sparse(
            tensor.map_data(|value| value.re + Atom::i() * value.im),
        ))
    });
    library.insert_explicit(projp);
    library
        .insert_explicit_sparse(
            dirac::spinor_matrix_structure::<GroupingIndex>(AGS.charge_conjugation, 4),
            CHARGE_CONJUGATION_WEYL_COMPONENTS
                .map(|(indices, sign)| (indices.to_vec(), Atom::num(sign))),
            Atom::Zero,
        )
        .expect("charge-conjugation entries have valid four-dimensional spinor indices");
}

#[allow(clippy::too_many_arguments)]
fn insert_sample_vector(
    library: &mut GroupingTensorLibrary,
    head: Symbol,
    argument: Atom,
    label: &str,
    complex: bool,
    options: &GraphGroupingOptions,
    sample: usize,
) -> Result<(), GroupingError> {
    let data = sample_vector(label, complex, options, sample);
    insert_vector(library, head, argument, data, sample)
}

/// The four components of the sampled vector `label`.
fn sample_vector(
    label: &str,
    complex: bool,
    options: &GraphGroupingOptions,
    sample: usize,
) -> Vec<Atom> {
    (0..4)
        .map(|component| {
            let component_label = format!("{label}:{component}");
            if complex {
                complex_sample_value(&component_label, options.numerical_sample_seed, sample)
            } else {
                Atom::num(sample_value(
                    &component_label,
                    options.numerical_sample_seed,
                    sample,
                ))
            }
        })
        .collect()
}

/// Insert the four-vector `head(argument, mink(4, ·))` with the components `data`.
fn insert_vector(
    library: &mut GroupingTensorLibrary,
    head: Symbol,
    argument: Atom,
    data: Vec<Atom>,
    sample: usize,
) -> Result<(), GroupingError> {
    let key = ExplicitKey::from_iter([Minkowski {}.new_rep(4)], head, Some(vec![argument]));
    let tensor = ParamTensor::from_dense(key.into_canonical(), data).map_err(|error| {
        GroupingError::TensorEvaluation {
            diagram: Some("sample library".to_owned()),
            sample,
            message: error.to_string(),
        }
    })?;
    library.insert_explicit(Canonicalized::identity(tensor));
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn insert_sample_wavefunction(
    library: &mut GroupingTensorLibrary,
    head: Symbol,
    argument: Atom,
    label: &str,
    spin: i64,
    options: &GraphGroupingOptions,
    sample: usize,
) -> Result<(), GroupingError> {
    let representation = if spin == 2 {
        Bispinor {}.new_rep(4).cast::<LibraryRep>()
    } else {
        Minkowski {}.new_rep(4).cast::<LibraryRep>()
    };
    let key = ExplicitKey::from_iter([representation], head, Some(vec![argument]));
    let data = (0..4)
        .map(|component| {
            complex_sample_value(
                &format!("{label}:{component}"),
                options.numerical_sample_seed,
                sample,
            )
        })
        .collect();
    let tensor = ParamTensor::from_dense(key.into_canonical(), data).map_err(|error| {
        GroupingError::TensorEvaluation {
            diagram: Some("sample library".to_owned()),
            sample,
            message: error.to_string(),
        }
    })?;
    library.insert_explicit(Canonicalized::identity(tensor));
    Ok(())
}

fn complex_sample_value(expression: &str, seed: u16, sample: usize) -> Atom {
    Atom::num(sample_value(expression, seed, sample))
        + Atom::i()
            * Atom::num(sample_value(
                &format!("{expression}:imaginary"),
                seed,
                sample,
            ))
}

fn tensor_evaluation_error(
    diagram: &FeynmanDiagram,
    sample: usize,
    error: impl fmt::Display,
) -> GroupingError {
    GroupingError::TensorEvaluation {
        diagram: diagram.name().map(str::to_owned),
        sample,
        message: error.to_string(),
    }
}

fn modular_tensor_evaluation_error(
    diagram: &FeynmanDiagram,
    sample: usize,
    operation: &'static str,
    source: impl std::error::Error + Send + Sync + 'static,
) -> GroupingError {
    GroupingError::ModularTensorEvaluation {
        diagram: diagram.name().map(str::to_owned),
        sample,
        operation,
        source: Box::new(source),
    }
}

fn sample_hash(expression: &str, seed: u16, sample: usize) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64
        ^ u64::from(seed)
        ^ (sample as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    for byte in expression.bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

/// The residue of the model parameter `name` at the parameter point, which is neither zero nor
/// one.
fn parameter_point_value(name: &str, seed: u16) -> u64 {
    sample_hash(name, seed, 0) % (Mersenne61::MODULUS - 2) + 2
}

fn sample_value(expression: &str, seed: u16, sample: usize) -> i64 {
    let hash = sample_hash(expression, seed, sample);
    let magnitude = (hash % 29 + 2) as i64;
    if hash & (1 << 63) == 0 {
        magnitude
    } else {
        -magnitude
    }
}

/// The ratio of two compared numerators within one routing: the exact canonical quotient
/// when requested, otherwise their native samples, the leading ones first.
fn compare(
    candidate: &NativeSamples<'_>,
    master: &NativeSamples<'_>,
    mode: ComparisonMode,
    options: &GraphGroupingOptions,
    scalar_names: &BTreeSet<String>,
    comparison_error: impl Fn(TensorInferenceError) -> GroupingError,
) -> Result<Option<Atom>, GroupingError> {
    let all = options.number_of_numerical_samples;
    if options.check_canonical_numerator
        && let Some(ratio) = compare_atoms(
            &candidate.numerator.exact,
            &master.numerator.exact,
            mode,
            scalar_names,
        )
        .map_err(&comparison_error)?
    {
        // All completed samples belong to the certificate, including when canonical
        // equality would otherwise return before inspecting them.
        if candidate
            .first(all)?
            .iter()
            .chain(master.first(all)?.iter())
            .any(|value| !value.is_finite())
        {
            return Ok(None);
        }
        // A contracted native representation dimension, such as Nc^2 - 1, can survive
        // as a scalar coefficient of the quotient, so apply the requested concrete-color
        // choice here too. The concrete ratio is a ratio only if it does not vanish, as
        // (Nc^2 - 9)/3 does at Nc = 3.
        return Ok(if options.fully_numerical_substitution {
            written_ratio(ratio.replace(CS.nc).with(3))
        } else {
            Some(ratio)
        });
    }
    if candidate.point.refutes(&master.point, mode) {
        return Ok(None);
    }
    // The leading samples reject most pairs. A pair they accept, or leave undecided, is
    // decided on all samples, where any sample that is not finite rejects it, as when all are
    // compared at once.
    if compare_samples(
        &candidate.first(deciding_samples(mode))?,
        &master.first(deciding_samples(mode))?,
        mode,
        scalar_names,
    )
    .map_err(&comparison_error)?
    .refuses(None)
    {
        return Ok(None);
    }
    compare_samples(
        &candidate.first(all)?,
        &master.first(all)?,
        mode,
        scalar_names,
    )
    .map(SampleEvidence::into_ratio)
    .map_err(comparison_error)
}

/// [`compare_samples`] of two lazily evaluated sample sets, reading only the samples that
/// decide it: the first informative pair fixes the ratio, and a scalar ratio needs a second one.
/// `fixed` is the ratio the caller accepts, if only one: a different first ratio is not
/// confirmed further, as in [`LazySamples::compare`].
fn compare_lazily(
    candidate: &mut LazySamples<'_>,
    master: &mut LazySamples<'_>,
    mode: ComparisonMode,
    fixed: Option<&Atom>,
    scalar_names: &BTreeSet<String>,
    comparison_error: impl Fn(TensorInferenceError) -> GroupingError,
) -> Result<Option<Atom>, GroupingError> {
    if compare_samples(
        candidate.first(deciding_samples(mode))?,
        master.first(deciding_samples(mode))?,
        mode,
        scalar_names,
    )
    .map_err(&comparison_error)?
    .refuses(fixed)
    {
        return Ok(None);
    }
    compare_samples(
        candidate.first(usize::MAX)?,
        master.first(usize::MAX)?,
        mode,
        scalar_names,
    )
    .map(SampleEvidence::into_ratio)
    .map_err(comparison_error)
}

/// The number of leading samples that decide most comparisons in `mode`: one fixes a ratio of
/// +-1, and a scalar ratio needs a second one to confirm it.
fn deciding_samples(mode: ComparisonMode) -> usize {
    if matches!(mode, ComparisonMode::UpToScalar) {
        2
    } else {
        1
    }
}

/// What the samples of two numerators, taken at the same points, show about their ratio.
#[derive(Clone, Debug, PartialEq)]
enum SampleEvidence {
    /// A ratio that every informative pair agrees on, confirmed by as many pairs as the
    /// comparison mode requires.
    Ratio(Atom),
    /// The samples are not proportional, have different interfaces, or one is not finite.
    Rejected,
    /// Too few informative pairs to decide: a pair at which both numerators vanish is
    /// consistent with every ratio and says nothing.
    Undecided,
}

impl SampleEvidence {
    /// The ratio that the evidence proves; undecided evidence proves none.
    fn into_ratio(self) -> Option<Atom> {
        match self {
            Self::Ratio(ratio) => Some(ratio),
            Self::Rejected | Self::Undecided => None,
        }
    }

    /// Whether leading samples already refuse a comparison: they reject it, or give a ratio
    /// other than `fixed`, the only one the caller accepts. Undecided leading samples leave the
    /// decision to the others.
    fn refuses(&self, fixed: Option<&Atom>) -> bool {
        match self {
            Self::Ratio(ratio) => fixed.is_some_and(|fixed| ratio != fixed),
            Self::Rejected => true,
            Self::Undecided => false,
        }
    }
}

/// Whether a completed sample vanishes: zero as a scalar, or in every color coefficient. An
/// exact sample keeps only its nonzero coefficients, each written canonically.
fn sample_vanishes(sample: &EvaluatedSample) -> Result<bool, TensorInferenceError> {
    match sample {
        EvaluatedSample::Exact(sample) if sample.sectors.is_empty() => Ok(true),
        EvaluatedSample::Exact(sample) if sample.is_single_pure_sector() => Ok(false),
        EvaluatedSample::Exact(sample) => symbolic_sample_vanishes(sample.to_symbolic()?),
        EvaluatedSample::Symbolic(sample) => symbolic_sample_vanishes(sample),
    }
}

/// [`sample_vanishes`] for a sample written as a tensor.
fn symbolic_sample_vanishes(
    sample: &SymbolicTensor<PartialStructure>,
) -> Result<bool, TensorInferenceError> {
    if PreparedNumerator::finite_samples_equal(sample.expression(), &Atom::Zero) {
        return Ok(true);
    }
    sample
        .coefficients_are_zero(TensorCollectFilter::Reps([
            ColorAdjoint {}.into(),
            ColorFundamental {}.into(),
            ColorSextet {}.into(),
        ]))
        .map(|proof| proof.is_true())
}

/// The common ratio of completed finite numerator samples, taken at the same points.
///
/// A pair at which both numerators vanish is consistent with every ratio, so it is skipped; a
/// pair at which only the candidate vanishes has no ratio (see [`written_ratio`]) and rejects the
/// comparison. The first informative pair fixes the ratio, and every later one must agree. A
/// scalar ratio read off one informative pair proves nothing (any two nonzero sampled numerators
/// have one), so it needs a second; identical and sign comparisons fix the ratio to +-1 and need
/// one. Fewer informative pairs leave the comparison undecided.
///
/// Two exact samples are compared, and their ratios kept, as exact scalars
/// ([`ExactSample::compare`]); the ratio is written canonically once, when it is proved. A pair
/// that the exact samples do not decide is compared as tensors ([`compare_symbolic_samples`]).
fn compare_samples(
    candidate: &[EvaluatedSample],
    master: &[EvaluatedSample],
    mode: ComparisonMode,
    scalar_names: &BTreeSet<String>,
) -> Result<SampleEvidence, TensorInferenceError> {
    if candidate
        .iter()
        .chain(master)
        .any(|value| !value.is_finite())
    {
        return Ok(SampleEvidence::Rejected);
    }
    let mut first: Option<SampleRatio> = None;
    let mut informative = 0;
    for (candidate, master) in candidate.iter().zip(master) {
        let exact = match (candidate, master) {
            (EvaluatedSample::Exact(candidate), EvaluatedSample::Exact(master)) => {
                candidate.compare(master, mode, scalar_names)
            }
            _ => None,
        };
        let comparison = match exact {
            Some(comparison) => comparison.map(SampleRatio::Exact),
            None => compare_symbolic_samples(
                candidate.to_symbolic()?,
                master.to_symbolic()?,
                mode,
                scalar_names,
            )?
            .map(SampleRatio::Written),
        };
        let ratio = match comparison {
            SampleComparison::Ratio(ratio) => ratio,
            // Two vanishing samples compare at +-1; such a pair is no evidence.
            SampleComparison::Vanishing => continue,
            SampleComparison::Rejected => return Ok(SampleEvidence::Rejected),
        };
        if let Some(first) = &first {
            if !ratio.agrees_with(first, candidate, master)? {
                return Ok(SampleEvidence::Rejected);
            }
        } else {
            first = Some(ratio);
        }
        informative += 1;
    }
    Ok(match first {
        Some(ratio) if informative >= deciding_samples(mode) => {
            SampleEvidence::Ratio(ratio.to_atom())
        }
        _ => SampleEvidence::Undecided,
    })
}

/// How the samples of two numerators at one point relate.
enum SampleComparison<R> {
    /// Both samples vanish, which is consistent with every ratio.
    Vanishing,
    /// The candidate is this multiple of the master.
    Ratio(R),
    /// No ratio of the comparison mode relates the samples.
    Rejected,
}

impl<R> SampleComparison<R> {
    fn map<S>(self, ratio: impl FnOnce(R) -> S) -> SampleComparison<S> {
        match self {
            Self::Vanishing => SampleComparison::Vanishing,
            Self::Ratio(value) => SampleComparison::Ratio(ratio(value)),
            Self::Rejected => SampleComparison::Rejected,
        }
    }
}

/// The ratio of two samples at one point, as [`compare_samples`] reads it: an exact scalar when
/// both samples are exact, otherwise the quotient as written.
enum SampleRatio {
    Exact(ExactScalar),
    Written(Atom),
}

impl SampleRatio {
    /// The ratio as the group records it: written canonically when it is exact.
    fn to_atom(&self) -> Atom {
        match self {
            Self::Exact(ratio) => SampleDomain::to_canonical_atom(ratio),
            Self::Written(ratio) => ratio.clone(),
        }
    }

    /// Whether this ratio of `candidate` to `master` agrees with `first`, the ratio of an earlier
    /// pair. Exact ratios of one field are equal exactly when they are equal scalars. These
    /// ratios contain only model/color scalars: all tensor heads have already been excluded.
    /// Two ratios written canonically are unequal values when they are unequal atoms, so their
    /// difference is not put over a common denominator, which factors it; that normalization
    /// decides only for a ratio kept as written (a decimal coupling).
    fn agrees_with(
        &self,
        first: &Self,
        candidate: &EvaluatedSample,
        master: &EvaluatedSample,
    ) -> Result<bool, TensorInferenceError> {
        if let (Self::Exact(ratio), Self::Exact(first)) = (self, first)
            && ratio.numerator.ring() == first.numerator.ring()
        {
            return Ok(SampleDomain::exact_equal(ratio, first));
        }
        let (ratio, first) = (self.to_atom(), first.to_atom());
        if ratio == first {
            return Ok(true);
        }
        if !canonical_scalar::is_canonical_scalar(&ratio)
            || !canonical_scalar::is_canonical_scalar(&first)
        {
            let diff = &ratio - &first;
            if canonical_scalar::within_together_budget(diff.as_view()) && diff.together().is_zero()
            {
                return Ok(true);
            }
        }
        Ok(PreparedNumerator::finite_samples_equal(
            candidate.to_symbolic()?.expression(),
            &(&first * master.to_symbolic()?.expression()),
        ))
    }
}

/// The ratio of two completed finite samples written as tensors, taken at the same point.
fn compare_symbolic_samples(
    candidate: &SymbolicTensor<PartialStructure>,
    master: &SymbolicTensor<PartialStructure>,
    mode: ComparisonMode,
    scalar_names: &BTreeSet<String>,
) -> Result<SampleComparison<Atom>, TensorInferenceError> {
    if !InterfaceInference::additive_interfaces_match(candidate.structure(), master.structure()) {
        return Ok(SampleComparison::Rejected);
    }
    // This certificate is restricted to completed finite component samples.
    // The optional raw tensor comparison above keeps its existing policy.
    let ratio =
        if PreparedNumerator::finite_samples_equal(candidate.expression(), master.expression()) {
            Some(Atom::one())
        } else if matches!(mode, ComparisonMode::UpToSign)
            && PreparedNumerator::finite_samples_equal(
                candidate.expression(),
                &(-master.expression()),
            )
        {
            Some(-Atom::one())
        } else {
            compare_atoms(candidate, master, mode, scalar_names)?
        };
    let Some(ratio) = ratio else {
        return Ok(SampleComparison::Rejected);
    };
    if (ratio == Atom::one() || ratio == -Atom::one())
        && symbolic_sample_vanishes(master)?
        && symbolic_sample_vanishes(candidate)?
    {
        return Ok(SampleComparison::Vanishing);
    }
    Ok(SampleComparison::Ratio(ratio))
}

fn compare_atoms(
    candidate: &SymbolicTensor<PartialStructure>,
    master: &SymbolicTensor<PartialStructure>,
    mode: ComparisonMode,
    scalar_names: &BTreeSet<String>,
) -> Result<Option<Atom>, TensorInferenceError> {
    if !InterfaceInference::additive_interfaces_match(candidate.structure(), master.structure()) {
        return Ok(None);
    }
    // Reject both operands before equality or division can conceal undefined
    // values (equal infinities or a finite value divided by infinity).
    if !candidate.expression().is_finite() || !master.expression().is_finite() {
        return Ok(None);
    }
    if expressions_equal(candidate, master)? {
        return Ok(Some(Atom::num(1)));
    }
    if matches!(mode, ComparisonMode::UpToSign) && expressions_equal(candidate, &(-master.clone()))?
    {
        return Ok(Some(Atom::num(-1)));
    }
    if !matches!(mode, ComparisonMode::UpToScalar) || master.is_zero() {
        return Ok(None);
    }
    // Couplings write the same radical with different bases, such as (1/2)^(1/2) and
    // 2^(-1/2); combine them so an exact rational quotient is stored as a rational.
    let ratio = combine_rational_radicals(&(candidate.expression() / master.expression()))
        .collect_factors();
    let ratio = if expression_is_scalar(&ratio, scalar_names) {
        ratio
    } else {
        // Completed component samples can place exact numerical content differently
        // in equivalent colour-sector sums. Pull content only from existing sums
        // in the quotient, as canonical preparation already does. This neither
        // distributes a numerator nor changes either admitted operand or its history.
        collect_nested_numeric_content(&ratio).collect_factors()
    };
    // Polynomial conversion of a graph numerator is deliberately excluded.
    // Dummy indices can be alpha-equivalent across separately prepared graphs;
    // accept an exact quotient only after every tensor head has disappeared.
    if !expression_is_scalar(&ratio, scalar_names) || !ratio.is_finite() {
        return Ok(None);
    }
    // The quotient now depends on model scalars only. A sampled quotient still
    // carries the sample-dependent polynomial factors that its numerator and
    // denominator share; the canonical form cancels them, so the recorded ratio is
    // the exact scalar, independent of the sampled coordinates, the seed and how
    // either sample was computed, and written alike in every process. A quotient
    // outside the canonical domain, such as one with a decimal model coupling, is
    // kept as it is.
    Ok(written_ratio(ratio))
}

/// The ratio that a scalar quotient of two numerators records, or `None` if the quotient is no
/// ratio. A group member is a finite nonzero multiple of its master, so a quotient whose value is
/// zero, or one over a master sample worth zero, only shows that one of the two numerators
/// vanishes where the other does not. Admission removes the numerators proven zero and those
/// whose own samples are all proven to vanish; a candidate can still vanish at its master's
/// points.
///
/// In the canonical domain the quotient is written canonically, and a zero value is written `0`.
/// Outside it, such as with a decimal coefficient, the quotient is kept as written and its value
/// decides ([`has_finite_nonzero_value`]).
fn written_ratio(quotient: Atom) -> Option<Atom> {
    match canonical_scalar::canonical_scalar(&quotient) {
        Some(ratio) => (ratio.is_finite() && !ratio.is_zero()).then_some(ratio),
        None => has_finite_nonzero_value(&quotient).then_some(quotient),
    }
}

/// Whether a scalar is shown to have a finite nonzero value: its reciprocal is proven nonzero.
/// The reciprocal of a scalar over a denominator worth zero is zero, and that of a scalar worth
/// zero is undefined, which no sound test proves nonzero. Floating coefficients are taken at
/// their stored values, and only finite-field samples and the exact test decide: Symbolica's
/// numerical samples are heuristic witnesses, not certificates. A scalar that neither decides
/// is not shown to have such a value.
fn has_finite_nonzero_value(scalar: &Atom) -> bool {
    if !scalar.is_finite() || scalar.is_zero() {
        return false;
    }
    let reciprocal = Atom::one() / scalar;
    let exact_fallback = canonical_scalar::within_together_budget(reciprocal.as_view());
    reciprocal
        .check_zero_with(
            &ZeroTestSettings::default()
                .numerical_samples(0)
                .treat_floats_as_exact(true)
                .exact_fallback(exact_fallback),
        )
        .is_false()
}

/// Extracts the numerical content of every sum of `expression`, bottom-up in a single pass
/// ([`Collectable::collect_numeric_content`]), including the sums in function arguments.
///
/// Representation arguments such as `coad(Nc^2 - 1, a)` identify slots. They are never entered,
/// at any nesting depth, and unchanged subtrees are not rebuilt.
fn collect_nested_numeric_content(expression: &Atom) -> Atom {
    /// Returns `None`, without allocating a list, if no child changes.
    fn collect_children<'a>(
        children: impl Iterator<Item = AtomView<'a>> + Clone,
    ) -> Option<Vec<AtomOrView<'a>>> {
        let mut rest = children.clone();
        let (unchanged, first) = rest
            .by_ref()
            .enumerate()
            .find_map(|(position, child)| Some((position, collect(child)?)))?;
        Some(
            children
                .take(unchanged)
                .map(AtomOrView::from)
                .chain([first.into()])
                .chain(rest.map(|child| collect(child).map_or(child.into(), AtomOrView::from)))
                .collect(),
        )
    }

    /// Returns `None` if the whole subtree is unchanged.
    fn collect(view: AtomView<'_>) -> Option<Atom> {
        let rebuilt = match view {
            AtomView::Num(_) | AtomView::Var(_) => return None,
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                if head.has_tag(&SPENSO_TAG.representation) {
                    return None;
                }
                collect_children(function.iter())
                    .map(|arguments| FunctionBuilder::new(head).add_args(arguments).finish())
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let new_base = collect(base);
                let new_exponent = collect(exponent);
                (new_base.is_some() || new_exponent.is_some()).then(|| {
                    new_base
                        .as_ref()
                        .map_or(base, Atom::as_view)
                        .pow(new_exponent.as_ref().map_or(exponent, Atom::as_view))
                })
            }
            AtomView::Mul(product) => collect_children(product.iter()).map(Atom::product),
            AtomView::Add(sum) => collect_children(sum.iter()).map(Atom::sum),
        };
        let node = rebuilt.as_ref().map_or(view, Atom::as_view);
        if matches!(node, AtomView::Add(_)) {
            let collected = node.collect_numeric_content();
            if collected.as_view() != node {
                return Some(collected);
            }
        }
        rebuilt
    }

    collect(expression.as_view()).unwrap_or_else(|| expression.clone())
}

/// Writes every power of a positive rational with a fractional exponent as powers of primes
/// and adds the exponents of each prime within a product, so that equal radicals of
/// different bases combine, as in `sqrt(1/2)*sqrt(2) = 1`. A base whose factorization needs
/// trial division beyond `10^6` is left as it is.
fn combine_rational_radicals(expression: &Atom) -> Atom {
    fn prime_powers(mut n: i64) -> Option<Vec<(i64, i64)>> {
        let mut factors = Vec::new();
        let mut prime = 2;
        while prime * prime <= n {
            if prime > 1_000_000 {
                return None;
            }
            let mut power = 0;
            while n % prime == 0 {
                n /= prime;
                power += 1;
            }
            if power > 0 {
                factors.push((prime, power));
            }
            prime += 1;
        }
        if n > 1 {
            factors.push((n, 1));
        }
        Some(factors)
    }
    /// The prime exponents of a radical `(n/d)^(top/bottom)`, `n/d > 0`, `bottom > 1`.
    fn radical(view: AtomView<'_>) -> Option<Vec<(i64, Atom)>> {
        let AtomView::Pow(power) = view else {
            return None;
        };
        let (AtomView::Num(base), AtomView::Num(exponent)) = power.get_base_exp() else {
            return None;
        };
        let (
            symbolica::coefficient::CoefficientView::Natural(numerator, denominator, 0, _),
            symbolica::coefficient::CoefficientView::Natural(top, bottom, 0, _),
        ) = (base.get_coeff_view(), exponent.get_coeff_view())
        else {
            return None;
        };
        if bottom == 1 || numerator <= 0 {
            return None;
        }
        let exponent = |power: i64| Some(Atom::num((power.checked_mul(top)?, bottom)));
        let mut factors = Vec::new();
        for (prime, power) in prime_powers(numerator)? {
            factors.push((prime, exponent(power)?));
        }
        for (prime, power) in prime_powers(denominator)? {
            factors.push((prime, exponent(power.checked_neg()?)?));
        }
        Some(factors)
    }
    let combine = |factors: &mut dyn Iterator<Item = AtomView<'_>>| -> Option<Atom> {
        let mut exponents = BTreeMap::<i64, Atom>::new();
        let mut rest = Atom::one();
        let mut combined = false;
        for factor in factors {
            if let Some(primes) = radical(factor) {
                combined = true;
                for (prime, power) in primes {
                    let entry = exponents.entry(prime).or_default();
                    *entry += &power;
                }
            } else {
                rest *= factor.to_owned();
            }
        }
        combined.then(|| {
            exponents.into_iter().fold(rest, |product, (prime, power)| {
                product * Atom::num(prime).pow(power)
            })
        })
    };
    expression.replace_map_bottom_up(|view, _, out| {
        let combined = match view {
            AtomView::Mul(product) => combine(&mut product.iter()),
            AtomView::Pow(_) => combine(&mut std::iter::once(view)),
            _ => None,
        };
        if let Some(combined) = combined {
            **out = combined;
        }
    })
}

/// Whether every color coefficient of `left` equals that of `right`. Samples write each
/// coefficient canonically ([`canonical_scalar`]), so equal values are equal atoms and a
/// difference cancels exactly; zero detection of a sample reads the same coefficients.
fn expressions_equal(
    left: &SymbolicTensor<PartialStructure>,
    right: &SymbolicTensor<PartialStructure>,
) -> Result<bool, TensorInferenceError> {
    let filter = TensorCollectFilter::Reps([
        ColorAdjoint {}.into(),
        ColorFundamental {}.into(),
        ColorSextet {}.into(),
    ]);
    if right.is_zero() {
        return left
            .coefficients_are_zero(filter)
            .map(|proof| proof.is_true());
    }
    if left.expression().is_zero() {
        return right
            .coefficients_are_zero(filter)
            .map(|proof| proof.is_true());
    }
    left.coefficients_equal(right, filter)
        .map(|proof| proof.is_true())
}

fn expression_is_scalar(expression: &Atom, scalar_names: &BTreeSet<String>) -> bool {
    let mut scalar = true;
    expression.visitor(&mut |atom| {
        if !scalar {
            return false;
        }
        let symbol = match atom {
            AtomView::Var(variable) => variable.get_symbol(),
            AtomView::Fun(function)
                if [Symbol::CONJ, INBUILTS.conj].contains(&function.get_symbol()) =>
            {
                // Conjugation broadcasts over both scalars and tensors. Its
                // argument must still pass this check; the head alone does
                // not certify a scalar ratio (notably for CKM couplings).
                scalar = function.get_nargs() == 1;
                return scalar;
            }
            AtomView::Fun(function) => function.get_symbol(),
            _ => return true,
        };
        // Scalar functions own their metadata: representation labels inside
        // a Casimir or Dynkin index are not open tensor factors.
        if symbol.is_scalar() {
            return false;
        }
        if symbol == CS.nc {
            return true;
        }
        scalar = is_model_scalar_symbol(symbol, scalar_names);
        scalar
    });
    scalar
}

/// Whether `symbol` is a model scalar name and not a reserved kinematics, tensor, index, or
/// internal namespace symbol.
fn is_model_scalar_symbol(symbol: Symbol, scalar_names: &BTreeSet<String>) -> bool {
    if symbol == kinematics_symbols::loop_momentum()
        || symbol == kinematics_symbols::external_momentum()
        || symbol == kinematics_symbols::momentum()
        || symbol == time_direction()
        || symbol == AIND_SYMBOLS.cind
        || symbol.has_tag(&SPENSO_TAG.tensor)
        || symbol.has_tag(&SPENSO_TAG.index)
        || symbol.has_tag(&SPENSO_TAG.representation)
        || matches!(
            symbol.get_namespace(),
            "gammalooprs" | "spenso" | "feynkit" | "FeynKit"
        )
    {
        return false;
    }
    scalar_names.contains(symbol.get_stripped_name())
}

fn canonical_topology(
    diagram: &FeynmanDiagram,
    model: &Model,
    options: &GraphGroupingOptions,
    symmetrize_left_right: bool,
) -> Result<CanonicalTopology, GroupingError> {
    canonical_topologies(diagram, model, options, symmetrize_left_right)?
        .into_iter()
        .min_by(|left, right| {
            left.key
                .cmp(&right.key)
                .then(left.left_right_swapped.cmp(&right.left_right_swapped))
        })
        .ok_or_else(|| GroupingError::TopologyConstruction("no canonical topology".to_owned()))
}

fn canonical_topologies(
    diagram: &FeynmanDiagram,
    model: &Model,
    options: &GraphGroupingOptions,
    symmetrize_left_right: bool,
) -> Result<Vec<CanonicalTopology>, GroupingError> {
    let mut topologies = vec![topology_key_variant(diagram, model, options, false)?];
    if symmetrize_left_right && is_sewn(diagram) {
        topologies.push(topology_key_variant(diagram, model, options, true)?);
    }
    Ok(topologies)
}

/// Whether every external edge of `diagram` is a sewn initial-state edge.
fn is_sewn(diagram: &FeynmanDiagram) -> bool {
    let mut external = diagram
        .edges()
        .filter(|(_, _, edge)| edge.external.is_some())
        .peekable();
    external.peek().is_some()
        && external
            .all(|(_, endpoints, _)| endpoints.source.is_some() && endpoints.target.is_some())
}

/// The canonical topology of `diagram`, with the sewn initial-state edges reversed for the
/// global left/right exchange when `left_right_swapped`.
fn topology_key_variant(
    diagram: &FeynmanDiagram,
    model: &Model,
    options: &GraphGroupingOptions,
    left_right_swapped: bool,
) -> Result<CanonicalTopology, GroupingError> {
    // Without cut partitions, lines of equal denominators share a colour whatever their spin
    // (a W and its Goldstone boson, massless gluons, ghosts and quarks): numerators are compared
    // separately, and only threshold partitions move through the vertex frame, which maps
    // lines of equal denominators onto each other. A cut partition of a cross section keeps the
    // spin too, so the frame never exchanges a cut line for one of another spin or denominator
    // (`InternalParticleColor::of_line`).
    let mut graph = HedgeGraphBuilder::new();
    let nodes: Vec<NodeIndex> = diagram.vertices().map(|_| graph.add_node(())).collect();
    let mut edges = Vec::new();
    for (edge_id, endpoints, edge) in diagram.edges() {
        let (orientation, color) = if let Some(external) = &edge.external {
            // External edges retain both their exact particle species and
            // direction: exchanging different mass-degenerate external states
            // would change the process rather than merely its topology.
            (
                Orientation::Default,
                TopologyEdge::External {
                    particle: edge.particle,
                    directed: edge.directed,
                    external: external.clone(),
                },
            )
        } else {
            let color = InternalParticleColor::of_line(model, edge.particle, options, diagram)?;
            let orientation = if preserves_line_orientation(model, edge, options)? {
                Orientation::Default
            } else {
                Orientation::Undirected
            };
            (orientation, TopologyEdge::Internal(color))
        };
        let (mut source, mut target) = (endpoints.source, endpoints.target);
        if left_right_swapped && edge.external.is_some() {
            std::mem::swap(&mut source, &mut target);
        }
        edges.push((
            edge_id,
            color.clone(),
            !matches!(orientation, Orientation::Undirected),
            [source, target],
        ));
        match (source, target) {
            (Some(source), Some(target)) => {
                graph.add_edge(nodes[source.0], nodes[target.0], color, orientation)
            }
            (Some(_), None) | (None, Some(_)) if edge.external.is_none() => {
                return Err(GroupingError::TopologyConstruction(
                    "dangling edge has no external metadata".into(),
                ));
            }
            (Some(vertex), None) => {
                graph.add_external_edge(nodes[vertex.0], color, orientation, Flow::Source)
            }
            (None, Some(vertex)) => {
                graph.add_external_edge(nodes[vertex.0], color, orientation, Flow::Sink)
            }
            (None, None) => {
                return Err(GroupingError::TopologyConstruction(
                    "edge has no attached vertex".into(),
                ));
            }
        }
    }
    let graph: HedgeGraph<TopologyEdge, ()> = graph.build();
    let canonical = graph.canonize_by(ignore, Clone::clone, ignore);
    let edge_keys = edges
        .into_iter()
        .map(|(edge, color, directed, ends)| {
            let mut ends =
                ends.map(|vertex| vertex.map(|vertex| canonical.canonical_node(nodes[vertex.0]).0));
            if !directed {
                ends.sort();
            }
            (edge, (color, directed, ends))
        })
        .collect();
    Ok(CanonicalTopology {
        vertex_map: nodes
            .into_iter()
            .map(|node| canonical.canonical_node(node).0)
            .collect(),
        edge_keys,
        key: canonical.into_canonical_form(),
        left_right_swapped,
    })
}

#[cfg(test)]
mod tests {
    use crate::FeynmanDiagramRulesExt;
    use crate::Process;
    use crate::{GenerationControl, Loops, NumeratorOptions, Restrict, Stage, TopologyRules};
    use feynkit_model::ParameterCard;
    use idenso::CookSourceFilter;
    use idenso::IndexTooling;
    use idenso::tensor::SymbolicNetParse;
    use serde::Deserialize;
    use serde_json::Value;
    use spenso::iterators::IteratableTensor;
    use spenso::network::library::symbolic::ETS;
    use spenso::network::{MinResultRank, Sequential};
    use spenso::structure::TensorDataLayout;
    use spenso::structure::TensorStructure;
    use spenso::structure::dimension::Dimension;
    use spenso_hep_lib as hep_lib;
    use std::env;
    use std::fs;
    use std::path::PathBuf;
    use std::process::Command;
    use std::ptr;
    use std::sync::atomic::AtomicBool;
    use std::sync::mpsc;
    use std::thread;
    use std::time::Duration;
    use symbolica::atom::ZeroTestSettings;
    use symbolica::parse;

    use feynkit_graph::{
        DiagramCut, DiagramCutSide, DiagramEdge, DiagramEndpoint, DiagramHalfEdge, DiagramVertex,
        ExternalState, VertexId, VertexSlot,
    };
    use spenso::structure::representation::{Minkowski, RepName};
    use spenso::tensor_symbol;

    use super::*;

    /// The comparison within one routing with every sample evaluated beforehand, as before
    /// [`NativeSamples`]; the reference of the frozen-sample tests.
    fn compare(
        candidate: &PreparedNumerator,
        master: &PreparedNumerator,
        mode: ComparisonMode,
        options: &GraphGroupingOptions,
        scalar_names: &BTreeSet<String>,
    ) -> Result<Option<Atom>, TensorInferenceError> {
        if candidate
            .samples
            .iter()
            .chain(&master.samples)
            .any(|value| !value.expression().is_finite())
        {
            return Ok(None);
        }
        if options.check_canonical_numerator
            && let Some(ratio) =
                super::compare_atoms(&candidate.exact, &master.exact, mode, scalar_names)?
        {
            return Ok(if options.fully_numerical_substitution {
                written_ratio(ratio.replace(CS.nc).with(3))
            } else {
                Some(ratio)
            });
        }
        super::compare_samples(&candidate.samples, &master.samples, mode, scalar_names)
            .map(SampleEvidence::into_ratio)
    }

    fn test_atom(expression: &str) -> Atom {
        Atom::parse(
            expression,
            "feynkit_grouping_test",
            ParseSettings::default(),
        )
        .unwrap()
    }

    #[test]
    fn symmetric_polarization_normalization_retains_the_constructor_ports() {
        let port = Bispinor {}
            .new_rep(4)
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(71431))
            .to_atom();
        let source = SymbolicTensor::infer(function!(symbols::ubar(), 7, &port)).unwrap();
        let normalized = super::normalize_symmetric_polarizations(&source).unwrap();
        assert_eq!(normalized.expression(), &function!(symbols::u(), 7, &port));
        let network = normalized
            .parse_to_symbolic_net::<AbstractIndex>(&TensorParseSettings::default())
            .unwrap();
        assert_eq!(network.graph.dangling_indices().len(), 1);
    }

    // C gamma^T C^-1 = -gamma. In a closed spinor circuit the inserted
    // C matrices cancel; the spinor metric is unchanged. Keep each matrix
    // product and propagator sum factorized, as in the sewn self-energy proof.
    fn conjugate_spinor_circuits(input: &Atom) -> Atom {
        input.replace_map(|atom, _, output| {
            if let AtomView::Fun(function) = atom
                && function.get_symbol() == AGS.gamma
            {
                assert_eq!(function.get_nargs(), 3);
                **output = -FunctionBuilder::new(AGS.gamma)
                    .add_args([function.get(1), function.get(0), function.get(2)])
                    .finish();
            }
        })
    }

    #[test]
    #[ignore = "bounded proof over frozen scalar observations; requires FEYNKIT_ORACLE_DUMP"]
    fn scalar_changed_factorized_components() {
        let directory = PathBuf::from(env::var("FEYNKIT_ORACLE_DUMP").unwrap());
        let observations = ["baseline", "candidate"].map(|label| {
            let data = fs::read(directory.join(format!("{label}.json"))).unwrap();
            serde_json::from_slice::<Value>(&data).unwrap()
        });
        let data = fs::read(directory.join("components.json")).unwrap();
        let components: Value = serde_json::from_slice(&data).unwrap();
        let model = Model::qcd_qed();
        let options = GraphGroupingOptions {
            number_of_numerical_samples: 0,
            fully_numerical_substitution: true,
            check_canonical_numerator: true,
            symmetric_polarizations: true,
            ..GraphGroupingOptions::default()
        };
        let scalars = scalar_names(&model);
        let mut results = Vec::new();
        for component in components.as_array().unwrap() {
            let anchor = component["candidate_groups"][0]["master_source"]
                .as_u64()
                .unwrap();
            let exact = |side: usize, source: u64| {
                let event = observations[side]["events"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|event| {
                        event["stage"] == "canonical_numerator" && event["source"] == source
                    })
                    .unwrap();
                let expression = test_atom(event["exact"].as_str().unwrap());
                SymbolicTensor::infer(expression).unwrap()
            };
            let master = exact(1, anchor);
            let master = PreparedNumerator {
                sample_source: master.clone(),
                exact: master,
                samples: Vec::new(),
                evaluator: SharedEvaluator::default(),
            };
            let mut totals = Vec::new();
            let mut certificates = Vec::new();
            let mut complete = true;
            for (side, label) in ["baseline", "candidate"].into_iter().enumerate() {
                let mut total = Atom::Zero;
                for group in component[format!("{label}_groups")].as_array().unwrap() {
                    for member in group["members"].as_array().unwrap() {
                        let source = member["source"].as_u64().unwrap();
                        let numerator = exact(side, source);
                        let prepared = PreparedNumerator {
                            sample_source: numerator.clone(),
                            exact: numerator,
                            samples: Vec::new(),
                            evaluator: SharedEvaluator::default(),
                        };
                        let mut ratio = compare(
                            &prepared,
                            &master,
                            ComparisonMode::UpToScalar,
                            &options,
                            &scalars,
                        )
                        .unwrap();
                        let mut charge_conjugated = false;
                        if ratio.is_none() {
                            assert_eq!(
                                prepared
                                    .exact
                                    .structure()
                                    .canonical()
                                    .external_structure_iter()
                                    .count(),
                                0,
                                "charge conjugation requires closed spinor circuits"
                            );
                            let conjugated = conjugate_spinor_circuits(prepared.exact.expression());
                            assert_eq!(
                                conjugate_spinor_circuits(&conjugated),
                                *prepared.exact.expression()
                            );
                            let exact = prepared
                                .exact
                                .with_checked_expression(conjugated)
                                .unwrap()
                                .canonize()
                                .unwrap();
                            let conjugated = PreparedNumerator {
                                sample_source: exact.clone(),
                                exact,
                                samples: Vec::new(),
                                evaluator: SharedEvaluator::default(),
                            };
                            ratio = compare(
                                &conjugated,
                                &master,
                                ComparisonMode::UpToScalar,
                                &options,
                                &scalars,
                            )
                            .unwrap();
                            charge_conjugated = true;
                        }
                        if let Some(ratio) = &ratio {
                            let factor = test_atom(member["factor"].as_str().unwrap());
                            total += ratio * evaluate_overall_factor(factor.as_view());
                        } else {
                            complete = false;
                        }
                        certificates.push(json!({
                            "side": label, "source": source,
                            "charge_conjugated_closed_spinor_circuits": charge_conjugated,
                            "ratio_to_anchor": ratio.map(|ratio| ratio.to_canonical_string()),
                        }));
                    }
                }
                totals.push(total);
            }
            let difference = (&totals[0] - &totals[1]).collect_factors();
            let equal = complete
                && difference
                    .check_zero_with(
                        &ZeroTestSettings::default()
                            .finite_field_samples(0)
                            .numerical_samples(0)
                            .exact_fallback(true),
                    )
                    .is_true();
            results.push(json!({
                "component": component["component"], "anchor_candidate_source": anchor,
                "certificates": certificates, "complete": complete, "equal": equal,
                "difference": difference.to_canonical_string(),
            }));
        }
        let output = directory.join("proof-result.json");
        assert!(!output.exists(), "proof output must be new");
        fs::write(&output, serde_json::to_vec(&results).unwrap()).unwrap();
        assert!(results.iter().all(|result| result["equal"] == true));
    }
    // Authored fixture expressions enter at the source boundary. These exact
    // oracles intentionally compare decoded expressions after the production
    // path has retained its carrier through all intermediate operations.
    fn evaluate_tensor_sample(
        source: &Atom,
        diagram: &FeynmanDiagram,
        options: &GraphGroupingOptions,
        sample: usize,
    ) -> Result<Atom, GroupingError> {
        let source = feynkit_graph::NumeratorInterface::admit(source.clone(), None)
            .map_err(|error| tensor_evaluation_error(diagram, sample, error))?;
        let result = super::evaluate_tensor_sample(&source, diagram, options, sample)?;
        Ok(feynkit_graph::NumeratorInterface::export(&result).0)
    }

    fn expressions_equal(left: &Atom, right: &Atom) -> Result<bool, TensorInferenceError> {
        let admit = |source: &Atom| {
            feynkit_graph::NumeratorInterface::admit(source.clone(), None)
                .map_err(|error| TensorInferenceError::Invalid(error.to_string()))
        };
        super::expressions_equal(&admit(left)?, &admit(right)?)
    }

    fn compare_atoms(
        left: &Atom,
        right: &Atom,
        mode: ComparisonMode,
        scalars: &BTreeSet<String>,
    ) -> Result<Option<Atom>, TensorInferenceError> {
        let admit = |source: &Atom| {
            feynkit_graph::NumeratorInterface::admit(source.clone(), None)
                .map_err(|error| TensorInferenceError::Invalid(error.to_string()))
        };
        super::compare_atoms(&admit(left)?, &admit(right)?, mode, scalars)
    }

    fn normalize_momentum_routing(diagram: &FeynmanDiagram, source: Atom) -> Atom {
        let source = feynkit_graph::NumeratorInterface::admit(source, None).unwrap();
        let result = super::normalize_momentum_routing(diagram, &source).unwrap();
        feynkit_graph::NumeratorInterface::export(&result).0
    }

    /// The grouping test model, without propagator entries: every line has the class of a
    /// missing propagator with its mass.
    const GROUPING_MODEL: &str = r#"{
                "name":"grouping",
                "restriction":null,
                "orders":[],
                "parameters":[
                    {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null},
                    {"name":"M","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null},
                    {"name":"N","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[2.0,0.0],"expression":null}
                ],
                "particles":[
                    {"pdg_code":25,"name":"phi","antiname":"phi","spin":1,"color":1,"mass":"M","width":"ZERO","texname":"phi","antitexname":"phi","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":35,"name":"chi","antiname":"chi","spin":1,"color":1,"mass":"M","width":"ZERO","texname":"chi","antitexname":"chi","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":45,"name":"eta","antiname":"eta","spin":1,"color":1,"mass":"N","width":"ZERO","texname":"eta","antitexname":"eta","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":21,"name":"A","antiname":"A","spin":3,"color":1,"mass":"M","width":"ZERO","texname":"A","antitexname":"A","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":37,"name":"hp","antiname":"hm","spin":1,"color":1,"mass":"M","width":"ZERO","texname":"hp","antitexname":"hm","charge":1.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":-37,"name":"hm","antiname":"hp","spin":1,"color":1,"mass":"M","width":"ZERO","texname":"hm","antitexname":"hp","charge":-1.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":38,"name":"kp","antiname":"km","spin":1,"color":1,"mass":"N","width":"ZERO","texname":"kp","antitexname":"km","charge":1.0,"ghost_number":0,"lepton_number":0,"y_charge":0},
                    {"pdg_code":-38,"name":"km","antiname":"kp","spin":1,"color":1,"mass":"N","width":"ZERO","texname":"km","antitexname":"kp","charge":-1.0,"ghost_number":0,"lepton_number":0,"y_charge":0}
                ],
                "propagators":[],
                "lorentz_structures":[
                    {"name":"L","spins":[1,1],"structure":"1"}
                ],
                "couplings":[
                    {"name":"GC","expression":"1","orders":[],"value":null}
                ],
                "vertex_rules":[
                    {"name":"V","particles":["phi","phi"],"color_structures":["1"],"lorentz_structures":["L"],"couplings":[["GC"]]}
                ],
                "functions":[],
                "form_factors":[]
            }"#;

    fn model() -> Model {
        model_with_propagators("")
    }

    /// The grouping test model with the propagator entries `propagators` (JSON objects).
    fn model_with_propagators(propagators: &str) -> Model {
        Model::from_json(&GROUPING_MODEL.replace(
            "\"propagators\":[]",
            &format!("\"propagators\":[{propagators}]"),
        ))
        .unwrap()
    }

    fn particle(model: &Model, pdg: i64) -> ParticleId {
        model.particle_id_by_pdg(pdg).unwrap()
    }

    fn diagram(
        model: &Arc<Model>,
        name: &str,
        numerator: &str,
        internal_pdg: i64,
        external_pdg: i64,
    ) -> FeynmanDiagram {
        diagram_with_projector(model, name, numerator, "1", internal_pdg, external_pdg)
    }

    fn diagram_with_projector(
        model: &Arc<Model>,
        name: &str,
        numerator: &str,
        projector: &str,
        internal_pdg: i64,
        external_pdg: i64,
    ) -> FeynmanDiagram {
        let numerator =
            Atom::parse(numerator, "feynkit_grouping_test", ParseSettings::default()).unwrap();
        let projector =
            Atom::parse(projector, "feynkit_grouping_test", ParseSettings::default()).unwrap();
        diagram_with_atoms(
            model,
            name,
            numerator,
            projector,
            internal_pdg,
            external_pdg,
        )
    }

    /// An inner line as generation writes it: directed unless the particle is its own antiparticle.
    fn inner_line(model: &Model, pdg: i64) -> DiagramEdge {
        let particle = particle(model, pdg);
        DiagramEdge::new(particle, !model.particle_is_self_conjugate(particle))
    }

    /// `GROUPING_MODEL` with these widths and denominators for `phi`, `hm` and `hp`.
    fn model_with_charged_lines(widths: [&str; 3], denominators: [Option<&str>; 3]) -> Arc<Model> {
        let mut model: Value = serde_json::from_str(GROUPING_MODEL).unwrap();
        let names = ["phi", "hm", "hp"];
        for particle in model["particles"].as_array_mut().unwrap() {
            if let Some(index) = names.iter().position(|name| particle["name"] == *name) {
                particle["width"] = json!(widths[index]);
            }
        }
        model["propagators"] = (names.iter().zip(denominators))
            .filter_map(|(name, denominator)| {
                Some(json!({
                    "name": format!("{name}_prop"), "particle": name,
                    "numerator": "1", "denominator": denominator?,
                }))
            })
            .collect();
        Arc::new(Model::from_json(&model.to_string()).unwrap())
    }

    /// The number of groups up to a factor, from two samples.
    fn sampled_groups(model: &Arc<Model>, diagrams: Vec<DiagramPair>) -> usize {
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        group_diagrams(
            diagrams,
            model,
            &Grouping::UpToScalar(options),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap()
        .groups
        .len()
    }

    fn leg(name: &str, index: usize, state: ExternalState, connection: usize) -> ExternalLeg {
        ExternalLeg {
            name: name.to_owned(),
            index,
            state,
            connection,
        }
    }

    /// Builds fixtures with the endpoint slots in edge insertion order, as `add_edge` assigns
    /// them, for internal edges and generated legs alike.
    struct FixtureBuilder {
        builder: feynkit_graph::FeynmanDiagramBuilder,
        degrees: BTreeMap<VertexId, usize>,
    }

    impl FixtureBuilder {
        fn new(builder: feynkit_graph::FeynmanDiagramBuilder) -> Self {
            Self {
                builder,
                degrees: BTreeMap::new(),
            }
        }

        fn slot(&mut self, vertex: VertexId) -> VertexSlot {
            let degree = self.degrees.entry(vertex).or_default();
            *degree += 1;
            VertexSlot(*degree - 1)
        }

        fn add_vertex(&mut self, vertex: DiagramVertex) -> VertexId {
            self.builder.add_vertex(vertex)
        }

        fn add_edge(&mut self, source: VertexId, target: VertexId, edge: DiagramEdge) -> EdgeId {
            let (source_slot, target_slot) = (self.slot(source), self.slot(target));
            self.builder
                .add_edge_with_slots(source, target, edge, source_slot, target_slot)
                .unwrap()
        }

        fn add_leg(
            &mut self,
            vertex: VertexId,
            flow: Flow,
            edge: DiagramEdge,
            leg: ExternalLeg,
        ) -> EdgeId {
            let slot = self.slot(vertex);
            self.builder
                .add_generation_external(vertex, flow, edge, slot, leg)
                .unwrap()
        }
    }

    fn diagram_with_atoms(
        model: &Arc<Model>,
        name: &str,
        numerator: Atom,
        projector: Atom,
        internal_pdg: i64,
        external_pdg: i64,
    ) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(
            FeynmanDiagram::builder(Arc::clone(model), name)
                .numerator(feynkit_graph::NumeratorInterface::admit(numerator, None).unwrap())
                .projector(feynkit_graph::NumeratorInterface::admit(projector, None).unwrap()),
        );
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        builder.add_leg(
            left,
            Flow::Sink,
            DiagramEdge::new(particle(model, external_pdg), false),
            leg("in", 0, ExternalState::Incoming, 0),
        );
        builder.add_edge(left, right, inner_line(model, internal_pdg));
        builder.add_leg(
            right,
            Flow::Source,
            DiagramEdge::new(particle(model, external_pdg), false),
            leg("out", 1, ExternalState::Outgoing, 1),
        );
        builder.builder.build().unwrap()
    }

    fn routed_projector_diagram(
        model: &Arc<Model>,
        name: &str,
        internal_edges_first: bool,
    ) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let scalar = || DiagramEdge::new(particle(model, 25), false);
        let vector = || DiagramEdge::new(particle(model, 21), false);
        let add_internals = |builder: &mut FixtureBuilder| {
            let first = builder.add_edge(left, right, scalar());
            let second = builder.add_edge(left, right, scalar());
            if internal_edges_first { first } else { second }
        };
        let add_incoming = |builder: &mut FixtureBuilder| {
            builder.add_leg(
                left,
                Flow::Sink,
                vector(),
                leg("in", 0, ExternalState::Incoming, 0),
            )
        };
        let (incoming_edge, loop_edge) = if internal_edges_first {
            let loop_edge = add_internals(&mut builder);
            (add_incoming(&mut builder), loop_edge)
        } else {
            let incoming_edge = add_incoming(&mut builder);
            (incoming_edge, add_internals(&mut builder))
        };
        builder.add_leg(
            right,
            Flow::Source,
            vector(),
            leg("out", 1, ExternalState::Outgoing, 1),
        );
        let builder = builder.builder;
        let endpoint = symbols::hedge_index().call((
            (2 * incoming_edge.0 + 1) as i64,
            if internal_edges_first { 2_i64 } else { 1_i64 },
        ));
        let index = Minkowski {}.new_rep(4).to_symbolic([endpoint]);
        let numerator = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(loop_edge.0 as i64)
            .add_arg(index.clone())
            .finish();
        let projector = FunctionBuilder::new(feynkit_graph::symbols::epsilon())
            .add_arg(incoming_edge.0 as i64)
            .add_arg(index)
            .finish();
        let diagram = builder
            .numerator(feynkit_graph::NumeratorInterface::admit(numerator, None).unwrap())
            .projector(feynkit_graph::NumeratorInterface::admit(projector, None).unwrap())
            .build()
            .unwrap();
        let AtomView::Fun(momentum) = diagram.numerator().unwrap().expression().as_view() else {
            panic!("the fixture numerator is one edge momentum");
        };
        let loop_edge = EdgeId(usize::try_from(momentum.iter().next().unwrap()).unwrap());
        let diagram = diagram.with_loop_momentum_edges(&[loop_edge]).unwrap();
        assert_eq!(diagram.loop_momentum_basis().loop_edges, vec![loop_edge]);
        diagram
    }

    /// A bubble whose numerator is its loop momentum, routed through the
    /// `loop_pdg` propagator, while the `tree_pdg` propagator closes the loop.
    fn mass_routed_bubble(
        model: &Arc<Model>,
        name: &str,
        loop_pdg: i64,
        tree_pdg: i64,
    ) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let vector = || DiagramEdge::new(particle(model, 21), false);
        let incoming = builder.add_leg(
            left,
            Flow::Sink,
            vector(),
            leg("in", 0, ExternalState::Incoming, 0),
        );
        let loop_edge = builder.add_edge(
            left,
            right,
            DiagramEdge::new(particle(model, loop_pdg), false),
        );
        builder.add_edge(
            left,
            right,
            DiagramEdge::new(particle(model, tree_pdg), false),
        );
        builder.add_leg(
            right,
            Flow::Source,
            vector(),
            leg("out", 1, ExternalState::Outgoing, 1),
        );
        let endpoint = feynkit_graph::symbols::hedge_index().call(((2 * incoming.0 + 1) as i64, 1));
        let index = Minkowski {}.new_rep(4).to_symbolic([endpoint]);
        let numerator = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(loop_edge.0 as i64)
            .add_arg(index.clone())
            .finish();
        let projector = FunctionBuilder::new(feynkit_graph::symbols::epsilon())
            .add_arg(incoming.0 as i64)
            .add_arg(index)
            .finish();
        let diagram = builder
            .builder
            .numerator(feynkit_graph::NumeratorInterface::admit(numerator, None).unwrap())
            .projector(feynkit_graph::NumeratorInterface::admit(projector, None).unwrap())
            .build()
            .unwrap();
        let AtomView::Fun(momentum) = diagram.numerator().unwrap().expression().as_view() else {
            panic!("the fixture numerator is one edge momentum");
        };
        let loop_edge = EdgeId(usize::try_from(momentum.iter().next().unwrap()).unwrap());
        diagram.with_loop_momentum_edges(&[loop_edge]).unwrap()
    }

    /// A vacuum sunset of one M and two N propagators whose numerator is the square of
    /// the M momentum. The loop momenta run through the M and one N propagator, or through
    /// both N propagators, so the two frames route different propagators through k_0.
    fn mass_routed_sunset(model: &Arc<Model>, name: &str, loop_through_m: bool) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let m_edge = builder.add_edge(left, right, DiagramEdge::new(particle(model, 25), false));
        builder.add_edge(left, right, DiagramEdge::new(particle(model, 45), false));
        builder.add_edge(left, right, DiagramEdge::new(particle(model, 45), false));
        let index = Minkowski {}
            .new_rep(4)
            .to_symbolic([feynkit_graph::symbols::hedge_index().call((0_i64, 1_i64))]);
        let momentum = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(m_edge.0 as i64)
            .add_arg(index)
            .finish();
        let diagram = builder
            .builder
            .numerator(
                feynkit_graph::NumeratorInterface::admit(&momentum * &momentum, None).unwrap(),
            )
            .build()
            .unwrap();
        let m_particle = particle(model, 25);
        let (m, n): (Vec<_>, Vec<_>) = diagram
            .edges()
            .map(|(id, _, edge)| (id, edge.particle))
            .partition(|&(_, particle)| particle == m_particle);
        let loop_edges = if loop_through_m {
            [m[0].0, n[0].0]
        } else {
            [n[0].0, n[1].0]
        };
        diagram.with_loop_momentum_edges(&loop_edges).unwrap()
    }

    /// A vacuum bubble of an M line of species `m_pdg` and an N line, with numerator `Q_M^2`
    /// and the loop momentum through the M line.
    fn species_bubble(model: &Arc<Model>, name: &str, m_pdg: i64) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let m_edge = builder.add_edge(left, right, DiagramEdge::new(particle(model, m_pdg), false));
        builder.add_edge(left, right, DiagramEdge::new(particle(model, 45), false));
        let index = Minkowski {}
            .new_rep(4)
            .to_symbolic([feynkit_graph::symbols::hedge_index().call((0_i64, 1_i64))]);
        let momentum = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(m_edge.0 as i64)
            .add_arg(index)
            .finish();
        let diagram = builder
            .builder
            .numerator(
                feynkit_graph::NumeratorInterface::admit(&momentum * &momentum, None).unwrap(),
            )
            .build()
            .unwrap();
        let m_edge = diagram
            .edges()
            .find(|(_, _, edge)| edge.particle == particle(model, m_pdg))
            .unwrap()
            .0;
        diagram.with_loop_momentum_edges(&[m_edge]).unwrap()
    }

    /// An amplitude bubble of two lines of mass M between two vector legs, with numerator
    /// `(Q_1 - Q_2) . e`: with the loop momentum on the first line it is `(2k - p) . e`.
    fn odd_bubble(model: &Arc<Model>, name: &str, lines: [i64; 2]) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let vector = || DiagramEdge::new(particle(model, 21), false);
        let incoming = builder.add_leg(
            left,
            Flow::Sink,
            vector(),
            leg("in", 0, ExternalState::Incoming, 0),
        );
        let [first, second] =
            lines.map(|pdg| builder.add_edge(left, right, inner_line(model, pdg)));
        builder.add_leg(
            right,
            Flow::Source,
            vector(),
            leg("out", 1, ExternalState::Outgoing, 1),
        );
        let endpoint = feynkit_graph::symbols::hedge_index().call(((2 * incoming.0 + 1) as i64, 1));
        let index = Minkowski {}.new_rep(4).to_symbolic([endpoint]);
        let momentum = |edge: EdgeId| {
            FunctionBuilder::new(kinematics_symbols::momentum())
                .add_arg(edge.0 as i64)
                .add_arg(index.clone())
                .finish()
        };
        let projector = FunctionBuilder::new(feynkit_graph::symbols::epsilon())
            .add_arg(incoming.0 as i64)
            .add_arg(index.clone())
            .finish();
        let diagram = builder
            .builder
            .numerator(
                feynkit_graph::NumeratorInterface::admit(momentum(first) - momentum(second), None)
                    .unwrap(),
            )
            .projector(feynkit_graph::NumeratorInterface::admit(projector, None).unwrap())
            .build()
            .unwrap();
        let loop_edge = diagram
            .edges()
            .find(|(_, _, edge)| {
                edge.external.is_none() && edge.particle == particle(model, lines[0])
            })
            .unwrap()
            .0;
        diagram.with_loop_momentum_edges(&[loop_edge]).unwrap()
    }

    #[test]
    fn groups_odd_under_a_self_relabelling_integrate_to_zero() {
        let model = Arc::new(model());
        // Exchanging the two lines of mass M, k -> p - k, maps the propagators onto themselves
        // and the numerator (2k - p) . e onto its negative, so the integral vanishes although
        // the numerator does not: the equal-mass scalar loop with one vector coupling.
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        for grouping in [
            Grouping::Identical(options.clone()),
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options.clone()),
        ] {
            let grouped = group_diagrams(
                vec![DiagramPair::Shared(odd_bubble(&model, "g0", [25, 35]))],
                &model,
                &grouping,
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.zero_numerator_count, 0);
            assert!(grouped.groups.is_empty());
        }
        // The numerator k.e of the same bubble is not odd under the exchange and is kept.
        let grouped = group_diagrams(
            vec![DiagramPair::Shared(mass_routed_bubble(
                &model, "g1", 25, 35,
            ))],
            &model,
            &Grouping::UpToScalar(options),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
    }

    /// A vacuum bubble of two lines in opposite directions, so both carry the loop momentum k,
    /// with the numerator `Q(first, cind(0)) = k^0`.
    fn reversed_vacuum_bubble(model: &Arc<Model>, name: &str, lines: [i64; 2]) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let first = builder.add_edge(left, right, inner_line(model, lines[0]));
        builder.add_edge(right, left, inner_line(model, lines[1]));
        let numerator = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(first.0 as i64)
            .add_arg(AIND_SYMBOLS.cind.call_args([0_i64]))
            .finish();
        let diagram = builder
            .builder
            .numerator(feynkit_graph::NumeratorInterface::admit(numerator, None).unwrap())
            .build()
            .unwrap();
        let loop_edge = diagram
            .edges()
            .find(|(_, _, edge)| edge.particle == particle(model, lines[0]))
            .unwrap()
            .0;
        diagram.with_loop_momentum_edges(&[loop_edge]).unwrap()
    }

    #[test]
    fn oriented_denominators_keep_the_sign_of_their_momentum() {
        // The same lines with a custom denominator: even in the momentum (a constant term), or
        // with a term linear in it, D(q) = q^2 - M^2 + M q, so that D(-q) != D(q).
        let propagators = |extra: &str| {
            ["phi", "chi"]
                .map(|particle| {
                    format!(
                        r#"{{"name":"{particle}_prop","particle":"{particle}","numerator":"1","denominator":"(UFO::{{}}::P(UFO::{{}}::idx(1,1)))^2+-1*UFO::{{}}::M^2+{extra}"}}"#
                    )
                })
                .join(",")
        };
        let even = Arc::new(model_with_propagators(&propagators(
            "UFO::{}::M*UFO::{}::N",
        )));
        let oriented = Arc::new(model_with_propagators(&propagators(
            "UFO::{}::M*UFO::{}::P(UFO::{}::idx(1,1))",
        )));
        let class = |model: &Model| PropagatorClass::of(model, particle(model, 25)).unwrap();
        assert!(matches!(class(&even), PropagatorClass::Denominator(..)));
        assert!(matches!(class(&oriented), PropagatorClass::Particle(_)));
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        // The inversion k -> -k reverses both momenta. Even propagators are mapped onto
        // themselves, the numerator k^0 is odd under it and the group integrates to zero; an
        // oriented propagator is not its own reversal, so the group is kept.
        for (model, kept) in [(even, 0), (oriented, 1)] {
            let bubble = reversed_vacuum_bubble(&model, "g0", [25, 35]);
            let own = RoutedPropagators::of(&bubble, &model, &options).unwrap();
            assert_eq!(own.relabellings_onto(&own).len(), 2 - kept);
            let grouped = group_diagrams(
                vec![DiagramPair::Shared(bubble)],
                &model,
                &Grouping::UpToSign(options.clone()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), kept);
        }
        // Two lines of `hm`, whose own entry is even. The physical graph can contain `hp` instead.
        let squared = "(P^2-M^2)^2";
        for (antiparticle, kept) in [(squared, 0), ("P^2-M^2+M*P", 1)] {
            let entries = [Some("P^2-M^2"), Some(squared), Some(antiparticle)];
            let model = model_with_charged_lines(["ZERO"; 3], entries);
            let bubble = reversed_vacuum_bubble(&model, "g0", [-37, -37]);
            let groups = sampled_groups(&model, vec![DiagramPair::Shared(bubble)]);
            assert_eq!(groups, kept, "{antiparticle}");
        }
    }

    #[test]
    fn vanishing_sample_pairs_are_no_evidence() {
        // A pair at which both numerators vanish
        // is consistent with every ratio, so it neither fixes nor confirms one.
        let names = BTreeSet::new();
        let samples = |values: &[&str]| {
            values
                .iter()
                .map(|value| SymbolicTensor::infer(test_atom(value)).unwrap())
                .map(EvaluatedSample::from)
                .collect::<Vec<_>>()
        };
        let evidence = |candidate: &[&str], master: &[&str], mode| {
            compare_samples(&samples(candidate), &samples(master), mode, &names).unwrap()
        };
        // The ratio 2 of the informative pairs, after a leading zero pair.
        assert_eq!(
            evidence(
                &["0", "2*x", "2*y"],
                &["0", "x", "y"],
                ComparisonMode::UpToScalar
            ),
            SampleEvidence::Ratio(Atom::num(2))
        );
        // One informative pair does not confirm a scalar ratio; it fixes a ratio of +-1.
        assert_eq!(
            evidence(&["0", "2*x"], &["0", "x"], ComparisonMode::UpToScalar),
            SampleEvidence::Undecided
        );
        assert_eq!(
            evidence(&["0", "-x"], &["0", "x"], ComparisonMode::UpToSign),
            SampleEvidence::Ratio(-Atom::one())
        );
        // Only zero pairs decide nothing, in every mode, and a leading zero pair does not refuse
        // a fixed ratio of -1.
        for mode in [
            ComparisonMode::Identical,
            ComparisonMode::UpToSign,
            ComparisonMode::UpToScalar,
        ] {
            let zeros = evidence(&["0", "0"], &["0", "0"], mode);
            assert_eq!(zeros, SampleEvidence::Undecided);
            assert!(!zeros.refuses(Some(&-Atom::one())));
            assert_eq!(zeros.into_ratio(), None);
        }
        // A one-sided zero is evidence against the pair.
        assert_eq!(
            evidence(&["0", "x"], &["x", "x"], ComparisonMode::UpToScalar),
            SampleEvidence::Rejected
        );
    }

    #[test]
    fn candidates_that_vanish_where_their_master_does_not_have_no_ratio() {
        // After the zero pair is skipped, the informative pairs
        // of a candidate that vanishes at every point agree on the quotient 0. Admission removes
        // every numerator that vanishes, so no candidate is zero times its master, and the
        // quotient 0 is evidence against the pair, on the sampled and on the exact path.
        let names = BTreeSet::new();
        let samples = |values: &[&str]| {
            values
                .iter()
                .map(|value| SymbolicTensor::infer(test_atom(value)).unwrap())
                .map(EvaluatedSample::from)
                .collect::<Vec<_>>()
        };
        for mode in [
            ComparisonMode::Identical,
            ComparisonMode::UpToSign,
            ComparisonMode::UpToScalar,
        ] {
            assert_eq!(
                compare_samples(
                    &samples(&["0", "0", "0"]),
                    &samples(&["0", "1", "2"]),
                    mode,
                    &names
                )
                .unwrap(),
                SampleEvidence::Rejected
            );
        }
        assert_eq!(
            compare_atoms(
                &Atom::Zero,
                &test_atom("M^2"),
                ComparisonMode::UpToScalar,
                &names
            )
            .unwrap(),
            None
        );
    }

    #[test]
    fn ratios_outside_the_canonical_domain_are_decided_by_value() {
        // A decimal coefficient keeps a quotient outside
        // the canonical domain, where it stays as computed, and a value of zero need not be
        // written 0. The value decides instead: a candidate worth zero against a nonzero master
        // has no ratio, nor has a nonzero candidate against a master worth zero. A nonzero
        // decimal ratio is still a ratio.
        let names = BTreeSet::from(["g".to_owned()]);
        let samples = |values: &[&str]| {
            values
                .iter()
                .map(|value| SymbolicTensor::infer(test_atom(value)).unwrap())
                .map(EvaluatedSample::from)
                .collect::<Vec<_>>()
        };
        let zero = "(1.5*(g+1)^2-1.5*g^2-3.0*g-1.5)";
        assert!(!test_atom(zero).is_zero());
        let zeros = [zero.to_owned(), format!("2*{zero}"), format!("3*{zero}")];
        let zeros = zeros.iter().map(String::as_str).collect::<Vec<_>>();
        let masters = ["g", "2*g", "3*g"];
        let written_differently = [
            "1.5*(g+1)^2-1.5*g^2-3.0*g-1.5",
            "2.5*(g+2)^2-2.5*g^2-10.0*g-10.0",
            "0.5*(g+3)^2-0.5*g^2-3.0*g-4.5",
        ];
        for (candidate, master) in [
            (&zeros[..], &masters[..]),
            (&masters[..], &zeros[..]),
            (&written_differently[..], &masters[..]),
        ] {
            assert_eq!(
                compare_samples(
                    &samples(candidate),
                    &samples(master),
                    ComparisonMode::UpToScalar,
                    &names
                )
                .unwrap(),
                SampleEvidence::Rejected,
                "{candidate:?} against {master:?}"
            );
        }
        // The exact quotients, also over a master worth zero in the canonical domain.
        for (candidate, master) in [(zero, "g"), ("g", zero), ("g", "(g+1)^2-g^2-2*g-1")] {
            assert_eq!(
                compare_atoms(
                    &test_atom(candidate),
                    &test_atom(master),
                    ComparisonMode::UpToScalar,
                    &names
                )
                .unwrap(),
                None,
                "{candidate} against {master}"
            );
        }
        assert!(matches!(
            compare_samples(
                &samples(&["1.5*g^2", "3.0*g^2", "4.5*g^2"]),
                &samples(&masters),
                ComparisonMode::UpToScalar,
                &names
            )
            .unwrap(),
            SampleEvidence::Ratio(_)
        ));
        // A nonzero decimal ratio written as an unexpanded sum, 3g + 1.5, is shown nonzero only at
        // a sample of its stored values.
        assert!(
            compare_atoms(
                &test_atom("(1.5*(g+1)^2-1.5*g^2)*g"),
                &test_atom("g"),
                ComparisonMode::UpToScalar,
                &names
            )
            .unwrap()
            .is_some()
        );
    }

    #[test]
    fn lazy_samples_read_only_the_samples_that_decide_a_comparison() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        assert_eq!(options.number_of_numerical_samples, 5);
        let names = scalar_names(&model);
        let odd = odd_bubble(&model, "g0", [25, 35]);
        let even = mass_routed_bubble(&model, "g1", 25, 35);
        // The projected numerator in loop momenta, as grouping prepares it for sampling.
        let source = |diagram: &FeynmanDiagram| {
            let projected = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            super::normalize_momentum_routing(diagram, &projected).unwrap()
        };
        let samples = |diagram: &FeynmanDiagram| {
            numerical_tensor_samples(&source(diagram), diagram, &options).unwrap()
        };
        let (odd_samples, even_samples) = (samples(&odd), samples(&even));
        let error = |error| GroupingError::NumeratorComparison {
            candidate: None,
            master: None,
            source: Box::new(error),
        };
        for (mode, deciding) in [
            (ComparisonMode::Identical, 1),
            (ComparisonMode::UpToSign, 1),
            (ComparisonMode::UpToScalar, 2),
        ] {
            // The numerators (2k - p).e and k.e are not proportional: the deciding samples
            // reject the master, as all samples do, without evaluating the others.
            let odd_source = source(&odd);
            let mut lazy = LazySamples::new(&odd_source, &odd, &options);
            assert_eq!(
                lazy.compare(&even_samples, mode, None, &names, error)
                    .unwrap(),
                None
            );
            assert_eq!(
                compare_samples(&odd_samples, &even_samples, mode, &names).unwrap(),
                SampleEvidence::Rejected
            );
            assert_eq!(lazy.evaluated.len(), deciding);
            // A master they accept is confirmed at every sample.
            assert_eq!(
                lazy.compare(&odd_samples, mode, None, &names, error)
                    .unwrap(),
                Some(Atom::one())
            );
            assert_eq!(lazy.evaluated.len(), 5);
        }
        // A first ratio other than the one the caller accepts is not confirmed further.
        let odd_source = source(&odd);
        let mut lazy = LazySamples::new(&odd_source, &odd, &options);
        assert_eq!(
            lazy.compare(
                &odd_samples,
                ComparisonMode::UpToSign,
                Some(&-Atom::one()),
                &names,
                error
            )
            .unwrap(),
            None
        );
        assert_eq!(lazy.evaluated.len(), 1);
    }

    /// A bubble of a phi and a chi line whose numerator is `head(e, x)` on the phi line `e`,
    /// which carries the loop momentum, contracted with the incoming polarization. The phi
    /// line is inserted first or second, so its edge label differs between the variants.
    fn spatial_bubble(
        model: &Arc<Model>,
        name: &str,
        head: Symbol,
        phi_first: bool,
    ) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let vector = || DiagramEdge::new(particle(model, 21), false);
        let incoming = builder.add_leg(
            left,
            Flow::Sink,
            vector(),
            leg("in", 0, ExternalState::Incoming, 0),
        );
        builder.add_leg(
            right,
            Flow::Source,
            vector(),
            leg("out", 1, ExternalState::Outgoing, 1),
        );
        let mut line =
            |pdg| builder.add_edge(left, right, DiagramEdge::new(particle(model, pdg), false));
        let phi = if phi_first {
            let phi = line(25);
            line(35);
            phi
        } else {
            line(35);
            line(25)
        };
        let endpoint = feynkit_graph::symbols::hedge_index().call(((2 * incoming.0 + 1) as i64, 1));
        let index = Minkowski {}.new_rep(4).to_symbolic([endpoint]);
        let numerator = FunctionBuilder::new(head)
            .add_arg(phi.0 as i64)
            .add_arg(index.clone())
            .finish();
        let projector = FunctionBuilder::new(feynkit_graph::symbols::epsilon())
            .add_arg(incoming.0 as i64)
            .add_arg(index)
            .finish();
        let admit = |atom| feynkit_graph::NumeratorInterface::admit(atom, None).unwrap();
        let diagram = builder
            .builder
            .numerator(admit(numerator))
            .projector(admit(projector))
            .build()
            .unwrap();
        // Building lists the legs first, so it keeps the labels that the numerator names.
        let built = diagram
            .edges()
            .find(|(_, _, edge)| edge.external.is_none() && edge.particle == particle(model, 25))
            .unwrap()
            .0;
        assert_eq!(built, phi);
        diagram.with_loop_momentum_edges(&[phi]).unwrap()
    }

    #[test]
    fn spatial_momenta_are_routed_like_edge_momenta() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        // GammaLoop owns the spatial momentum, a rank-one tensor; name it as GammaLoop does.
        let spatial = symbol!(
            SPATIAL_MOMENTUM,
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        let group = |diagrams: Vec<FeynmanDiagram>| {
            group_diagrams(
                diagrams.into_iter().map(DiagramPair::Shared).collect(),
                &model,
                &Grouping::Identical(options.clone()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        };
        // The loop line carries the same routed momentum k in both variants, so q and its
        // spatial part are each the same numerator whatever the line's label.
        for head in [kinematics_symbols::momentum(), spatial] {
            let variants = [false, true].map(|phi_first| {
                spatial_bubble(
                    &model,
                    &format!("g{}", u8::from(phi_first)),
                    head,
                    phi_first,
                )
            });
            assert_ne!(
                variants[0].loop_momentum_basis().loop_edges,
                variants[1].loop_momentum_basis().loop_edges
            );
            let grouped = group(variants.to_vec());
            assert_eq!(grouped.groups.len(), 1, "{head}");
            assert_eq!(grouped.groups[0].members.len(), 2, "{head}");
        }
        // The spatial part is not the momentum itself.
        let grouped = group(vec![
            spatial_bubble(&model, "g0", kinematics_symbols::momentum(), false),
            spatial_bubble(&model, "g1", spatial, true),
        ]);
        assert_eq!(grouped.groups.len(), 2);
        // Routing leaves no spatial momentum behind: its edge label is resolved.
        let diagram = spatial_bubble(&model, "g2", spatial, true);
        let projected = diagram
            .numerator()
            .unwrap()
            .try_mul(diagram.projector())
            .unwrap();
        let routed = super::normalize_momentum_routing(&diagram, &projected).unwrap();
        assert!(!routed.expression().contains_symbol(spatial));
        assert!(routed.expression().contains_symbol(time_direction()));
    }

    #[test]
    fn uncut_topologies_of_equal_denominators_share_a_bucket() {
        let model = Arc::new(model());
        // A vector and a scalar M line in otherwise equal bubbles: the (mass, spin) topologies
        // differ, the denominators (k^2-M^2)(k^2-N^2) and the numerator k^2 do not.
        let vector = species_bubble(&model, "g0", 21);
        let scalar = species_bubble(&model, "g1", 25);
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        assert_eq!(
            canonical_topology(&vector, &model, &options, false)
                .unwrap()
                .key,
            canonical_topology(&scalar, &model, &options, false)
                .unwrap()
                .key
        );
        for grouping in [
            Grouping::Identical(options.clone()),
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options.clone()),
        ] {
            let grouped = group_diagrams(
                vec![vector.clone(), scalar.clone()]
                    .into_iter()
                    .map(DiagramPair::Shared)
                    .collect(),
                &model,
                &grouping,
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(grouped.groups[0].members[1].ratio, Atom::one());
        }
        // Exact particle grouping keeps the species apart, and so does a medium, whose line
        // weights depend on more than the denominator.
        let exact = GraphGroupingOptions {
            differentiate_particle_masses_only: false,
            ..options.clone()
        };
        let medium = GraphGroupingOptions {
            identify_equal_denominators: false,
            ..options
        };
        for separated in [exact, medium.clone()] {
            assert_ne!(
                canonical_topology(&vector, &model, &separated, false)
                    .unwrap()
                    .key,
                canonical_topology(&scalar, &model, &separated, false)
                    .unwrap()
                    .key
            );
        }
        let grouped = group_diagrams(
            vec![vector, scalar]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::UpToScalar(medium),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
    }

    /// A sewn line `v0 - v1 - v2` closed by the initial-state edge `v0 -> v2`, with edges
    /// `[initial, v0-v1, v1-v2]`, before any cut is installed.
    fn cut_line(model: &Arc<Model>) -> (feynkit_graph::FeynmanDiagramBuilder, Vec<VertexId>) {
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "cut-line");
        let vertices = (0..3)
            .map(|index| {
                builder.add_vertex(DiagramVertex {
                    name: format!("interaction{index}"),
                    interaction: None,
                    numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
                })
            })
            .collect::<Vec<_>>();
        let mut external = DiagramEdge::new(particle(model, 25), false);
        external.external = Some(ExternalLeg {
            name: "incoming".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        builder
            .add_edge(vertices[0], vertices[2], external)
            .unwrap();
        for pair in vertices.windows(2) {
            builder
                .add_edge(
                    pair[0],
                    pair[1],
                    DiagramEdge::new(particle(model, 25), false),
                )
                .unwrap();
        }
        (builder, vertices)
    }

    /// The sewn line selected only by a spectator cut crossing `crossed`.
    fn spectator_diagram(model: &Arc<Model>, crossed: usize) -> FeynmanDiagram {
        let (builder, _) = cut_line(model);
        let diagram = builder
            .spectator_cuts(vec![DiagramSpectatorCut {
                cut: vec![DiagramHalfEdge {
                    edge: EdgeId(crossed),
                    endpoint: DiagramEndpoint::Target,
                }],
                left_spectators: vec![0],
                right_spectators: Vec::new(),
            }])
            .build()
            .unwrap();
        diagram.validate().unwrap();
        diagram
    }

    fn cut_diagram(model: &Arc<Model>, mirrored: bool) -> FeynmanDiagram {
        let (builder, vertices) = cut_line(model);
        let diagram = builder.build().unwrap();
        // The global transformation exchanges both physical sides at once;
        // the two distinct cuts cross the first or second internal propagator.
        let selected = if mirrored {
            &vertices[1..]
        } else {
            &vertices[2..]
        };
        let (left, right): (Vec<_>, Vec<_>) = diagram.half_edges().partition(|half_edge| {
            let node = diagram
                .underlying()
                .node_id(diagram.half_edge_id(*half_edge).unwrap());
            selected.contains(&VertexId(node.0))
        });
        let diagram = diagram.with_cut_partitions(vec![(left, right)]).unwrap();
        diagram.validate().unwrap();
        diagram
    }

    /// An edge end of the partitioned fixtures: a vertex or the far end of a generated leg.
    #[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
    enum End {
        Vertex(VertexId),
        Incoming,
        Outgoing,
    }

    /// The topology shared by the partitioned fixtures: generation legs `in` and `out`,
    /// parallel `left - right` edges and a `marker` leaf, with optionally permuted IDs and a
    /// global left/right swap of the legs. It returns the builder, every edge with its ends,
    /// and the ends `[left, right, marker]`.
    #[allow(clippy::type_complexity)]
    fn partitioned_topology(
        model: &Arc<Model>,
        name: &str,
        permuted_ids: bool,
        global_left_right_swap: bool,
    ) -> (
        feynkit_graph::FeynmanDiagramBuilder,
        Vec<(EdgeId, End, End)>,
        [End; 3],
    ) {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let internal = |name: &str| DiagramVertex {
            name: name.to_owned(),
            interaction: None,

            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
        };
        let (left, right, marker) = if permuted_ids {
            let marker = builder.add_vertex(internal("marker"));
            let right = builder.add_vertex(internal("right"));
            let left = builder.add_vertex(internal("left"));
            (left, right, marker)
        } else {
            let left = builder.add_vertex(internal("left"));
            let right = builder.add_vertex(internal("right"));
            let marker = builder.add_vertex(internal("marker"));
            (left, right, marker)
        };
        let (source_side, target_side) = if global_left_right_swap {
            (right, left)
        } else {
            (left, right)
        };
        let scalar = || DiagramEdge::new(particle(model, 25), false);
        let mut edges = Vec::new();
        let mut add_edge = |source, target| {
            let edge = match (source, target) {
                (End::Vertex(source), End::Vertex(target)) => {
                    builder.add_edge(source, target, scalar())
                }
                (End::Incoming, End::Vertex(target)) => builder.add_leg(
                    target,
                    Flow::Sink,
                    scalar(),
                    leg("in", 0, ExternalState::Incoming, 0),
                ),
                (End::Vertex(source), End::Outgoing) => builder.add_leg(
                    source,
                    Flow::Source,
                    scalar(),
                    leg("out", 1, ExternalState::Outgoing, 0),
                ),
                _ => unreachable!("legs end at a vertex"),
            };
            edges.push((edge, source, target));
        };
        let [left, right, marker, source_side, target_side] =
            [left, right, marker, source_side, target_side].map(End::Vertex);
        if permuted_ids {
            add_edge(left, marker);
            add_edge(target_side, End::Outgoing);
            add_edge(left, right);
            add_edge(End::Incoming, source_side);
            add_edge(left, right);
        } else {
            add_edge(End::Incoming, source_side);
            add_edge(left, right);
            add_edge(left, right);
            add_edge(left, marker);
            add_edge(target_side, End::Outgoing);
        }
        (builder.builder, edges, [left, right, marker])
    }

    fn partitioned_diagram(
        model: &Arc<Model>,
        name: &str,
        permuted_ids: bool,
        global_left_right_swap: bool,
    ) -> FeynmanDiagram {
        let (builder, edges, [left, right, marker]) =
            partitioned_topology(model, name, permuted_ids, global_left_right_swap);
        let left_vertices = if global_left_right_swap {
            BTreeSet::from([End::Incoming, right])
        } else {
            BTreeSet::from([End::Incoming, left, marker])
        };
        let mut left_half_edges = Vec::new();
        let mut right_half_edges = Vec::new();
        let mut crossing = Vec::new();
        for (edge, source, target) in edges {
            let source_half = DiagramHalfEdge {
                edge,
                endpoint: DiagramEndpoint::Source,
            };
            let target_half = DiagramHalfEdge {
                edge,
                endpoint: DiagramEndpoint::Target,
            };
            let source_is_left = left_vertices.contains(&source);
            let target_is_left = left_vertices.contains(&target);
            if source_is_left {
                left_half_edges.push(source_half);
            } else {
                right_half_edges.push(source_half);
            }
            if target_is_left {
                left_half_edges.push(target_half);
            } else {
                right_half_edges.push(target_half);
            }
            if source_is_left != target_is_left {
                crossing.push(if source_is_left {
                    source_half
                } else {
                    target_half
                });
            }
        }
        let side = |half_edges| DiagramCutSide {
            half_edges,
            coupling_orders: BTreeMap::new(),
            loop_count: 0,
        };
        let cut = DiagramCut {
            cut: crossing.clone(),
            left: side(left_half_edges.clone()),
            right: side(right_half_edges.clone()),
        };
        let diagram = builder.cuts(vec![cut]).build().unwrap();
        let partitions = diagram
            .cuts()
            .iter()
            .map(|cut| (cut.left.half_edges.clone(), cut.right.half_edges.clone()))
            .collect();
        let diagram = diagram
            .with_topology_threshold_partitions(partitions)
            .unwrap();
        diagram.validate().unwrap();
        diagram
    }

    /// The partitioned topology selected only by a spectator cut that crosses both parallel
    /// `left - right` edges at the incoming attachment and names the sewn connection on both
    /// sides.
    fn spectator_partitioned_diagram(
        model: &Arc<Model>,
        name: &str,
        permuted_ids: bool,
        global_left_right_swap: bool,
    ) -> FeynmanDiagram {
        let (builder, edges, [left, right, _]) =
            partitioned_topology(model, name, permuted_ids, global_left_right_swap);
        let incoming_attachment = if global_left_right_swap { right } else { left };
        let cut = edges
            .iter()
            .filter(|(_, source, target)| {
                (*source, *target) == (left, right) || (*source, *target) == (right, left)
            })
            .map(|&(edge, source, _)| DiagramHalfEdge {
                edge,
                endpoint: if source == incoming_attachment {
                    DiagramEndpoint::Source
                } else {
                    DiagramEndpoint::Target
                },
            })
            .collect();
        let diagram = builder
            .spectator_cuts(vec![DiagramSpectatorCut {
                cut,
                left_spectators: vec![0],
                right_spectators: vec![0],
            }])
            .build()
            .unwrap();
        diagram.validate().unwrap();
        diagram
    }

    #[derive(Clone, Copy)]
    enum LeftRightAttachment {
        Identity,
        GlobalSwap,
        PartialSwap,
    }

    fn left_right_diagram(model: &Arc<Model>, attachment: LeftRightAttachment) -> FeynmanDiagram {
        let mut builder =
            FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), "left-right"));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let marker = builder.add_vertex(DiagramVertex::interaction("marker", interaction));
        let targets = match attachment {
            LeftRightAttachment::Identity => [left, left, right, right],
            LeftRightAttachment::GlobalSwap => [right, right, left, left],
            LeftRightAttachment::PartialSwap => [right, left, left, right],
        };
        let legs = [
            ("in0", 0, ExternalState::Incoming, 0),
            ("in1", 1, ExternalState::Incoming, 1),
            ("out0", 2, ExternalState::Outgoing, 0),
            ("out1", 3, ExternalState::Outgoing, 1),
        ];
        for ((name, index, state, connection), vertex) in legs.into_iter().zip(targets) {
            let flow = match state {
                ExternalState::Incoming => Flow::Sink,
                ExternalState::Outgoing => Flow::Source,
            };
            builder.add_leg(
                vertex,
                flow,
                DiagramEdge::new(particle(model, 25), false),
                leg(name, index, state, connection),
            );
        }
        builder.add_edge(left, right, DiagramEdge::new(particle(model, 25), false));
        builder.add_edge(left, marker, DiagramEdge::new(particle(model, 25), false));
        builder.builder.build().unwrap()
    }

    fn exact_options() -> GraphGroupingOptions {
        GraphGroupingOptions {
            check_canonical_numerator: true,
            ..GraphGroupingOptions::default()
        }
    }

    #[test]
    fn canonical_grouping_ignores_numeric_content_placement_in_chiral_cycles() {
        let model = Arc::new(model());
        let bridge_x = spenso::tensor_symbol!("feynkit_grouping_test::chiral_bridge_x");
        let bridge_y = spenso::tensor_symbol!("feynkit_grouping_test::chiral_bridge_y");
        let different_bridge = spenso::tensor_symbol!("feynkit_grouping_test::different_bridge");
        let spectator = test_atom("(M+N)^7");
        let closed_cycle = |indices: [usize; 7], scaled_left: bool, bridge| {
            let [a, b, c, d, x, y, mu] = indices;
            let spinor = |index: usize| Bispinor {}.to_symbolic([Atom::num(4), Atom::num(index)]);
            let lorentz = Minkowski {}.to_symbolic([Atom::num(4), Atom::num(mu)]);
            let vector = |left, right| function!(AGS.gamma, spinor(left), spinor(right), &lorentz);
            let axial = |left, right, internal| {
                vector(left, internal) * function!(AGS.gamma5, spinor(internal), spinor(right))
            };
            let scales = if scaled_left { [3, 1] } else { [1, 3] };
            // Put the number inside one chiral sum. Equality follows by moving a
            // scalar across a product, without distributing either matrix sum.
            let left = scales[0] * test_atom("M") * vector(a, b)
                + scales[0] * test_atom("N") * axial(a, b, x);
            let right = scales[1] * test_atom("M") * vector(c, d)
                + scales[1] * test_atom("N") * axial(c, d, y);
            left * right
                * function!(bridge, spinor(b), spinor(c))
                * function!(bridge_y, spinor(d), spinor(a))
                * &spectator
        };
        let grouping = Grouping::UpToScalar(GraphGroupingOptions {
            number_of_numerical_samples: 0,
            fully_numerical_substitution: true,
            ..exact_options()
        });
        for indices in [
            [701, 703, 702, 707, 704, 706, 705],
            [19, 13, 17, 11, 23, 29, 31],
        ] {
            for reversed in [false, true] {
                let mut sources: [Atom; 2] = [
                    closed_cycle([101, 102, 103, 104, 105, 106, 107], true, bridge_x),
                    closed_cycle(indices, false, bridge_x),
                ];
                if reversed {
                    sources.reverse();
                }
                let diagrams = sources
                    .iter()
                    .enumerate()
                    .map(|(index, source)| {
                        diagram_with_atoms(
                            &model,
                            &format!("cycle{index}"),
                            source.clone(),
                            Atom::one(),
                            25,
                            25,
                        )
                        .with_overall_factor(Atom::num(-1))
                    })
                    .map(DiagramPair::Shared)
                    .collect();
                let grouped = group_diagrams(
                    diagrams,
                    &model,
                    &grouping,
                    false,
                    &Run::default().threads(1),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap();
                assert_eq!(
                    grouped.groups.len(),
                    1,
                    "indices={indices:?}, reversed={reversed}"
                );
                assert_eq!(grouped.groups[0].members.len(), 2);
                assert_eq!(grouped.groups[0].members[1].ratio, Atom::one());
                assert_eq!(grouped.diagrams.len(), 1);
                assert_eq!(
                    grouped.diagrams[0].numerator().unwrap().expression(),
                    &sources[0]
                );
                assert!(
                    grouped.diagrams[0]
                        .numerator()
                        .unwrap()
                        .expression()
                        .contains(&spectator)
                );
                assert_eq!(
                    expressions::evaluate_overall_factor(
                        grouped.diagrams[0].overall_factor().as_view()
                    ),
                    Atom::num(-2),
                );
            }
        }

        // A distinct matrix factor is not an overall scalar rescaling.
        let grouped = group_diagrams(
            [bridge_x, different_bridge]
                .into_iter()
                .enumerate()
                .map(|(index, bridge)| {
                    diagram_with_atoms(
                        &model,
                        &format!("control{index}"),
                        closed_cycle([41, 42, 43, 44, 45, 46, 47], index == 0, bridge),
                        Atom::one(),
                        25,
                        25,
                    )
                })
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &grouping,
            false,
            &Run::default().threads(1),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
    }

    #[test]
    fn invariant_ratios_are_scalar_without_exposing_representation_metadata() {
        let coefficient = idenso::color_cas!(2, idenso::coad!(8))
            * idenso::color_cas!(2, cof!(3)).pow(-2)
            * color_idx!(2, cof!(3));
        let scalars = BTreeSet::new();
        assert!(expression_is_scalar(&coefficient, &scalars));
        let tensor = test_atom("spenso::g(spenso::coad(8,a),spenso::coad(8,b))");
        assert!(!expression_is_scalar(&(coefficient * tensor), &scalars));
    }

    #[test]
    fn numeric_grouping_contracts_the_shared_charge_conjugation_matrix() {
        let _ = AGS.charge_conjugation;
        let model = Arc::new(model());
        let diagram = diagram(&model, "charge_conjugation", "1", 25, 25);
        let options = GraphGroupingOptions::default();
        for (expression, expected) in [
            (
                "spenso::charge_conjugation(spenso::bis(4,1),spenso::bis(4,2))*spenso::charge_conjugation(spenso::bis(4,2),spenso::bis(4,1))",
                -4,
            ),
            (
                "spenso::charge_conjugation(spenso::bis(4,1),spenso::bis(4,2))^2",
                4,
            ),
        ] {
            assert_eq!(
                evaluate_tensor_sample(&test_atom(expression), &diagram, &options, 0).unwrap(),
                Atom::num(expected),
            );
        }
    }

    #[test]
    fn sampled_lorentz_components_keep_open_color_and_zero_interfaces() {
        let model = Arc::new(model());
        let diagram = diagram(&model, "open-color-sample", "1", 25, 25);
        let options = GraphGroupingOptions::default();
        let color = feynkit_graph::NumeratorInterface::admit(
            test_atom("spenso::g(spenso::coad(8,a),spenso::coad(8,b))"),
            None,
        )
        .unwrap();
        let spin = feynkit_graph::NumeratorInterface::admit(test_atom(
            "spenso::charge_conjugation(spenso::bis(4,1),spenso::bis(4,2))*spenso::charge_conjugation(spenso::bis(4,2),spenso::bis(4,1))",
        ), None).unwrap();
        let source = color.try_mul(&spin).unwrap();
        let sampled = super::evaluate_tensor_sample(&source, &diagram, &options, 0).unwrap();
        assert_eq!(sampled.rank(), 2);
        assert_eq!(sampled.structure(), color.structure());
        assert_eq!(sampled.expression(), &(Atom::num(-4) * color.expression()));
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let sampled_zero = super::evaluate_tensor_sample(&zero, &diagram, &options, 0).unwrap();
        assert!(sampled_zero.is_zero());
        assert_eq!(sampled_zero.structure(), color.structure());
    }

    /// Samples have no value for a hatted index; canonical numerators compare it as written.
    /// A color index in a subspace has no value in either.
    #[test]
    fn split_indices_are_refused_by_samples_only() {
        let model = Arc::new(model());
        let hatted = Dimension::from(symbols::dimension())
            .slice(4, symbol!("split_indices_test::dim_hat"))
            .unwrap();
        let slot = Minkowski {}.new_rep(hatted).to_symbolic([Atom::num(1)]);
        let momentum = |edge: i64| kinematics_symbols::momentum().call((edge, slot.clone()));
        let split = momentum(0) * momentum(1);
        let group = |numerators: [&Atom; 2], samples| {
            let pairs = numerators.map(|numerator| {
                let diagram =
                    diagram_with_atoms(&model, "split", numerator.clone(), Atom::one(), 25, 25);
                DiagramPair::Shared(diagram)
            });
            let options = GraphGroupingOptions {
                check_canonical_numerator: true,
                number_of_numerical_samples: samples,
                ..GraphGroupingOptions::default()
            };
            group_diagrams(
                pairs.into(),
                &model,
                &Grouping::UpToSign(options),
                false,
                &Run::default().threads(1),
                false,
                DiagramLabels::default(),
            )
        };
        assert_eq!(group([&split; 2], 0).unwrap().groups.len(), 1);
        let Err(GenerationError::Grouping(GroupingError::Diagram(error))) = group([&split; 2], 1)
        else {
            panic!("a numerator with a hatted index must not be sampled");
        };
        assert!(matches!(*error, DiagramError::SplitIndices { .. }));
        // The dimensions n = 1 and 2 of two subspaces of the adjoint representation: their
        // color algebra would sum over all of it, so the two must not become one group. Nor must
        // their Casimir invariants: a subspace has none.
        for numerator in [
            "spenso::g(spenso::coad(SPACE,a),spenso::coad(SPACE,b))^2",
            "spenso::cas(2,spenso::coad(SPACE))",
        ] {
            let [one, two] = [1, 2].map(|n| {
                test_atom(&numerator.replace("SPACE", &format!("spenso::slice(8,0,{n})")))
            });
            let groups = group([&one, &two], 0).map(|outcome| outcome.groups.len());
            let refused = groups.unwrap_err().to_string();
            assert!(
                refused.contains("subspace of a color representation"),
                "{refused}"
            );
            // With samples, the search for split indices refuses the subspace first.
            assert!(matches!(
                group([&one, &two], 1),
                Err(GenerationError::Grouping(GroupingError::Diagram(_)))
            ));
        }
    }

    /// The stored numerators name the coupling, whose definition is a hatted scalar product.
    #[test]
    fn split_indices_in_couplings_are_refused_by_samples_only() {
        let momentum = "gammalooprs::Q(0,spenso::mink(spenso::slice(gammalooprs::dim,4,split_indices_test::dim_hat)))";
        let model = Arc::new(
            Model::from_json(&GROUPING_MODEL.replace(
                r#""expression":"1","orders""#,
                &format!(r#""expression":"spenso::dot({momentum},{momentum})","orders""#),
            ))
            .unwrap(),
        );
        let group = |samples| {
            let pairs = [(); 2].map(|()| {
                let coupling = Atom::var(symbol!("UFO::GC"));
                let diagram = diagram_with_atoms(&model, "split", coupling, Atom::one(), 25, 25);
                diagram
                    .refuse_split_indices("a test", None)
                    .expect("the coupling is a name");
                DiagramPair::Shared(diagram)
            });
            let options = GraphGroupingOptions {
                check_canonical_numerator: true,
                number_of_numerical_samples: samples,
                ..GraphGroupingOptions::default()
            };
            group_diagrams(
                pairs.into(),
                &model,
                &Grouping::UpToSign(options),
                false,
                &Run::default().threads(1),
                false,
                DiagramLabels::default(),
            )
        };
        assert_eq!(group(0).unwrap().groups.len(), 1);
        let Err(GenerationError::Grouping(GroupingError::Diagram(error))) = group(1) else {
            panic!("a coupling with a hatted scalar product must not be sampled");
        };
        assert!(matches!(
            *error,
            DiagramError::SplitIndices { diagram, place, step: SAMPLE_STEP }
                if diagram == "split" && place == "the expanded couplings"
        ));
    }

    #[test]
    fn tensor_samples_keep_symbolic_parameters_and_exact_component_values() {
        let _ = AGS.charge_conjugation;
        let model = Arc::new(model());
        let diagram = diagram(&model, "factored-sample", "1", 25, 25);
        let spectator = test_atom("(UFO::M+UFO::N)^30");
        let contracted = test_atom(
            "spenso::charge_conjugation(spenso::bis(4,1),spenso::bis(4,2))*spenso::charge_conjugation(spenso::bis(4,2),spenso::bis(4,1))",
        );
        let numerator = &spectator * contracted;
        let options = GraphGroupingOptions::default();
        assert_eq!(
            evaluate_tensor_sample(&numerator, &diagram, &options, 0).unwrap(),
            canonical_scalar::canonical_scalar(&(Atom::num(-4) * &spectator)).unwrap(),
        );
        let options = GraphGroupingOptions {
            fully_numerical_substitution: true,
            ..options
        };
        // Every sample substitutes its own parameter values.
        for sample in 0..options.number_of_numerical_samples {
            let m = complex_sample_value("model:UFO::M", options.numerical_sample_seed, sample);
            let n = complex_sample_value("model:UFO::N", options.numerical_sample_seed, sample);
            assert_eq!(
                evaluate_tensor_sample(&numerator, &diagram, &options, sample).unwrap(),
                Atom::num(-4) * (m + n).pow(30),
            );
        }
    }

    #[test]
    fn finite_sample_certificate_covers_the_degree_and_rejects_unsupported_domains() {
        let left = test_atom("(x+1)*(x+2)*(x+3)");
        let right = test_atom("6+x*(11+x*(6+x))");
        assert!(PreparedNumerator::finite_samples_equal(&left, &right));
        // Six coincident probes are insufficient for this nonzero degree-six
        // polynomial. A complete certificate must also test its seventh point.
        let vanishing_probes = test_atom("x*(x-1)*(x-2)*(x-3)*(x-4)*(x-5)");
        assert!(!PreparedNumerator::finite_samples_equal(
            &vanishing_probes,
            &Atom::Zero
        ));
        assert!(!PreparedNumerator::finite_samples_equal(
            &test_atom("(x+y)^1000"),
            &Atom::Zero
        ));
        for unsupported in ["sin(x)", "(x+1)^(-1)", "(x+1)^(1/2)", "1.25`20*x"] {
            assert!(PreparedNumerator::sample_degrees(test_atom(unsupported).as_view()).is_none());
        }
        assert_eq!(left, test_atom("(x+1)*(x+2)*(x+3)"));
    }

    #[test]
    fn massive_closed_loop_flow_reversal_preserves_the_complete_nlo_inventory() {
        // The physical e+e- -> ttH NLO command's native process/options, without
        // application state. Main combines the 30 nonzero flow assignments into
        // 16 masters, including both closed-top-loop orientations in one master.
        let input: serde_json::Value =
            serde_json::from_str(include_str!("../tests/fixtures/tt_higgs_nlo_grouping.json"))
                .unwrap();
        let process: crate::Process = serde_json::from_value(input["process"].clone()).unwrap();
        let model =
            Model::from_json(include_str!("../tests/fixtures/tt_higgs_nlo_model.json")).unwrap();
        let run = Run::default().threads(1);
        let result = process
            .cross_section(crate::Loops::forward(3..=3))
            .with_orders(
                crate::Orders::new()
                    .exact("QCD", 2)
                    .exact("QED", 6)
                    .perturbative("QCD", 1),
            )
            .with_restrict(crate::Restrict::new().exclude_particles([
                1_i64, 2, 3, 4, 5, 12, 13, 14, 15, 16, 23, 24, 250, 251, 9000001, 9000002, 9000003,
                9000004,
            ]))
            .with_topology(
                crate::TopologyRules::new()
                    .with_self_energies(crate::Veto::all())
                    .with_snails(crate::Veto::massless())
                    .with_tadpoles(crate::Veto::all()),
            )
            .with_cuts(crate::Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
            .generate(Arc::new(model), &run)
            .unwrap()
            .build(
                &crate::NumeratorOptions::default().with_naming(crate::Naming::prefix("GL")),
                &run,
            )
            .unwrap()
            .group(&Grouping::UpToScalar(GraphGroupingOptions::default()), &run)
            .unwrap();
        assert!(result.report().completed);
        assert_eq!(
            result.report().zero_numerator_count,
            16_u32.into(),
            "{:?}",
            result.report()
        );
        assert_eq!(result.diagrams().len(), 16, "{:?}", result.report());
        assert_eq!(
            result
                .groups()
                .iter()
                .map(|group| group.members.len())
                .sum::<usize>(),
            30
        );
    }

    #[test]
    fn finite_closed_top_loop_samples_match_under_charge_conjugation() {
        // Captured finite component coefficients for the two six-vertex closed
        // top-loop flows in e+e- -> ttH at NLO (main groups them with weight -2).
        // Their raw tensor numerators stay factorized; this certificate only
        // collects the completed exact scalar sample bodies.
        let samples: [Vec<String>; 2] = serde_json::from_str(include_str!(
            "../tests/fixtures/closed_top_loop_cc_samples.json"
        ))
        .unwrap();
        let model = Arc::new(model());
        let diagram = diagram(&model, "finite-closed-loop", "1", 25, 25);
        let options = GraphGroupingOptions::default();
        assert_eq!(samples[0].len(), 5);
        assert_eq!(samples[1].len(), 5);
        for (left, right) in samples[0].iter().zip(&samples[1]) {
            let left = evaluate_tensor_sample(&test_atom(left), &diagram, &options, 0).unwrap();
            let right = evaluate_tensor_sample(&test_atom(right), &diagram, &options, 0).unwrap();
            assert_eq!(left, right);
        }
    }

    #[test]
    fn tensor_sample_library_covers_every_finalized_external_endpoint() {
        let model = Arc::new(
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
        );
        let heads = [
            symbols::epsilon(),
            symbols::epsilonbar(),
            symbols::u(),
            symbols::ubar(),
            symbols::v(),
            symbols::vbar(),
        ];
        let spectator = test_atom("(UFO::MT+UFO::MH)^11");
        for pdg in [22, 6, -6] {
            for paired in [false, true] {
                for state in [ExternalState::Incoming, ExternalState::Outgoing] {
                    for reverse_storage in [false, true] {
                        for connection in [0, 3] {
                            let mut builder =
                                FeynmanDiagram::builder(model.clone(), "sample-endpoints");
                            let vertices = ["left", "right"].map(|name| {
                                builder.add_vertex(DiagramVertex {
                                    name: name.into(),
                                    interaction: None,
                                    numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
                                })
                            });
                            let mut edge = DiagramEdge::new(particle(&model, pdg), pdg != 22);
                            if paired {
                                edge.external = Some(ExternalLeg {
                                    name: "paired".into(),
                                    index: 0,
                                    state,
                                    connection,
                                });
                                let (source, target) = if reverse_storage {
                                    (vertices[1], vertices[0])
                                } else {
                                    (vertices[0], vertices[1])
                                };
                                builder.add_edge(source, target, edge).unwrap();
                            } else {
                                // A generated leg stored against its process flow is
                                // conjugated when finalization orients it.
                                let flow = match state {
                                    ExternalState::Incoming => Flow::Sink,
                                    ExternalState::Outgoing => Flow::Source,
                                };
                                let flow = if reverse_storage { -flow } else { flow };
                                builder
                                    .add_generation_external(
                                        vertices[0],
                                        flow,
                                        edge,
                                        VertexSlot(0),
                                        ExternalLeg {
                                            name: "external".into(),
                                            index: 0,
                                            state,
                                            connection,
                                        },
                                    )
                                    .unwrap();
                                builder
                                    .add_generation_external(
                                        vertices[1],
                                        Flow::Source,
                                        DiagramEdge::new(particle(&model, 25), false),
                                        VertexSlot(0),
                                        ExternalLeg {
                                            name: "spectator".into(),
                                            index: 1,
                                            state: ExternalState::Outgoing,
                                            connection: connection + 17,
                                        },
                                    )
                                    .unwrap();
                            }
                            builder
                                .add_edge(
                                    vertices[0],
                                    vertices[1],
                                    DiagramEdge::new(particle(&model, 25), false),
                                )
                                .unwrap();
                            let diagram = builder.build().unwrap();
                            if paired && state == ExternalState::Outgoing {
                                assert!(matches!(
                                    diagram.validate(),
                                    Err(DiagramError::Invariant {
                                        operation: "validating sewn external flow",
                                        ..
                                    })
                                ));
                                continue;
                            }
                            let diagram = if paired {
                                let (left, right) = diagram.half_edges().partition(|half_edge| {
                                    let node = diagram
                                        .underlying()
                                        .node_id(diagram.half_edge_id(*half_edge).unwrap());
                                    VertexId(node.0) == vertices[0]
                                });
                                diagram.with_cut_partitions(vec![(left, right)]).unwrap()
                            } else {
                                diagram
                            };
                            diagram.validate().unwrap();
                            // This independent producer owns endpoint semantics.
                            let projector = diagram.external_state_projector().unwrap();
                            let projector = feynkit_graph::NumeratorInterface::export(&projector).0;
                            let expected_heads = heads
                                .into_iter()
                                .filter(|head| projector.contains_symbol(*head))
                                .collect::<Vec<_>>();
                            assert_eq!(expected_heads.len(), if paired { 2 } else { 1 });
                            for symmetric_polarizations in [false, true] {
                                let options = GraphGroupingOptions {
                                    symmetric_polarizations,
                                    ..GraphGroupingOptions::default()
                                };
                                let library = tensor_sample_library(&diagram, &options, 0).unwrap();
                                let mut values = Vec::new();
                                for head in heads {
                                    let representation = if heads[..2].contains(&head) {
                                        Minkowski {}.new_rep(4).cast::<LibraryRep>()
                                    } else {
                                        Bispinor {}.new_rep(4).cast::<LibraryRep>()
                                    };
                                    let key = ExplicitKey::from_iter(
                                        [representation],
                                        head,
                                        Some(vec![
                                            symbol!("FeynKit::ExternalMomentum")
                                                .call(connection as i64),
                                        ]),
                                    );
                                    let tensor = library.get_storage(key.canonical());
                                    assert_eq!(
                                        tensor.is_ok(),
                                        expected_heads.contains(&head),
                                        "pdg={pdg}, paired={paired}, state={state:?}, reverse={reverse_storage}, head={head}"
                                    );
                                    if let Ok(tensor) = tensor {
                                        let actual = tensor
                                            .iter_flat()
                                            .map(|(_, value)| value.to_owned())
                                            .collect::<Vec<Atom>>();
                                        let label = if symmetric_polarizations {
                                            format!("polarization:{connection}")
                                        } else {
                                            format!("polarization:{head}:{connection}")
                                        };
                                        let expected = (0..4)
                                            .map(|component| {
                                                complex_sample_value(
                                                    &format!("{label}:{component}"),
                                                    options.numerical_sample_seed,
                                                    0,
                                                )
                                            })
                                            .collect::<Vec<_>>();
                                        assert_eq!(actual, expected);
                                        values.push(actual);
                                    }
                                    let foreign = ExplicitKey::from_iter(
                                        [representation],
                                        head,
                                        Some(vec![
                                            symbol!("FeynKit::ExternalMomentum")
                                                .call((connection + 1) as i64),
                                        ]),
                                    );
                                    assert!(library.get(foreign.canonical()).is_err());
                                }
                                if paired {
                                    if symmetric_polarizations {
                                        assert_eq!(values[0], values[1]);
                                    } else {
                                        assert_ne!(values[0], values[1]);
                                        assert_ne!(
                                            values[0],
                                            values[1]
                                                .iter()
                                                .map(AtomCore::conj)
                                                .collect::<Vec<_>>()
                                        );
                                    }
                                    let mut ports = Vec::new();
                                    projector.visitor(&mut |atom| {
                                        if let AtomView::Fun(function) = atom
                                            && expected_heads.contains(&function.get_symbol())
                                        {
                                            ports.push(function.get(1).to_owned());
                                            false
                                        } else {
                                            true
                                        }
                                    });
                                    assert_eq!(ports.len(), 2);
                                    // Lorentz sampling leaves the automatic color
                                    // completeness tensor of the sewn state symbolic.
                                    let (edge, _, data) = diagram
                                        .edges()
                                        .find(|(_, _, edge)| edge.external.is_some())
                                        .unwrap();
                                    let color_indices =
                                        [DiagramEndpoint::Source, DiagramEndpoint::Target].map(
                                            |endpoint| {
                                                symbols::hedge_index().call((
                                                    diagram
                                                        .half_edge_id(DiagramHalfEdge {
                                                            edge,
                                                            endpoint,
                                                        })
                                                        .unwrap()
                                                        .0,
                                                    1_i64,
                                                ))
                                            },
                                        );
                                    let color = feynkit_amplitude::ColorSum::new(
                                        model.particle_by_id(data.particle).unwrap(),
                                    )
                                    .unwrap()
                                    .expression(color_indices);
                                    let numerator =
                                        &spectator * &projector * spenso::g!(&ports[0], &ports[1]);
                                    let routed = normalize_momentum_routing(&diagram, numerator);
                                    let scalar = Atom::sum((0..4).map(|i| {
                                        let product = &values[0][i] * &values[1][i];
                                        if pdg == 22 && i != 0 {
                                            -product
                                        } else {
                                            product
                                        }
                                    }));
                                    assert_eq!(
                                        evaluate_tensor_sample(&routed, &diagram, &options, 0)
                                            .unwrap(),
                                        canonical_scalar::canonical_scalar(
                                            &(&scalar * &spectator * &color),
                                        )
                                        .unwrap(),
                                    );
                                    let numeric_options = GraphGroupingOptions {
                                        fully_numerical_substitution: true,
                                        ..options
                                    };
                                    let mt = complex_sample_value(
                                        "model:UFO::MT",
                                        options.numerical_sample_seed,
                                        0,
                                    );
                                    let mh = complex_sample_value(
                                        "model:UFO::MH",
                                        options.numerical_sample_seed,
                                        0,
                                    );
                                    assert_eq!(
                                        evaluate_tensor_sample(
                                            &routed,
                                            &diagram,
                                            &numeric_options,
                                            0
                                        )
                                        .unwrap(),
                                        scalar * (mt + mh).pow(11) * &color,
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn charge_conjugate_sewn_self_energy_samples_bind_both_endpoints() {
        let _ = AGS.gamma;
        let model = Arc::new(
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
        );
        // Actual pre-UV native inputs for the two massive-quark self-energy
        // supergraphs in gamma* -> t tbar. Preserve their matrix products.
        let sources = [
            test_atom(include_str!(
                "../tests/fixtures/sewn_top_self_energy_cc_left.atom"
            )),
            test_atom(include_str!(
                "../tests/fixtures/sewn_top_self_energy_cc_right.atom"
            )),
        ];
        // C gamma^T C^-1=-gamma, so a closed spinor circuit is unchanged by
        // transposing every matrix and inserting these signs. This exact
        // certificate is independent of the numerical grouping decision.
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        for source in &sources {
            let tensor =
                SymbolicTensor::infer(cooking.try_cook(source.as_view()).unwrap()).unwrap();
            assert_eq!(
                tensor
                    .structure()
                    .canonical()
                    .external_structure_iter()
                    .count(),
                0
            );
        }
        assert_eq!(conjugate_spinor_circuits(&sources[0]), sources[1]);
        assert_eq!(
            conjugate_spinor_circuits(&conjugate_spinor_circuits(&sources[0])),
            sources[0]
        );

        let diagrams = sources
            .into_iter()
            .enumerate()
            .map(|(index, numerator)| {
                let mut builder =
                    FeynmanDiagram::builder(model.clone(), format!("self_energy_{index}"));
                let vertices = ["qcd0", "qcd1", "photon0", "photon1"].map(|name| {
                    builder.add_vertex(DiagramVertex {
                        name: name.into(),
                        interaction: None,
                        numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
                    })
                });
                let mut external = DiagramEdge::new(particle(&model, 22), false);
                external.external = Some(ExternalLeg {
                    name: "ext0".into(),
                    index: 0,
                    state: ExternalState::Incoming,
                    connection: 0,
                });
                builder
                    .add_edge(vertices[3], vertices[2], external)
                    .unwrap();
                let sign = if index == 0 { -1 } else { 1 };
                for (source, target, pdg) in [
                    (0, 1, sign * 6),
                    (0, 1, 21),
                    (0, 3, -sign * 6),
                    (1, 2, sign * 6),
                    (2, 3, sign * 6),
                ] {
                    builder
                        .add_edge(
                            vertices[source],
                            vertices[target],
                            DiagramEdge::new(particle(&model, pdg), pdg != 21),
                        )
                        .unwrap();
                }
                let diagram = builder.build().unwrap();
                let (left, right) = diagram.half_edges().partition(|half_edge| {
                    let node = diagram
                        .underlying()
                        .node_id(diagram.half_edge_id(*half_edge).unwrap());
                    VertexId(node.0) == vertices[2]
                });
                let diagram = diagram.with_cut_partitions(vec![(left, right)]).unwrap();
                // Replay the recorded grouping input without claiming its
                // replacement fragment is a local Feynman-rule numerator.
                let diagram = diagram
                    .with_numerator(
                        feynkit_graph::NumeratorInterface::admit(numerator, None).unwrap(),
                    )
                    .unwrap();
                diagram.validate().unwrap();
                diagram
            })
            .collect::<Vec<_>>();
        let options = GraphGroupingOptions::default();
        assert!(scalar_names(&model).contains("MT"));
        assert_eq!(
            diagrams[0].loop_momentum_basis(),
            diagrams[1].loop_momentum_basis()
        );
        assert_eq!(
            canonical_topology(&diagrams[0], &model, &options, true)
                .unwrap()
                .key,
            canonical_topology(&diagrams[1], &model, &options, true)
                .unwrap()
                .key,
        );
        let mut sampled_words = Vec::new();
        for diagram in &diagrams {
            let samples = numerical_tensor_samples(diagram.numerator().unwrap(), diagram, &options)
                .unwrap()
                .iter()
                .map(EvaluatedSample::tensor)
                .collect::<Vec<_>>();
            for value in &samples {
                assert!(!value.expression().contains_symbol(symbols::epsilon()));
                assert!(!value.expression().contains_symbol(symbols::epsilonbar()));
                assert!(value.expression().contains_symbol(symbol!("UFO::MT")));
            }
            sampled_words.push(samples);
        }
        for (sample, (left, right)) in sampled_words[0].iter().zip(&sampled_words[1]).enumerate() {
            // The source words obey the exact charge-conjugation identity
            // above. These finite component probes also check its numerical
            // execution without distributing the recorded numerator.
            for mass in 0..=4 {
                let left = left
                    .with_checked_expression(
                        left.expression()
                            .replace(symbol!("UFO::MT"))
                            .with(Atom::num(mass)),
                    )
                    .unwrap();
                let right = right
                    .with_checked_expression(
                        right
                            .expression()
                            .replace(symbol!("UFO::MT"))
                            .with(Atom::num(mass)),
                    )
                    .unwrap();
                assert!(
                    super::expressions_equal(&left, &right).unwrap(),
                    "sample={sample}, mass={mass}: left={left}; right={right}"
                );
            }
            assert!(
                super::expressions_equal(left, right).unwrap(),
                "symbolic sample={sample}: left={left}; right={right}"
            );
        }
    }

    #[test]
    fn factor_preserving_comparison_retains_unproved_identities_and_checks_tensor_scopes() {
        let left = test_atom("x*(y+z)");
        let right = test_atom("x*y+x*z");
        assert!(expressions_equal(&left, &right).unwrap());
        assert!(expressions_equal(&test_atom("x+y"), &test_atom("y+x")).unwrap());
        assert!(!expressions_equal(&test_atom("(x+y)^2"), &test_atom("x^2+2*x*y+y^2"),).unwrap());
        let opaque = test_atom("v(spenso::mink(4,1))^3");
        assert!(expressions_equal(&opaque, &opaque).unwrap());
        // A tensor-tagged fixture keeps the index-multiplicity rejection covered.
        let vector = FunctionBuilder::new(tensor_symbol!("grouping::scope_vector"))
            .add_arg(Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]))
            .finish();
        let invalid = vector.pow(3);
        assert!(expressions_equal(&invalid, &invalid).is_err());
    }

    #[test]
    fn sampling_progress_allows_reentrant_parallel_completion() {
        let (finished, result) = mpsc::channel();
        let worker = thread::spawn(move || {
            let progress = Arc::new(SamplingProgress::new(2, 0));
            let reentrant = Arc::clone(&progress);
            let updates = Arc::new(Mutex::new(Vec::new()));
            let captured = Arc::clone(&updates);
            let run = Run::default().threads(2).progress(move |snapshot| {
                if snapshot.completed == 1usize.into() {
                    // A nested Rayon scope waits for a queued outer sample to finish.
                    // Holding the progress mutex across this callback deadlocks it.
                    rayon::scope(|scope| {
                        scope.spawn(|_| reentrant.complete(1, true, &Run::default()));
                    });
                }
                captured.lock().unwrap().push((
                    usize::try_from(snapshot.completed).unwrap(),
                    usize::try_from(snapshot.zero_numerator_count).unwrap(),
                ));
                GenerationControl::Continue
            });
            run.in_pool(|| progress.complete(0, false, &run)).unwrap();
            finished.send(updates.lock().unwrap().clone()).unwrap();
        });
        assert_eq!(
            result
                .recv_timeout(Duration::from_secs(5))
                .expect("reentrant sampling progress must finish"),
            [(1, 0), (2, 1)]
        );
        worker.join().unwrap();
    }

    #[test]
    fn parallel_grouping_samples_preserve_results_and_progress_on_cancellation() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            numerical_sample_seed: 42,
            check_canonical_numerator: false,
            ..Default::default()
        };
        for grouping in [
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options),
        ] {
            let mut reference = None;
            for threads in [1, 8, 32] {
                for cancel in [false, true] {
                    let updates = Arc::new(Mutex::new(Vec::new()));
                    let captured = updates.clone();
                    let caller = thread::current().id();
                    let run = Run::default().threads(threads).progress(move |snapshot| {
                        if snapshot.stage == crate::Stage::GroupingSamples {
                            if threads == 1 {
                                assert_eq!(thread::current().id(), caller);
                            }
                            let stop = cancel && snapshot.completed == 1usize.into();
                            captured.lock().unwrap().push(snapshot);
                            if stop {
                                return crate::GenerationControl::Cancel;
                            }
                        }
                        crate::GenerationControl::Continue
                    });
                    let inputs = (0..33)
                        .map(|index| {
                            let numerator = if index == 32 {
                                Atom::Zero
                            } else if index % 4 == 0 {
                                // Survives exact preparation, vanishes only at Nc = 3.
                                Atom::var(CS.nc) - 3
                            } else {
                                Atom::num([1, -1, 2, 3][index % 4]) * test_atom("(x+y)^3")
                            };
                            DiagramPair::Shared(diagram_with_atoms(
                                &model,
                                &format!("g{index}"),
                                numerator,
                                Atom::one(),
                                25,
                                25,
                            ))
                        })
                        .collect();
                    let grouped = run
                        .in_pool(|| {
                            group_diagrams(
                                inputs,
                                &model,
                                &grouping,
                                false,
                                &run,
                                false,
                                DiagramLabels::default(),
                            )
                        })
                        .unwrap()
                        .unwrap();
                    assert_eq!(run.cancellation_requested(), cancel);
                    assert_eq!(grouped.zero_numerator_count, 9);
                    let result = (
                        grouped
                            .diagrams
                            .iter()
                            .map(|diagram| diagram.to_json().unwrap())
                            .collect::<Vec<_>>(),
                        grouped
                            .groups
                            .iter()
                            .map(|group| {
                                (
                                    group.master,
                                    group
                                        .members
                                        .iter()
                                        .map(|member| {
                                            (
                                                member.source_diagram,
                                                member.diagram,
                                                member.ratio.clone(),
                                                member.overall_factor.clone(),
                                            )
                                        })
                                        .collect::<Vec<_>>(),
                                )
                            })
                            .collect::<Vec<_>>(),
                    );
                    if let Some(reference) = &reference {
                        assert_eq!(&result, reference);
                    } else {
                        assert!(grouped.groups.iter().any(|group| group.members.len() > 1));
                        reference = Some(result);
                    }
                    let progress = updates
                        .lock()
                        .unwrap()
                        .iter()
                        .map(|snapshot| {
                            (
                                usize::try_from(&snapshot.completed).unwrap(),
                                usize::try_from(snapshot.total.as_ref().unwrap()).unwrap(),
                                usize::try_from(&snapshot.zero_numerator_count).unwrap(),
                            )
                        })
                        .collect::<Vec<_>>();
                    assert_eq!(
                        progress,
                        (0usize..=32)
                            .map(|count| (count, 32, 1 + count.div_ceil(4)))
                            .collect::<Vec<_>>()
                    );
                }
            }
        }
    }

    #[test]
    fn grouping_progress_counts_zero_and_retained_inputs() {
        let model = Arc::new(model());
        let updates = Arc::new(std::sync::Mutex::new(Vec::new()));
        let captured = updates.clone();
        let options = Run::default().progress(move |snapshot| {
            captured.lock().unwrap().push(snapshot);
            crate::GenerationControl::Continue
        });
        let grouped = group_diagrams(
            vec![
                diagram(&model, "g0", "x+y", 25, 25),
                diagram(&model, "g1", "y+x", 25, 25),
                diagram(&model, "g2", "0", 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &options,
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.zero_numerator_count, 1);
        let updates = updates.lock().unwrap();
        for (stage, total) in [
            (crate::Stage::GroupingPreparation, 3),
            (crate::Stage::GroupingSamples, 2),
            (crate::Stage::GroupingComparison, 2),
        ] {
            let counts = updates
                .iter()
                .filter(|snapshot| snapshot.stage == stage)
                .map(|snapshot| {
                    (
                        usize::try_from(&snapshot.completed).unwrap(),
                        snapshot.total.as_ref().map(|n| usize::try_from(n).unwrap()),
                    )
                })
                .collect::<Vec<_>>();
            assert_eq!(
                counts,
                (0..=total).map(|n| (n, Some(total))).collect::<Vec<_>>()
            );
        }
        assert_eq!(updates.last().unwrap().stage, crate::Stage::Grouping);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn transient_cancellation_never_compares_unprepared_numerators() {
        let model = Arc::new(model());
        let inputs = vec![
            diagram(&model, "first", "2", 25, 25),
            diagram(&model, "second", "1", 25, 25),
        ];
        let expected = inputs
            .iter()
            .map(|diagram| diagram.to_json().unwrap())
            .collect::<Vec<_>>();
        let signal = Arc::new(AtomicBool::new(false));
        let arm = signal.clone();
        let poll = signal.clone();
        let stages = Arc::new(Mutex::new(Vec::new()));
        let observed = stages.clone();
        let options = Run::default()
            .progress(move |update| {
                observed.lock().unwrap().push(update.stage);
                if update.stage == crate::Stage::ZeroColor && update.completed == 0usize.into() {
                    arm.store(true, Ordering::Release);
                }
                crate::GenerationControl::Continue
            })
            .cancellation_check(move || poll.swap(false, Ordering::AcqRel));
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let grouped = pool
            .install(|| {
                group_diagrams(
                    inputs.into_iter().map(DiagramPair::Shared).collect(),
                    &model,
                    &Grouping::Identical(exact_options()),
                    false,
                    &options,
                    true,
                    DiagramLabels::default(),
                )
            })
            .unwrap();

        // Skipping the first numerator leaves an internal placeholder of one.
        // A cleared signal must not let it compare equal to the second input.
        assert!(!signal.load(Ordering::Acquire));
        assert!(options.cancellation_requested());
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(
            grouped
                .diagrams
                .iter()
                .map(|diagram| diagram.to_json().unwrap())
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(grouped.groups.len(), 2);
        for (source, group) in grouped.groups.iter().enumerate() {
            assert_eq!(group.master, source);
            assert_eq!(group.members.len(), 1);
            assert_eq!(group.members[0].source_diagram, source);
            assert_eq!(group.members[0].diagram, source);
        }
        assert!(
            stages
                .lock()
                .unwrap()
                .iter()
                .all(|&stage| stage == crate::Stage::ZeroColor)
        );
    }

    #[test]
    fn shared_finalized_masters_move_through_grouping() {
        let model = Arc::new(model());
        for grouping in [Grouping::None, Grouping::Identical(exact_options())] {
            let first = diagram(&model, "first", "1", 25, 25);
            let allocation = first.vertices().next().unwrap().1 as *const DiagramVertex;
            let second = diagram(&model, "second", "1", 25, 25);
            let grouped = group_diagrams(
                vec![DiagramPair::Shared(first), DiagramPair::Shared(second)],
                &model,
                &grouping,
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(
                grouped.diagrams[0].vertices().next().unwrap().1 as *const DiagramVertex,
                allocation,
                "the retained master must keep its owned graph allocation",
            );
            assert!(
                grouped
                    .groups
                    .iter()
                    .flat_map(|group| &group.members)
                    .all(|member| member.source_identity.is_none())
            );
            assert_eq!(
                grouped.diagrams[0].numerator().unwrap().expression(),
                &Atom::one()
            );
        }
    }

    #[test]
    fn cancelled_grouping_moves_the_distinct_physical_owner() {
        let model = Arc::new(model());
        let comparison = diagram(&model, "source", "0", 25, 25);
        let representative = diagram(&model, "source", "x+y", 25, 25);
        let expected = representative.to_json().unwrap();
        let allocation = representative.vertices().next().unwrap().1 as *const DiagramVertex;
        let grouped = group_diagrams(
            vec![DiagramPair::Distinct {
                comparison,
                representative: Box::new(representative),
                reversed_edges: BTreeSet::new(),
            }],
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &Run::default().cancellation_check(|| true),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(grouped.diagrams[0].to_json().unwrap(), expected);
        assert_eq!(
            grouped.diagrams[0].vertices().next().unwrap().1 as *const DiagramVertex,
            allocation
        );
    }

    #[test]
    fn groups_identical_numerators() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![
                diagram(&model, "g0", "x+y", 25, 25),
                diagram(&model, "g1", "y+x", 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].master, 0);
        assert_eq!(grouped.groups[0].members[1].ratio, test_atom("1"));
        assert!(
            grouped.diagrams[0]
                .overall_factor()
                .get_all_symbols(true)
                .contains(&symbol!(
                    "feynkit_generator_factor::NumeratorDependentGrouping"
                ))
        );
    }

    #[test]
    fn lmb_routing_and_projector_local_ids_do_not_split_numerator_groups() {
        let model = Arc::new(model());
        let external_first = routed_projector_diagram(&model, "g0", false);
        let internal_first = routed_projector_diagram(&model, "g1", true);
        assert_ne!(
            external_first.loop_momentum_basis().loop_edges,
            internal_first.loop_momentum_basis().loop_edges
        );
        assert_ne!(external_first.projector(), internal_first.projector());
        let grouped = group_diagrams(
            vec![external_first, internal_first]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(GraphGroupingOptions {
                check_canonical_numerator: false,
                number_of_numerical_samples: 2,
                ..GraphGroupingOptions::default()
            }),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();

        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members.len(), 2);
    }

    #[test]
    fn equal_samples_group_only_with_equal_routed_propagators() {
        let model = Arc::new(model());
        // Same topology and the same loop-momentum numerator, but the loop
        // momentum flows through the M propagator of one bubble and through the
        // N propagator of the other, so the two integrands differ.
        let through_m = mass_routed_bubble(&model, "g0", 25, 45);
        let through_n = mass_routed_bubble(&model, "g1", 45, 25);
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        assert_eq!(
            canonical_topology(&through_m, &model, &options, false)
                .unwrap()
                .key,
            canonical_topology(&through_n, &model, &options, false)
                .unwrap()
                .key
        );
        assert_ne!(
            routed_denominators(&through_m, &model, &options, false).unwrap(),
            routed_denominators(&through_n, &model, &options, false).unwrap()
        );
        let grouped = group_diagrams(
            vec![through_m, through_n]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::UpToScalar(options),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
    }

    /// An amplitude bubble of an M and an N line between two vector legs, with numerator
    /// `Q_M . e`. The loop momentum runs through the M line or through the N line; the other
    /// line then carries `p - k`.
    fn shifted_bubble(model: &Arc<Model>, name: &str, loop_through_m: bool) -> FeynmanDiagram {
        scaled_shifted_bubble(model, name, loop_through_m, 1)
    }

    /// [`shifted_bubble`] with its numerator multiplied by `scale`.
    fn scaled_shifted_bubble(
        model: &Arc<Model>,
        name: &str,
        loop_through_m: bool,
        scale: i64,
    ) -> FeynmanDiagram {
        amplitude_bubble(
            model,
            name,
            [25, 45],
            if loop_through_m { 0 } else { 1 },
            true,
            |[m, _], index| edge_momentum(m, index) * Atom::num(scale),
        )
    }

    /// The momentum `Q(edge, index)` of an edge.
    fn edge_momentum(edge: EdgeId, index: &Atom) -> Atom {
        FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(edge.0 as i64)
            .add_arg(index.clone())
            .finish()
    }

    /// An amplitude bubble of two lines of `species`, both from the left to the right vertex,
    /// between two vector legs, with the loop momentum through line `loop_line`; the other line
    /// then carries `p - k`. `numerator` writes the numerator from the two lines (as the builder
    /// labels them) and the Lorentz index of the incoming polarization `e`, which is the
    /// projector when `projected`. Building orders the legs by state and connection, so the
    /// outgoing momentum is the dependent one.
    fn amplitude_bubble(
        model: &Arc<Model>,
        name: &str,
        species: [i64; 2],
        loop_line: usize,
        projected: bool,
        numerator: impl FnOnce([EdgeId; 2], &Atom) -> Atom,
    ) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let vector = || DiagramEdge::new(particle(model, 21), false);
        let incoming = builder.add_leg(
            left,
            Flow::Sink,
            vector(),
            leg("in", 0, ExternalState::Incoming, 0),
        );
        let lines = species.map(|pdg| {
            builder.add_edge(left, right, DiagramEdge::new(particle(model, pdg), false))
        });
        builder.add_leg(
            right,
            Flow::Source,
            vector(),
            leg("out", 1, ExternalState::Outgoing, 1),
        );
        let endpoint = feynkit_graph::symbols::hedge_index().call(((2 * incoming.0 + 1) as i64, 1));
        let index = Minkowski {}.new_rep(4).to_symbolic([endpoint]);
        let numerator = numerator(lines, &index);
        let mut diagram = builder
            .builder
            .numerator(feynkit_graph::NumeratorInterface::admit(numerator, None).unwrap());
        if projected {
            let projector = FunctionBuilder::new(feynkit_graph::symbols::epsilon())
                .add_arg(incoming.0 as i64)
                .add_arg(index)
                .finish();
            diagram = diagram
                .projector(feynkit_graph::NumeratorInterface::admit(projector, None).unwrap());
        }
        // Building moves the legs first and carries the numerator along; the lines keep their
        // order.
        let diagram = diagram.build().unwrap();
        let built = diagram
            .edges()
            .filter(|(_, _, edge)| edge.external.is_none())
            .map(|(id, _, edge)| (id, edge.particle))
            .collect::<Vec<_>>();
        assert_eq!(
            built
                .iter()
                .map(|&(_, particle)| particle)
                .collect::<Vec<_>>(),
            species.map(|pdg| particle(model, pdg))
        );
        diagram
            .with_loop_momentum_edges(&[built[loop_line].0])
            .unwrap()
    }

    #[test]
    fn moved_points_evaluate_relabelled_numerators_exactly() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let through_m = shifted_bubble(&model, "g0", true);
        let through_n = shifted_bubble(&model, "g1", false);
        let candidate = RoutedPropagators::of(&through_n, &model, &options).unwrap();
        let relabelling = candidate
            .relabellings_onto(&RoutedPropagators::of(&through_m, &model, &options).unwrap())
            .remove(0);
        // An affine map: the loop momentum is shifted by the external one.
        assert!(relabelling.shifts.iter().flatten().any(|&c| c != 0));
        let moved = MovedPoint {
            relabelling: &relabelling,
            connections: &candidate.connections,
        };
        let lines = through_n
            .edges()
            .filter(|(_, _, edge)| edge.external.is_none())
            .map(|(id, _, _)| id.0 as i64)
            .collect::<Vec<_>>();
        let component = |head: Symbol, edge: i64, index: i64| {
            FunctionBuilder::new(head)
                .add_arg(Atom::num(edge))
                .add_arg(AIND_SYMBOLS.cind.call_args([index]))
                .finish()
        };
        let spatial = symbol!(
            SPATIAL_MOMENTUM,
            tags = [SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()]
        );
        let q = kinematics_symbols::momentum();
        let projected = through_n
            .numerator()
            .unwrap()
            .try_mul(through_n.projector())
            .unwrap();
        // A momentum contracted with a polarization; temporal and spatial components of a
        // momentum and of its spatial part; a complex conjugate; a component in a denominator,
        // as the a_a projectors divide by one.
        let scalars = [
            component(q, lines[0], 0).pow(Atom::num(2))
                - Atom::num(3) * component(q, lines[1], 1) * component(spatial, lines[0], 2)
                + component(spatial, lines[1], 0),
            function!(Symbol::CONJ, component(q, lines[0], 3)) * component(q, lines[1], 3),
            component(q, lines[0], 1)
                * (component(q, lines[1], 0) + Atom::num(2) * component(spatial, lines[0], 1))
                    .pow(Atom::num(-1)),
        ];
        let numerators = std::iter::once(projected)
            .chain(
                scalars
                    .into_iter()
                    .map(|scalar| feynkit_graph::NumeratorInterface::admit(scalar, None).unwrap()),
            )
            .collect::<Vec<_>>();
        for numerator in &numerators {
            let routed = super::normalize_momentum_routing(&through_n, numerator).unwrap();
            let relabelled = relabelling.apply(&routed, &candidate.connections).unwrap();
            let mut moves = false;
            for sample in 0..options.number_of_numerical_samples {
                let substituted =
                    super::evaluate_tensor_sample(&relabelled, &through_n, &options, sample)
                        .unwrap();
                let at_moved_point = SampleEvaluator::new(
                    &relabelling
                        .apply_to_components(&routed, &candidate.connections)
                        .unwrap(),
                    &through_n,
                    &options,
                    sample,
                    &SampleDomain::default(),
                )
                .unwrap()
                .evaluate(&through_n, &options, sample, Some(moved))
                .unwrap();
                let unmoved =
                    super::evaluate_tensor_sample(&routed, &through_n, &options, sample).unwrap();
                // Components stay symbols in a sample. Its canonical form is a function of its
                // value, so the two routes to the moved sample write it alike.
                assert_eq!(substituted.expression(), at_moved_point.expression());
                moves |= unmoved.expression() != at_moved_point.expression();
            }
            assert!(moves);
            // Grouping relabels a numerator with components in its expression; the sample
            // entry refuses to move its points.
            assert_eq!(
                evaluate_tensor_sample_at(&routed, &through_n, &options, 0, Some(moved)).is_err(),
                has_momentum_components(&routed, true)
            );
        }
    }

    #[test]
    fn shifted_amplitude_frames_group_after_loop_relabelling() {
        let model = Arc::new(model());
        // The two frames route different propagators through k. The map k_N = p - k_M carries
        // both propagators and the numerator of the second frame onto the first, so the
        // integrands are equal, but only after a shift by the external momentum.
        let through_m = shifted_bubble(&model, "g0", true);
        let through_n = shifted_bubble(&model, "g1", false);
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        assert_ne!(
            routed_denominators(&through_m, &model, &options, false).unwrap(),
            routed_denominators(&through_n, &model, &options, false).unwrap()
        );
        let relabellings = RoutedPropagators::of(&through_n, &model, &options)
            .unwrap()
            .relabellings_onto(&RoutedPropagators::of(&through_m, &model, &options).unwrap());
        assert_eq!(relabellings.len(), 1);
        assert!(relabellings[0].is_unimodular());
        assert!(relabellings[0].shifts.iter().flatten().any(|&c| c != 0));
        for grouping in [
            Grouping::Identical(options.clone()),
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options.clone()),
        ] {
            let grouped = group_diagrams(
                vec![through_m.clone(), through_n.clone()]
                    .into_iter()
                    .map(DiagramPair::Shared)
                    .collect(),
                &model,
                &grouping,
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(grouped.groups[0].members.len(), 2);
            assert_eq!(grouped.groups[0].members[1].ratio, Atom::one());
        }
    }

    #[test]
    fn propagators_with_equal_denominators_are_routed_alike() {
        let model = Arc::new(model());
        // A W/Goldstone bubble: a vector and a scalar line of the same mass M. The loop
        // momentum runs through the vector in one frame and through the scalar in the
        // other. Both frames have the denominators (k^2-M^2)((k-p)^2-M^2) and the numerator
        // k.e, so the integrands are equal pointwise although the spins are swapped.
        let through_vector = mass_routed_bubble(&model, "g0", 21, 25);
        let through_scalar = mass_routed_bubble(&model, "g1", 25, 21);
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        assert_eq!(
            canonical_topology(&through_vector, &model, &options, false)
                .unwrap()
                .key,
            canonical_topology(&through_scalar, &model, &options, false)
                .unwrap()
                .key
        );
        assert_eq!(
            routed_denominators(&through_vector, &model, &options, false).unwrap(),
            routed_denominators(&through_scalar, &model, &options, false).unwrap()
        );
        for grouping in [
            Grouping::Identical(options.clone()),
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options.clone()),
        ] {
            let grouped = group_diagrams(
                vec![through_vector.clone(), through_scalar.clone()]
                    .into_iter()
                    .map(DiagramPair::Shared)
                    .collect(),
                &model,
                &grouping,
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(grouped.groups[0].members.len(), 2);
            assert_eq!(grouped.groups[0].members[1].ratio, Atom::one());
        }
    }

    /// A vacuum multigraph of two equivalent vertices joined by `parallel` phi lines of mixed
    /// orientation (lines 2, 3, ...), with a chi self-loop at each vertex (lines 0 and 1).
    /// `order` permutes the insertion of the lines and `tree` picks the phi line left out of
    /// the loop basis (among the built diagram's phi lines, in its edge order), so the same
    /// graph is built with other edge labels and another basis. The numerator is a constant.
    fn symmetric_multigraph(
        model: &Arc<Model>,
        name: &str,
        parallel: usize,
        order: &[usize],
        tree: usize,
        numerator: i64,
    ) -> FeynmanDiagram {
        let mut builder =
            FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name).numerator(
                feynkit_graph::NumeratorInterface::admit(Atom::num(numerator), None).unwrap(),
            ));
        let interaction = model.vertex_rule_id("V").unwrap();
        let a = builder.add_vertex(DiagramVertex::interaction("a", interaction));
        let b = builder.add_vertex(DiagramVertex::interaction("b", interaction));
        let line = |line: usize| match line {
            0 => (a, a, 35),
            1 => (b, b, 35),
            even if even % 2 == 0 => (a, b, 25),
            _ => (b, a, 25),
        };
        assert_eq!(order.len(), parallel + 2);
        for &position in order {
            let (source, target, pdg) = line(position);
            builder.add_edge(
                source,
                target,
                DiagramEdge::new(particle(model, pdg), false),
            );
        }
        let diagram = builder.builder.build().unwrap();
        let phi = diagram
            .edges()
            .filter(|(_, endpoints, _)| endpoints.source != endpoints.target)
            .map(|(id, _, _)| id)
            .collect::<Vec<_>>();
        let tree = phi[tree % phi.len()];
        let loops = diagram
            .edges()
            .map(|(id, _, _)| id)
            .filter(|&id| id != tree)
            .collect::<Vec<_>>();
        diagram.with_loop_momentum_edges(&loops).unwrap()
    }

    /// The own routing of a diagram, its canonical frame and the frame's self-maps.
    fn framed(
        model: &Model,
        options: &GraphGroupingOptions,
        diagram: &FeynmanDiagram,
    ) -> (RoutedPropagators, CanonicalFrame, Vec<LoopRelabelling>) {
        let own = RoutedPropagators::of(diagram, model, options).unwrap();
        let topology = canonical_topology(diagram, model, options, false).unwrap();
        let frame = CanonicalFrame::of(diagram, model, options, &topology, &own)
            .unwrap()
            .unwrap();
        let maps = frame.propagators.relabellings_onto(&frame.propagators);
        (own, frame, maps)
    }

    #[test]
    fn canonical_frames_carry_every_relabelling_between_routings() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions::default();
        // An amplitude bubble of unequal masses whose frames differ by k -> p - k, a vacuum
        // sunset whose frames route different lines through the loop momenta, and a multigraph
        // with parallel lines of one colour, self-loops and two equivalent vertices, built in
        // permuted orders.
        let pairs = [
            (
                shifted_bubble(&model, "g0", false),
                shifted_bubble(&model, "g1", true),
            ),
            (
                mass_routed_sunset(&model, "g2", false),
                mass_routed_sunset(&model, "g3", true),
            ),
            (
                symmetric_multigraph(&model, "g4", 3, &[0, 1, 2, 3, 4], 0, 1),
                symmetric_multigraph(&model, "g5", 3, &[4, 1, 3, 0, 2], 2, 1),
            ),
        ];
        for (candidate, master) in &pairs {
            let (candidate_own, candidate_frame, maps) = framed(&model, &options, candidate);
            let (master_own, master_frame, _) = framed(&model, &options, master);
            // Both diagrams route their propagators alike in the canonical frame.
            assert_eq!(
                candidate_frame.propagators.denominators(),
                master_frame.propagators.denominators()
            );
            assert_eq!(
                candidate_frame.propagators.connections,
                master_frame.propagators.connections
            );
            let externals = candidate_frame.propagators.connections.len();
            // Every relabelling between the own routings is F_C g^-1 F_M^-1 for exactly one
            // self-map g of the canonical routing: R o F_M o g = F_C.
            let relabellings = candidate_own.relabellings_onto(&master_own);
            assert!(!relabellings.is_empty());
            assert_eq!(relabellings.len(), maps.len());
            for relabelling in &relabellings {
                let images = maps
                    .iter()
                    .filter(|map| {
                        relabelling
                            .compose(&master_frame.to_own.compose(map, externals), externals)
                            .same_map(&candidate_frame.to_own, externals)
                    })
                    .count();
                assert_eq!(images, 1, "{relabelling:?}");
            }
        }
    }

    #[test]
    fn cross_routing_comparisons_keep_the_legacy_evidence_rules() {
        let model = Arc::new(model());
        // The shifted bubble in its two routings, the second numerator twice the first: the
        // stored ratio is the candidate's over its master's.
        let scaled = |name: &str, through_m: bool, scale: i64| {
            scaled_shifted_bubble(&model, name, through_m, scale)
        };
        let group =
            |samples: usize, canonical: bool, mode: fn(GraphGroupingOptions) -> Grouping| {
                let options = GraphGroupingOptions {
                    check_canonical_numerator: canonical,
                    number_of_numerical_samples: samples,
                    ..GraphGroupingOptions::default()
                };
                group_diagrams(
                    vec![scaled("g0", true, 1), scaled("g1", false, 2)]
                        .into_iter()
                        .map(DiagramPair::Shared)
                        .collect(),
                    &model,
                    &mode(options),
                    false,
                    &Run::default(),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap()
            };
        let grouped = group(2, false, Grouping::UpToScalar);
        assert_eq!(grouped.groups.len(), 1);
        // The members point at the collapsed master; their sources keep the input order. The
        // master has ratio one and the other member its numerator over the master's.
        let members = &grouped.groups[0].members;
        let scale = |source: usize| Atom::num([1, 2][source]);
        let master = members
            .iter()
            .find(|member| member.ratio == Atom::one())
            .unwrap()
            .source_diagram;
        for member in members {
            assert_eq!(member.ratio, scale(member.source_diagram) / scale(master));
        }
        // One sample cannot confirm a scalar ratio across routings, with or without the exact
        // canonical comparison, which only compares diagrams of one routing.
        for canonical in [false, true] {
            assert_eq!(group(1, canonical, Grouping::UpToScalar).groups.len(), 2);
        }
        // Identical numerators would merge; these differ by the factor 2.
        assert_eq!(group(2, false, Grouping::Identical).groups.len(), 2);
    }

    #[test]
    fn highly_symmetric_frames_group_through_their_self_maps() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        // Five parallel lines and two self-loops: a large self-map group, the same graph
        // built in four orders with four loop bases, each with the numerators 1, 2 and 3.
        let builds = [
            (vec![0, 1, 2, 3, 4, 5, 6], 0),
            (vec![6, 5, 4, 3, 2, 1, 0], 4),
            (vec![2, 0, 6, 1, 4, 3, 5], 1),
            (vec![3, 1, 5, 0, 6, 2, 4], 3),
        ];
        let diagrams = (1..=3)
            .flat_map(|numerator| {
                builds
                    .iter()
                    .enumerate()
                    .map(move |(index, (order, tree))| (numerator, index, order, *tree))
            })
            .map(|(numerator, index, order, tree)| {
                symmetric_multigraph(
                    &model,
                    &format!("g{numerator}_{index}"),
                    5,
                    order,
                    tree,
                    numerator,
                )
            })
            .collect::<Vec<_>>();
        let (_, _, maps) = framed(&model, &options, &diagrams[0]);
        assert!(maps.len() >= 2 * 5 * 4 * 3 * 2);
        let (grouped, trace) = search_trace::traced(false, || {
            group_diagrams(
                diagrams.into_iter().map(DiagramPair::Shared).collect(),
                &model,
                &Grouping::Identical(options),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        });
        assert_eq!(grouped.groups.len(), 3);
        assert!(grouped.groups.iter().all(|group| group.members.len() == 4));
        // A candidate that matches no master tries every self-map of the routing. Its
        // relabelled samples are shared by the masters it is compared with, each master's
        // canonical samples by every candidate, and the three masters' odd tests read their
        // own relabelled samples.
        assert_eq!(trace.per_pair_topologies, 0);
        assert!(trace.orbits >= maps.len(), "{trace:?}");
        assert!(trace.orbits <= 12 * maps.len(), "{trace:?}");
        assert!(trace.comparisons > trace.orbits, "{trace:?}");
        assert_eq!(trace.largest_cache, 3, "{trace:?}");
        assert_eq!(trace.odd_tests, 3, "{trace:?}");
    }

    /// The groups of `grouped` by source diagram, each with the ratios of its members.
    fn partition(grouped: &GroupingOutcome) -> (Vec<Vec<(usize, String)>>, usize) {
        let mut groups = grouped
            .groups
            .iter()
            .map(|group| {
                group
                    .members
                    .iter()
                    .map(|member| (member.source_diagram, member.ratio.to_canonical_string()))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        groups.sort();
        (groups, grouped.zero_numerator_count)
    }

    /// Group with canonical frames and with the per-pair search; both must decide alike.
    /// Returns the grouping and what the canonical frames evaluated.
    fn grouped_as_per_pair(
        group: impl Fn() -> GroupingOutcome,
    ) -> (GroupingOutcome, search_trace::Trace) {
        let (framed, trace) = search_trace::traced(false, &group);
        let (per_pair, per_pair_trace) = search_trace::traced(true, &group);
        assert_eq!(partition(&framed), partition(&per_pair));
        assert_eq!(per_pair_trace.orbits, 0);
        (framed, trace)
    }

    #[test]
    fn canonical_frames_refuse_another_external_chart() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions::default();
        // Building orders the legs by state and connection, so the outgoing momentum is the
        // dependent one of every built diagram and of its canonical frame: the bubble routes
        // {k, k - p_in}. A basis that took the incoming momentum instead would route
        // {k, k - p_out}, which no change of loop momenta maps onto the first. The frame then
        // fails its exactness check, and the topology keeps the per-pair search.
        let diagram = amplitude_bubble(&model, "g0", [25, 45], 0, true, |[m, _], index| {
            edge_momentum(m, index)
        });
        let own = RoutedPropagators::of(&diagram, &model, &options).unwrap();
        let mut other = RoutedPropagators::of(&diagram, &model, &options).unwrap();
        for (_, _, external) in &mut other.edges {
            external.reverse();
        }
        assert_ne!(own.denominators(), other.denominators());
        assert!(other.relabellings_onto(&own).is_empty());
        let topology = canonical_topology(&diagram, &model, &options, false).unwrap();
        let frame = |own: &RoutedPropagators| {
            CanonicalFrame::of(&diagram, &model, &options, &topology, own).unwrap()
        };
        assert!(frame(&own).is_some());
        assert!(frame(&other).is_none());
    }

    #[test]
    fn canonical_frames_decide_as_the_per_pair_search() {
        let model = Arc::new(model());
        let sampled = |samples: usize, canonical: bool| GraphGroupingOptions {
            check_canonical_numerator: canonical,
            number_of_numerical_samples: samples,
            ..GraphGroupingOptions::default()
        };
        let modes: [fn(GraphGroupingOptions) -> Grouping; 3] = [
            Grouping::Identical,
            Grouping::UpToSign,
            Grouping::UpToScalar,
        ];
        let group = |diagrams: &[FeynmanDiagram], grouping: &Grouping, symmetrize: bool| {
            group_diagrams(
                diagrams.iter().cloned().map(DiagramPair::Shared).collect(),
                &model,
                grouping,
                symmetrize,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        };
        // Amplitude bubbles in both routings with numerators Q_M.e, 2 Q_M.e and -Q_M.e, and the
        // sunset and the multigraph in several routings, in every mode and evidence rule.
        let sets = [
            vec![
                scaled_shifted_bubble(&model, "g0", true, 1),
                scaled_shifted_bubble(&model, "g1", false, 1),
                scaled_shifted_bubble(&model, "g2", false, 2),
                scaled_shifted_bubble(&model, "g3", true, -1),
            ],
            vec![
                mass_routed_sunset(&model, "g0", true),
                mass_routed_sunset(&model, "g1", false),
            ],
            vec![
                symmetric_multigraph(&model, "g0", 3, &[0, 1, 2, 3, 4], 0, 1),
                symmetric_multigraph(&model, "g1", 3, &[4, 1, 3, 0, 2], 2, 2),
                symmetric_multigraph(&model, "g2", 3, &[2, 4, 0, 3, 1], 1, 1),
            ],
        ];
        let mut compared = 0;
        for diagrams in &sets {
            for mode in modes {
                for (samples, canonical) in [(1, false), (1, true), (2, false), (2, true)] {
                    let grouping = mode(sampled(samples, canonical));
                    let (_, trace) = grouped_as_per_pair(|| group(diagrams, &grouping, false));
                    assert_eq!(trace.per_pair_topologies, 0);
                    compared += trace.comparisons;
                }
            }
        }
        assert!(compared > 0);
        // Without samples, and for sewn diagrams, nothing is compared across routings.
        let exact = [
            diagram(&model, "g0", "x+y", 25, 25),
            diagram(&model, "g1", "2*x+2*y", 25, 25),
        ];
        let (grouped, trace) =
            grouped_as_per_pair(|| group(&exact, &Grouping::UpToScalar(sampled(0, true)), false));
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(trace, search_trace::Trace::default());
        for options in [sampled(2, false), sampled(0, true)] {
            for sign in [1, -1] {
                let sewn = [
                    sewn_parity_bubble(&model, "a", false, 1),
                    sewn_parity_bubble(&model, "b", true, sign),
                ];
                let (_, trace) = grouped_as_per_pair(|| {
                    group(&sewn, &Grouping::UpToScalar(options.clone()), true)
                });
                assert_eq!(trace, search_trace::Trace::default());
            }
        }
    }

    #[test]
    fn equal_mass_shifted_bubbles_relabel_through_their_reflection() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        // Two M lines carry k and p - k; the reflection k -> p - k exchanges them. It maps
        // Q_a.e onto Q_b.e, and (Q_a - Q_b).e onto its negative, so the odd bubbles vanish,
        // in both routings, and the even one survives.
        let bubble = |name: &str, loop_line: usize, numerator: fn([EdgeId; 2], &Atom) -> Atom| {
            amplitude_bubble(&model, name, [25, 25], loop_line, true, numerator)
        };
        let group = |diagrams: Vec<FeynmanDiagram>| {
            grouped_as_per_pair(|| {
                group_diagrams(
                    diagrams.iter().cloned().map(DiagramPair::Shared).collect(),
                    &model,
                    &Grouping::UpToScalar(options.clone()),
                    false,
                    &Run::default(),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap()
            })
            .0
        };
        let (_, _, maps) = framed(
            &model,
            &options,
            &bubble("g", 0, |[a, _], index| edge_momentum(a, index)),
        );
        assert!(
            maps.iter()
                .any(|map| map.shifts.iter().flatten().any(|&c| c != 0))
        );
        let reflected = group(vec![
            bubble("g0", 0, |[a, _], index| edge_momentum(a, index)),
            bubble("g1", 0, |[_, b], index| edge_momentum(b, index)),
        ]);
        assert_eq!(
            partition(&reflected).0,
            vec![vec![(0, "1".to_owned()), (1, "1".to_owned())]]
        );
        let odd =
            |[a, b]: [EdgeId; 2], index: &Atom| edge_momentum(a, index) - edge_momentum(b, index);
        let even =
            |[a, b]: [EdgeId; 2], index: &Atom| edge_momentum(a, index) + edge_momentum(b, index);
        assert!(
            group(vec![bubble("g0", 0, odd), bubble("g1", 1, odd)])
                .groups
                .is_empty()
        );
        assert_eq!(
            group(vec![bubble("g0", 0, even), bubble("g1", 1, even)])
                .groups
                .len(),
            1
        );
    }

    #[test]
    fn component_samples_keep_their_substituted_relabelling() {
        // Samples keep momentum components as symbols, so the samples of `Q_M^0 Q_M^1` are
        // polynomials in them, compared as they are written. Such a numerator is relabelled
        // in the expression and sampled at the sample points, exactly as before the moved
        // points, and its topology keeps the per-pair search. A numerator of vectors only is
        // sampled at the moved points.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        let component = |edge: EdgeId, index: i64| {
            FunctionBuilder::new(kinematics_symbols::momentum())
                .add_arg(edge.0 as i64)
                .add_arg(AIND_SYMBOLS.cind.call_args([index]))
                .finish()
        };
        let bubble = |name: &str, loop_line: usize| {
            amplitude_bubble(&model, name, [25, 45], loop_line, false, |[m, _], _| {
                component(m, 0) * component(m, 1)
            })
        };
        let (through_m, through_n) = (bubble("g0", 0), bubble("g1", 1));
        let candidate = RoutedPropagators::of(&through_n, &model, &options).unwrap();
        let relabelling = candidate
            .relabellings_onto(&RoutedPropagators::of(&through_m, &model, &options).unwrap())
            .remove(0);
        for diagram in [&through_n, &shifted_bubble(&model, "g2", false)] {
            let numerator = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            let routed = super::normalize_momentum_routing(diagram, &numerator).unwrap();
            let symbolic = has_momentum_components(&routed, true);
            let mut lazy = LazySamples::new(&routed, diagram, &options)
                .relabelled(relabelling.clone(), candidate.connections.clone());
            let samples = lazy.first(2).unwrap().to_vec();
            // The written samples of the two paths can coincide; the path taken is the rule.
            assert_eq!(lazy.substituted.is_some(), symbolic);
            let substituted = relabelling.apply(&routed, &candidate.connections).unwrap();
            let moved = MovedPoint {
                relabelling: &relabelling,
                connections: &candidate.connections,
            };
            for (sample, value) in samples.iter().enumerate() {
                let expected = if symbolic {
                    super::evaluate_tensor_sample(&substituted, diagram, &options, sample)
                } else {
                    evaluate_tensor_sample_at(&routed, diagram, &options, sample, Some(moved))
                }
                .unwrap();
                assert_eq!(value.expression(), expected.expression());
            }
            assert_eq!(symbolic, std::ptr::eq(diagram, &through_n));
        }
        let (grouped, trace) = grouped_as_per_pair(|| {
            group_diagrams(
                vec![
                    DiagramPair::Shared(through_m.clone()),
                    DiagramPair::Shared(through_n.clone()),
                ],
                &model,
                &Grouping::UpToScalar(options.clone()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        });
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(trace.per_pair_topologies, 1);
        assert_eq!(trace.orbits, 0);
    }

    /// A vacuum sunset of an M line and two N lines, with numerator `Q_e^2` of its line
    /// `numerator_line` (0 the M line, 1 and 2 the N lines in insertion order) and the loop
    /// momenta through the lines `loop_lines`.
    fn marked_sunset(
        model: &Arc<Model>,
        name: &str,
        numerator_line: usize,
        loop_lines: [usize; 2],
    ) -> FeynmanDiagram {
        let mut builder = FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(model), name));
        let interaction = model.vertex_rule_id("V").unwrap();
        let left = builder.add_vertex(DiagramVertex::interaction("left", interaction));
        let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
        let lines = [25, 45, 45].map(|pdg| {
            builder.add_edge(left, right, DiagramEdge::new(particle(model, pdg), false))
        });
        let index = Minkowski {}
            .new_rep(4)
            .to_symbolic([feynkit_graph::symbols::hedge_index().call((0_i64, 1_i64))]);
        let momentum = edge_momentum(lines[numerator_line], &index);
        let diagram = builder
            .builder
            .numerator(
                feynkit_graph::NumeratorInterface::admit(&momentum * &momentum, None).unwrap(),
            )
            .build()
            .unwrap();
        // Building keeps the order of the lines.
        let built = diagram.edges().map(|(id, _, _)| id).collect::<Vec<_>>();
        diagram
            .with_loop_momentum_edges(&loop_lines.map(|line| built[line]))
            .unwrap()
    }

    #[test]
    fn canonical_frames_compose_the_master_frame_after_the_self_map() {
        // Sunsets whose numerators mark one N line, in routings through the M line or through
        // both N lines. Their canonical frames differ from their own and the marked lines
        // are matched only by exchanging the N lines, so the master orbit is M o F_M o g, with
        // g the exchange applied first: g o F_M routes another point.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        let diagrams = [
            marked_sunset(&model, "g0", 1, [0, 1]),
            marked_sunset(&model, "g1", 2, [1, 2]),
            marked_sunset(&model, "g2", 2, [0, 1]),
            marked_sunset(&model, "g3", 1, [2, 0]),
        ];
        let moved = diagrams
            .iter()
            .filter(|diagram| !framed(&model, &options, diagram).1.to_own.is_identity())
            .count();
        assert!(moved >= 2);
        let (grouped, trace) = grouped_as_per_pair(|| {
            group_diagrams(
                diagrams.iter().cloned().map(DiagramPair::Shared).collect(),
                &model,
                &Grouping::Identical(options.clone()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        });
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members.len(), 4);
        assert!(trace.comparisons > 0);
        assert_eq!(trace.per_pair_topologies, 0);
    }

    #[test]
    fn native_samples_decide_as_when_all_are_evaluated() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let scalars = scalar_names(&model);
        let error =
            |error: TensorInferenceError| GroupingError::TopologyConstruction(error.to_string());
        let prepared = |diagram: &FeynmanDiagram| {
            let numerator = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            let routed = super::normalize_momentum_routing(diagram, &numerator).unwrap();
            PreparedNumerator {
                exact: routed.clone(),
                sample_source: routed,
                samples: Vec::new(),
                evaluator: SharedEvaluator::default(),
            }
        };
        // Bubbles with the numerators Q_M.e, 2 Q_M.e and -Q_M.e in one routing, and Q_M.e in
        // the other, which no ratio maps onto the first.
        let diagrams = [
            scaled_shifted_bubble(&model, "g0", true, 1),
            scaled_shifted_bubble(&model, "g1", true, 2),
            scaled_shifted_bubble(&model, "g2", true, -1),
            scaled_shifted_bubble(&model, "g3", false, 1),
        ];
        let numerators = diagrams.iter().map(prepared).collect::<Vec<_>>();
        let complete = diagrams
            .iter()
            .zip(&numerators)
            .map(|(diagram, numerator)| PreparedNumerator {
                exact: numerator.exact.clone(),
                sample_source: numerator.sample_source.clone(),
                samples: numerical_tensor_samples(&numerator.sample_source, diagram, &options)
                    .unwrap(),
                evaluator: SharedEvaluator::default(),
            })
            .collect::<Vec<_>>();
        let all = options.number_of_numerical_samples;
        for canonical in [false, true] {
            let options = GraphGroupingOptions {
                check_canonical_numerator: canonical,
                ..options.clone()
            };
            for mode in [
                ComparisonMode::Identical,
                ComparisonMode::UpToSign,
                ComparisonMode::UpToScalar,
            ] {
                let deciding = if matches!(mode, ComparisonMode::UpToScalar) {
                    2
                } else {
                    1
                };
                for candidate in 0..diagrams.len() {
                    for master in 0..diagrams.len() {
                        let native = |index: usize| {
                            NativeSamples::new(
                                &numerators[index],
                                &diagrams[index],
                                &options,
                                Vec::new(),
                            )
                        };
                        let (lazy_candidate, lazy_master) = (native(candidate), native(master));
                        let lazily = super::compare(
                            &lazy_candidate,
                            &lazy_master,
                            mode,
                            &options,
                            &scalars,
                            error,
                        )
                        .unwrap();
                        let at_once = compare(
                            &complete[candidate],
                            &complete[master],
                            mode,
                            &options,
                            &scalars,
                        )
                        .unwrap();
                        assert_eq!(
                            lazily, at_once,
                            "{candidate} {master} {deciding} {canonical}"
                        );
                        // A rejected pair reads only its deciding samples, unless the exact
                        // quotient needs every sample.
                        let read = lazy_candidate.evaluated.borrow().len();
                        if lazily.is_some() {
                            assert_eq!(read, all);
                        } else if !canonical {
                            assert_eq!(read, deciding);
                        }
                    }
                }
            }
        }
        // A disagreement only in the last sample rejects the pair, also when it is read last.
        let mut perturbed = complete[1].samples.clone();
        perturbed[all - 1] = perturbed[all - 1]
            .with_checked_expression(3 * perturbed[all - 1].expression())
            .unwrap();
        let frozen = NativeSamples::new(&numerators[1], &diagrams[1], &options, perturbed);
        let master = NativeSamples::new(&numerators[0], &diagrams[0], &options, Vec::new());
        assert!(
            super::compare(
                &frozen,
                &master,
                ComparisonMode::UpToScalar,
                &options,
                &scalars,
                error
            )
            .unwrap()
            .is_none()
        );
    }

    #[test]
    fn parameter_point_values_refute_only_what_exact_samples_refute() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let run = Run::default().threads(1);
        let scalars = scalar_names(&model);
        let (mass, other) = (parse!("UFO::M"), parse!("UFO::N"));
        let at_point =
            |name: &str| Atom::num(parameter_point_value(name, options.numerical_sample_seed));
        let ratio = mass.pow(2) / &other;
        // `coefficient * Q.e` in one of two routings, between which no ratio exists.
        let numerator = |name: &str, shifted: bool, coefficient: &Atom| {
            let diagram = scaled_shifted_bubble(&model, name, shifted, 1);
            let projected = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            let routed = super::normalize_momentum_routing(&diagram, &projected).unwrap();
            let sample_source = routed
                .with_produced_expression(coefficient * routed.expression())
                .unwrap();
            let prepared = PreparedNumerator {
                exact: sample_source.clone(),
                sample_source,
                samples: Vec::new(),
                evaluator: SharedEvaluator::default(),
            };
            (diagram, prepared)
        };
        let vanishing = &mass - at_point("UFO::M");
        let numerators = [
            numerator("g0", true, &Atom::one()),
            numerator("g1", true, &ratio),
            numerator("g2", true, &-Atom::one()),
            numerator("g3", false, &Atom::one()),
            numerator("g4", false, &(&mass + &other)),
            // Vanishes at the parameter point, although it is no zero numerator.
            numerator("g5", true, &vanishing),
        ];
        let leading = |index: usize, mode: ComparisonMode| {
            let (diagram, prepared) = &numerators[index];
            LeadingSamples::of(
                &prepared.sample_source,
                diagram,
                &options,
                &run,
                mode,
                &SampleDomain::default(),
            )
            .unwrap()
        };
        for mode in [
            ComparisonMode::Identical,
            ComparisonMode::UpToSign,
            ComparisonMode::UpToScalar,
        ] {
            for candidate in 0..numerators.len() {
                for master in 0..numerators.len() {
                    let native = |index: usize| {
                        let (diagram, prepared) = &numerators[index];
                        NativeSamples::new(prepared, diagram, &options, Vec::new())
                    };
                    let compared = |candidate: &NativeSamples<'_>, master: &NativeSamples<'_>| {
                        super::compare(candidate, master, mode, &options, &scalars, |error| {
                            GroupingError::TopologyConstruction(error.to_string())
                        })
                        .unwrap()
                    };
                    let exactly = compared(&native(candidate), &native(master));
                    let points = [candidate, master].map(|index| leading(index, mode).point);
                    let refuted = points[0].refutes(&points[1], mode);
                    assert!(!(refuted && exactly.is_some()), "{candidate} {master}");
                    let [screened_candidate, screened_master] = [candidate, master]
                        .map(|index| native(index).with_point(leading(index, mode).point));
                    assert_eq!(compared(&screened_candidate, &screened_master), exactly);
                    // A refuted pair evaluates no exact sample.
                    assert_eq!(
                        screened_candidate.evaluated.borrow().is_empty(),
                        refuted,
                        "{candidate} {master}"
                    );
                }
            }
        }
        // The recorded ratio is the exact one, and two routings are told apart at the point.
        let mode = ComparisonMode::UpToScalar;
        let points = (0..numerators.len())
            .map(|index| leading(index, mode))
            .collect::<Vec<_>>();
        assert!(points[1].point.admits(&points[0].point, mode));
        assert!(points[3].point.refutes(&points[0].point, mode));
        assert!(
            points[1]
                .point
                .refutes(&points[0].point, ComparisonMode::UpToSign)
        );
        // A value that is not zero spares the exact sample; one that is zero decides nothing.
        assert!(
            points[..5]
                .iter()
                .all(|leading| leading.exact.is_empty() && !leading.vanish)
        );
        assert_eq!((points[5].exact.len(), points[5].vanish), (1, false));
        assert!(!points[5].point.refutes(&points[0].point, mode));
    }

    #[test]
    fn parameter_point_needs_exact_closed_numerical_samples() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions::default();
        let run = Run::default().threads(1);
        let diagram = diagram(&model, "g0", "1", 25, 25);
        let values = |expression: &str, options: &GraphGroupingOptions| {
            let numerator = SymbolicTensor::from_produced_parts(
                parse!(expression),
                PartialStructure::from_logical_slots([]),
            )
            .unwrap();
            ParameterPointSamples::of(
                &numerator,
                &diagram,
                options,
                &run,
                2,
                &SharedEvaluator::default(),
            )
            .unwrap()
            .0
        };
        assert_eq!(values("UFO::M^2/UFO::N + 2^(1/2)", &options).len(), 2);
        // A decimal coefficient, a symbol that is no parameter, and an undefined value.
        assert!(values("0.5*UFO::M", &options).is_empty());
        assert!(values("UFO::M*feynkit_grouping_test::x", &options).is_empty());
        let pole = parameter_point_value("UFO::M", options.numerical_sample_seed);
        assert!(values(&format!("1/(UFO::M-{pole})"), &options).is_empty());
        // Roots keep the identities between them, and one outside the field has no value.
        assert_eq!(
            values("18^(1/2)*UFO::M", &options),
            values("3*2^(1/2)*UFO::M", &options)
        );
        assert_eq!(values("18^(1/2)*UFO::M", &options).len(), 2);
        assert!(values("3^(1/2)*UFO::M", &options).is_empty());
        // Color invariants are resolved inside modular reduction without symbolic power
        // evaluation or unrestricted factorization.
        let values_of = |expression: Atom| {
            let numerator = SymbolicTensor::from_produced_parts(
                expression,
                PartialStructure::from_logical_slots([]),
            )
            .unwrap();
            ParameterPointSamples::of(
                &numerator,
                &diagram,
                &options,
                &run,
                2,
                &SharedEvaluator::default(),
            )
            .unwrap()
            .0
        };
        assert_eq!(
            values_of(Atom::var(CS.nc).pow(Atom::num(4_294_967_296_u64))),
            vec![ModularScalar::new_re(Mersenne61::new(3).pow(4_294_967_296)); 2]
        );
        assert_eq!(
            values_of(Atom::var(CS.nc) * color_idx!(2, cof!(RS.d_))),
            vec![ModularScalar::new_re(Mersenne61::new(3) / Mersenne61::new(2)); 2]
        );
        let huge_radicand = (Atom::var(CS.nc) + parse!("10^30")).pow(Atom::num(1) / Atom::num(2));
        assert!(values_of(huge_radicand).is_empty());
        // The samples themselves substitute numbers already.
        let numerical = GraphGroupingOptions {
            fully_numerical_substitution: true,
            ..options
        };
        assert!(values("UFO::M^2", &numerical).is_empty());
    }

    /// The values at the parameter point of the numerators that `expressions` write from the
    /// contracted momentum `Q.e` of a bubble, in a model with the further parameters `UFO::a`
    /// and `UFO::c_val`.
    fn parameter_point_values<const N: usize>(
        expressions: [fn(&Atom) -> Atom; N],
    ) -> [ParameterPointSamples; N] {
        let mut definition: Value = serde_json::from_str(GROUPING_MODEL).unwrap();
        let parameters = definition["parameters"].as_array_mut().unwrap();
        for name in ["a", "c_val"] {
            parameters.push(json!({
                "name": name, "lhablock": null, "lhacode": null, "nature": "external",
                "parameter_type": "complex", "value": [1.0, 0.0], "expression": null
            }));
        }
        let model = Arc::new(Model::from_json(&definition.to_string()).unwrap());
        let options = GraphGroupingOptions::default();
        let run = Run::default().threads(1);
        let diagram = scaled_shifted_bubble(&model, "g0", true, 1);
        let projected = diagram
            .numerator()
            .unwrap()
            .try_mul(diagram.projector())
            .unwrap();
        let routed = super::normalize_momentum_routing(&diagram, &projected).unwrap();
        expressions.map(|expression| {
            let numerator = routed
                .with_produced_expression(expression(routed.expression()))
                .unwrap();
            let values = ParameterPointSamples::of(
                &numerator,
                &diagram,
                &options,
                &run,
                2,
                &SharedEvaluator::default(),
            )
            .unwrap();
            assert_eq!(values.0.len(), 2);
            values
        })
    }

    #[test]
    fn parameter_point_handles_multiple_parameters() {
        let [master, proportional, different, zero] = parameter_point_values([
            |tensor| parse!("UFO::c_val + UFO::a") * tensor + parse!("UFO::c_val"),
            // `UFO::a` times the master, with its first coefficient distributed.
            |tensor| {
                parse!("UFO::a*UFO::c_val") * tensor
                    + parse!("UFO::a^2") * tensor
                    + parse!("UFO::a*UFO::c_val")
            },
            |tensor| parse!("UFO::a") * tensor + parse!("UFO::c_val"),
            |tensor| {
                parse!("UFO::c_val + UFO::a") * tensor
                    - parse!("UFO::c_val") * tensor
                    - parse!("UFO::a") * tensor
            },
        ]);
        let mode = ComparisonMode::UpToScalar;
        assert!(!proportional.refutes(&master, mode));
        assert!(different.refutes(&master, mode));
        assert!(proportional.proves_nonzero(0));
        assert!((0..2).all(|sample| !zero.proves_nonzero(sample)));
    }

    #[test]
    fn parameter_point_evaluates_conjugated_parameters() {
        let [factored, expanded, unit, zero] = parameter_point_values([
            |tensor| parse!("conj(UFO::a)*(UFO::M + conj(UFO::c_val))") * tensor,
            |tensor| {
                parse!("conj(UFO::a)*UFO::M") * tensor
                    + parse!("conj(UFO::a)*conj(UFO::c_val)") * tensor
            },
            |tensor| tensor.clone(),
            |tensor| {
                parse!("conj(UFO::a) + UFO::M") * tensor
                    - parse!("conj(UFO::a)") * tensor
                    - parse!("UFO::M") * tensor
            },
        ]);
        for mode in [
            ComparisonMode::Identical,
            ComparisonMode::UpToSign,
            ComparisonMode::UpToScalar,
        ] {
            assert!(!factored.refutes(&expanded, mode));
        }
        assert!(factored.proves_nonzero(0));
        assert!(!factored.refutes(&unit, ComparisonMode::UpToScalar));
        assert!((0..2).all(|sample| !zero.proves_nonzero(sample)));
    }

    #[test]
    fn shared_results_are_computed_once_and_errors_are_not_kept() {
        let shared = SharedResults::<u8, u8>::default();
        assert_eq!(shared.get_or_compute(1, |_| Err("failed")), Err("failed"));
        assert_eq!(shared.get_or_compute(1, |key| Ok::<_, ()>(key + 1)), Ok(2));
        assert_eq!(shared.get_or_compute(1, |_| Err("not called")), Ok(2));
    }

    #[test]
    fn zero_detection_reads_the_samples_up_to_the_first_nonzero_one() {
        // A numerator that vanishes at its first sample and not at its second is not zero:
        // zero detection reads on to the first sample that does not vanish.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        let square =
            |[m, _]: [EdgeId; 2], index: &Atom| edge_momentum(m, index) * edge_momentum(m, index);
        let routed = |diagram: &FeynmanDiagram| {
            super::normalize_momentum_routing(diagram, diagram.numerator().unwrap()).unwrap()
        };
        let probe = amplitude_bubble(&model, "g0", [25, 45], 0, false, square);
        let first = super::evaluate_tensor_sample(&routed(&probe), &probe, &options, 0)
            .unwrap()
            .expression()
            .clone();
        let diagram = amplitude_bubble(&model, "g0", [25, 45], 0, false, |lines, index| {
            square(lines, index) - &first
        });
        let samples = (0..2)
            .map(|sample| {
                super::evaluate_tensor_sample(&routed(&diagram), &diagram, &options, sample)
                    .unwrap()
                    .expression()
                    .expand()
            })
            .collect::<Vec<_>>();
        assert!(samples[0].is_zero());
        assert!(!samples[1].is_zero());
        let grouped = group_diagrams(
            vec![DiagramPair::Shared(diagram)],
            &model,
            &Grouping::UpToScalar(options),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(grouped.groups.len(), 1);
    }

    #[test]
    fn shared_evaluators_sample_as_fresh_evaluations() {
        // One evaluator per numerator serves every point of its relabellings: at each
        // self-map of the canonical routing and each sample it gives exactly the sample that
        // a fresh evaluation gives, for an affine shift, two loops, open color sectors and
        // model parameters, with and without their numerical substitution.
        let model = Arc::new(model());
        let routed = |diagram: &FeynmanDiagram| {
            let numerator = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            super::normalize_momentum_routing(diagram, &numerator).unwrap()
        };
        let color = feynkit_graph::NumeratorInterface::admit(
            test_atom("spenso::g(spenso::coad(8,a),spenso::coad(8,b))"),
            None,
        )
        .unwrap();
        let spectator =
            feynkit_graph::NumeratorInterface::admit(test_atom("(UFO::M+UFO::N)^3+UFO::M"), None)
                .unwrap();
        let bubble = shifted_bubble(&model, "g0", false);
        let sunset = mass_routed_sunset(&model, "g1", false);
        let numerators = [
            (bubble.clone(), routed(&bubble)),
            (sunset.clone(), routed(&sunset)),
            (sunset.clone(), routed(&sunset).try_mul(&color).unwrap()),
            (bubble.clone(), routed(&bubble).try_mul(&spectator).unwrap()),
        ];
        for fully_numerical in [false, true] {
            let options = GraphGroupingOptions {
                check_canonical_numerator: false,
                fully_numerical_substitution: fully_numerical,
                ..GraphGroupingOptions::default()
            };
            for (diagram, numerator) in &numerators {
                let (_, frame, maps) = framed(&model, &options, diagram);
                let connections = &frame.propagators.connections;
                let externals = connections.len();
                let evaluator =
                    SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                        .unwrap();
                let shared = SharedEvaluator::default();
                for map in &maps {
                    let to_candidate = frame.to_own.compose(map, externals);
                    let moved = MovedPoint {
                        relabelling: &to_candidate,
                        connections,
                    };
                    let mut lazily = LazySamples::new(numerator, diagram, &options)
                        .relabelled(to_candidate.clone(), connections.clone())
                        .sharing(&shared);
                    let lazily = lazily.first(usize::MAX).unwrap().to_vec();
                    for (sample, lazy) in lazily.iter().enumerate() {
                        let fresh = evaluate_tensor_sample_at(
                            numerator,
                            diagram,
                            &options,
                            sample,
                            Some(moved),
                        )
                        .unwrap();
                        let reused = evaluator
                            .evaluate(diagram, &options, sample, Some(moved))
                            .unwrap();
                        assert_eq!(reused.expression(), fresh.expression());
                        assert_eq!(reused.structure(), fresh.structure());
                        assert_eq!(lazy.expression(), fresh.expression());
                    }
                }
            }
        }
    }

    /// The closed-color physical SM Dirac trace of the 1-loop forward cross section of
    /// Z -> d d~, routed canonically, with the diagram it belongs to.
    fn sm_dirac_trace() -> (FeynmanDiagram, SymbolicTensor<PartialStructure>) {
        let run = Run::default().threads(1);
        let mut sm_model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        sm_model.simplify_zero_values().unwrap();
        let sm_model = Arc::new(sm_model);
        let built = Process::new([23_i64], [1_i64, -1])
            .cross_section(crate::Loops::forward(1..=1))
            .with_topology(crate::TopologyRules::new().with_max_vertices(2))
            .generate(Arc::clone(&sm_model), &run)
            .unwrap()
            .build(&crate::NumeratorOptions::default(), &run)
            .unwrap();
        let sm_diagram = &built.diagrams()[0];
        let prefactor = sm_diagram
            .numerator_prefactor()
            .claim_private_indices(symbols::numerator_prefactor_scope())
            .unwrap();
        let projector = sm_diagram
            .projector()
            .claim_private_indices(symbols::projector_scope())
            .unwrap();
        let complete = sm_diagram
            .numerator()
            .unwrap()
            .try_mul(&prefactor)
            .unwrap()
            .try_mul(&projector)
            .unwrap();
        let complete = complete
            .with_checked_expression(sm_model.expand_couplings(complete.expression()))
            .unwrap();
        let color_reps = [
            ColorAdjoint {}.into(),
            ColorFundamental {}.into(),
            ColorSextet {}.into(),
        ];
        let algebra = AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            contract: AlgebraContraction::Selected(color_reps.to_vec()),
            ..Default::default()
        };
        let simplified = complete.simplify_algebra(&algebra).unwrap();
        let routed = super::normalize_momentum_routing(sm_diagram, &simplified).unwrap();
        (sm_diagram.clone(), routed)
    }

    #[test]
    fn samples_do_not_depend_on_the_contraction_order() {
        let model = Arc::new(model());
        let options = GraphGroupingOptions::default();
        let run = Run::default().threads(1);
        for diagram in [
            shifted_bubble(&model, "g0", false),
            mass_routed_sunset(&model, "g1", false),
        ] {
            let numerator = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            let spectator = NumeratorInterface::admit(test_atom("(UFO::M+UFO::N)^3+UFO::M"), None);
            let numerator = super::normalize_momentum_routing(&diagram, &numerator)
                .unwrap()
                .try_mul(&spectator.unwrap())
                .unwrap();
            let shared = SharedEvaluator::default();
            let evaluator = shared.lowered(&numerator, &diagram, &options, 0).unwrap();
            for sample in 0..options.number_of_numerical_samples {
                let [exact, point] =
                    [SampleExecutionMode::Exact, SampleExecutionMode::Point].map(|mode| {
                        evaluator
                            .evaluate_at(&diagram, &options, sample, None, mode)
                            .unwrap()
                    });
                assert_eq!(exact.expression(), point.expression());
                assert_eq!(exact.structure(), point.structure());
            }
            // Later samples, also of a clone, reuse the evaluator lowered first.
            let copy = shared.clone();
            copy.sample(&numerator, &diagram, &options, 1, None)
                .unwrap();
            assert!(ptr::eq(
                evaluator,
                copy.lowered(&numerator, &diagram, &options, 1).unwrap()
            ));
        }

        // Closed-color physical SM Dirac trace (Z -> d d~ 1-loop forward cross section):
        // point pre-screening followed by exact sampling through the same SharedEvaluator must
        // agree with a fresh evaluator under both contraction orders.
        let (sm_diagram, routed) = sm_dirac_trace();
        let sm_diagram = &sm_diagram;
        let shared = SharedEvaluator::default();
        let point_samples =
            ParameterPointSamples::of(&routed, sm_diagram, &options, &run, 2, &shared).unwrap();
        assert_eq!(point_samples.0.len(), 2);
        let fresh =
            SampleEvaluator::new(&routed, sm_diagram, &options, 0, &SampleDomain::default())
                .unwrap();
        for sample in 0..2 {
            let from_shared = shared
                .sample(&routed, sm_diagram, &options, sample, None)
                .unwrap();
            let from_fresh_exact = fresh
                .evaluate_at(
                    sm_diagram,
                    &options,
                    sample,
                    None,
                    SampleExecutionMode::Exact,
                )
                .unwrap();
            let from_fresh_point = fresh
                .evaluate_at(
                    sm_diagram,
                    &options,
                    sample,
                    None,
                    SampleExecutionMode::Point,
                )
                .unwrap();
            assert_eq!(from_shared.expression(), from_fresh_exact.expression());
            assert_eq!(from_shared.expression(), from_fresh_point.expression());
            assert_eq!(from_shared.structure(), from_fresh_exact.structure());
        }
    }

    #[test]
    fn recorded_contraction_orders_replay_as_fresh_contractions() {
        // The first sample of a mode records the contraction order of every sector and later
        // samples replay it, also at other parameters: each gives exactly the sample of an
        // evaluator that has recorded nothing, which searches its order at that sample.
        let model = Arc::new(model());
        let color = NumeratorInterface::admit(
            test_atom("spenso::g(spenso::coad(8,a),spenso::coad(8,b))"),
            None,
        )
        .unwrap();
        let spectator =
            NumeratorInterface::admit(test_atom("(UFO::M+UFO::N)^3+UFO::M"), None).unwrap();
        let routed = |diagram: &FeynmanDiagram| {
            let numerator = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            super::normalize_momentum_routing(diagram, &numerator).unwrap()
        };
        let bubble = shifted_bubble(&model, "g0", false);
        let sunset = mass_routed_sunset(&model, "g1", false);
        let (sm_diagram, sm_trace) = sm_dirac_trace();
        let numerators = [
            (bubble.clone(), routed(&bubble).try_mul(&spectator).unwrap()),
            (sunset.clone(), routed(&sunset).try_mul(&color).unwrap()),
            (sm_diagram, sm_trace),
        ];
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let parameters = ScalarValues::from([
            (symbol!("UFO::M"), Atom::num(7)),
            (symbol!("UFO::N"), Atom::num(11)),
        ]);
        for (diagram, numerator) in &numerators {
            let evaluator =
                SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                    .unwrap();
            assert!(!evaluator.sectors.is_empty());
            for mode in [SampleExecutionMode::Exact, SampleExecutionMode::Point] {
                let plans = |evaluator: &SampleEvaluator| {
                    evaluator
                        .sectors
                        .iter()
                        .map(|sector| match mode {
                            SampleExecutionMode::Point => sector.point_plan.get().cloned(),
                            SampleExecutionMode::Exact => sector.exact_plan.get().cloned(),
                        })
                        .collect::<Option<Vec<_>>>()
                };
                assert!(plans(&evaluator).is_none());
                let fresh_at = |sample: usize, values: Option<&ScalarValues>| {
                    SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                        .unwrap()
                        .evaluate_with_scalars(diagram, &options, sample, None, values, mode)
                        .unwrap()
                };
                for sample in 0..options.number_of_numerical_samples {
                    let replayed = evaluator
                        .evaluate_at(diagram, &options, sample, None, mode)
                        .unwrap();
                    let recorded = plans(&evaluator).unwrap();
                    assert!(recorded.iter().any(|plan| plan.operation_count() > 0));
                    let fresh = fresh_at(sample, None);
                    assert_eq!(replayed.expression(), fresh.expression());
                    assert_eq!(replayed.structure(), fresh.structure());

                    // Samples at other parameters replay the recorded orders.
                    let replayed = evaluator
                        .evaluate_with_scalars(
                            diagram,
                            &options,
                            sample,
                            None,
                            Some(&parameters),
                            mode,
                        )
                        .unwrap();
                    assert_eq!(
                        replayed.expression(),
                        fresh_at(sample, Some(&parameters)).expression()
                    );
                }
            }
        }
        // Concurrent first-time plan recording under Rayon must agree with serial execution.
        let (diagram, numerator) = &numerators[2];
        let parallel_run = Run::default().threads(4);
        let concurrent =
            SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                .unwrap();
        let sample_indices: Vec<usize> = (0..options.number_of_numerical_samples).collect();
        let parallel_results = parallel_run.map_ordered(sample_indices.clone(), |sample| {
            concurrent
                .evaluate_at(diagram, &options, sample, None, SampleExecutionMode::Exact)
                .unwrap()
        });
        let serial =
            SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                .unwrap();
        for (sample, parallel) in sample_indices.into_iter().zip(parallel_results) {
            let expected = serial
                .evaluate_at(diagram, &options, sample, None, SampleExecutionMode::Exact)
                .unwrap();
            assert_eq!(parallel.expression(), expected.expression());
            assert_eq!(parallel.structure(), expected.structure());
        }
    }

    #[test]
    fn modular_samples_are_the_residues_of_exact_samples() {
        // The samples at the parameter point are the images of the exact ones, for sectors with
        // color factors, chiral traces, conjugates and roots, whether a sample records the
        // contraction order or replays it.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let sunset = mass_routed_sunset(&model, "g1", false);
        let sunset_numerator = sunset
            .numerator()
            .unwrap()
            .try_mul(sunset.projector())
            .unwrap();
        let sunset_numerator =
            super::normalize_momentum_routing(&sunset, &sunset_numerator).unwrap();
        let (sm_diagram, sm_trace) = sm_dirac_trace();
        assert!(
            [AGS.gamma5, AGS.projm, AGS.projp]
                .iter()
                .any(|chiral| sm_trace.expression().contains_symbol(*chiral))
        );
        let factor = |expression: &str| NumeratorInterface::admit(test_atom(expression), None);
        let closed_color = factor(
            "UFO::M + 18^(1/2)*spenso::g(spenso::coad(8,a),spenso::coad(8,b))
                *spenso::g(spenso::coad(8,a),spenso::coad(8,b))",
        )
        .unwrap();
        let conjugated = factor("conj(UFO::M)*2^(1/2) + 1i*UFO::N^2").unwrap();
        for (diagram, numerator) in [
            (&sunset, sunset_numerator.try_mul(&closed_color).unwrap()),
            (&sunset, sunset_numerator.try_mul(&conjugated).unwrap()),
            (&sm_diagram, sm_trace.clone()),
            (&sm_diagram, sm_trace.try_mul(&conjugated).unwrap()),
        ] {
            let point = numerator
                .expression()
                .get_all_symbols(false)
                .into_iter()
                .filter(|symbol| symbol.get_namespace() == "UFO")
                .map(|symbol| {
                    let value = parameter_point_value(symbol.get_name(), 0);
                    (symbol, Mersenne61::new(value))
                })
                .collect::<HashMap<_, _>>();
            let exact =
                SampleEvaluator::new(&numerator, diagram, &options, 0, &SampleDomain::default())
                    .unwrap();
            let modular = exact.modular_at_parameters(&point).unwrap();
            assert_eq!(modular.sectors.len(), exact.sectors.len());
            assert!(
                modular
                    .sectors
                    .iter()
                    .all(|sector| sector.plan.get().is_none())
            );
            for sample in 0..options.number_of_numerical_samples {
                let expected = exact
                    .evaluate_at(diagram, &options, sample, None, SampleExecutionMode::Exact)
                    .unwrap();
                let expected =
                    ModularScalar::reduce_atom(expected.expression().as_view(), &|symbol| {
                        point.get(&symbol).copied()
                    });
                assert!(expected.is_some_and(|value| !value.is_zero()));
                let recorded = modular.evaluate_at(diagram, &options, sample).unwrap();
                assert_eq!(recorded, expected);
                assert!(
                    modular
                        .sectors
                        .iter()
                        .all(|sector| sector.plan.get().is_some())
                );
                let replayed = modular.evaluate_at(diagram, &options, sample).unwrap();
                assert_eq!(replayed, expected);
                let fresh = exact.modular_at_parameters(&point).unwrap();
                assert_eq!(
                    fresh.evaluate_at(diagram, &options, sample).unwrap(),
                    expected
                );
            }
        }

        // An open color structure is no number.
        let open_color = factor("spenso::g(spenso::coad(8,a),spenso::coad(8,b))").unwrap();
        let open = sunset_numerator.try_mul(&open_color).unwrap();
        let open =
            SampleEvaluator::new(&open, &sunset, &options, 0, &SampleDomain::default()).unwrap();
        assert!(open.modular_at_parameters(&HashMap::new()).is_none());
        // A numerator without sectors vanishes at every point.
        let empty = ModularEvaluator {
            sectors: Vec::new(),
            functions: ModularEvaluator::functions(),
        };
        assert_eq!(
            empty.evaluate_at(&sunset, &options, 0).unwrap(),
            Some(ModularScalar::default())
        );
    }

    #[test]
    fn scalar_substitution_replaces_only_equal_variables() {
        let [wildcard, plain] =
            ["a_", "a"].map(|name| symbol!(format!("feynkit_grouping_test::{name}")));
        let head = symbol!("feynkit_grouping_test::f");
        let [wildcard_value, plain_value] = [wildcard, plain].map(Atom::var);
        let other = test_atom("feynkit_grouping_test::b");
        let expression = head.call(&wildcard_value) * plain_value.pow(2) + &other * &wildcard_value;
        let values = ScalarValues::from([(wildcard, Atom::num(3))]);
        assert_eq!(
            substitute_scalars(expression.as_view(), &values),
            head.call(3) * plain_value.pow(2) + Atom::num(3) * &other
        );
        assert_eq!(
            substitute_scalars(expression.as_view(), &ScalarValues::new()),
            expression
        );
    }

    #[test]
    fn constant_library_knows_representations_registered_later() {
        constant_tensor_library();
        let late = LibraryRep::new_dual("feynkit_grouping_test::late").unwrap();
        let identity = ExplicitKey::<GroupingIndex>::from_iter(
            [late.new_rep(3), late.dual().new_rep(3)],
            ETS.metric,
            None,
        );
        assert!(constant_tensor_library().contains_key(identity.canonical()));
    }

    #[test]
    fn collected_lowering_samples_as_the_written_numerator() {
        // Lorentz parts are lowered from their collected factors. On numerators whose vertex
        // factors recur in the terms of a coupling sum, as admission leaves them, the lowered
        // network holds each factor once, as the factored numerator's does; on every numerator
        // the samples equal those of the network lowered as written, at every self-map point.
        let model = Arc::new(model());
        let routed = |diagram: &FeynmanDiagram| {
            let numerator = diagram
                .numerator()
                .unwrap()
                .try_mul(diagram.projector())
                .unwrap();
            super::normalize_momentum_routing(diagram, &numerator).unwrap()
        };
        let dummy = Minkowski {}
            .new_rep(4)
            .to_symbolic([Atom::var(symbol!("feynkit_grouping_test::d"))]);
        let couplings = [test_atom("UFO::M"), test_atom("UFO::N")];
        let vertex = |[m, n]: [EdgeId; 2]| edge_momentum(m, &dummy) * edge_momentum(n, &dummy);
        let distributed = amplitude_bubble(&model, "g0", [25, 45], 1, true, |lines, index| {
            let vertex = vertex(lines);
            (&couplings[0] * &vertex + &couplings[1] * &vertex) * edge_momentum(lines[1], index)
        });
        let factored = amplitude_bubble(&model, "g1", [25, 45], 1, true, |lines, index| {
            vertex(lines) * (&couplings[0] + &couplings[1]) * edge_momentum(lines[1], index)
        });
        let color = feynkit_graph::NumeratorInterface::admit(
            test_atom("spenso::g(spenso::coad(8,a),spenso::coad(8,b))"),
            None,
        )
        .unwrap();
        let spectator =
            feynkit_graph::NumeratorInterface::admit(test_atom("(UFO::M+UFO::N)^3+UFO::M"), None)
                .unwrap();
        let bubble = shifted_bubble(&model, "g2", false);
        let sunset = mass_routed_sunset(&model, "g3", false);
        let numerators = [
            (distributed.clone(), routed(&distributed)),
            (
                distributed.clone(),
                routed(&distributed).try_mul(&color).unwrap(),
            ),
            (bubble.clone(), routed(&bubble)),
            (sunset.clone(), routed(&sunset).try_mul(&color).unwrap()),
            (bubble.clone(), routed(&bubble).try_mul(&spectator).unwrap()),
        ];
        let nodes = |evaluator: &SampleEvaluator| {
            evaluator
                .sectors
                .iter()
                .map(|sector| sector.network.graph.graph.iter_node_ids().count())
                .sum::<usize>()
        };
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let collected = SampleEvaluator::new(
            &numerators[0].1,
            &distributed,
            &options,
            0,
            &SampleDomain::default(),
        )
        .unwrap();
        let written = sample_lowering::written(|| {
            SampleEvaluator::new(
                &numerators[0].1,
                &distributed,
                &options,
                0,
                &SampleDomain::default(),
            )
            .unwrap()
        });
        let as_factored = sample_lowering::written(|| {
            SampleEvaluator::new(
                &routed(&factored),
                &factored,
                &options,
                0,
                &SampleDomain::default(),
            )
            .unwrap()
        });
        assert_eq!(nodes(&collected), nodes(&as_factored));
        assert!(nodes(&collected) < nodes(&written));
        for fully_numerical in [false, true] {
            let options = GraphGroupingOptions {
                check_canonical_numerator: false,
                fully_numerical_substitution: fully_numerical,
                ..GraphGroupingOptions::default()
            };
            for (diagram, numerator) in &numerators {
                let (_, frame, maps) = framed(&model, &options, diagram);
                let connections = &frame.propagators.connections;
                let collected =
                    SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                        .unwrap();
                let written = sample_lowering::written(|| {
                    SampleEvaluator::new(numerator, diagram, &options, 0, &SampleDomain::default())
                        .unwrap()
                });
                for map in &maps {
                    let to_candidate = frame.to_own.compose(map, connections.len());
                    let moved = MovedPoint {
                        relabelling: &to_candidate,
                        connections,
                    };
                    for sample in 0..options.number_of_numerical_samples {
                        let collected = collected
                            .evaluate(diagram, &options, sample, Some(moved))
                            .unwrap();
                        let written = written
                            .evaluate(diagram, &options, sample, Some(moved))
                            .unwrap();
                        // Samples are written canonically, so equal values are equal atoms.
                        assert_eq!(collected.structure(), written.structure());
                        assert_eq!(collected.expression(), written.expression());
                    }
                }
            }
        }
    }

    /// The value of the scalar numerator that `numerator` writes on a bubble of two lines of
    /// `species`, at the first canonical sample point of that bubble's topology.
    fn at_first_canonical_point(
        model: &Arc<Model>,
        species: [i64; 2],
        projected: bool,
        options: &GraphGroupingOptions,
        numerator: impl Fn([EdgeId; 2], &Atom) -> Atom,
    ) -> Atom {
        let probe = amplitude_bubble(model, "probe", species, 0, projected, numerator);
        let frame = framed(model, options, &probe).1;
        let moved = MovedPoint {
            relabelling: &frame.to_own,
            connections: &frame.propagators.connections,
        };
        let numerator = probe
            .numerator()
            .unwrap()
            .try_mul(probe.projector())
            .unwrap();
        let routed = super::normalize_momentum_routing(&probe, &numerator).unwrap();
        evaluate_tensor_sample_at(&routed, &probe, options, 0, Some(moved))
            .unwrap()
            .expression()
            .clone()
    }

    #[test]
    fn sample_pairs_that_both_vanish_do_not_fix_the_ratio() {
        // A master and a candidate in the two
        // routings of one bubble, with numerators X - c and 2 (X - c), X = Q_M^2 and c its
        // value at the first canonical sample point: both vanish there, so that pair says
        // nothing about their ratio, which every other point gives as 2.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 3,
            ..GraphGroupingOptions::default()
        };
        let square =
            |[m, _]: [EdgeId; 2], index: &Atom| edge_momentum(m, index) * edge_momentum(m, index);
        let first = at_first_canonical_point(&model, [25, 45], false, &options, square);
        let numerator = |scale: i64| {
            let first = first.clone();
            move |lines: [EdgeId; 2], index: &Atom| {
                Atom::num(scale) * (square(lines, index) - &first)
            }
        };
        let master = amplitude_bubble(&model, "g0", [25, 45], 0, false, numerator(1));
        let candidate = amplitude_bubble(&model, "g1", [25, 45], 1, false, numerator(2));
        let (grouped, _) = grouped_as_per_pair(|| {
            group_diagrams(
                vec![
                    DiagramPair::Shared(master.clone()),
                    DiagramPair::Shared(candidate.clone()),
                ],
                &model,
                &Grouping::UpToScalar(options.clone()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        });
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(grouped.groups.len(), 1);
        let ratio = &grouped.groups[0].members[1].ratio;
        assert!(
            *ratio == Atom::num(2) || *ratio == Atom::num((1, 2)),
            "{ratio}"
        );
    }

    #[test]
    fn groups_odd_after_a_vanishing_first_sample_integrate_to_zero() {
        // For the odd test: the odd numerator
        // (Q_phi - Q_chi) . e of the equal-mass bubble times Y - y, with Y = Q_phi^2 + Q_chi^2
        // even under the exchange k -> p - k and y its value at the first canonical sample
        // point. The numerator and its image both vanish there; the other points show it odd.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 3,
            ..GraphGroupingOptions::default()
        };
        let dummy = Minkowski {}
            .new_rep(4)
            .to_symbolic([Atom::var(symbol!("feynkit_grouping_test::d"))]);
        let even = move |[phi, chi]: [EdgeId; 2]| {
            edge_momentum(phi, &dummy) * edge_momentum(phi, &dummy)
                + edge_momentum(chi, &dummy) * edge_momentum(chi, &dummy)
        };
        let first =
            at_first_canonical_point(&model, [25, 35], false, &options, |lines, _| even(lines));
        let odd = amplitude_bubble(&model, "g0", [25, 35], 0, true, |[phi, chi], index| {
            (edge_momentum(phi, index) - edge_momentum(chi, index)) * (even([phi, chi]) - &first)
        });
        for grouping in [
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options.clone()),
        ] {
            let (grouped, _) = grouped_as_per_pair(|| {
                group_diagrams(
                    vec![DiagramPair::Shared(odd.clone())],
                    &model,
                    &grouping,
                    false,
                    &Run::default(),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap()
            });
            assert_eq!(grouped.zero_numerator_count, 0);
            assert!(grouped.groups.is_empty());
        }
    }

    #[test]
    fn zero_detection_stays_at_the_native_sample_points() {
        // The seed-3 case: a numerator can vanish at the canonical sample point of its
        // topology and not at its own. Zero detection and admission read the own points, so
        // the numerator is kept, as the per-pair search keeps it.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 1,
            ..GraphGroupingOptions::default()
        };
        let square =
            |[m, _]: [EdgeId; 2], index: &Atom| edge_momentum(m, index) * edge_momentum(m, index);
        let routed = |diagram: &FeynmanDiagram| {
            super::normalize_momentum_routing(diagram, diagram.numerator().unwrap()).unwrap()
        };
        // The routing whose canonical frame is not its own.
        let (loop_line, frame) = [0, 1]
            .into_iter()
            .map(|line| {
                let probe = amplitude_bubble(&model, "g0", [25, 45], line, false, square);
                (line, framed(&model, &options, &probe).1)
            })
            .find(|(_, frame)| !frame.to_own.is_identity())
            .unwrap();
        let canonical = |diagram: &FeynmanDiagram| {
            let moved = MovedPoint {
                relabelling: &frame.to_own,
                connections: &frame.propagators.connections,
            };
            evaluate_tensor_sample_at(&routed(diagram), diagram, &options, 0, Some(moved))
                .unwrap()
                .expression()
                .clone()
        };
        let probe = amplitude_bubble(&model, "g0", [25, 45], loop_line, false, square);
        let at_canonical = canonical(&probe);
        let diagram = amplitude_bubble(&model, "g0", [25, 45], loop_line, false, |lines, index| {
            square(lines, index) - &at_canonical
        });
        assert!(canonical(&diagram).expand().is_zero());
        let native =
            super::evaluate_tensor_sample(&routed(&diagram), &diagram, &options, 0).unwrap();
        assert!(!native.expression().expand().is_zero());
        let (grouped, _) = grouped_as_per_pair(|| {
            group_diagrams(
                vec![DiagramPair::Shared(diagram.clone())],
                &model,
                &Grouping::UpToScalar(options.clone()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
        });
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(grouped.groups.len(), 1);
    }

    #[test]
    fn candidates_that_vanish_at_the_points_of_their_master_stay_ungrouped() {
        // With X = Q_M^2 and r_i its value at the master's
        // sample point i, the candidate (X - r_0)(X - r_1)(X - r_2) vanishes at all three
        // points and not at its own, so admission keeps it. The master X - r_0 vanishes at the
        // first point only. Skipping that pair left two that agreed on the quotient 0, and the
        // candidate was grouped as zero times the master: dropped from the sum.
        let model = Arc::new(model());
        let sampled = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 3,
            ..GraphGroupingOptions::default()
        };
        let square =
            |[m, _]: [EdgeId; 2], index: &Atom| edge_momentum(m, index) * edge_momentum(m, index);
        let probe = amplitude_bubble(&model, "probe", [25, 45], 1, false, square);
        let routed_probe =
            super::normalize_momentum_routing(&probe, probe.numerator().unwrap()).unwrap();
        let roots = (0..3)
            .map(|sample| {
                super::evaluate_tensor_sample(&routed_probe, &probe, &sampled, sample)
                    .unwrap()
                    .expression()
                    .clone()
            })
            .collect::<Vec<_>>();
        assert!(roots[1..].iter().all(|root| root != &roots[0]));
        let master = amplitude_bubble(&model, "g1", [25, 45], 1, false, |lines, index| {
            square(lines, index) - &roots[0]
        });
        let candidate = amplitude_bubble(&model, "g0", [25, 45], 0, false, |lines, index| {
            let x = square(lines, index);
            Atom::product(roots.iter().map(|root| &x - root))
        });
        // The master orders first, so the candidate is compared at the master's points.
        assert!(
            routed_denominators(&master, &model, &sampled, false).unwrap()
                < routed_denominators(&candidate, &model, &sampled, false).unwrap()
        );
        let exact = GraphGroupingOptions {
            number_of_numerical_samples: 3,
            ..exact_options()
        };
        for options in [sampled, exact] {
            let (grouped, _) = grouped_as_per_pair(|| {
                group_diagrams(
                    vec![
                        DiagramPair::Shared(candidate.clone()),
                        DiagramPair::Shared(master.clone()),
                    ],
                    &model,
                    &Grouping::UpToScalar(options.clone()),
                    false,
                    &Run::default(),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap()
            });
            assert_eq!(grouped.zero_numerator_count, 0);
            assert_eq!(
                grouped.groups.len(),
                2,
                "{:?}, exact: {}",
                partition(&grouped),
                options.check_canonical_numerator
            );
        }
    }

    #[test]
    fn swapped_propagator_frames_group_after_loop_relabelling() {
        let model = Arc::new(model());
        // The same vacuum sunset in two loop frames: k_0 runs through the M propagator in
        // one and through an N propagator in the other, so equal topologies route different
        // propagators through the same basis position, as for the swapped MZ/MW ghost lines
        // of the full-SM vacuum. Relabelling the second frame's loop momenta maps all three
        // propagators and the numerator onto the first.
        let through_m = mass_routed_sunset(&model, "g0", true);
        let through_n = mass_routed_sunset(&model, "g1", false);
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        assert_ne!(
            routed_denominators(&through_m, &model, &options, false).unwrap(),
            routed_denominators(&through_n, &model, &options, false).unwrap()
        );
        let relabellings = RoutedPropagators::of(&through_n, &model, &options)
            .unwrap()
            .relabellings_onto(&RoutedPropagators::of(&through_m, &model, &options).unwrap());
        // The two N lines can be exchanged and the loop momenta inverted.
        assert_eq!(relabellings.len(), 4);
        assert!(relabellings.iter().all(LoopRelabelling::is_unimodular));
        let grouped = group_diagrams(
            vec![through_m, through_n]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(options),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members.len(), 2);
        assert_eq!(grouped.groups[0].members[1].ratio, Atom::one());
    }

    /// A sewn bubble with propagators M and N, one beam carrier and numerator
    /// `1 + sign * k.p`, with k the M line. Reversing the carrier reverses the
    /// external flow: the N propagator changes from `(k+p)^2-N^2` to `(k-p)^2-N^2`.
    fn sewn_parity_bubble(
        model: &Arc<Model>,
        name: &str,
        reverse: bool,
        sign: i64,
    ) -> FeynmanDiagram {
        let mut builder = FeynmanDiagram::builder(model.clone(), name);
        let vertex = |name: &str| DiagramVertex {
            name: name.to_owned(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
        };
        let a = builder.add_vertex(vertex("A"));
        let z = builder.add_vertex(vertex("B"));
        let mut beam = DiagramEdge::new(particle(model, 21), false);
        beam.external = Some(leg("incoming", 0, ExternalState::Incoming, 0));
        let (source, target) = if reverse { (z, a) } else { (a, z) };
        builder.add_edge(source, target, beam).unwrap();
        for pdg in [25, 45] {
            builder
                .add_edge(a, z, DiagramEdge::new(particle(model, pdg), false))
                .unwrap();
        }
        let diagram = builder.build().unwrap();
        let (left, right) = diagram.half_edges().partition(|half_edge| {
            diagram
                .underlying()
                .node_id(diagram.half_edge_id(*half_edge).unwrap())
                .0
                == target.0
        });
        let diagram = diagram.with_cut_partitions(vec![(left, right)]).unwrap();
        let k = diagram
            .edges()
            .find(|(_, _, edge)| edge.particle == particle(model, 25))
            .unwrap()
            .0;
        let p = diagram
            .edges()
            .find(|(_, _, edge)| edge.external.is_some())
            .unwrap()
            .0;
        let mu = Minkowski {}
            .new_rep(4)
            .to_symbolic([feynkit_graph::symbols::vertex_index().call((0, 9))]);
        let q = |edge: EdgeId| {
            FunctionBuilder::new(kinematics_symbols::momentum())
                .add_arg(edge.0 as i64)
                .add_arg(mu.clone())
                .finish()
        };
        diagram
            .with_loop_momentum_edges(&[k])
            .unwrap()
            .with_numerator(
                SymbolicTensor::infer(Atom::one() + Atom::num(sign) * q(k) * q(p)).unwrap(),
            )
            .unwrap()
    }

    #[test]
    fn sewn_flow_reversal_is_compared_after_loop_inversion() {
        // Left/right identification gives the
        // bubble and its carrier reversal one denominator key. That key is the loop
        // inversion k -> -k of the reversed bubble, so its numerator `1 + k.p` becomes
        // `1 - k.p` there: the two integrands are not proportional.
        let model = Arc::new(model());
        let sampled = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..Default::default()
        };
        // The canonical numerator is prepared from the same transported routing.
        for options in [sampled, exact_options()] {
            let group = |reversed_sign| {
                let a = sewn_parity_bubble(&model, "a", false, 1);
                let b = sewn_parity_bubble(&model, "b", true, reversed_sign);
                assert_ne!(
                    routed_denominators(&a, &model, &options, false).unwrap(),
                    routed_denominators(&b, &model, &options, false).unwrap()
                );
                assert_eq!(
                    routed_denominators(&a, &model, &options, true).unwrap(),
                    routed_denominators(&b, &model, &options, true).unwrap()
                );
                group_diagrams(
                    vec![DiagramPair::Shared(a), DiagramPair::Shared(b)],
                    &model,
                    &Grouping::UpToScalar(options.clone()),
                    true,
                    &Run::default(),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap()
            };
            assert_eq!(group(1).groups.len(), 2);
            // The reversed bubble with numerator `1 - k.p` is the same integrand after k -> -k.
            let grouped = group(-1);
            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(grouped.groups[0].members.len(), 2);
            assert_eq!(grouped.groups[0].members[1].ratio, Atom::one());
        }
    }

    #[test]
    fn every_spelling_of_the_standard_denominator_is_the_mass_class() {
        for momentum in [
            "P",
            "P(1)",
            "P(idx(1,1))",
            "P(dummy(1))",
            "P(dummy(1),idx(1,1))",
            "P('mu',id)",
        ] {
            let phi = |mass: &str| {
                let model = model_with_propagators(&format!(
                    r#"{{"name":"phi_prop","particle":"phi","numerator":"1","denominator":"{momentum}^2-{mass}^2"}}"#
                ));
                let id = particle(&model, 25);
                let mass = model.particle_by_id(id).unwrap().mass;
                (PropagatorClass::of(&model, id).unwrap(), mass)
            };
            let (class, mass) = phi("M");
            assert_eq!(class, PropagatorClass::Pole(Some(mass)), "{momentum}");
            let (other, _) = phi("N");
            assert!(
                matches!(other, PropagatorClass::Denominator(..)),
                "{momentum}"
            );
        }
    }

    /// A group is one integral of its master. So a line without a propagator, whose numerator is
    /// 1, is not in the group of a line that has one, `Mass(id)` is another mass for each
    /// particle, and a denominator that names a width is `P^2 - m^2` with a width only for the
    /// particle that has it.
    #[test]
    fn lines_are_grouped_by_the_form_of_their_denominator_and_their_mass() {
        // phi (25) and chi (35) have the mass M, eta (45) has the mass N; phi and eta have the
        // width N, chi has none
        let mut widths: Value = serde_json::from_str(GROUPING_MODEL).unwrap();
        for wide in [0, 2] {
            widths["particles"][wide]["width"] = json!("N");
        }
        let groups = |denominators: [Option<&str>; 3], pair: [i64; 2]| {
            let mut model = widths.clone();
            model["propagators"] = (["phi", "chi", "eta"].iter().zip(denominators))
                .filter_map(|(name, denominator)| {
                    Some(json!({
                        "name": format!("{name}_prop"), "particle": name,
                        "numerator": "1", "denominator": denominator?,
                    }))
                })
                .collect();
            let model = Arc::new(Model::from_json(&model.to_string()).unwrap());
            let diagrams = pair.map(|pdg| {
                let opposite = pdg == 35 && denominators[1] == Some("M^2-P^2");
                let numerator = if opposite { "-1" } else { "1" };
                diagram(&model, &format!("line_{pdg}"), numerator, pdg, 21)
            });
            group_diagrams(
                diagrams.map(DiagramPair::Shared).into(),
                &model,
                &Grouping::UpToScalar(GraphGroupingOptions::default()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap()
            .groups
            .len()
        };
        let own = Some("P('mu',id)^2-Mass(id)^2");
        let width = Some("P('mu',id)^2-Mass(id)^2+1𝑖*Mass(id)*Width(id)");
        let named = Some("P^2-M^2+1𝑖*M*N");
        let squared = Some("(P^2-Mass(id)^2)^2");
        for (denominators, pair, expected) in [
            ([Some("P^2-M^2"), None, None], [25, 35], 2),
            ([None; 3], [25, 35], 1),
            ([None; 3], [25, 45], 2),
            ([Some("P^2-M^2"), own, None], [25, 35], 1),
            ([own; 3], [25, 35], 1),
            ([own; 3], [25, 45], 2),
            ([width; 3], [25, 35], 2),
            ([width; 3], [25, 45], 2),
            ([named, named, None], [25, 35], 2),
            ([squared; 3], [25, 45], 2),
            ([Some("P^2-M^2"), squared, None], [25, 35], 2),
            // `-1/(M^2-P^2)` is the same line; in one group the two would cancel
            ([Some("P^2-M^2"), Some("M^2-P^2"), None], [25, 35], 2),
        ] {
            assert_eq!(
                groups(denominators, pair),
                expected,
                "{denominators:?}, {pair:?}"
            );
        }
    }

    /// The definition of Z makes it zero, but a parameter card can give it another value. So it is a
    /// mass and a width like every other, before and after such a card.
    #[test]
    fn a_definition_does_not_make_two_lines_equal() {
        for (mass, denominator, groups) in [
            ("Z", "P(1)^2-Z^2", 1),
            ("Z", "P(1)^2-2*Z^2", 2),
            ("Z", "P(1)^2-Z^2+1𝑖*Z*Z", 2),
            ("M", "P(1)^2-M^2", 1),
            ("M", "P(1)^2-M^2+1𝑖*M*Z", 2),
            ("M", "P(1)^2-M^2+2𝑖*M*Z", 2),
        ] {
            let mut model: Value = serde_json::from_str(GROUPING_MODEL).unwrap();
            for (name, expression) in [("Y", "N"), ("Z", "Y-N")] {
                model["parameters"].as_array_mut().unwrap().push(json!({
                    "name": name, "lhablock": null, "lhacode": null, "nature": "internal",
                    "parameter_type": "real", "value": null, "expression": expression,
                }));
            }
            model["particles"][0]["width"] = json!("Z");
            for line in [0, 1] {
                model["particles"][line]["mass"] = json!(mass);
            }
            let standard = format!("P(1)^2-{mass}^2");
            model["propagators"] = [("phi", denominator), ("chi", &standard)]
                .map(|(name, denominator)| {
                    json!({
                        "name": format!("{name}_prop"), "particle": name,
                        "numerator": "1", "denominator": denominator,
                    })
                })
                .into();
            let model = Model::from_json(&model.to_string()).unwrap();
            let mut changed = model.clone();
            let card = ParameterCard::from_json(r#"{"Z": [1.0, 0.0]}"#).unwrap();
            changed.apply_parameter_card(&card).unwrap();
            assert_eq!(changed.parameter("Z").unwrap().value.unwrap().re, 1.0);
            for model in [model, changed].map(Arc::new) {
                for order in [[25, 35], [35, 25]] {
                    let diagrams = order.map(|pdg| {
                        DiagramPair::Shared(diagram(&model, &format!("line_{pdg}"), "1", pdg, 21))
                    });
                    let found = sampled_groups(&model, diagrams.into());
                    assert_eq!(found, groups, "{denominator}, {order:?}");
                }
            }
        }
    }

    /// The lines are compared in a graph where the line of `hp` can be one of `hm` running
    /// backwards. A line that has to be refused as `hp` is not in the group of a good one then, and
    /// a pair with two denominators or two widths is in no group with another particle.
    #[test]
    fn a_line_is_grouped_by_both_entries_of_its_particle_and_antiparticle() {
        let mass = Some("P^2-M^2");
        let width = Some("P^2-M^2+1𝑖*M*N");
        let own_width = Some("P^2-M^2+1𝑖*M*Width(id)");
        let other_width = Some("P^2-M^2+1𝑖*M*M");
        let squared = Some("(P^2-M^2)^2");
        let squared_width = Some("(P^2-M^2+1𝑖*M*Width(id))^2");
        let none = ["ZERO"; 3];
        for (widths, denominators, groups, refused) in [
            (none, [mass, Some("P^2-Mass(id)^2"), squared], 2, true),
            (["N"; 3], [width, width, squared], 2, true),
            // N is the width of phi and hm, but not of hp
            (["N", "N", "ZERO"], [width, mass, width], 2, true),
            // the two entries of a pair need not agree about the width
            (["N"; 3], [width, mass, width], 2, false),
            (["N"; 3], [width; 3], 1, false),
            (["N", "N", "M"], [width, mass, other_width], 2, false),
            (["N", "N", "M"], [own_width; 3], 2, false),
            (none, [mass, mass, None], 1, false),
            (none, [squared; 3], 1, true),
            (["N", "M", "M"], [own_width; 3], 2, false),
            (["N", "M", "M"], [squared_width; 3], 2, true),
            (
                ["ZERO", "ZERO", "N"],
                [squared_width, mass, squared_width],
                2,
                true,
            ),
        ] {
            let model = model_with_charged_lines(widths, denominators);
            let [hp, hm] = [37, -37].map(|pdg| model.particle_by_id(particle(&model, pdg)));
            let [hp, hm] = [hp.unwrap(), hm.unwrap()];
            for order in [[25, -37], [-37, 25]] {
                let diagrams = order.map(|pdg| {
                    DiagramPair::Shared(diagram(&model, &format!("line_{pdg}"), "1", pdg, 21))
                });
                assert_eq!(
                    sampled_groups(&model, diagrams.into()),
                    groups,
                    "{widths:?}, {denominators:?}, {order:?}"
                );
            }
            // zero only if its two lines are the same line
            let bubble = DiagramPair::Shared(odd_bubble(&model, "g0", [25, -37]));
            assert_eq!(
                sampled_groups(&model, vec![bubble]),
                groups - 1,
                "{widths:?}, {denominators:?}"
            );
            let form = |line| std::mem::discriminant(&model.line_form(line).unwrap());
            assert_eq!(form(hp), form(hm), "{widths:?}, {denominators:?}");
            for line in [hp, hm] {
                assert_eq!(model.validate_denominator(line).is_err(), refused);
            }
        }
    }

    /// The diagrams get their numerators directly. The first two rows are `1/D` and `-1/(-D)`, which
    /// are equal; the third has a line with a width and one without. A group of both diagrams, which
    /// compares only the numerators, would drop them. The last row is one line with one entry in
    /// both directions.
    #[test]
    fn different_lines_do_not_cancel() {
        let mass = Some("P^2-M^2");
        let negative = Some("M^2-P^2");
        let width = Some("P^2-M^2+1𝑖*M*N");
        let (none, wide) = (["ZERO"; 3], ["N"; 3]);
        for (widths, denominators, lines, groups) in [
            (none, [negative, negative, mass], [(25, "-1"), (37, "1")], 2),
            (none, [mass, negative, mass], [(37, "1"), (-37, "-1")], 2),
            (wide, [width, mass, width], [(25, "1"), (-37, "-1")], 2),
            (wide, [width; 3], [(37, "1"), (-37, "1")], 1),
        ] {
            let model = model_with_charged_lines(widths, denominators);
            let class = |pdg| PropagatorClass::of(&model, particle(&model, pdg)).unwrap();
            let [(first, _), (second, _)] = lines;
            assert_eq!(class(first) == class(second), groups == 1, "{lines:?}");
            for order in [[0, 1], [1, 0]] {
                let diagrams = order.map(|index| {
                    let (pdg, numerator) = lines[index];
                    let name = format!("line_{pdg}");
                    DiagramPair::Shared(diagram(&model, &name, numerator, pdg, 21))
                });
                assert_eq!(
                    sampled_groups(&model, diagrams.into()),
                    groups,
                    "{widths:?}, {denominators:?}, {lines:?}, {order:?}"
                );
            }
        }
    }

    /// Only `hp` has an entry. It is the one of `hm` for the opposite momentum, which makes another
    /// line of it if the denominator is not even.
    #[test]
    fn an_odd_denominator_of_the_antiparticle_runs_backwards() {
        for (denominator, groups) in [("P^2-M^2+M*P", 2), ("P^2-M^2", 1), ("(P^2-M^2)^2", 1)] {
            let model = model_with_charged_lines(["ZERO"; 3], [None, None, Some(denominator)]);
            let diagrams = [37, -37].map(|pdg| {
                DiagramPair::Shared(diagram(&model, &format!("line_{pdg}"), "1", pdg, 21))
            });
            assert_eq!(
                sampled_groups(&model, diagrams.into()),
                groups,
                "{denominator}"
            );
        }
    }

    /// [`odd_bubble`] is zero only if its two lines are the same line. Otherwise it is kept, and an
    /// amplitude refuses it.
    #[test]
    fn a_bubble_of_two_different_lines_is_not_zero() {
        let mass = Some("P^2-M^2");
        let squared = Some("(P^2-M^2)^2");
        let odd = Some("P^2-M^2+M*P");
        for (denominators, lines, groups) in [
            ([mass; 3], [25, -37], 0),
            ([mass, mass, squared], [25, -37], 1),
            ([squared, squared, mass], [25, 37], 1),
            ([None, None, mass], [37, -37], 0),
            ([None, None, odd], [37, -37], 1),
        ] {
            let model = model_with_charged_lines(["ZERO"; 3], denominators);
            let bubble = DiagramPair::Shared(odd_bubble(&model, "g0", lines));
            assert_eq!(
                sampled_groups(&model, vec![bubble]),
                groups,
                "{denominators:?}, {lines:?}"
            );
            let line = model.particle_by_id(particle(&model, -37)).unwrap();
            assert_eq!(model.validate_denominator(line).is_err(), groups == 1);
        }
    }

    /// Two squared masses of equal value are two masses: one of them can change alone.
    #[test]
    fn lines_with_different_squared_masses_of_equal_value_are_not_grouped() {
        let mut definition: serde_json::Value = serde_json::from_str(GROUPING_MODEL).unwrap();
        definition["schema_version"] = json!(2);
        let parameters = definition["parameters"].as_array_mut().unwrap();
        parameters.extend(["m2", "n2"].map(|name| {
            json!({
                "name": name, "lhablock": null, "lhacode": null, "nature": "external",
                "parameter_type": "real", "value": [4.0, 0.0], "expression": null
            })
        }));
        for (index, squared) in [(0, "m2"), (1, "m2"), (2, "n2")] {
            let particle = &mut definition["particles"][index];
            particle["mass"] = json!("ZERO");
            particle["mass_squared"] = json!(squared);
        }
        let model = Arc::new(Model::from_json(&definition.to_string()).unwrap());
        let class = |pdg| PropagatorClass::of(&model, particle(&model, pdg)).unwrap();
        assert_eq!(class(25), class(35));
        assert_ne!(class(25), class(45));
        for (lines, groups) in [([25, 35], 1), ([25, 45], 2)] {
            let diagrams = lines.map(|pdg| diagram(&model, &format!("line_{pdg}"), "1", pdg, 21));
            let grouped = group_diagrams(
                diagrams.map(DiagramPair::Shared).into(),
                &model,
                &Grouping::UpToScalar(GraphGroupingOptions::default()),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), groups, "{lines:?}");
        }
    }

    #[test]
    fn sewn_reversal_keeps_oriented_loop_lines_apart() {
        // The sewn reversal is compared through
        // the loop inversion k -> -k of the numerator, which also inverts the loop-basis line.
        // With the oriented propagator D(q) = q^2 - M^2 + M q on that line, the reversed bubble
        // with numerator `1 - k.p` has D(-k) after the inversion, where the bubble `1 + k.p`
        // has D(k): the two integrands differ and must keep different keys.
        let model = |momentum: &str| {
            Arc::new(model_with_propagators(&format!(
                r#"{{"name":"phi_prop","particle":"phi","numerator":"1","denominator":"({momentum})^2-M^2+M*{momentum}"}}"#
            )))
        };
        let [indexed, bare] = [model("P(idx(1,1))"), model("P")];
        for oriented in [&indexed, &bare] {
            assert!(matches!(
                PropagatorClass::of(oriented, particle(oriented, 25)).unwrap(),
                PropagatorClass::Particle(_)
            ));
        }
        let sampled = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..Default::default()
        };
        for (oriented, options) in [
            (&indexed, sampled.clone()),
            (&indexed, exact_options()),
            (&bare, sampled),
            (&bare, exact_options()),
        ] {
            let a = sewn_parity_bubble(oriented, "a", false, 1);
            let b = sewn_parity_bubble(oriented, "b", true, -1);
            let grouped = group_diagrams(
                vec![
                    DiagramPair::Shared(a.clone()),
                    DiagramPair::Shared(b.clone()),
                ],
                oriented,
                &Grouping::UpToScalar(options.clone()),
                true,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), 2);
            assert_ne!(
                routed_denominators(&a, oriented, &options, true).unwrap(),
                routed_denominators(&b, oriented, &options, true).unwrap()
            );
        }
    }

    #[test]
    fn sewn_reversal_keeps_every_oriented_line_apart() {
        // Variants: the oriented propagator on the shifted line
        // only (the N line, which carries the external momentum), and on both lines. The loop
        // inversion of the reversed bubble reverses each oriented line against the bubble's, so
        // the reversal has another key and stays apart for either numerator sign, in sampled
        // and in exact mode. The identical bubble shares the key and groups.
        let phi = r#"{"name":"phi_prop","particle":"phi","numerator":"1","denominator":"(UFO::{}::P(UFO::{}::idx(1,1)))^2+-1*UFO::{}::M^2+UFO::{}::M*UFO::{}::P(UFO::{}::idx(1,1))"}"#;
        let eta = r#"{"name":"eta_prop","particle":"eta","numerator":"1","denominator":"(UFO::{}::P(UFO::{}::idx(1,1)))^2+-1*UFO::{}::N^2+UFO::{}::N*UFO::{}::P(UFO::{}::idx(1,1))"}"#;
        let sampled = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..Default::default()
        };
        for propagators in [eta.to_owned(), format!("{phi},{eta}")] {
            let oriented = Arc::new(model_with_propagators(&propagators));
            assert!(matches!(
                PropagatorClass::of(&oriented, particle(&oriented, 45)).unwrap(),
                PropagatorClass::Particle(_)
            ));
            let a = sewn_parity_bubble(&oriented, "a", false, 1);
            for (reverse, sign) in [(true, -1), (true, 1), (false, 1)] {
                let b = sewn_parity_bubble(&oriented, "b", reverse, sign);
                let case = format!("{propagators}, reversed: {reverse}, sign: {sign}");
                assert_eq!(
                    routed_denominators(&a, &oriented, &sampled, true).unwrap()
                        == routed_denominators(&b, &oriented, &sampled, true).unwrap(),
                    !reverse,
                    "{case}"
                );
                for options in [sampled.clone(), exact_options()] {
                    let grouped = group_diagrams(
                        vec![
                            DiagramPair::Shared(a.clone()),
                            DiagramPair::Shared(b.clone()),
                        ],
                        &oriented,
                        &Grouping::UpToScalar(options),
                        true,
                        &Run::default(),
                        false,
                        DiagramLabels::default(),
                    )
                    .unwrap();
                    assert_eq!(grouped.groups.len(), if reverse { 2 } else { 1 }, "{case}");
                }
            }
        }
    }

    #[test]
    fn cancellation_during_beam_image_preparation_keeps_sources_ungrouped() {
        // Two exchange-invariant two-beam diagrams
        // with numerators 1 and 2 and factors +1 and -1 sum to -1. Cancelling on the first
        // image preparation must not let placeholder images cancel that weight.
        let model = Arc::new(model());
        let mut builder = FeynmanDiagram::builder(model.clone(), "beams");
        let vertex = |name: &str| DiagramVertex {
            name: name.to_owned(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
        };
        let a = builder.add_vertex(vertex("a"));
        let z = builder.add_vertex(vertex("z"));
        for beam in 0..2 {
            let mut edge = DiagramEdge::new(particle(&model, 25), false);
            edge.external = Some(leg(
                &format!("beam{beam}"),
                beam,
                ExternalState::Incoming,
                beam,
            ));
            builder.add_edge(a, z, edge).unwrap();
        }
        builder
            .add_edge(a, z, DiagramEdge::new(particle(&model, 25), false))
            .unwrap();
        let diagram = builder.build().unwrap();
        let (left, right) = diagram.half_edges().partition(|half_edge| {
            diagram
                .underlying()
                .node_id(diagram.half_edge_id(*half_edge).unwrap())
                .0
                == z.0
        });
        let unit = diagram.with_cut_partitions(vec![(left, right)]).unwrap();
        let double = unit
            .clone()
            .with_numerator_prefactor(SymbolicTensor::infer(Atom::num(2)).unwrap())
            .with_overall_factor(Atom::num(-1));
        for cancel in [false, true] {
            let polls = AtomicUsize::new(0);
            // The fifth poll is the first image preparation.
            let run = Run::default()
                .threads(1)
                .cancellation_check(move || cancel && polls.fetch_add(1, Ordering::SeqCst) >= 4);
            let pair = |diagram: &FeynmanDiagram| {
                (
                    DiagramPair::Shared(diagram.clone()),
                    Some(DiagramPair::Shared(diagram.clone())),
                )
            };
            let grouped = group_diagrams_with_beam_images(
                vec![pair(&unit), pair(&double)],
                &model,
                &Grouping::Identical(exact_options()),
                false,
                &run,
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(run.cancellation_requested(), cancel);
            assert_eq!(grouped.zero_numerator_count, 0);
            assert_eq!(grouped.groups.len(), 2, "cancel {cancel}");
            for (source, group) in grouped.groups.iter().enumerate() {
                assert_eq!(group.members.len(), 1);
                assert_eq!(group.members[0].source_diagram, source);
                assert_eq!(group.members[0].ratio, Atom::one());
            }
        }
    }

    #[test]
    fn groups_numerators_up_to_sign() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![
                diagram(&model, "g0", "x+y", 25, 25).with_overall_factor(Atom::num(2)),
                diagram(&model, "g1", "-x-y", 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::UpToSign(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members[1].ratio, test_atom("-1"));
    }

    #[test]
    fn scalar_ratio_is_member_over_master() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![
                diagram(&model, "g0", "x+y", 25, 25),
                diagram(&model, "g1", "2*x+2*y", 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::UpToScalar(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members[1].ratio, test_atom("2"));
    }

    // Frozen DIS19 local factors and signed routes; only legacy particle IDs
    // were translated to names. The restricted SM keeps the source mass classes.
    fn sampled_quotient_physical_pair() -> (Arc<Model>, Vec<FeynmanDiagram>) {
        let mut model = Model::standard_model();
        let root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
            .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
            .map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../.."));
        let card =
            ParameterCard::from_path(root.join("assets/models/json/sm/restrict_default.json"))
                .unwrap();
        model.apply_parameter_card(&card).unwrap();
        model.simplify_zero_values().unwrap();
        let model = Arc::new(model);
        let diagrams = [
            include_str!("../tests/fixtures/sampled_quotient/GL29.dot"),
            include_str!("../tests/fixtures/sampled_quotient/GL68.dot"),
        ]
        .map(|dot| FeynmanDiagram::from_dot(Arc::clone(&model), dot).unwrap())
        .to_vec();
        for diagram in &diagrams {
            for (_, _, edge) in diagram.edges() {
                let mass = model.particle_by_id(edge.particle).unwrap().mass;
                assert_eq!(model.parameter_by_id(mass).unwrap().name, "ZERO");
            }
            assert_eq!(
                evaluate_overall_factor(diagram.overall_factor().as_view()),
                -Atom::one()
            );
        }
        let [master, candidate] = diagrams.as_slice() else {
            unreachable!()
        };
        assert_eq!(
            master.loop_momentum_basis(),
            candidate.loop_momentum_basis()
        );
        assert_eq!(master.projector(), candidate.projector());
        assert_eq!(
            master.numerator_prefactor(),
            candidate.numerator_prefactor()
        );
        for ((id, vertex), (other_id, other)) in master.vertices().zip(candidate.vertices()) {
            assert_eq!(id, other_id);
            let ratio = Atom::num(if id.0 == 0 { -2_i64 } else { 1 });
            assert_eq!(
                model
                    .expand_couplings(other.numerator.expression())
                    .collect_factors(),
                (ratio * model.expand_couplings(vertex.numerator.expression())).collect_factors(),
                "exact local coupling/factor witness at vertex {id:?}",
            );
        }
        for ((id, endpoints, edge), (other_id, other_endpoints, other)) in
            master.edges().zip(candidate.edges())
        {
            assert_eq!((id, endpoints), (other_id, other_endpoints));
            assert_eq!(edge.numerator, other.numerator);
        }
        (model, diagrams)
    }

    #[test]
    fn sampled_quotient_groups_physical_local_factors() {
        const REGISTRATION: &str = "FEYNKIT_QUOTIENT_REGISTRATION";
        if let Ok(case) = env::var(REGISTRATION) {
            let (order, threads) = case.split_once(':').unwrap();
            let threads = threads.parse::<usize>().unwrap();
            assert!(matches!(order, "forward" | "reverse"));
            assert!([1, 8, 32].contains(&threads));
            // #209 preserves valid native Named indices. Deliberately construct
            // public reversible aliases, and use them in the actual physical inputs.
            let cooking = CookSettings::indices()
                .with_source_filter(CookSourceFilter::AnyFunction)
                .with_mode(CookMode::ReversibleEncoding);
            let mut labels = (0..18).collect::<Vec<i64>>();
            if order == "reverse" {
                labels.reverse();
            }
            let mut registered = BTreeMap::new();
            let mut replacements = Vec::new();
            for &label in &labels {
                let payload = function!(symbols::hedge_index(), label, 1);
                let AtomView::Fun(function) = payload.as_view() else {
                    unreachable!()
                };
                let cooked = cooking.cook_function(function).unwrap();
                let AtomView::Var(variable) = cooked.as_view() else {
                    panic!("explicit codec did not create an index symbol")
                };
                registered.insert(variable.get_symbol(), label);
                replacements.push(Replacement::new(payload, cooked));
            }
            assert_eq!(registered.values().copied().collect::<Vec<_>>(), labels);
            let (model, diagrams) = sampled_quotient_physical_pair();
            let encode = |value: &SymbolicTensor<PartialStructure>| {
                NumeratorInterface::translate::<DiagramError>(value, |atom| {
                    Ok(atom.replace_multiple(&replacements))
                })
                .unwrap()
            };
            let diagrams = diagrams
                .into_iter()
                .map(|diagram| {
                    let vertices = diagram
                        .vertices()
                        .map(|(id, vertex)| (id, encode(&vertex.numerator).into()))
                        .collect::<Vec<_>>();
                    let edges = diagram
                        .edges()
                        .map(|(id, _, edge)| (id, encode(&edge.numerator).into()))
                        .collect::<Vec<_>>();
                    let prefactor = encode(diagram.numerator_prefactor());
                    let projector = encode(diagram.projector());
                    let encoded = diagram
                        .with_numerator_prefactor(prefactor)
                        .with_projector(projector)
                        .with_numerator_fragments(vertices, edges)
                        .unwrap();
                    let mut used = BTreeSet::new();
                    for value in [encoded.numerator().unwrap(), encoded.projector()] {
                        value.expression().visitor(&mut |part| {
                            if let AtomView::Var(variable) = part {
                                let symbol = variable.get_symbol();
                                if registered.contains_key(&symbol) {
                                    used.insert(symbol);
                                }
                            }
                            true
                        });
                    }
                    assert_eq!(
                        used.len(),
                        labels.len(),
                        "all18 actual hedge aliases must occur in the physical input"
                    );
                    encoded
                })
                .collect::<Vec<_>>();
            let master_numerator = diagrams[0].numerator().unwrap().clone();
            let options = GraphGroupingOptions {
                check_canonical_numerator: false,
                ..Default::default()
            };
            let observed = Arc::new(AtomicUsize::new(0));
            let sink = Arc::clone(&observed);
            let caller = thread::current().id();
            let run = Run::default().threads(threads).progress(move |progress| {
                if progress.stage == Stage::GroupingPreparation
                    && progress.completed > 0usize.into()
                {
                    if threads == 1 {
                        assert_eq!(thread::current().id(), caller);
                        assert!(rayon::current_thread_index().is_none());
                    } else {
                        assert_eq!(rayon::current_num_threads(), threads);
                    }
                    sink.fetch_add(1, Ordering::Relaxed);
                }
                GenerationControl::Continue
            });
            let grouped = run
                .in_pool(|| {
                    group_diagrams(
                        diagrams.into_iter().map(DiagramPair::Shared).collect(),
                        &model,
                        &Grouping::UpToScalar(options),
                        true,
                        &run,
                        false,
                        DiagramLabels::default(),
                    )
                })
                .unwrap()
                .unwrap();
            assert!(
                observed.load(Ordering::Relaxed) > 0,
                "physical witness did not observe its actual preparation pool"
            );
            assert_eq!(grouped.groups.len(), 1, "threads={threads}");
            assert_eq!(grouped.groups[0].members.len(), 2);
            assert_eq!(grouped.groups[0].members[0].ratio, Atom::one());
            assert_eq!(grouped.groups[0].members[1].ratio, Atom::num(-2));
            assert_eq!(
                evaluate_overall_factor(grouped.diagrams[0].overall_factor().as_view()),
                Atom::one()
            );
            assert_eq!(grouped.diagrams[0].numerator().unwrap(), &master_numerator);
            let members = grouped.groups[0]
                .members
                .iter()
                .map(|member| {
                    (
                        member.source_diagram,
                        member.ratio.to_canonical_string(),
                        member.overall_factor.to_canonical_string(),
                    )
                })
                .collect::<Vec<_>>();
            let graph: Value =
                serde_json::from_str(&grouped.diagrams[0].to_json().unwrap()).unwrap();
            println!(
                "FEYNKIT_QUOTIENT_RESULT {}",
                serde_json::to_string(&(graph, members)).unwrap()
            );
            return;
        }
        let mut reference = None;
        for order in ["forward", "reverse"] {
            for threads in [1, 8, 32] {
                let case = format!("{order}:{threads}");
                let output = Command::new(env::current_exe().unwrap())
                    .args([
                        "--exact",
                        "grouping::tests::sampled_quotient_groups_physical_local_factors",
                        "--nocapture",
                    ])
                    .env(REGISTRATION, &case)
                    .output()
                    .unwrap();
                assert!(
                    output.status.success()
                        && String::from_utf8_lossy(&output.stdout)
                            .contains("1 passed; 0 failed; 0 ignored"),
                    "{case}: {}\n{}\n{}",
                    output.status,
                    String::from_utf8_lossy(&output.stdout),
                    String::from_utf8_lossy(&output.stderr),
                );
                let text = String::from_utf8(output.stdout).unwrap();
                let snapshot = text
                    .lines()
                    .find(|line| line.starts_with("FEYNKIT_QUOTIENT_RESULT "))
                    .expect(
                        "fresh child did not export its physical graph and exact group members",
                    );
                if let Some(reference) = &reference {
                    assert_eq!(snapshot, reference, "{case}: complete graph/group payload");
                } else {
                    reference = Some(snapshot.to_owned());
                }
            }
        }
    }

    #[test]
    fn sampled_quotient_requires_scalar_interfaces_and_all_samples() {
        #[derive(Deserialize)]
        struct Sample {
            expression: String,
            interface: Option<String>,
        }
        let frozen: [Vec<Sample>; 2] = serde_json::from_str(include_str!(
            "../tests/fixtures/sampled_quotient/prepared_samples.json"
        ))
        .unwrap();
        let [mut master, mut candidate] = frozen.map(|samples| PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: samples
                .into_iter()
                .map(|sample| {
                    let interface = sample
                        .interface
                        .map(|ports| NumeratorInterface::parse(&ports).unwrap());
                    EvaluatedSample::from(
                        NumeratorInterface::admit(test_atom(&sample.expression), interface)
                            .unwrap(),
                    )
                })
                .collect(),
            evaluator: SharedEvaluator::default(),
        });
        let scalars = scalar_names(&Model::standard_model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..Default::default()
        };
        let scalar_ratio = |candidate: &PreparedNumerator, master: &PreparedNumerator| {
            compare(
                candidate,
                master,
                ComparisonMode::UpToScalar,
                &options,
                &scalars,
            )
            .unwrap()
        };
        assert_eq!(master.samples.len(), options.number_of_numerical_samples);
        assert_eq!(scalar_ratio(&candidate, &master), Some(Atom::num(-2)));
        assert!(
            compare(
                &candidate,
                &master,
                ComparisonMode::UpToSign,
                &options,
                &scalars
            )
            .unwrap()
            .is_none()
        );
        let original = candidate.samples.clone();
        candidate.samples = master
            .samples
            .iter()
            .map(|value| value.with_checked_expression(-value.expression()).unwrap())
            .collect();
        assert_eq!(
            compare(
                &candidate,
                &master,
                ComparisonMode::UpToSign,
                &options,
                &scalars
            )
            .unwrap(),
            Some(-Atom::one())
        );

        // All earlier samples agree: a disagreement only in the final sample
        // must still reject the proposed common ratio.
        candidate.samples = original.clone();
        candidate.samples[4] = candidate.samples[4]
            .with_checked_expression(3 * candidate.samples[4].expression())
            .unwrap();
        assert!(scalar_ratio(&candidate, &master).is_none());

        // Perturb one of the two actual color-basis coefficients independently.
        candidate.samples = original.clone();
        let sectors = candidate.samples[0]
            .tensor()
            .coefficient_list(TensorCollectFilter::Reps([
                ColorAdjoint {}.into(),
                ColorFundamental {}.into(),
                ColorSextet {}.into(),
            ]))
            .unwrap();
        assert_eq!(sectors.len(), 2);
        candidate.samples[0] = candidate.samples[0]
            .with_checked_expression(candidate.samples[0].expression() + sectors[0].0.expression())
            .unwrap();
        assert!(scalar_ratio(&candidate, &master).is_none());

        candidate.samples = original.clone();
        // Equal zero expressions must retain distinct declared interfaces;
        // otherwise the finite-sample equality shortcut would accept them.
        candidate.samples[4] = EvaluatedSample::from(
            NumeratorInterface::admit(
                test_atom("spenso::g(spenso::cof(3,other_a),spenso::dind(spenso::cof(3,other_b)))"),
                None,
            )
            .unwrap()
            .with_algebra_result(Atom::Zero)
            .unwrap(),
        );
        master.samples[4] = master.samples[4].with_algebra_result(Atom::Zero).unwrap();
        assert!(candidate.samples[4].expression().is_zero());
        assert!(master.samples[4].expression().is_zero());
        assert!(!InterfaceInference::additive_interfaces_match(
            candidate.samples[4].structure(),
            master.samples[4].structure(),
        ));
        assert!(scalar_ratio(&candidate, &master).is_none());

        // A zero master sample cannot define a nonzero candidate/master ratio.
        candidate.samples = original;
        assert!(scalar_ratio(&candidate, &master).is_none());
    }

    #[test]
    fn sampled_quotient_rejects_undefined_ratios() {
        let scalars = scalar_names(&model());
        for (candidate, master) in [
            (Atom::one(), Atom::Zero),
            (Atom::one() / Atom::Zero, Atom::one()),
            (Atom::Zero / Atom::Zero, Atom::one()),
        ] {
            assert!(
                compare_atoms(&candidate, &master, ComparisonMode::UpToScalar, &scalars)
                    .unwrap()
                    .is_none()
            );
        }
    }

    #[test]
    fn sampled_quotient_does_not_group_nonfinite_operands() {
        let model = Arc::new(model());
        for canonical in [false, true] {
            let options = GraphGroupingOptions {
                check_canonical_numerator: canonical,
                ..Default::default()
            };
            for nonfinite in [Atom::one() / Atom::Zero, Atom::Zero / Atom::Zero] {
                for (master, candidate) in [
                    (nonfinite.clone(), nonfinite.clone()),
                    (nonfinite.clone(), Atom::one()),
                    (Atom::one(), nonfinite.clone()),
                ] {
                    for grouping in [
                        Grouping::Identical(options.clone()),
                        Grouping::UpToSign(options.clone()),
                        Grouping::UpToScalar(options.clone()),
                    ] {
                        let diagrams = [master.clone(), candidate.clone()]
                            .into_iter()
                            .enumerate()
                            .map(|(index, value)| {
                                DiagramPair::Shared(diagram_with_atoms(
                                    &model,
                                    &format!("nonfinite-{index}"),
                                    value,
                                    Atom::one(),
                                    25,
                                    25,
                                ))
                            })
                            .collect();
                        let grouped = group_diagrams(
                            diagrams,
                            &model,
                            &grouping,
                            false,
                            &Run::default(),
                            false,
                            DiagramLabels::default(),
                        )
                        .unwrap();
                        assert_eq!(grouped.zero_numerator_count, 0);
                        assert_eq!(grouped.groups.len(), 2, "{candidate}/{nonfinite}");
                    }
                }
            }
        }
    }

    #[test]
    fn sampled_quotient_checks_nonfinite_operands_in_every_sample() {
        for canonical in [false, true] {
            let options = GraphGroupingOptions {
                check_canonical_numerator: canonical,
                ..Default::default()
            };
            let scalars = scalar_names(&model());
            let prepared = |expression: Atom| {
                let value = NumeratorInterface::admit(expression, None).unwrap();
                PreparedNumerator {
                    exact: value.clone(),
                    sample_source: value.clone(),
                    samples: vec![
                        EvaluatedSample::from(value);
                        options.number_of_numerical_samples
                    ],
                    evaluator: SharedEvaluator::default(),
                }
            };
            for mode in [
                ComparisonMode::Identical,
                ComparisonMode::UpToSign,
                ComparisonMode::UpToScalar,
            ] {
                // Finite equality remains a valid certificate. Samples that all vanish are no
                // evidence on their own; the
                // exact canonical path still proves 0 = 0.
                for finite in [Atom::one(), Atom::Zero] {
                    let certified = canonical || !finite.is_zero();
                    assert_eq!(
                        compare(
                            &prepared(finite.clone()),
                            &prepared(finite),
                            mode,
                            &options,
                            &scalars,
                        )
                        .unwrap(),
                        certified.then(Atom::one)
                    );
                }
                for nonfinite in [Atom::one() / Atom::Zero, Atom::Zero / Atom::Zero] {
                    for (candidate, master) in [
                        (nonfinite.clone(), nonfinite.clone()),
                        (Atom::one(), nonfinite.clone()),
                        (nonfinite, Atom::one()),
                    ] {
                        for sample in 0..options.number_of_numerical_samples {
                            let mut candidate_samples = prepared(Atom::one());
                            let mut master_samples = prepared(Atom::one());
                            candidate_samples.samples[sample] = EvaluatedSample::from(
                                NumeratorInterface::admit(candidate.clone(), None).unwrap(),
                            );
                            master_samples.samples[sample] = EvaluatedSample::from(
                                NumeratorInterface::admit(master.clone(), None).unwrap(),
                            );
                            assert!(
                                compare(
                                    &candidate_samples,
                                    &master_samples,
                                    mode,
                                    &options,
                                    &scalars,
                                )
                                .unwrap()
                                .is_none(),
                                "sample {sample}: {candidate}/{master}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn canonical_quotient_rejects_nonfinite_operands_before_equality() {
        let scalars = scalar_names(&model());
        for mode in [
            ComparisonMode::Identical,
            ComparisonMode::UpToSign,
            ComparisonMode::UpToScalar,
        ] {
            for finite in [Atom::Zero, Atom::one()] {
                assert_eq!(
                    compare_atoms(&finite, &finite, mode, &scalars).unwrap(),
                    Some(Atom::one())
                );
            }
            for nonfinite in [Atom::one() / Atom::Zero, Atom::Zero / Atom::Zero] {
                for (candidate, master) in [
                    (nonfinite.clone(), nonfinite.clone()),
                    (Atom::one(), nonfinite.clone()),
                    (nonfinite, Atom::one()),
                ] {
                    assert!(
                        compare_atoms(&candidate, &master, mode, &scalars)
                            .unwrap()
                            .is_none()
                    );
                }
            }
        }
    }

    #[test]
    fn canonical_quotient_rejects_nonfinite_concrete_dimensions() {
        let nc = Atom::var(CS.nc);
        let dimension = &nc - 3;
        assert!(matches!(
            Dimension::try_from(dimension.as_view()),
            Ok(Dimension::Expr(_))
        ));
        let prepared = |expression| PreparedNumerator {
            exact: NumeratorInterface::admit(expression, None).unwrap(),
            sample_source: NumeratorInterface::admit(Atom::one(), None).unwrap(),
            samples: Vec::new(),
            evaluator: SharedEvaluator::default(),
        };
        let candidate = prepared(Atom::one() / &dimension);
        let master = prepared(Atom::one());
        let scalars = scalar_names(&model());
        for concrete in [false, true] {
            let ratio = compare(
                &candidate,
                &master,
                ComparisonMode::UpToScalar,
                &GraphGroupingOptions {
                    check_canonical_numerator: true,
                    fully_numerical_substitution: concrete,
                    number_of_numerical_samples: 0,
                    ..Default::default()
                },
                &scalars,
            )
            .unwrap();
            if concrete {
                assert!(ratio.is_none());
            } else {
                assert_eq!(ratio, Some(Atom::one() / &dimension));
            }
        }
    }

    #[test]
    fn sampled_scalar_ratios_use_exact_common_denominators() {
        let model = model();
        let master = PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: [test_atom("M-N"), Atom::num(3)]
                .map(|value| EvaluatedSample::from(SymbolicTensor::infer(value).unwrap()))
                .to_vec(),
            evaluator: SharedEvaluator::default(),
        };
        let mut candidate = PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: [test_atom("M^2-N^2"), test_atom("3*(M+N)")]
                .map(|value| EvaluatedSample::from(SymbolicTensor::infer(value).unwrap()))
                .to_vec(),
            evaluator: SharedEvaluator::default(),
        };
        let options = GraphGroupingOptions::default();
        let ratio = compare(
            &candidate,
            &master,
            ComparisonMode::UpToScalar,
            &options,
            &scalar_names(&model),
        )
        .unwrap()
        .unwrap();
        // The first sample's quotient shares the factor M-N; the stored ratio is reduced.
        assert_eq!(ratio, test_atom("M+N"));
        candidate.samples[1] =
            EvaluatedSample::from(SymbolicTensor::infer(test_atom("3*(M+N+1)")).unwrap());
        assert!(
            compare(
                &candidate,
                &master,
                ComparisonMode::UpToScalar,
                &options,
                &scalar_names(&model)
            )
            .unwrap()
            .is_none()
        );
    }

    #[test]
    fn sampled_scalar_ratios_need_a_confirming_sample() {
        let model = model();
        let numerator = |samples: &[&str]| PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: samples
                .iter()
                .map(|value| {
                    EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap())
                })
                .collect(),
            evaluator: SharedEvaluator::default(),
        };
        let options = GraphGroupingOptions::default();
        let compare_in = |mode, candidate: &[&str], master: &[&str]| {
            compare(
                &numerator(candidate),
                &numerator(master),
                mode,
                &options,
                &scalar_names(&model),
            )
            .unwrap()
        };
        // One sample of two unrelated numerators has a quotient; it is no proportionality.
        assert_eq!(compare_in(ComparisonMode::UpToScalar, &["3"], &["7"]), None);
        assert_eq!(compare_in(ComparisonMode::UpToScalar, &["M"], &["M"]), None);
        // A second sample confirms or refutes the ratio read off the first.
        assert_eq!(
            compare_in(ComparisonMode::UpToScalar, &["3", "6"], &["7", "14"]),
            Some(test_atom("3/7"))
        );
        assert_eq!(
            compare_in(ComparisonMode::UpToScalar, &["3", "6"], &["7", "13"]),
            None
        );
        // Identical and sign comparisons test their fixed ratio at the one sample.
        assert_eq!(
            compare_in(ComparisonMode::Identical, &["M"], &["M"]),
            Some(Atom::one())
        );
        assert_eq!(
            compare_in(ComparisonMode::UpToSign, &["-M"], &["M"]),
            Some(-Atom::one())
        );
    }

    #[test]
    fn radical_ratios_are_stored_as_the_rationals_they_are() {
        // One coupling writes 1/sqrt(2) as (1/2)^(1/2), another as 2^(-1/2). Their quotient is
        // the rational 4/3; a census that evaluates the stored ratio needs it in that form.
        let model = model();
        let numerator = |samples: &[&str]| PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: samples
                .iter()
                .map(|value| {
                    EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap())
                })
                .collect(),
            evaluator: SharedEvaluator::default(),
        };
        // The second sample is the first scaled by 2, which confirms the same ratio.
        let ratio = |candidate: &str, master: &str| {
            compare(
                &numerator(&[candidate, &format!("2*({candidate})")]),
                &numerator(&[master, &format!("2*({master})")]),
                ComparisonMode::UpToScalar,
                &GraphGroupingOptions::default(),
                &scalar_names(&model),
            )
            .unwrap()
            .unwrap()
        };
        assert_eq!(ratio("4/3*(1/2)^(1/2)*M", "2^(-1/2)*M"), test_atom("4/3"));
        assert_eq!(ratio("(3/4)^(1/2)*M", "M"), test_atom("1/2*3^(1/2)"));
    }

    #[test]
    fn sampled_scalar_ratios_are_stored_in_normalized_form() {
        let model = model();
        let prepared = |samples: [&str; 2]| PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: samples
                .map(|value| {
                    EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap())
                })
                .to_vec(),
            evaluator: SharedEvaluator::default(),
        };
        let ratio = |candidate: [&str; 2], master: [&str; 2]| {
            compare(
                &prepared(candidate),
                &prepared(master),
                ComparisonMode::UpToScalar,
                &GraphGroupingOptions::default(),
                &scalar_names(&model),
            )
            .unwrap()
            .unwrap()
        };
        // No factor is shared syntactically, yet the quotient is a constant.
        assert_eq!(
            ratio(["-2/7*(M+N)*(M-N)", "6"], ["M^2-N^2", "-21"]),
            test_atom("-2/7")
        );
        // A parameter-dependent ratio stays symbolic, in reduced form.
        assert_eq!(
            ratio(["M^2-N^2", "3*(M+N)"], ["M-N", "3"]),
            test_atom("M+N")
        );
    }

    #[test]
    fn sampled_ratios_do_not_keep_constants_of_the_samples() {
        // Two numerators whose ratio 3*M^2/(M-N)^2 shares no polynomial factor: the sampled
        // quotient keeps the samples' common constant in its numerator and denominator,
        // which cancellation alone does not remove. The stored ratio must not depend on it.
        let model = model();
        let numerator = |samples: &[String]| PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: samples
                .iter()
                .map(|value| {
                    EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap())
                })
                .collect(),
            evaluator: SharedEvaluator::default(),
        };
        let ratio = |constants: [&str; 2]| {
            compare(
                &numerator(&constants.map(|c| format!("({c})*3*M^2"))),
                &numerator(&constants.map(|c| format!("({c})*(M^2-2*M*N+N^2)"))),
                ComparisonMode::UpToScalar,
                &GraphGroupingOptions::default(),
                &scalar_names(&model),
            )
            .unwrap()
            .unwrap()
        };
        let expected =
            canonical_scalar::canonical_scalar(&test_atom("3*M^2*(M^2-2*M*N+N^2)^(-1)")).unwrap();
        assert_eq!(ratio(["-629-278𝑖", "2-5𝑖"]), expected);
        assert_eq!(ratio(["-715-136𝑖", "7+𝑖"]), expected);
        assert_eq!(expected, test_atom("3*M^2*(M^2-2*M*N+N^2)^(-1)"));
        // A sum and its negative are written alike, whichever variable leads.
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom("(-1*N^2+M^2)*-1*M^(-2)")).unwrap(),
            canonical_scalar::canonical_scalar(&test_atom("(-1*M^2+N^2)*M^(-2)")).unwrap()
        );
        // The stored ratio is the canonical form of the quotient, not the quotient with its
        // common factors cancelled, which keeps the factored sums and signs of the samples.
        let quotient = compare(
            &numerator(&["(M+N)^3".to_owned(), "2*(M+N)^3".to_owned()]),
            &numerator(&["N-M".to_owned(), "2*N-2*M".to_owned()]),
            ComparisonMode::UpToScalar,
            &GraphGroupingOptions::default(),
            &scalar_names(&model),
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            quotient,
            canonical_scalar::canonical_scalar(&test_atom(
                "-1*(M^3+3*M^2*N+3*M*N^2+N^3)*(M-N)^(-1)"
            ))
            .unwrap()
        );
    }

    #[test]
    fn canonical_scalars_are_functions_of_their_values() {
        // Each row writes one value in several ways: factored, expanded and nested; with a
        // common constant of samples; with a sum and its negative; with radicals of different
        // bases and powers, rationalized or not; with complex coefficients, conjugates and the
        // momentum components that samples keep, also in denominators; and zero. Every way has
        // one canonical atom, which is its own canonical form.
        let rows = [
            &[
                "(M+N)^3",
                "M^3+3*M^2*N+3*M*N^2+N^3",
                "M*(M*(M+3*N)+3*N^2)+N^3",
            ][..],
            &[
                "(2-5𝑖)*3*M^2*((2-5𝑖)*(M-N)^2)^(-1)",
                "3*M^2*(M^2-2*M*N+N^2)^(-1)",
                "3*(1-N*M^(-1))^(-2)",
            ],
            &[
                "(N-M)^(-1)*(M+N)",
                "-1*(M-N)^(-1)*(N+M)",
                "(M^2-N^2)*(2*M*N-M^2-N^2)^(-1)",
            ],
            &[
                "(1/2)^(1/2)*M",
                "2^(-1/2)*M",
                "2^(1/2)*M/2",
                "M*(2^(1/2)+2)^(-1)*(1+2^(1/2))",
            ],
            &[
                "(1+2^(1/2))^(-1)",
                "2^(1/2)-1",
                "(3-2^(3/2))*(2^(1/2)-1)^(-1)",
            ],
            &["(2^(1/2)*M+N)^(-1)", "(N-2^(1/2)*M)*(N^2-2*M^2)^(-1)"],
            &["6^(1/2)*M", "2^(1/2)*3^(1/2)*M", "(3/2)^(1/2)*2*M"],
            &[
                "(2^(1/2)+3^(1/2))^(-1)",
                "3^(1/2)-2^(1/2)",
                "(5-2*6^(1/2))*(3^(1/2)-2^(1/2))^(-1)",
            ],
            &["𝑖*(M+𝑖*N)", "-N+𝑖*M", "(M^2+N^2)*𝑖*(M-𝑖*N)^(-1)"],
            &["conj(M)*(conj(M)+N)", "conj(M)^2+conj(M)*N"],
            &[
                "K(1,cind(0))*(K(1,cind(0))^2-K(1,cind(0))*P(0,cind(1)))^(-1)",
                "(K(1,cind(0))-P(0,cind(1)))^(-1)",
            ],
            &["(M+N)^2-M^2-2*M*N-N^2", "0"],
        ];
        for row in rows {
            let canonical = row
                .iter()
                .map(|value| canonical_scalar::canonical_scalar(&test_atom(value)).unwrap())
                .collect::<Vec<_>>();
            for (value, written) in row.iter().zip(&canonical) {
                assert_eq!(written, &canonical[0], "{value} against {}", row[0]);
                assert_eq!(
                    &canonical_scalar::canonical_scalar(written).unwrap(),
                    written
                );
            }
        }
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom("2^(3/2)*M")).unwrap(),
            Atom::num(2) * test_atom("2^(1/2)*M")
        );
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom("(1+2^(1/2))^(-1)")).unwrap(),
            test_atom("2^(1/2)-1")
        );
        // Outside the canonical domain a scalar is kept as it is written.
        // A radicand that trial division does not factor could share a prime with another one.
        for outside in [
            "1.25*M",
            "M^(1/3)",
            "(M+N)^(1/2)",
            "M^N",
            "1000036000099^(1/2)*M",
        ] {
            assert!(
                canonical_scalar::canonical_scalar(&test_atom(outside)).is_none(),
                "{outside}"
            );
        }
    }

    /// The polynomial variable that `expression`, a symbol or a function, writes.
    fn test_variable(expression: &str) -> PolyVariable {
        let atom = test_atom(expression);
        match atom.as_view() {
            AtomView::Var(variable) => PolyVariable::Symbol(variable.get_symbol()),
            AtomView::Fun(function) => PolyVariable::Function(function.get_symbol(), atom.clone()),
            _ => panic!("{expression} is no variable"),
        }
    }

    #[test]
    fn exact_scalars_over_shared_variables_are_written_canonically() {
        // Shared variables on which a scalar does not depend carry exponent zero in every term:
        // they change neither the lexicographic leading term nor the written form.
        let domain = SampleDomain::new(
            ["A", "M", "N", "Z", "conj(M)", "conj(Q)", "UFO::f(M)"].map(test_variable),
        );
        let values = [
            "(M+N)^3",
            "(2-5𝑖)*3*M^2*((2-5𝑖)*(M-N)^2)^(-1)",
            "(N-M)^(-1)*(M+N)",
            "M*(2^(1/2)+2)^(-1)*(1+2^(1/2))",
            "(3-2^(3/2))*(2^(1/2)-1)^(-1)",
            "(N-2^(1/2)*M)*(N^2-2*M^2)^(-1)",
            "(5-2*6^(1/2))*(3^(1/2)-2^(1/2))^(-1)",
            "(M^2+N^2)*𝑖*(M-𝑖*N)^(-1)",
            "conj(M)*(conj(M)+N)",
            "-3*N^2*M^(-1)*(N+conj(M))^(-2)",
            "K(1,cind(0))*(K(1,cind(0))^2-K(1,cind(0))*P(0,cind(1)))^(-1)",
            "M*K(1,cind(0))+N",
            "(M+N)^2-M^2-2*M*N-N^2",
        ];
        let shared = domain.try_from_atom(&test_atom("M+N")).unwrap();
        for value in values {
            let exact = domain.try_from_atom(&test_atom(value)).unwrap();
            assert_eq!(
                SampleDomain::to_canonical_atom(&exact),
                canonical_scalar::canonical_scalar(&test_atom(value)).unwrap(),
                "{value}"
            );
            // A scalar of shared variables is converted with the shared list itself; one with
            // a momentum component with that list extended by it.
            assert_eq!(
                Arc::ptr_eq(exact.numerator.variables(), shared.numerator.variables()),
                !value.contains("K("),
                "{value}"
            );
            assert!(exact.numerator.variables().len() >= 7, "{value}");
        }
    }

    #[test]
    fn exact_scalars_of_one_field_compare_and_divide_exactly() {
        let domain = SampleDomain::new(["M", "X"].map(test_variable));
        let exact = |value: &str| domain.try_from_atom(&test_atom(value)).unwrap();
        let (root, product) = (exact("6^(1/2)*M"), exact("2^(1/2)*3^(1/2)*M"));
        assert!(Arc::ptr_eq(
            root.numerator.variables(),
            product.numerator.variables()
        ));
        assert!(SampleDomain::exact_equal(&root, &product));
        assert!(SampleDomain::exact_neg_equal(
            &root,
            &exact("-(3/2)^(1/2)*2*M")
        ));
        assert!(!SampleDomain::exact_equal(&root, &exact("6^(1/2)*M+1")));
        // A quotient of shared scalars keeps the shared list.
        let half = SampleDomain::exact_div(&exact("3^(1/2)*M^2"), &product).unwrap();
        assert!(Arc::ptr_eq(
            half.numerator.variables(),
            product.numerator.variables()
        ));
        assert_eq!(
            SampleDomain::to_canonical_atom(&half),
            canonical_scalar::canonical_scalar(&test_atom("2^(-1/2)*M")).unwrap()
        );
        assert!(SampleDomain::exact_div(&root, &exact("0")).is_none());
        // Scalars of different lists: N extends the shared list, and its quotient is written
        // in the common list.
        let extended = exact("6^(1/2)*M*N");
        assert!(!Arc::ptr_eq(
            extended.numerator.variables(),
            product.numerator.variables()
        ));
        let ratio = SampleDomain::exact_div(&extended, &product).unwrap();
        assert_eq!(SampleDomain::to_canonical_atom(&ratio), test_atom("N"));
        let unified = SampleDomain::exact_div(&extended, &exact("N")).unwrap();
        assert!(!Arc::ptr_eq(
            unified.numerator.variables(),
            root.numerator.variables()
        ));
        assert!(SampleDomain::exact_equal(&unified, &root));
        assert!(SampleDomain::exact_equal(&root, &unified));
        assert!(!SampleDomain::exact_equal(&unified, &exact("2*M")));
        // Scalars of different fields are not compared exactly.
        let other = SampleDomain::new(["M"].map(test_variable));
        let foreign = other.try_from_atom(&test_atom("6^(1/2)*M")).unwrap();
        assert!(SampleDomain::exact_div(&root, &foreign).is_none());
    }

    /// An exact sample with scalar color structures `structure` and coefficients `coefficient`
    /// in `domain`.
    fn exact_sample(domain: &SampleDomain, sectors: &[(&str, &str)]) -> EvaluatedSample {
        let color = SymbolicTensor::infer(Atom::one()).unwrap();
        EvaluatedSample::Exact(ExactSample::new(
            Arc::new(color.with_checked_expression(Atom::Zero).unwrap()),
            sectors
                .iter()
                .map(|(structure, coefficient)| ExactSector {
                    color: Arc::new(color.clone()),
                    structure: test_atom(structure),
                    coefficient: domain.try_from_atom(&test_atom(coefficient)).unwrap(),
                })
                .collect(),
        ))
    }

    #[test]
    fn exact_samples_compare_sector_by_sector() {
        let domain = SampleDomain::new(["M", "N"].map(test_variable));
        let names = ["M", "N"].map(str::to_owned).into_iter().collect();
        let samples = |rows: &[&[(&str, &str)]]| {
            rows.iter()
                .map(|sectors| exact_sample(&domain, sectors))
                .collect::<Vec<_>>()
        };
        let evidence = |candidate: &[EvaluatedSample], master: &[EvaluatedSample], mode| {
            compare_samples(candidate, master, mode, &names).unwrap()
        };
        let master = samples(&[
            &[("s1", "M+N"), ("s2", "6^(1/2)")],
            &[("s1", "2*M"), ("s2", "N^2")],
        ]);
        // The candidate's sectors in another order, with radicals of other bases.
        let identical = samples(&[
            &[("s2", "2^(1/2)*3^(1/2)"), ("s1", "N+M")],
            &[("s2", "N^2"), ("s1", "M*2")],
        ]);
        let negative = samples(&[
            &[("s1", "-M-N"), ("s2", "-6^(1/2)")],
            &[("s1", "-2*M"), ("s2", "-N^2")],
        ]);
        let scaled = samples(&[
            &[("s1", "M^2+M*N"), ("s2", "6^(1/2)*M")],
            &[("s1", "2*M^2"), ("s2", "M*N^2")],
        ]);
        let skewed = samples(&[
            &[("s1", "M^2+M*N"), ("s2", "6^(1/2)*N")],
            &[("s1", "2*M^2"), ("s2", "M*N^2")],
        ]);
        let one = SampleEvidence::Ratio(Atom::one());
        for mode in [
            ComparisonMode::Identical,
            ComparisonMode::UpToSign,
            ComparisonMode::UpToScalar,
        ] {
            assert_eq!(evidence(&identical, &master, mode), one);
            assert_eq!(evidence(&skewed, &master, mode), SampleEvidence::Rejected);
        }
        assert_eq!(
            evidence(&negative, &master, ComparisonMode::Identical),
            SampleEvidence::Rejected
        );
        assert_eq!(
            evidence(&negative, &master, ComparisonMode::UpToSign),
            SampleEvidence::Ratio(-Atom::one())
        );
        assert_eq!(
            evidence(&negative, &master, ComparisonMode::UpToScalar),
            SampleEvidence::Ratio(-Atom::one())
        );
        assert_eq!(
            evidence(&scaled, &master, ComparisonMode::UpToSign),
            SampleEvidence::Rejected
        );
        assert_eq!(
            evidence(&scaled, &master, ComparisonMode::UpToScalar),
            SampleEvidence::Ratio(test_atom("M"))
        );
        // A ratio that one sample point fixes and the next contradicts.
        let drifting = samples(&[
            &[("s1", "M^2+M*N"), ("s2", "6^(1/2)*M")],
            &[("s1", "2*M*N"), ("s2", "N^3")],
        ]);
        assert_eq!(
            evidence(&drifting, &master, ComparisonMode::UpToScalar),
            SampleEvidence::Rejected
        );
        // Vanishing pairs are no evidence; one vanishing sample rejects the pair.
        let vanishing = samples(&[&[]]);
        assert_eq!(
            evidence(
                &[vanishing[0].clone(), scaled[0].clone(), scaled[1].clone()],
                &[vanishing[0].clone(), master[0].clone(), master[1].clone()],
                ComparisonMode::UpToScalar
            ),
            SampleEvidence::Ratio(test_atom("M"))
        );
        assert_eq!(
            evidence(&vanishing, &master[..1], ComparisonMode::UpToScalar),
            SampleEvidence::Rejected
        );
        assert!(sample_vanishes(&vanishing[0]).unwrap());
        assert!(!sample_vanishes(&master[0]).unwrap());
        // Sectors with other color structures leave the decision to the tensor comparison.
        let EvaluatedSample::Exact(other) = exact_sample(&domain, &[("s3", "M"), ("s2", "N")])
        else {
            unreachable!()
        };
        let EvaluatedSample::Exact(first) = &master[0] else {
            unreachable!()
        };
        assert!(
            other
                .compare(first, ComparisonMode::UpToScalar, &names)
                .is_none()
        );
    }

    #[test]
    fn exact_scalar_ratios_must_not_retain_momentum_components() {
        let domain = SampleDomain::new(["M"].map(test_variable));
        let names = ["M"].map(str::to_owned).into_iter().collect();
        let sample = |coefficient: &str| {
            let EvaluatedSample::Exact(sample) = exact_sample(&domain, &[("1", coefficient)])
            else {
                unreachable!()
            };
            sample
        };
        let compare = |candidate: &str, master: &str| {
            sample(candidate).compare(&sample(master), ComparisonMode::UpToScalar, &names)
        };
        // The component cancels in the quotient, which is the model scalar M.
        let Some(SampleComparison::Ratio(ratio)) = compare("M*K(1,cind(0))+M^2", "K(1,cind(0))+M")
        else {
            panic!("a scalar ratio");
        };
        assert_eq!(SampleDomain::to_canonical_atom(&ratio), test_atom("M"));
        // A quotient that retains the component is no scalar ratio.
        assert!(matches!(
            compare("M*K(1,cind(0))", "M"),
            Some(SampleComparison::Rejected)
        ));
        assert!(matches!(
            compare("M", "K(1,cind(0))"),
            Some(SampleComparison::Rejected)
        ));
    }

    #[test]
    fn exact_scalar_division_refuses_dense_cancellation_and_coeff_blowup() {
        let domain = SampleDomain::new(["M", "N", "K"].map(test_variable));
        let exact = |value: &str| domain.try_from_atom(&test_atom(value)).unwrap();
        // Univariate dense cross-cancellation: `(M^10^9 - 1) / (M - 1)` has a billion terms.
        let huge_uni = exact("M^1000000000-1");
        let linear_uni = exact("M-1");
        assert!(SampleDomain::exact_div(&huge_uni, &linear_uni).is_none());
        assert!(SampleDomain::exact_div(&linear_uni, &huge_uni).is_none());
        // Multivariate dense cross-cancellation: quotient has 1000^3 = 10^9 terms despite each
        // operand having only 8 terms and per-variable degree 1000. Both `exact_div` and
        // `canonical_scalar` (on the symbolic fallback path) must refuse before running GCD.
        let huge_multi = exact("(M^1000-1)*(N^1000-1)*(K^1000-1)");
        let linear_multi = exact("(M-1)*(N-1)*(K-1)");
        assert!(SampleDomain::exact_div(&huge_multi, &linear_multi).is_none());
        assert!(
            canonical_scalar::canonical_scalar(&test_atom(
                "(M^1000-1)*(N^1000-1)*(K^1000-1)*((M-1)*(N-1)*(K-1))^(-1)"
            ))
            .is_none()
        );
        let names = ["M", "N", "K"].map(str::to_owned).into_iter().collect();
        let cand_multi = [
            exact_sample(&domain, &[("1", "(M^1000-1)*(N^1000-1)*(K^1000-1)")]),
            exact_sample(&domain, &[("1", "2*(M^1000-1)*(N^1000-1)*(K^1000-1)")]),
        ];
        let mast_multi = [
            exact_sample(&domain, &[("1", "(M-1)*(N-1)*(K-1)")]),
            exact_sample(&domain, &[("1", "2*(M-1)*(N-1)*(K-1)")]),
        ];
        let SampleEvidence::Ratio(unexpanded_ratio) =
            compare_samples(&cand_multi, &mast_multi, ComparisonMode::UpToScalar, &names).unwrap()
        else {
            panic!("symbolic fallback should return an unexpanded finite ratio without blowing up");
        };
        assert!(canonical_scalar::canonical_scalar(&unexpanded_ratio).is_none());
        // Coefficient bit-width blowup: `(2^3000 * M) / (2^(-3000) * N) = 2^6000 * M / N`
        // and monic-normalization doubling `1 / (2^-3000*M + 2^3000) -> M + 2^6000`.
        let big = Atom::num(2).pow(Atom::num(3000));
        let big_num = domain.try_from_atom(&(&big * test_atom("M"))).unwrap();
        let tiny_den = domain.try_from_atom(&(test_atom("N") / &big)).unwrap();
        assert!(SampleDomain::exact_div(&big_num, &tiny_den).is_none());
        let monic_blowup = (test_atom("M") / &big + &big).pow(-1);
        assert!(canonical_scalar::canonical_scalar(&monic_blowup).is_none());
        let mid = Atom::num(2).pow(Atom::num(900));
        let mid_a = domain
            .try_from_atom(&(test_atom("M") / &mid + &mid).pow(-1))
            .unwrap();
        let mid_b = domain
            .try_from_atom(&(test_atom("N") / &mid + &mid))
            .unwrap();
        assert!(SampleDomain::exact_div(&mid_a, &mid_b).is_none());
        // Multiquadratic inversion bit-width growth: `1 / (1 + (2^1500 + sqrt(2) + sqrt(3))*M)`
        // has biquadratic norm of degree 4 (~6000 bits) on monic normalization.
        let p1500 = Atom::num(2).pow(Atom::num(1500));
        let biquadratic_blowup =
            (Atom::one() + (&p1500 + test_atom("2^(1/2)+3^(1/2)")) * test_atom("M")).pow(-1);
        assert!(canonical_scalar::canonical_scalar(&biquadratic_blowup).is_none());
        // Radical reciprocal outside the expansion budget must not trigger unguarded `.together()`
        // in Symbolica's exact zero-test fallback.
        let radical_blowup = test_atom("1+2^(1/2)") * test_atom("1+M+N+K").pow(Atom::num(-10_000));
        assert!(written_ratio(radical_blowup).is_none());
        // Exponents beyond `u32::MAX` must stay out of `.together()` in `SampleRatio::agrees_with`.
        let huge_exp = test_atom("M").pow(Atom::num(4_294_967_296_i64));
        assert!(!canonical_scalar::within_together_budget(
            (Atom::one() - &huge_exp).as_view()
        ));
        let cand_sample = EvaluatedSample::from(SymbolicTensor::infer(huge_exp.clone()).unwrap());
        let mast_sample = EvaluatedSample::from(SymbolicTensor::infer(Atom::one()).unwrap());
        assert!(
            !SampleRatio::Written(huge_exp)
                .agrees_with(
                    &SampleRatio::Written(Atom::one()),
                    &cand_sample,
                    &mast_sample
                )
                .unwrap()
        );
        // Symbolic exponents (including inside function arguments or cancelling down to huge
        // integers during `.expand()`) must stay out of both `.together()` and `.expand()`.
        for sym_exp in [
            test_atom("M").pow(Atom::num(-4_294_967_296_i64) * test_atom("N")),
            test_atom("1+M").pow(test_atom("N") + Atom::num(1_000_000_000_i64)),
            test_atom("M").pow(
                Atom::num(-2) * (Atom::num(4_294_967_296_i64) * test_atom("N") + test_atom("K")),
            ),
            function!(
                Symbol::SIN,
                test_atom("1+M").pow(test_atom("N") + Atom::num(1_000_000_000_i64))
            ),
        ] {
            assert!(!canonical_scalar::within_together_budget(
                (Atom::one() / &sym_exp).as_view()
            ));
            let _ = written_ratio(sym_exp);
        }
        let hidden_huge_exp = test_atom("1+M")
            .pow(Atom::num(999_999_999_i64) + test_atom("N+1").pow(2) - test_atom("N^2+2*N"));
        assert!(!canonical_scalar::within_expansion_budget(
            hidden_huge_exp.as_view()
        ));
        // Rational radicand denominator growth: `2^(-4090) * sqrt(1/257)` rationalizes to
        // `sqrt(257) / (257 * 2^4090)` (4099-bit denominator > 4096).
        let p4090 = Atom::num(2).pow(Atom::num(4090));
        let rat_rad_den = (Atom::one() / &p4090) * test_atom("(1/257)^(1/2)");
        assert!(canonical_scalar::canonical_scalar(&rat_rad_den).is_none());
        // Common-denominator growth, rational-denominator + inversion growth, and generator
        // radicand magnitude in multiquadratic inversion:
        // - `a = 2^1200 + sqrt(2) / 2^1200` has inverse denominator `2^4799 - 1` (> 4096 bits);
        // - `2^(-3000) / (1 + 2^1500 * M)` produces canonical coefficient `2^(-4500)`;
        // - `1 / (1 + 2^2040 * sqrt(2147483647))` has 4111-bit reduced denominator.
        let p1200 = Atom::num(2).pow(Atom::num(1200));
        let common_den_a = &p1200 + test_atom("2^(1/2)") / &p1200;
        assert!(
            canonical_scalar::canonical_scalar(
                &(Atom::one() + &common_den_a * test_atom("M")).pow(-1)
            )
            .is_none()
        );
        let exact_a = domain.try_from_atom(&common_den_a).unwrap();
        assert!(SampleDomain::exact_div(&exact("1"), &exact_a).is_none());
        let rat_den_growth = (Atom::one() / &big) * (Atom::one() + &p1500 * test_atom("M")).pow(-1);
        assert!(canonical_scalar::canonical_scalar(&rat_den_growth).is_none());
        let p2040 = Atom::num(2).pow(Atom::num(2040));
        let big_prime_rad = Atom::one() + &p2040 * test_atom("2147483647^(1/2)");
        let exact_big_prime = domain.try_from_atom(&big_prime_rad).unwrap();
        assert!(SampleDomain::exact_div(&exact("1"), &exact_big_prime).is_none());
        // Final group-weight zero test must stay out of `.together()` for an unexpanded
        // billion-term ratio, high-power trig rewrites, and huge negative powers.
        assert!(!canonical_scalar::within_together_budget(
            (Atom::one() + &unexpanded_ratio).as_view()
        ));
        assert!(!canonical_scalar::within_together_budget(
            function!(Symbol::SIN, test_atom("M"))
                .pow(Atom::num(1_000_000_000_i64))
                .as_view()
        ));
        assert!(!canonical_scalar::within_together_budget(
            function!(Symbol::SIN, test_atom("M"))
                .pow(Atom::num(5_000_i64))
                .as_view()
        ));
        assert!(!canonical_scalar::within_together_budget(
            function!(Symbol::SIN, Atom::num(4_294_967_296_i64) * test_atom("M")).as_view()
        ));
        assert!(!canonical_scalar::within_together_budget(
            (test_atom("M") + test_atom("M").pow(Atom::num(-1_000_000_000_i64))).as_view()
        ));
        // Aggregate radical rank across function arguments must share the MAX_RADICANDS budget.
        let mut many_radicals = FunctionBuilder::new(symbol!("UFO::F"));
        for prime in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53] {
            many_radicals = many_radicals.add_arg(test_atom(&format!("{prime}^(1/2)")));
        }
        assert!(!canonical_scalar::within_together_budget(
            (Atom::one() + many_radicals.finish()).as_view()
        ));
        // Equivalent function arguments (`F((t+1)^2)` vs `F(t^2+2*t+1)`) become identical during
        // Symbolica's exact zero test; dense cancellation guard must still reject the billion-term
        // quotient.
        let equiv_fun_quotient = Atom::one()
            + ["x", "y", "z"]
                .into_iter()
                .map(|var| {
                    let num = test_atom(&format!("UFO::F(({var}+1)^2)^1000-1"));
                    let den = test_atom(&format!("UFO::F({var}^2+2*{var}+1)-1"));
                    num / den
                })
                .product::<Atom>();
        assert!(!canonical_scalar::within_together_budget(
            equiv_fun_quotient.as_view()
        ));
        // Sparse degree accumulation in `cancellation_fits` stays linear in AST size, while
        // `MAX_EXPONENT_ENTRIES` caps Symbolica's dense `terms * variables` exponent table.
        let f_sym = symbol!("UFO::F");
        let medium_sum = Atom::sum((0_i64..1_000).map(|index| function!(f_sym, index)))
            / (function!(f_sym, 0_i64) - Atom::one());
        assert!(canonical_scalar::within_together_budget(
            medium_sum.as_view()
        ));
        let wide_sum = Atom::sum((0_i64..5_000).map(|index| function!(f_sym, index)))
            / (function!(f_sym, 0_i64) - Atom::one());
        assert!(!canonical_scalar::within_together_budget(
            wide_sum.as_view()
        ));
        assert!(canonical_scalar::canonical_scalar(&wide_sum).is_none());
        // Nested `spenso::conj` (`C(C(u) + Z)`) simplifies double conjugation after normalizing
        // `Z -> 0`, exposing a billion-term quotient; `cancellation_fits` must still reject it.
        let zero_poly = test_atom("(t+1)^2-t^2-2*t-1");
        let nested_conj_quotient = Atom::one()
            + ["x", "y", "z"]
                .into_iter()
                .map(|var| {
                    let u = test_atom(var);
                    let num = u.pow(Atom::num(1_000_i64)) - Atom::one();
                    let den = function!(INBUILTS.conj, function!(INBUILTS.conj, u) + &zero_poly)
                        - Atom::one();
                    num / den
                })
                .product::<Atom>();
        assert!(!canonical_scalar::within_together_budget(
            nested_conj_quotient.as_view()
        ));
        // Nested conjugation outside a denominator cannot hide reciprocals or wide sums.
        let hidden_recip_conj = Atom::one()
            + ["x", "y", "z"]
                .into_iter()
                .map(|var| {
                    let u = test_atom(var);
                    let num = u.pow(Atom::num(1_000_i64)) - Atom::one();
                    let recip = (u - Atom::one()).pow(-1);
                    num * function!(INBUILTS.conj, function!(INBUILTS.conj, recip) + &zero_poly)
                })
                .product::<Atom>();
        assert!(!canonical_scalar::within_together_budget(
            hidden_recip_conj.as_view()
        ));
        let hidden_wide_conj = Atom::one()
            + test_atom("a+b").pow(Atom::num(300_i64))
                * function!(
                    INBUILTS.conj,
                    function!(
                        INBUILTS.conj,
                        Atom::sum((0_i64..3_000).map(|index| function!(f_sym, index)))
                    ) + &zero_poly
                );
        assert!(!canonical_scalar::within_together_budget(
            hidden_wide_conj.as_view()
        ));
        // `exact_equal` and `exact_neg_equal` compare across differing variable lists without
        // remapping exponent tables (no `terms * variables` blowup).
        let empty_domain = SampleDomain::default();
        let high_terms = empty_domain
            .try_from_atom(&test_atom("(x^2000-1)*(x-1)^(-1)"))
            .unwrap();
        let wide_vars = empty_domain
            .try_from_atom(&Atom::sum(
                (0_i64..2_000).map(|index| function!(f_sym, index)),
            ))
            .unwrap();
        assert!(!SampleDomain::exact_equal(&high_terms, &wide_vars));
        assert!(!SampleDomain::exact_neg_equal(&high_terms, &wide_vars));
        let neg_high = empty_domain
            .try_from_atom(&(-test_atom("(x^2000-1)*(x-1)^(-1)")))
            .unwrap();
        assert!(SampleDomain::exact_neg_equal(&high_terms, &neg_high));
        // `exact_equal` and `exact_neg_equal` must agree even when Symbolica's `unify_variables`
        // inside `exact_div` produces active variables in registration order instead of canonical
        // order (e.g. `b` registered before `a`).
        let sym_b = Atom::var(symbol!("feynkit_exact_eq_order::b"));
        let sym_a = Atom::var(symbol!("feynkit_exact_eq_order::a"));
        let ratio_from_div = SampleDomain::exact_div(
            &empty_domain.try_from_atom(&sym_b).unwrap(),
            &empty_domain.try_from_atom(&sym_a.pow(-1)).unwrap(),
        )
        .unwrap();
        let ratio_direct = SampleDomain::exact_div(
            &empty_domain.try_from_atom(&(&sym_a * &sym_b)).unwrap(),
            &empty_domain.try_from_atom(&Atom::one()).unwrap(),
        )
        .unwrap();
        let neg_direct = empty_domain.try_from_atom(&(-(&sym_a * &sym_b))).unwrap();
        assert!(SampleDomain::exact_equal(&ratio_from_div, &ratio_direct));
        assert!(SampleDomain::exact_neg_equal(&ratio_from_div, &neg_direct));
        // Also when a multi-term denominator has different monic normalization under `[b, a]` vs
        // `[a, b]` (e.g. `(a + 2*b) / (2*a + 3*b)`).
        let rat_div = SampleDomain::exact_div(
            &empty_domain
                .try_from_atom(
                    &((&sym_a + Atom::num(2) * &sym_b)
                        / (Atom::num(2) * &sym_a + Atom::num(3) * &sym_b)
                        * &sym_b),
                )
                .unwrap(),
            &empty_domain.try_from_atom(&sym_b).unwrap(),
        )
        .unwrap();
        let rat_ba_div = SampleDomain::exact_div(
            &empty_domain
                .try_from_atom(&(Atom::num(2) * &sym_b + &sym_a))
                .unwrap(),
            &empty_domain
                .try_from_atom(&(Atom::num(3) * &sym_b + Atom::num(2) * &sym_a))
                .unwrap(),
        )
        .unwrap();
        let rat_merged = SampleDomain::exact_div(
            &empty_domain.try_from_atom(&sym_b).unwrap(),
            &empty_domain
                .try_from_atom(
                    &((Atom::num(2) * &sym_a + Atom::num(3) * &sym_b) * &sym_b
                        / (&sym_a + Atom::num(2) * &sym_b)),
                )
                .unwrap(),
        )
        .unwrap();
        assert!(SampleDomain::exact_equal(&rat_div, &rat_ba_div));
        assert!(SampleDomain::exact_equal(&rat_merged, &rat_div));
        assert!(SampleDomain::exact_neg_equal(
            &rat_merged,
            &(-rat_div.clone())
        ));
        // Distributing an expanded denominator across an expanded numerator multiplies term
        // occurrences during `.expand()`; `(a+b+c)^500 / (d+e+f)^500` must be refused.
        let distrib_blowup =
            test_atom("a+b+c").pow(Atom::num(500_i64)) / test_atom("d+e+f").pow(Atom::num(500_i64));
        assert!(!canonical_scalar::within_expansion_budget(
            distrib_blowup.as_view()
        ));
        // Replicating a large opaque function across hundreds of thousands of expanded terms
        // exceeds the expanded byte budget: `(a+b+c)^1000 / F(x_0 + ... + x_4999)`,
        // `(a+b+c+d)^100 * F(x_0 + ... + x_2999) + 1` (with exponent 100 well below
        // `MAX_COEFF_BITS`), sums of reciprocals of large functions, separate-operand exact
        // division cancellation of a large function `(F(big)^500000 - 1) / (F(big) - 1)`, and
        // nested cancellation growth inside a function argument
        // `1 + (a+b+c+d)^100 * F((x^10000 - 1) / (x - 1))`.
        let big_arg_fun = function!(
            f_sym,
            Atom::sum((0_i64..5_000).map(|index| function!(symbol!("UFO::X"), index)))
        );
        let replicated_fun_blowup =
            test_atom("a+b+c").pow(Atom::num(1_000_i64)) / big_arg_fun.clone();
        assert!(!canonical_scalar::within_expansion_budget(
            replicated_fun_blowup.as_view()
        ));
        let four_var_pow = test_atom("a+b+c+d").pow(Atom::num(80_i64));
        let small_together_control =
            four_var_pow.clone() * function!(f_sym, test_atom("x")) + Atom::one();
        assert!(canonical_scalar::within_together_budget(
            small_together_control.as_view()
        ));
        let medium_arg_fun = function!(
            f_sym,
            Atom::sum((0_i64..3_000).map(|index| function!(symbol!("UFO::X"), index)))
        );
        let replicated_together_blowup = four_var_pow.clone() * medium_arg_fun + Atom::one();
        assert!(!canonical_scalar::within_together_budget(
            replicated_together_blowup.as_view()
        ));
        let recip_arg = Atom::sum((0_i64..2_000).map(|index| function!(symbol!("UFO::X"), index)));
        let recip_fun_sum =
            Atom::sum((0_i64..500).map(|index| {
                Atom::one() / function!(f_sym, Atom::num(index), recip_arg.as_view())
            }));
        assert!(!canonical_scalar::within_together_budget(
            recip_fun_sum.as_view()
        ));
        let byte_budget_domain = canonical_scalar::SampleDomain::default();
        assert!(byte_budget_domain.try_from_atom(&recip_fun_sum).is_none());
        let big_fun_num_atom = big_arg_fun.as_view().pow(Atom::num(500_000_i64)) - Atom::one();
        let big_fun_den_atom = big_arg_fun - Atom::one();
        let big_fun_num = byte_budget_domain
            .try_from_atom(&big_fun_num_atom)
            .expect("sparse big-function numerator should convert");
        let big_fun_den = byte_budget_domain
            .try_from_atom(&big_fun_den_atom)
            .expect("linear big-function denominator should convert");
        assert!(canonical_scalar::SampleDomain::exact_div(&big_fun_num, &big_fun_den).is_none());
        let nested_cancel_arg = (test_atom("x").pow(Atom::num(10_000_i64)) - Atom::one())
            / (test_atom("x") - Atom::one());
        let nested_cancel_fun = Atom::one() + four_var_pow * function!(f_sym, nested_cancel_arg);
        assert!(!canonical_scalar::within_together_budget(
            nested_cancel_fun.as_view()
        ));
        // Conjugating a non-real denominator variable produces an independent outer variable:
        // `(x^10000 - 1) / (x - 1) * (1 + conj(x))^1000` has 10,010,000 terms after cancellation.
        let complex_sym = symbol!("UFO::Z_COMPLEX");
        let z_var = Atom::var(complex_sym);
        let conj_outer_cancel = (z_var.as_view().pow(Atom::num(10_000_i64)) - Atom::one())
            / (z_var.clone() - Atom::one())
            * (Atom::one() + function!(Symbol::CONJ, z_var.clone())).pow(Atom::num(1_000_i64));
        assert!(!canonical_scalar::within_together_budget(
            conj_outer_cancel.as_view()
        ));
        assert!(
            byte_budget_domain
                .try_from_atom(&conj_outer_cancel)
                .is_none()
        );
        // Exact division must charge multiquadratic coefficient storage per quotient monomial:
        // dividing `x^500000*(x - 1) + C*(x^500000 - 1)` by `x - 1` where
        // `C = prod_{p in {2,3,5,7,11,13}} (1 + sqrt(p))` replicates a 64-component field element
        // across 500,000 terms (> 768 MB).
        let mq_coeff = [2_i64, 3, 5, 7, 11, 13]
            .into_iter()
            .fold(Atom::one(), |acc, prime| {
                acc * (Atom::one() + Atom::num(prime).pow(Atom::num((1, 2))))
            });
        let x_var = test_atom("x");
        let x_minus_one = x_var.clone() - Atom::one();
        let mq_num_atom = x_var.as_view().pow(Atom::num(500_000_i64)) * x_minus_one.clone()
            + mq_coeff * (x_var.as_view().pow(Atom::num(500_000_i64)) - Atom::one());
        let mq_domain = canonical_scalar::SampleDomain::default();
        let mq_num = mq_domain
            .try_from_atom(&mq_num_atom)
            .expect("sparse multiquadratic numerator should convert");
        let mq_den = mq_domain
            .try_from_atom(&x_minus_one)
            .expect("linear denominator should convert");
        assert!(canonical_scalar::SampleDomain::exact_div(&mq_num, &mq_den).is_none());
        // Conversion must charge post-inversion coefficient widths from monic normalization:
        // `A*x^40000 + (x^40000 - 1)/(x - 1)` with `A = 2^200 + sqrt(2) + sqrt(3) + sqrt(5) + sqrt(7)`
        // would materialize 40,000 copies of `1/A` (~464 MB of integer payload).
        let monic_a = Atom::num(2_i64).pow(Atom::num(200_i64))
            + [2_i64, 3, 5, 7].into_iter().fold(Atom::Zero, |acc, prime| {
                acc + Atom::num(prime).pow(Atom::num((1, 2)))
            });
        let monic_blowup = monic_a * x_var.as_view().pow(Atom::num(40_000_i64))
            + (x_var.as_view().pow(Atom::num(40_000_i64)) - Atom::one()) / x_minus_one.clone();
        assert!(mq_domain.try_from_atom(&monic_blowup).is_none());
        // Exact division must account for heap-backed `Term::Large` rational components when
        // post-inversion coefficients exceed `i64`: `A = 2^35 + sqrt(2)` in
        // `(A*x^650000*(x - 1) + (x^650000 - 1)) / (x - 1)`.
        let large_term_a =
            Atom::num(2_i64).pow(Atom::num(35_i64)) + Atom::num(2_i64).pow(Atom::num((1, 2)));
        let large_term_num_atom =
            large_term_a * x_var.as_view().pow(Atom::num(650_000_i64)) * x_minus_one.clone()
                + (x_var.as_view().pow(Atom::num(650_000_i64)) - Atom::one());
        let large_term_domain = canonical_scalar::SampleDomain::default();
        let large_term_num = large_term_domain
            .try_from_atom(&large_term_num_atom)
            .expect("sparse large-term numerator should convert");
        let large_term_den = large_term_domain
            .try_from_atom(&x_minus_one)
            .expect("linear denominator should convert");
        assert!(
            canonical_scalar::SampleDomain::exact_div(&large_term_num, &large_term_den).is_none()
        );
        // Multi-word generator masks (> 63 primes in one shared domain) force `Term::Large`
        // heap allocations even for small rationals: `A = 1 + sqrt(311)` (64th prime -> word 1)
        // in `(A*x^650000*(x - 1) + (x^650000 - 1)) / (x - 1)`.
        let multiword_domain = canonical_scalar::SampleDomain::default();
        let mut adjoined = 0usize;
        let mut candidate = 2_i64;
        while adjoined < 63 {
            let is_prime = (2_i64..)
                .take_while(|divisor| divisor * divisor <= candidate)
                .all(|divisor| candidate % divisor != 0);
            if is_prime {
                let radical = Atom::num(candidate).pow(Atom::num((1, 2)));
                assert!(multiword_domain.try_from_atom(&radical).is_some());
                adjoined += 1;
            }
            candidate += 1;
        }
        let spill_a = Atom::one() + Atom::num(311_i64).pow(Atom::num((1, 2)));
        let spill_num_atom =
            spill_a * x_var.as_view().pow(Atom::num(650_000_i64)) * x_minus_one.clone()
                + (x_var.as_view().pow(Atom::num(650_000_i64)) - Atom::one());
        let spill_num = multiword_domain
            .try_from_atom(&spill_num_atom)
            .expect("sparse multiword-mask numerator should convert");
        let spill_den = multiword_domain
            .try_from_atom(&x_minus_one)
            .expect("linear denominator should convert");
        assert!(canonical_scalar::SampleDomain::exact_div(&spill_num, &spill_den).is_none());
        // The 32-byte `MultiquadraticNumber` container plus boxed `Term` slice exceeds 64 MB for
        // `A = 1 + sqrt(2)` at exponent 850,000 even in a fresh domain (`850,000 * (32 + 48)`).
        let container_a = Atom::one() + Atom::num(2_i64).pow(Atom::num((1, 2)));
        let container_num_atom =
            container_a * x_var.as_view().pow(Atom::num(850_000_i64)) * x_minus_one.clone()
                + (x_var.as_view().pow(Atom::num(850_000_i64)) - Atom::one());
        let container_domain = canonical_scalar::SampleDomain::default();
        let container_num = container_domain
            .try_from_atom(&container_num_atom)
            .expect("sparse container-budget numerator should convert");
        let container_den = container_domain
            .try_from_atom(&x_minus_one)
            .expect("linear denominator should convert");
        assert!(
            canonical_scalar::SampleDomain::exact_div(&container_num, &container_den).is_none()
        );
        // Dense cancellation increases quotient coefficient bit widths: `(x^80000 - 1)^8 / (x - 1)^8`
        // produces `(1 + x + ... + x^79999)^8` whose coefficients exceed `i64` (heap-backed
        // `Term::Large` across > 619,000 terms). Both exact division and conversion must reject it.
        let cancel_num_atom =
            (x_var.as_view().pow(Atom::num(80_000_i64)) - Atom::one()).pow(Atom::num(8_i64));
        let cancel_den_atom = x_minus_one.clone().pow(Atom::num(8_i64));
        let cancel_quot_atom = cancel_num_atom.clone() / cancel_den_atom.clone();
        assert!(container_domain.try_from_atom(&cancel_quot_atom).is_none());
        let cancel_num = container_domain
            .try_from_atom(&cancel_num_atom)
            .expect("9-term binomial numerator should convert");
        let cancel_den = container_domain
            .try_from_atom(&cancel_den_atom)
            .expect("9-term binomial denominator should convert");
        assert!(canonical_scalar::SampleDomain::exact_div(&cancel_num, &cancel_den).is_none());
        // Cancellation coefficient growth also applies when the numerator support does not
        // increase: `S = 1 + x + ... + x^32767` (`log2_ceil = 15`), so `(x^32768 - 1)^8 * S` has
        // 294,912 terms with post-monic width 62 < 63 (~26 MB, converting cleanly), whereas
        // dividing by `(x - 1)^8` keeps ~294,912 terms while growing coefficients past `i64`
        // (`Term::Large`, > 76 MB) and must be rejected in both conversion and exact division.
        let dense_sum = Atom::sum((0_i64..32_768).map(|k| x_var.as_view().pow(Atom::num(k))));
        let unchanged_num_atom = (x_var.as_view().pow(Atom::num(32_768_i64)) - Atom::one())
            .pow(Atom::num(8_i64))
            * dense_sum;
        let unchanged_quot_atom = unchanged_num_atom.clone() / cancel_den_atom.clone();
        assert!(
            container_domain
                .try_from_atom(&unchanged_quot_atom)
                .is_none()
        );
        let unchanged_num = container_domain
            .try_from_atom(&unchanged_num_atom)
            .expect("unchanged-support numerator must convert before cancellation");
        assert!(canonical_scalar::SampleDomain::exact_div(&unchanged_num, &cancel_den).is_none());
        // Built-in normalizing functions like `if(...)` that can expose sums during
        // reconstruction must stay out of both `.together()` and `.expand()` fallbacks.
        let if_blowup = Atom::one()
            + function!(
                Symbol::IF,
                test_atom("(t+1)^2-t^2-2*t"),
                test_atom("1+x+y+z"),
                Atom::one()
            )
            .pow(Atom::num(2_000_i64));
        assert!(!canonical_scalar::within_together_budget(
            if_blowup.as_view()
        ));
        assert!(!canonical_scalar::within_expansion_budget(
            if_blowup.as_view()
        ));
        let conj_blowup = function!(Symbol::CONJ, test_atom("1+x+y+z")).pow(Atom::num(2_000_i64));
        assert!(!canonical_scalar::within_together_budget(
            conj_blowup.as_view()
        ));
        assert!(!canonical_scalar::within_expansion_budget(
            conj_blowup.as_view()
        ));
        // Positive regressions mirroring 4-loop ZZ amplitudes:
        // 1) A product of low-degree factors over few variables whose naive tree-product exceeds
        //    `MAX_EXPANDED_TERMS` (`4^10 = 1,048,576`) still fits cleanly once capped by the
        //    multivariate monomial support.
        let low_var_product = (1_i64..=10).fold(
            test_atom("ee^4 * gs^6") / test_atom("cw^4 * sw^4"),
            |acc, k| {
                acc * (Atom::num(k)
                    + test_atom("MT")
                    + Atom::num(k + 1) * test_atom("cw")
                    + Atom::num(k + 2) * test_atom("sw"))
            },
        );
        let zz_domain = canonical_scalar::SampleDomain::default();
        assert!(zz_domain.try_from_atom(&low_var_product).is_some());
        assert!(canonical_scalar::within_together_budget(
            low_var_product.as_view()
        ));
        assert!(canonical_scalar::within_expansion_budget(
            low_var_product.as_view()
        ));
        // 2) Many additive terms sharing one common monomial denominator `cw^(-2) * sw^(-2)` must
        //    not suffer quadratic denominator-byte double-counting.
        let shared_den = test_atom("cw^2 * sw^2");
        let shared_den_sum = Atom::sum((1_i64..=2_000).map(|k| {
            (Atom::num(k) * test_atom("MT").pow(Atom::num(k % 5)) + test_atom("ee"))
                / shared_den.clone()
        }));
        assert!(zz_domain.try_from_atom(&shared_den_sum).is_some());
        assert!(canonical_scalar::within_together_budget(
            shared_den_sum.as_view()
        ));
        // Intermediate allocation guards with `SupportBounds`:
        // 1) `Pow` multinomial enumeration `(1 + x + x^2 + x^3)^700` (~57.6M multinomial terms).
        let multinomial_pow = test_atom("1 + x + x^2 + x^3").pow(Atom::num(700_i64));
        assert!(!canonical_scalar::within_expansion_budget(
            multinomial_pow.as_view()
        ));
        assert!(!canonical_scalar::within_together_budget(
            multinomial_pow.as_view()
        ));
        // 2) Additive intermediates before combining like terms: `sum_{i=1}^{10000} x^i*(1+x)^1000`
        //    retains 10,010,000 summand terms prior to fusion.
        let one_plus_x_1000 = test_atom("1 + x").pow(Atom::num(1_000_i64));
        let additive_intermediate = Atom::sum(
            (1_i64..=10_000).map(|i| x_var.as_view().pow(Atom::num(i)) * one_plus_x_1000.clone()),
        );
        assert!(zz_domain.try_from_atom(&additive_intermediate).is_none());
        assert!(!canonical_scalar::within_together_budget(
            additive_intermediate.as_view()
        ));
        assert!(!canonical_scalar::within_expansion_budget(
            additive_intermediate.as_view()
        ));
        // 3) Symbolic reciprocal products in `.expand()`: `prod_{k=1}^{24} (1 + 1/(x + k))`
        //    distributes across 2^24 distinct reciprocal-factor subsets.
        let reciprocal_subsets = (1_i64..=24).fold(Atom::one(), |acc, k| {
            acc * (Atom::one() + Atom::one() / (x_var.clone() + Atom::num(k)))
        });
        assert!(!canonical_scalar::within_expansion_budget(
            reciprocal_subsets.as_view()
        ));
        // 4) Numerical square roots are independent variables in `.together()` / `.expand()`:
        //    `(sqrt(2)+...+sqrt(19))^26` produces 4,272,048 polynomial monomials.
        let eight_roots_26 = [2_i64, 3, 5, 7, 11, 13, 17, 19]
            .into_iter()
            .fold(Atom::Zero, |acc, prime| {
                acc + Atom::num(prime).pow(Atom::num((1, 2)))
            })
            .pow(Atom::num(26_i64));
        assert!(!canonical_scalar::within_together_budget(
            eight_roots_26.as_view()
        ));
        assert!(!canonical_scalar::within_expansion_budget(
            eight_roots_26.as_view()
        ));
        // 5) `Pow` raw multinomial byte size before support capping: `(F + F^2 + F^3 + F^4)^100`
        //    with a ~1 KiB opaque `F` retains 176,851 multinomial terms (> 172 MiB) before fusion.
        let one_kib_fun = function!(
            f_sym,
            Atom::sum((0_i64..140).map(|index| function!(symbol!("UFO::X"), index)))
        );
        let raw_pow_bytes = (one_kib_fun.clone()
            + one_kib_fun.as_view().pow(Atom::num(2_i64))
            + one_kib_fun.as_view().pow(Atom::num(3_i64))
            + one_kib_fun.as_view().pow(Atom::num(4_i64)))
        .pow(Atom::num(100_i64));
        assert!(!canonical_scalar::within_expansion_budget(
            raw_pow_bytes.as_view()
        ));
        // 6) Enclosing `Add` retains each child `Mul`'s final unnormalized product in `.expand()`:
        //    `sum_{k=2}^{201} (1 + x)^100 * (k + x)^100` retains 2,040,200 unfused terms.
        let one_plus_x_100 = test_atom("1 + x").pow(Atom::num(100_i64));
        let unfused_product_sum = Atom::sum((2_i64..=201).map(|k| {
            one_plus_x_100.clone() * (Atom::num(k) + x_var.clone()).pow(Atom::num(100_i64))
        }));
        assert!(!canonical_scalar::within_expansion_budget(
            unfused_product_sum.as_view()
        ));
        // 7) Exact conversion checks dense exponent storage against retained intermediate summands:
        //    `sum_{i=1}^{1000} x^i * (1 + x)^100` in a 1,000-variable shared domain retains
        //    101,000 summands * 1,000 vars = 101M dense exponent entries (> 16M cap).
        let wide_domain = canonical_scalar::SampleDomain::new((0_i64..1_000).map(|i| {
            symbolica::poly::PolyVariable::Function(
                symbol!("UFO::V"),
                function!(symbol!("UFO::V"), i),
            )
        }));
        let dense_intermediate_sum = Atom::sum(
            (1_i64..=1_000).map(|i| x_var.as_view().pow(Atom::num(i)) * one_plus_x_100.clone()),
        );
        assert!(wide_domain.try_from_atom(&dense_intermediate_sum).is_none());
        // 8) Expanded reciprocals inside sums in `.expand()`:
        //    `sum_{i=1}^{2000} x^i * (1 + x)^100 / (1 + y)^100` retains 20,402,000 denominator
        //    occurrences before fusion.
        let one_plus_y_100 = test_atom("1 + y").pow(Atom::num(100_i64));
        let sum_with_reciprocals = Atom::sum((1_i64..=2_000).map(|i| {
            x_var.as_view().pow(Atom::num(i)) * one_plus_x_100.clone() / one_plus_y_100.clone()
        }));
        assert!(!canonical_scalar::within_expansion_budget(
            sum_with_reciprocals.as_view()
        ));
        // 9) Dense quotients from cancellation within individual summands in a wide domain:
        //    `sum_{k=1}^{10} (x^(10000+k) - 1) / (x - 1)` retains ~100,055 summand monomials
        //    across 1,000 shared variables (> 100M dense exponent entries).
        let cancelled_summands = Atom::sum((1_i64..=10).map(|k| {
            (x_var.as_view().pow(Atom::num(10_000_i64 + k)) - Atom::one()) / x_minus_one.clone()
        }));
        assert!(wide_domain.try_from_atom(&cancelled_summands).is_none());
        // 10) Nested reciprocal expansion in `.expand()`:
        //     `(1 + (1 + (1 + y)^(-100))^(-1))^5` enumerates C(105, 5) = 96,560,646 terms.
        let nested_recip = (Atom::one()
            + (Atom::one() + test_atom("1 + y").pow(Atom::num(-100_i64))).pow(Atom::num(-1_i64)))
        .pow(Atom::num(5_i64));
        assert!(!canonical_scalar::within_expansion_budget(
            nested_recip.as_view()
        ));
        // 11) Cancellation after denominator grouping in `Add`:
        //     `sum_{k=2}^{11} (x^10000 / ((x - 1)(x + k)) - 1 / ((x - 1)(x + k)))` groups into
        //     10 independent 10,000-term cancelled quotients (> 100M dense exponent entries in a
        //     1,000-variable domain).
        let grouped_den_cancel = Atom::sum((2_i64..=11).flat_map(|k| {
            let den = x_minus_one.clone() * (x_var.clone() + Atom::num(k));
            [
                x_var.as_view().pow(Atom::num(10_000_i64)) / den.clone(),
                -Atom::one() / den,
            ]
        }));
        assert!(wide_domain.try_from_atom(&grouped_den_cancel).is_none());
        // 12) Mixed singleton + grouped denominator cancellation retained simultaneously:
        //     `x^12000/(x-1) - 1/(x-1) + (x^12001-1)/(x-1)` retains > 24,000 monomials across
        //     1,000 shared variables (> 24M dense exponent entries).
        let mixed_den_cancel = x_var.as_view().pow(Atom::num(12_000_i64)) / x_minus_one.clone()
            - Atom::one() / x_minus_one.clone()
            + (x_var.as_view().pow(Atom::num(12_001_i64)) - Atom::one()) / x_minus_one.clone();
        assert!(wide_domain.try_from_atom(&mixed_den_cancel).is_none());
        // 13) Overlapping nested additive intermediates: each `A` retains 14,140 terms before
        //     fusing to 5,661 monomials, so `y*A + z*A` peaks at 19,801 simultaneous terms
        //     (> 19.8M dense exponent entries in a 1,000-variable domain).
        let nested_a = Atom::sum(
            (1_i64..=140)
                .map(|i| x_var.as_view().pow(Atom::num(40_i64 * i)) * one_plus_x_100.clone()),
        );
        let overlapping_nested_sum = test_atom("y") * nested_a.clone() + test_atom("z") * nested_a;
        assert!(wide_domain.try_from_atom(&overlapping_nested_sum).is_none());
        // 14) Simultaneous input + output allocation during final two-way addition:
        //     for `A = sum_{i=1}^{48} x^(90*i)*(1+x)^100` (4,331 fused terms), `A` alone fits
        //     within the 16M dense exponent budget, while `y*A + z*A` borrows both inputs while
        //     allocating the combined output (> 17M dense exponent entries in `wide_domain`).
        let smaller_a = Atom::sum(
            (1_i64..=48)
                .map(|i| x_var.as_view().pow(Atom::num(90_i64 * i)) * one_plus_x_100.clone()),
        );
        assert!(wide_domain.try_from_atom(&smaller_a).is_some());
        let io_overlap_sum = test_atom("y") * smaller_a.clone() + test_atom("z") * smaller_a;
        assert!(wide_domain.try_from_atom(&io_overlap_sum).is_none());
        // 15) Binary exponentiation clone overlap in `RationalPolynomial::pow`:
        //     `(x + y + z)^128` has 8,385 terms, and the final `result = &1 * &base` holds both
        //     `base` and `result` simultaneously (> 16.77M dense exponent entries in `wide_domain`).
        let pow_clone_overlap =
            (x_var.clone() + test_atom("y") + test_atom("z")).pow(Atom::num(128_i64));
        assert!(wide_domain.try_from_atom(&pow_clone_overlap).is_none());
        // 16) Cross-cancellation cofactor + output clone overlap in `RationalPolynomial::mul`
        //     and `exact_division_fits`: `(x^12000 - 1) / (x - 1)` allocates a 12,000-term owned
        //     cofactor and clones it during multiplication by `1` (> 24M dense exponent entries).
        let x_12000_minus_one = x_var.as_view().pow(Atom::num(12_000_i64)) - Atom::one();
        let mul_cancel_overlap = x_12000_minus_one.clone() / x_minus_one.clone();
        assert!(wide_domain.try_from_atom(&mul_cancel_overlap).is_none());
        let wide_num = wide_domain.try_from_atom(&x_12000_minus_one).unwrap();
        let wide_den = wide_domain.try_from_atom(&x_minus_one).unwrap();
        assert!(canonical_scalar::SampleDomain::exact_div(&wide_num, &wide_den).is_none());
        // 17) Post-cancellation base propagated into `Pow`: `A = x^6000/(x - 1) - 1/(x - 1)`
        //     reduces to 6,000 terms (fitting within 16M dense exponent entries on its own), while
        //     `A^2` holds 6,000 + 6,000 + 11,999 terms simultaneously during squaring (> 23.9M).
        let cancelled_base = x_var.as_view().pow(Atom::num(6_000_i64)) / x_minus_one.clone()
            - Atom::one() / x_minus_one;
        assert!(wide_domain.try_from_atom(&cancelled_base).is_some());
        let cancelled_base_sq = cancelled_base.as_view().pow(Atom::num(2_i64));
        assert!(wide_domain.try_from_atom(&cancelled_base_sq).is_none());
        // 19) Post-grouping unequal-denominator addition retains the cancelled group numerator,
        //     its scaled copy, and the addition output simultaneously (> 18M dense exponent
        //     entries in `wide_domain`, while `cancelled_base` alone still passes above).
        let post_group_unequal_sum = cancelled_base + Atom::one() / x_var.clone();
        assert!(wide_domain.try_from_atom(&post_group_unequal_sum).is_none());
        // 20) Singleton scaled copy + output alongside a smaller cancelled group:
        //     `x^4850/(x - 1) - 1/(x - 1) + (1 + x)^900 / x` retains 5,751 input terms,
        //     5,751 scaled terms, and 4,851 output terms simultaneously (> 16M entries).
        let x_minus_one_20 = x_var.clone() - Atom::one();
        let smaller_cancelled_group = x_var.as_view().pow(Atom::num(4_850_i64))
            / x_minus_one_20.clone()
            - Atom::one() / x_minus_one_20;
        let singleton_term = (Atom::one() + x_var.clone()).pow(Atom::num(900_i64)) / x_var;
        assert!(
            wide_domain
                .try_from_atom(&smaller_cancelled_group)
                .is_some()
        );
        assert!(wide_domain.try_from_atom(&singleton_term).is_some());
        let mixed_singleton_cancelled = smaller_cancelled_group + singleton_term;
        assert!(
            wide_domain
                .try_from_atom(&mixed_singleton_cancelled)
                .is_none()
        );
        // 18) Unequal-denominator addition retains inputs, scaled numerators `num1` and `num2`,
        //     and `num1 + num2` simultaneously (`rational_polynomial.rs:1125`,
        //     `polynomial.rs:2019`): for `A = (1 + x)^55 * (1 + y)^55`, `A / z` fits on its own,
        //     while `A / z + A / w` exceeds 18.8M dense exponent entries in `wide_domain`.
        let unequal_den_num =
            test_atom("1 + x").pow(Atom::num(55_i64)) * test_atom("1 + y").pow(Atom::num(55_i64));
        let unequal_den_single = unequal_den_num.clone() / test_atom("z");
        assert!(wide_domain.try_from_atom(&unequal_den_single).is_some());
        let unequal_den_sum = unequal_den_single + unequal_den_num / test_atom("w");
        assert!(wide_domain.try_from_atom(&unequal_den_sum).is_none());
    }

    #[test]
    fn open_color_exact_samples_defer_cancelling_sectors_and_keep_single_pure_sector_fast() {
        let domain = SampleDomain::new(["D", "M"].map(test_variable));
        let names = ["D", "M"].map(str::to_owned).into_iter().collect();
        let tensor_atom = test_atom("spenso::g(spenso::dind(spenso::cof(3,1)),spenso::cof(3,2))");
        let color = Arc::new(SymbolicTensor::infer(tensor_atom.clone()).unwrap());
        let zero_tensor = Arc::new(color.with_checked_expression(Atom::Zero).unwrap());
        // Two sectors with scalar-weighted structures `D*T` (coeff 1) and `T` (coeff -D) cancel
        // to zero symbolically; exact comparison must defer and recognize vanishing.
        let cancelling = ExactSample::new(
            Arc::clone(&zero_tensor),
            vec![
                ExactSector {
                    color: Arc::clone(&color),
                    structure: test_atom("D") * &tensor_atom,
                    coefficient: domain.try_from_atom(&Atom::one()).unwrap(),
                },
                ExactSector {
                    color: Arc::clone(&color),
                    structure: tensor_atom.clone(),
                    coefficient: domain.try_from_atom(&(-test_atom("D"))).unwrap(),
                },
            ],
        );
        let zero_sample = ExactSample::new(Arc::clone(&zero_tensor), Vec::new());
        assert!(
            cancelling
                .compare(&zero_sample, ComparisonMode::Identical, &names)
                .is_none()
        );
        assert!(
            cancelling
                .compare(&cancelling, ComparisonMode::Identical, &names)
                .is_none()
        );
        let cancelling_eval = EvaluatedSample::Exact(cancelling);
        let zero_eval = EvaluatedSample::Exact(zero_sample.clone());
        assert!(sample_vanishes(&cancelling_eval).unwrap());
        assert_eq!(
            compare_samples(
                slice::from_ref(&cancelling_eval),
                &[zero_eval],
                ComparisonMode::Identical,
                &names,
            )
            .unwrap(),
            SampleEvidence::Undecided
        );
        assert_eq!(
            compare_samples(
                slice::from_ref(&cancelling_eval),
                slice::from_ref(&cancelling_eval),
                ComparisonMode::Identical,
                &names,
            )
            .unwrap(),
            SampleEvidence::Undecided
        );
        // Single pure open-color tensor sector stays on the exact fast path.
        let single = |coeff: &str| {
            ExactSample::new(
                Arc::clone(&zero_tensor),
                vec![ExactSector {
                    color: Arc::clone(&color),
                    structure: tensor_atom.clone(),
                    coefficient: domain.try_from_atom(&test_atom(coeff)).unwrap(),
                }],
            )
        };
        let twice = single("2*M");
        let once = single("M");
        assert!(!sample_vanishes(&EvaluatedSample::Exact(once.clone())).unwrap());
        let Some(SampleComparison::Ratio(ratio)) =
            twice.compare(&once, ComparisonMode::UpToScalar, &names)
        else {
            panic!("single pure open-color sector should decide ratio directly");
        };
        assert_eq!(SampleDomain::to_canonical_atom(&ratio), Atom::num(2));
        assert!(matches!(
            once.compare(&zero_sample, ComparisonMode::Identical, &names),
            Some(SampleComparison::Rejected)
        ));
    }

    #[test]
    fn expression_is_scalar_rejects_internal_kinematics_even_when_model_shares_names() {
        let names = ["K", "Q", "P", "cind", "M"]
            .map(str::to_owned)
            .into_iter()
            .collect();
        let k_comp = FunctionBuilder::new(kinematics_symbols::external_momentum())
            .add_arg(1_i64)
            .add_arg(AIND_SYMBOLS.cind.call_args([0_i64]))
            .finish();
        let q_comp = FunctionBuilder::new(kinematics_symbols::loop_momentum())
            .add_arg(1_i64)
            .add_arg(AIND_SYMBOLS.cind.call_args([0_i64]))
            .finish();
        let tagged_index = function!(
            symbol!("custom_index_test::M", tag = SPENSO_TAG.index),
            1_i64
        );
        assert!(!expression_is_scalar(&k_comp, &names));
        assert!(!expression_is_scalar(&q_comp, &names));
        assert!(!expression_is_scalar(&tagged_index, &names));
        assert!(expression_is_scalar(&Atom::var(symbol!("UFO::K")), &names));
        assert!(expression_is_scalar(&test_atom("M"), &names));
        assert!(expression_is_scalar(&Atom::var(CS.nc), &names));
        let domain = SampleDomain::default();
        let ratio = domain.try_from_atom(&k_comp).unwrap();
        assert!(!exact_ratio_is_scalar(&ratio, &names));
    }

    #[test]
    fn exact_and_symbolic_samples_compare_as_tensors() {
        // A decimal coupling keeps a sample outside the exact domain; an exact sample compared
        // with it is written as a tensor, with the result of comparing tensors only.
        let domain = SampleDomain::new(["M"].map(test_variable));
        let names = ["M"].map(str::to_owned).into_iter().collect();
        let exact = [
            exact_sample(&domain, &[("s1", "3*M"), ("s2", "M^2")]),
            exact_sample(&domain, &[("s1", "6*M"), ("s2", "M")]),
        ];
        let symbolic = ["1.5*M*s1+0.5*M^2*s2", "3.0*M*s1+0.5*M*s2"]
            .map(|value| EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap()));
        let written = exact
            .iter()
            .map(|sample| EvaluatedSample::from(sample.tensor()))
            .collect::<Vec<_>>();
        assert_eq!(written[0].expression(), &test_atom("3*M*s1+M^2*s2"),);
        assert!(matches!(symbolic[0], EvaluatedSample::Symbolic(_)));
        for mode in [ComparisonMode::UpToSign, ComparisonMode::UpToScalar] {
            let mixed = compare_samples(&exact, &symbolic, mode, &names).unwrap();
            assert_eq!(
                mixed,
                compare_samples(&written, &symbolic, mode, &names).unwrap()
            );
            assert_eq!(
                compare_samples(&symbolic, &exact, mode, &names).unwrap(),
                compare_samples(&symbolic, &written, mode, &names).unwrap()
            );
        }
        // A ratio of a decimal coupling is kept as written.
        let exact = [
            exact_sample(&domain, &[("s1", "3*M")]),
            exact_sample(&domain, &[("s1", "6*M")]),
        ];
        let symbolic = ["1.5*M*s1", "3.0*M*s1"]
            .map(|value| EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap()));
        let mixed = compare_samples(&exact, &symbolic, ComparisonMode::UpToScalar, &names).unwrap();
        let SampleEvidence::Ratio(ratio) = mixed else {
            panic!("a decimal ratio, got {mixed:?}");
        };
        assert!(canonical_scalar::canonical_scalar(&ratio).is_none());
        assert!(has_finite_nonzero_value(&ratio));
    }

    #[test]
    fn canonical_writer_bounds_the_degrees_of_its_products() {
        // Each input fits 16-bit exponents, but a common denominator multiplies two
        // denominators: the products exceed 16 bits. The writer bounds every product's degree
        // before forming it and works within 32-bit exponents up to `i32::MAX`, so these are
        // written, with their values.
        let at_one = |scalar: &Atom| {
            canonical_scalar::canonical_scalar(&scalar.replace(test_atom("M")).with(Atom::one()))
                .unwrap()
        };
        let roots = |count: usize| {
            [
                2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
            ][..count]
                .iter()
                .map(|prime| format!("{prime}^(1/2)"))
                .collect::<Vec<_>>()
                .join("+")
        };
        // Square roots are coefficients, not variables, so a denominator with up to eight
        // primes under roots keeps its degree: nothing is rationalized.
        let sparse = [
            "(M^40000+2^(1/2))^(-1)".to_owned(),
            "M^20000*(M^40000+2^(1/2))^(-1)".to_owned(),
            "(M^40000+1)^(-1)+(M^40000+2)^(-1)".to_owned(),
            "(2^(1/2)*M+N^65534)^(-1)".to_owned(),
            format!("(M^65535+{})^(-1)", roots(8)),
            format!("(M^40000*({}))^(-1)", roots(8)),
        ];
        for sparse in sparse {
            let scalar = test_atom(&sparse);
            let written = canonical_scalar::canonical_scalar(&scalar).unwrap();
            assert_eq!(at_one(&written), at_one(&scalar), "{sparse}");
            assert_eq!(
                canonical_scalar::canonical_scalar(&written).unwrap(),
                written,
                "{sparse}"
            );
        }
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom(&format!("(M^65535+{})^(-1)", roots(8))))
                .unwrap(),
            test_atom(&format!("(M^65535+{})^(-1)", roots(8)))
        );
        // Making a denominator monic inverts its leading coefficient, which over `k` roots has
        // up to `2^k` terms with rationals of degree `2^k` in its own: beyond eight distinct
        // primes, the scalar is refused before any product is formed and kept as written.
        assert!(
            canonical_scalar::canonical_scalar(&test_atom(&format!(
                "(M^65535+{})^(-1)",
                roots(17)
            )))
            .is_none()
        );
        assert!(
            canonical_scalar::canonical_scalar(&test_atom(&format!(
                "(M^40000*({}))^(-1)",
                roots(16)
            )))
            .is_none()
        );
        assert!(
            canonical_scalar::canonical_scalar(&test_atom(&format!("M+{}", roots(9)))).is_none()
        );
        // Huge unevaluated numerical powers, nested constant powers, and massive polynomial
        // expansions are refused before entering the field or fallback expansion.
        let mut nested = test_atom("2^(1/2)");
        for _ in 0..4 {
            nested = (Atom::one() + nested).pow(256);
        }
        assert!(canonical_scalar::canonical_scalar(&nested).is_none());
        assert!(!canonical_scalar::within_expansion_budget(nested.as_view()));
        for huge in [
            "2^(1099511627777/2)",
            "4^(9223372036854775807/2)",
            "(1+2^(1/2))^1000000",
            "(1+M)^1000000",
            "(a+b+c+d+e+f+g+h+k+l)^100",
            "M^((1+N)^1000000)",
        ] {
            let atom = test_atom(huge);
            assert!(
                canonical_scalar::canonical_scalar(&atom).is_none(),
                "{huge}"
            );
            assert!(
                !canonical_scalar::within_expansion_budget(atom.as_view()),
                "{huge}"
            );
        }
        // Cancelling a multi-term denominator against a huge-degree numerator would materialize
        // a billion-term quotient; refuse before GCD runs.
        assert!(
            canonical_scalar::canonical_scalar(&test_atom("(M^1000000000-1)*(M-1)^(-1)")).is_none()
        );
    }

    #[test]
    fn canonical_scalars_rationalize_and_cancel_over_square_roots() {
        // Square roots and `i` are coefficients of a multiquadratic field: a numerical
        // denominator is inverted in the field, and a common factor with radical coefficients
        // cancels, so each row writes one value. A polynomial denominator is monic, not
        // rationalized: it keeps its radical coefficients.
        let rows = [
            &[
                "(1+2^(1/2)+3^(1/2))^(-1)",
                "(2+2^(1/2)-6^(1/2))/4",
                "(2+2^(1/2)-2^(1/2)*3^(1/2))*4^(-1)",
            ][..],
            &["(𝑖+2^(1/2))^(-1)", "(2^(1/2)-𝑖)/3"],
            &["(2^(1/2)*x+2*y)*(x+2^(1/2)*y)^(-1)", "2^(1/2)"],
            &["(x^2-2)*(x-2^(1/2))^(-1)", "x+2^(1/2)"],
            &[
                "(x^2+1)*(x-𝑖)^(-1)*(x^2-3)^(-1)",
                "(x+𝑖)*(x+3^(1/2))^(-1)*(x-3^(1/2))^(-1)",
            ],
            &[
                "(2*x+6^(1/2)*y)^(-1)",
                "2^(-1/2)*(2^(1/2)*x+3^(1/2)*y)^(-1)",
            ],
            &["5^(1/2)*(M+(2/3)^(1/2))", "5^(1/2)*(M+2^(1/2)*3^(1/2)/3)"],
        ];
        for row in rows {
            let canonical = row
                .iter()
                .map(|value| canonical_scalar::canonical_scalar(&test_atom(value)).unwrap())
                .collect::<Vec<_>>();
            for (value, written) in row.iter().zip(&canonical) {
                assert_eq!(written, &canonical[0], "{value} against {}", row[0]);
                assert_eq!(
                    &canonical_scalar::canonical_scalar(written).unwrap(),
                    written,
                    "{value}"
                );
            }
        }
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom("(x^2-2)*(x-2^(1/2))^(-1)")).unwrap(),
            test_atom("x+2^(1/2)")
        );
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom("(𝑖+2^(1/2))^(-1)")).unwrap(),
            test_atom("2^(1/2)/3-𝑖/3")
        );
        assert_eq!(
            canonical_scalar::canonical_scalar(&test_atom("(2^(1/2)*M+N)^(-1)")).unwrap(),
            test_atom("2^(1/2)/2*(M+2^(1/2)/2*N)^(-1)")
        );
    }

    #[test]
    fn canonical_scalars_treat_function_atoms_as_opaque() {
        // A function atom is one variable, compared
        // as Symbolica writes it after the radicals are combined: a radical or a complex
        // coefficient among its arguments is part of that variable, not a coefficient of the
        // scalar, and a cubic algebraic root, which the field does not contain, is a variable
        // too. Each row writes one value in several ways.
        let rows = [
            &["F(2^(1/2))*(M+N)^2", "F(2^(1/2))*(M^2+2*M*N+N^2)"][..],
            &["F(1+2𝑖)*𝑖*(M-𝑖*N)", "F(1+2𝑖)*(N+𝑖*M)"],
            &[
                "conj(2^(1/2)*M)*(2^(1/2)+1)^(-1)",
                "conj(2^(1/2)*M)*(2^(1/2)-1)",
            ],
            &["F((1/2)^(1/2))*𝑖", "F(2^(-1/2))*𝑖"],
            &[
                "(F(2^(1/2))^2-2)*(F(2^(1/2))-2^(1/2))^(-1)",
                "F(2^(1/2))+2^(1/2)",
            ],
            &["root(x^3-2,0)*(M+N)", "root(x^3-2,0)*M+N*root(x^3-2,0)"],
        ];
        for row in rows {
            let canonical = row
                .iter()
                .map(|value| canonical_scalar::canonical_scalar(&test_atom(value)).unwrap())
                .collect::<Vec<_>>();
            for (value, written) in row.iter().zip(&canonical) {
                assert_eq!(written, &canonical[0], "{value} against {}", row[0]);
                assert_eq!(
                    &canonical_scalar::canonical_scalar(written).unwrap(),
                    written
                );
            }
        }
        // An argument is never evaluated: a function of 2^(1/2) is not 2^(1/2).
        for value in ["F(2^(1/2))-2^(1/2)", "F(𝑖)+𝑖"] {
            let written = canonical_scalar::canonical_scalar(&test_atom(value)).unwrap();
            assert_eq!(written, test_atom(value), "{value}");
        }
        // `abs` on a real symbol simplifies even powers on reconstruction, and antisymmetric
        // functions extract a registration-order-dependent sign: both are excluded from the
        // opaque-function domain rather than producing non-canonical or non-idempotent output.
        let real_symbol = symbol!("feynkit_canonical_real_abs_probe"; Real);
        let real_var = Atom::var(real_symbol);
        let abs_expr = (function!(Symbol::ABS, &real_var) + Atom::one()).pow(2) - real_var.pow(2);
        assert!(canonical_scalar::canonical_scalar(&abs_expr).is_none());

        let antisym = symbol!("feynkit_canonical_antisym_probe"; Antisymmetric);
        let antisym_expr = (Atom::one()
            + function!(
                antisym,
                Atom::var(symbol!("feynkit_canonical_anti_a")),
                Atom::var(symbol!("feynkit_canonical_anti_b"))
            ))
        .pow(-1);
        assert!(canonical_scalar::canonical_scalar(&antisym_expr).is_none());
    }

    #[test]
    fn symbols_are_not_identified_with_numerical_roots() {
        // Two admitted scalar numerators, `x + 2^(1/2)` and `2*2^(1/2)`, differ in value, so
        // identical grouping keeps them apart.
        let model = Arc::new(model());
        let options = GraphGroupingOptions {
            check_canonical_numerator: false,
            ..GraphGroupingOptions::default()
        };
        let grouped = group_diagrams(
            vec![
                diagram(
                    &model,
                    "named",
                    "feynkit_generator::canonical_root_2+2^(1/2)",
                    25,
                    25,
                ),
                diagram(&model, "root", "2*2^(1/2)", 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::Identical(options),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
    }

    #[test]
    fn canonical_scalars_do_not_depend_on_registration_order() {
        // The same scalars in two pairs of variables named alike, `a` before `b`, registered in
        // opposite orders. Symbolica orders terms and chooses leading terms by registration; the
        // canonical forms of the two copies print alike once their names are aligned, also in
        // the plain printer, which follows the internal order only within a sum.
        let early = [
            symbol!("feynkit_order_test::a1"),
            symbol!("feynkit_order_test::b1"),
        ];
        let late = [
            symbol!("feynkit_order_test::b2"),
            symbol!("feynkit_order_test::a2"),
        ];
        assert!(early[0] < early[1] && late[0] < late[1]);
        let copy = |template: &str, suffix: &str| {
            Atom::parse(
                template
                    .replace('a', &format!("feynkit_order_test::a{suffix}"))
                    .replace('b', &format!("feynkit_order_test::b{suffix}")),
                "feynkit_order_test",
                ParseSettings::default(),
            )
            .unwrap()
        };
        let aligned = |atom: &Atom, suffix: &str| {
            atom.to_canonical_string()
                .replace(&format!("a{suffix}"), "a")
                .replace(&format!("b{suffix}"), "b")
        };
        for template in [
            "(a-b)^(-1)",
            "(b^2-a^2)*(a+b)^(-1)*a^(-2)",
            "3*a^2*(a^2-2*a*b+b^2)^(-1)",
            "((a-b)*(a+b)+b^2)*(a+3*b)^(-1)",
            "(2+3𝑖)*(a-𝑖*b)^(-1)",
            "2^(-1/2)*(a+2^(1/2)*b)^(-1)",
        ] {
            let [first, second] = ["1", "2"]
                .map(|suffix| canonical_scalar::canonical_scalar(&copy(template, suffix)).unwrap());
            assert_eq!(aligned(&first, "1"), aligned(&second, "2"), "{template}");
        }
    }

    #[test]
    fn decimal_scalar_ratios_are_kept_without_polynomial_cancellation() {
        // A finite decimal coupling such as
        // `1.25*ee` leaves a floating-point factor in the scalar quotient. Polynomial
        // cancellation over the complex rationals cannot convert it, so the quotient is
        // kept as it is instead of aborting the comparison.
        let model = model();
        let numerator = |samples: &[&str]| PreparedNumerator {
            exact: SymbolicTensor::infer(Atom::one()).unwrap(),
            sample_source: SymbolicTensor::infer(Atom::one()).unwrap(),
            samples: samples
                .iter()
                .map(|value| {
                    EvaluatedSample::from(SymbolicTensor::infer(test_atom(value)).unwrap())
                })
                .collect(),
            evaluator: SharedEvaluator::default(),
        };
        let ratio = compare(
            &numerator(&["1.25*M*N", "2.5*M*N"]),
            &numerator(&["M", "2*M"]),
            ComparisonMode::UpToScalar,
            &GraphGroupingOptions::default(),
            &scalar_names(&model),
        )
        .unwrap()
        .unwrap();
        assert_eq!(ratio, test_atom("1.25*N"));
        // Rational quotients are still reduced.
        let ratio = compare(
            &numerator(&["5/4*(M^2-N^2)", "5/2*(M^2-N^2)"]),
            &numerator(&["M-N", "2*(M-N)"]),
            ComparisonMode::UpToScalar,
            &GraphGroupingOptions::default(),
            &scalar_names(&model),
        )
        .unwrap()
        .unwrap();
        assert_eq!(ratio, test_atom("5/4*(M+N)"));
    }

    #[test]
    fn conjugated_model_couplings_are_scalar_but_conjugated_tensors_are_not() {
        let model = model();
        let scalars = scalar_names(&model);
        let m = test_atom("M");
        let n = test_atom("N");
        let common = symbol!("FeynKit::conjugated_ratio_tensor").call(1);
        for head in [Symbol::CONJ, INBUILTS.conj] {
            let master = &common * function!(head, &m);
            let candidate = &common * function!(head, &n) * 2;
            let ratio = compare_atoms(&candidate, &master, ComparisonMode::UpToScalar, &scalars)
                .unwrap()
                .expect("a ratio of conjugated model couplings is scalar");
            assert_eq!(
                ratio,
                (Atom::num(2) * function!(head, &n) / function!(head, &m)).together()
            );
            let tensor = test_atom("spenso::g(spenso::coad(8,a),spenso::coad(8,b))");
            assert!(!expression_is_scalar(&function!(head, tensor), &scalars));
        }
        assert!(!expression_is_scalar(
            &function!(INBUILTS.conj, 1, 2),
            &scalars
        ));
        assert!(!expression_is_scalar(
            &test_atom("foreign::conj(M)"),
            &scalars
        ));
    }

    #[test]
    fn canonical_only_comparison_honors_concrete_color_dimensions() {
        let model = Arc::new(model());
        let nc = Atom::var(CS.nc);
        for concrete in [false, true] {
            let grouped = group_diagrams(
                vec![
                    diagram(&model, "g0", "x", 25, 25),
                    diagram(&model, "g1", &format!("{}*x", nc.to_plain_string()), 25, 25),
                ]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
                &model,
                &Grouping::UpToScalar(GraphGroupingOptions {
                    fully_numerical_substitution: concrete,
                    number_of_numerical_samples: 0,
                    ..exact_options()
                }),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(
                grouped.groups[0].members[1].ratio,
                if concrete { Atom::num(3) } else { nc.clone() }
            );
            assert_eq!(
                grouped.diagrams[0].numerator().unwrap().expression(),
                &test_atom("x")
            );
        }
    }

    #[test]
    fn canonical_scalar_rescaling_collects_only_numerical_sum_content() {
        let model = Arc::new(model());
        let master = diagram(&model, "master", "(M+N)^7*(1i/9*x-1i/9*y)", 25, 25);
        let source = master.numerator().unwrap().clone();
        let grouped = group_diagrams(
            vec![master, diagram(&model, "member", "(M+N)^7*(y-x)", 25, 25)]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::UpToScalar(GraphGroupingOptions {
                number_of_numerical_samples: 0,
                ..exact_options()
            }),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members[1].ratio, 9 * Atom::i());
        assert_eq!(grouped.diagrams[0].numerator().unwrap(), &source);
    }

    #[test]
    fn completed_samples_contract_closed_color_metric_coefficients() {
        let model = Arc::new(model());
        let diagram = diagram(&model, "color_loop", "1", 25, 25);
        let spectator = test_atom("(M+N)^7");
        for dimension in ["3", "spenso::Nc"] {
            let source = test_atom(&format!(
                "(M+N)^7
                 *spenso::g(spenso::dind(spenso::cof({dimension},FeynKit::DummyIndex(0))),spenso::cof({dimension},FeynKit::DummyIndex(1)))
                 *spenso::g(spenso::dind(spenso::cof({dimension},FeynKit::DummyIndex(1))),spenso::cof({dimension},FeynKit::DummyIndex(0)))"
            ));
            for sample in 0..3 {
                assert_eq!(
                    evaluate_tensor_sample(
                        &source,
                        &diagram,
                        &GraphGroupingOptions::default(),
                        sample
                    )
                    .unwrap(),
                    canonical_scalar::canonical_scalar(&(3 * &spectator)).unwrap()
                );
            }
            assert!(source.contains(&spectator));
            // A colorless sector beside the closed color loop: both contract to numbers, so the
            // sample is the canonical form of their sum, not a sum of canonical forms.
            let sectors = &source + test_atom("M^7-(M-N)^7");
            assert_eq!(
                evaluate_tensor_sample(&sectors, &diagram, &GraphGroupingOptions::default(), 0)
                    .unwrap(),
                canonical_scalar::canonical_scalar(&(3 * &spectator + test_atom("M^7-(M-N)^7")))
                    .unwrap()
            );
        }
    }

    #[test]
    fn exact_scalar_ratio_preserves_symbolic_color_dimension() {
        let model = Arc::new(model());
        let nc = Atom::var(CS.nc);
        let common_tensor = symbol!("FeynKit::grouping_test_tensor").call(1);
        let master = &nc * &common_tensor;
        let candidate = (nc.clone().pow(Atom::num(2)) - Atom::one()) * &common_tensor;
        let ratio = compare_atoms(
            &candidate,
            &master,
            ComparisonMode::UpToScalar,
            &scalar_names(&model),
        )
        .unwrap()
        .unwrap();

        assert_eq!(
            ratio,
            ((nc.clone().pow(Atom::num(2)) - Atom::one()) / nc).together()
        );

        let other_tensor = symbol!("FeynKit::other_grouping_test_tensor").call(1);
        assert!(
            compare_atoms(
                &common_tensor,
                &other_tensor,
                ComparisonMode::UpToScalar,
                &scalar_names(&model),
            )
            .unwrap()
            .is_none(),
            "a quotient retaining tensor heads must not be accepted as a scalar ratio"
        );
    }

    #[test]
    fn canonical_scalar_ratios_keep_native_dimension_weights_without_decoding_indices() {
        let model = Arc::new(model());
        let nc = Atom::var(CS.nc);
        let dimension = nc.clone().pow(2) - Atom::one();
        assert!(matches!(
            Dimension::try_from(dimension.as_view()),
            Ok(Dimension::Expr(_))
        ));

        for concrete in [false, true] {
            let grouped = group_diagrams(
                vec![
                    diagram(
                        &model,
                        "master",
                        &format!("{}*x", nc.to_canonical_string()),
                        25,
                        25,
                    ),
                    diagram(
                        &model,
                        "member",
                        &format!("({})*x", dimension.to_canonical_string()),
                        25,
                        25,
                    ),
                ]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
                &model,
                &Grouping::UpToScalar(GraphGroupingOptions {
                    fully_numerical_substitution: concrete,
                    number_of_numerical_samples: 0,
                    ..exact_options()
                }),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(
                grouped.groups[0].members[1].ratio,
                if concrete {
                    Atom::num(8) / Atom::num(3)
                } else {
                    (&dimension / &nc).together()
                },
            );
        }

        // An untagged function label is not a native index, so reversible cooking
        // encodes it as an index variable that restores the original label.
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let label = function!(symbol!("FeynKit::untagged_dimension_ratio_label"), 17, 2);
        let index = cooking.cook_function(label.as_fun_view().unwrap()).unwrap();
        assert!(matches!(index.as_view(), AtomView::Var(_)));
        assert_ne!(index, label);
        assert_eq!(cooking.uncook(index.as_view()), label);
        let common = symbol!("FeynKit::dimension_ratio_tensor").call(1);
        assert!(
            compare_atoms(
                &(&index * &common),
                &common,
                ComparisonMode::UpToScalar,
                &scalar_names(&model),
            )
            .unwrap()
            .is_none(),
            "an encoded index must not be accepted as a scalar dimension coefficient",
        );
    }

    #[test]
    fn concrete_colour_ratios_that_vanish_keep_the_member_apart() {
        // A native composite dimension weight gives the member `Nc^2 - 9` times `x` against
        // the master `Nc * x` the exact ratio (Nc^2 - 9)/Nc. With concrete colour that ratio
        // becomes 0 at Nc = 3, and the member is not grouped as zero times its master. Without
        // samples, admission cannot see that the member vanishes, so only the concrete ratio
        // check keeps it apart.
        let model = Arc::new(model());
        let nc = Atom::var(CS.nc);
        let dimension = nc.clone().pow(2) - Atom::num(9);
        assert!(matches!(
            Dimension::try_from(dimension.as_view()),
            Ok(Dimension::Expr(_))
        ));
        for concrete in [false, true] {
            let grouped = group_diagrams(
                vec![
                    diagram(
                        &model,
                        "master",
                        &format!("{}*x", nc.to_canonical_string()),
                        25,
                        25,
                    ),
                    diagram(
                        &model,
                        "member",
                        &format!("({})*x", dimension.to_canonical_string()),
                        25,
                        25,
                    ),
                ]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
                &model,
                &Grouping::UpToScalar(GraphGroupingOptions {
                    fully_numerical_substitution: concrete,
                    number_of_numerical_samples: 0,
                    ..exact_options()
                }),
                false,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();
            assert_eq!(grouped.zero_numerator_count, 0);
            assert_eq!(
                grouped.groups.len(),
                if concrete { 2 } else { 1 },
                "concrete: {concrete}"
            );
        }
    }

    #[test]
    fn numeric_content_is_collected_in_functions_but_not_in_representations() {
        // The sums in `bracket` and `dot` get one owner per sign, while the dimension
        // `1 - Nc^2` and the index `-a-b` of a slot stay as written at every depth.
        let slot = "spenso::coad(1-spenso::Nc^2,-a-b)";
        let source = test_atom(&format!(
            "spenso::bracket(-2*x-2*y*spenso::dot(-p-q,k))*f({slot})*spenso::g({slot},{slot})"
        ));
        let collected = collect_nested_numeric_content(&source);
        assert_eq!(
            collected,
            test_atom(&format!(
                "spenso::bracket(-2*(x+y*spenso::dot(-(p+q),k)))*f({slot})*spenso::g({slot},{slot})"
            ))
        );
        assert_ne!(collected, source);
        assert_eq!(collect_nested_numeric_content(&collected), collected);
        // Changed arguments keep their places among the unchanged ones.
        assert_eq!(
            collect_nested_numeric_content(&test_atom("f(a,-2*x-2*y,b,3*x+3*z,c)")),
            test_atom("f(a,-2*(x+y),b,3*(x+z),c)")
        );
    }

    #[test]
    fn canonical_grouping_keeps_open_symbolic_adjoint_dimensions_as_slot_identities() {
        // Scalar normalization may pull numerical content out of sums, but must leave the
        // native adjoint dimension `Nc^2 - 1` of each open slot unchanged: rewriting it to
        // `-(1 - Nc^2)` would detach the expression from its tensor interface.
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        let projector =
            test_atom("spenso::g(spenso::coad(spenso::Nc^2-1,a),spenso::coad(spenso::Nc^2-1,b))");
        let run = Run::default().threads(1);
        let grouped = Process::new(["scalar_0", "scalar_0"], ["scalar_0", "scalar_0"])
            .amplitude(Loops::total(0..=0))
            .with_restrict(Restrict::new().only_vertices(["V_3_SCALAR_000"]))
            .with_topology(TopologyRules::default().with_self_loops(false))
            .generate(Arc::clone(&model), &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_projector(projector.clone()),
                &run,
            )
            .unwrap()
            .group(
                &Grouping::UpToScalar(GraphGroupingOptions {
                    number_of_numerical_samples: 0,
                    ..exact_options()
                }),
                &run,
            )
            .unwrap();
        assert!(grouped.report().completed);
        assert!(!grouped.diagrams().is_empty());
        for diagram in grouped.diagrams() {
            assert_eq!(diagram.projector().expression(), &projector);
        }
    }

    #[test]
    fn topology_uses_internal_mass_and_spin_but_exact_external_species() {
        let model = Arc::new(model());
        let diagrams = vec![
            diagram(&model, "g0", "1", 25, 25),
            diagram(&model, "g1", "1", 35, 25),
            diagram(&model, "g2", "1", 45, 25),
            diagram(&model, "g3", "1", 25, 35),
        ];
        let grouped = group_diagrams(
            diagrams
                .clone()
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(
            grouped
                .groups
                .iter()
                .map(|group| {
                    group
                        .members
                        .iter()
                        .map(|member| member.source_diagram)
                        .collect()
                })
                .collect::<Vec<Vec<_>>>(),
            vec![vec![0, 1], vec![2], vec![3]]
        );

        let exact_species = GraphGroupingOptions {
            differentiate_particle_masses_only: false,
            ..exact_options()
        };
        let grouped = group_diagrams(
            diagrams.into_iter().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::Identical(exact_species),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 4);
    }

    /// Two bubbles in series, A-B and B-C, sewn by two beam carriers from C to A, or
    /// from A to C if `reverse`. The A-B lines are an M and an N scalar, the B-C lines
    /// two M scalars; `flip_internal` reverses every internal line. The cut crosses the
    /// A-B lines if `cut_at_a` and the B-C lines otherwise, with the carriers' target
    /// on the left.
    fn serial_bubbles(
        model: &Arc<Model>,
        reverse: bool,
        flip_internal: bool,
        cut_at_a: bool,
        numerator: Atom,
    ) -> FeynmanDiagram {
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "serial-bubbles");
        let mut vertex = |name: &str| {
            builder.add_vertex(DiagramVertex {
                name: name.to_owned(),
                interaction: None,
                numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
            })
        };
        let (a, b, c) = (vertex("A"), vertex("B"), vertex("C"));
        let (source, target) = if reverse { (a, c) } else { (c, a) };
        for connection in 0..2 {
            let mut carrier = DiagramEdge::new(particle(model, 21), false);
            carrier.external = Some(ExternalLeg {
                name: format!("incoming{connection}"),
                index: connection,
                state: ExternalState::Incoming,
                connection,
            });
            builder.add_edge(source, target, carrier).unwrap();
        }
        for (from, to, pdgs) in [(a, b, [25, 45]), (b, c, [25, 25])] {
            let (from, to) = if flip_internal {
                (to, from)
            } else {
                (from, to)
            };
            for pdg in pdgs {
                builder
                    .add_edge(from, to, DiagramEdge::new(particle(model, pdg), false))
                    .unwrap();
            }
        }
        let diagram = builder.build().unwrap();
        let loops = [(a, b), (b, c)].map(|(from, to)| {
            let (from, to) = if flip_internal {
                (to, from)
            } else {
                (from, to)
            };
            diagram
                .edges()
                .find(|(_, endpoints, edge)| {
                    edge.external.is_none()
                        && edge.particle == particle(model, 25)
                        && endpoints.source == Some(from)
                        && endpoints.target == Some(to)
                })
                .unwrap()
                .0
        });
        let left_vertices = if cut_at_a == reverse {
            [target, b].to_vec()
        } else {
            [target].to_vec()
        };
        let (left, right) = diagram.half_edges().partition(|half_edge| {
            let vertex = diagram
                .underlying()
                .node_id(diagram.half_edge_id(*half_edge).unwrap());
            left_vertices.contains(&VertexId(vertex.0))
        });
        diagram
            .with_loop_momentum_edges(&loops)
            .unwrap()
            .with_cut_partitions(vec![(left, right)])
            .unwrap()
            .with_numerator(SymbolicTensor::infer(numerator).unwrap())
            .unwrap()
            .with_overall_factor(Atom::one())
    }

    /// The groups of `sources`, as (members, number of cuts) each.
    fn group_shapes(
        model: &Arc<Model>,
        sources: Vec<FeynmanDiagram>,
        grouping: &Grouping,
        symmetrize_left_right: bool,
    ) -> Vec<(usize, usize)> {
        let grouped = group_diagrams(
            sources.into_iter().map(DiagramPair::Shared).collect(),
            model,
            grouping,
            symmetrize_left_right,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        grouped
            .groups
            .iter()
            .map(|group| {
                (
                    group.members.len(),
                    grouped.diagrams[group.master].cuts().len(),
                )
            })
            .collect()
    }

    /// Two lines from the vertex 0 to the vertex 3 of a beam, through the vertex 1 and through the
    /// vertex 2, with a phi between 1 and 2. `hp` runs through the vertex `of_hp` and `hm` through
    /// the other one. The cut has the vertex 0 and the vertex `near` on one side. The numerator is
    /// `k.p` with the momentum k of the first line of `hp`, a loop momentum, and the one of the beam.
    fn sewn_ladder(model: &Arc<Model>, of_hp: usize, near: usize) -> FeynmanDiagram {
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "sewn-ladder");
        let vertices = [0, 1, 2, 3].map(|index| {
            builder.add_vertex(DiagramVertex {
                name: format!("v{index}"),
                interaction: None,
                numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
            })
        });
        let mut beam = DiagramEdge::new(particle(model, 21), false);
        beam.external = Some(leg("incoming", 0, ExternalState::Incoming, 0));
        let beam = builder.add_edge(vertices[0], vertices[3], beam).unwrap();
        let mut first_of_hp = None;
        for middle in [1, 2] {
            let pdg = if middle == of_hp { 37 } else { -37 };
            for (from, to) in [(0, middle), (middle, 3)] {
                let line = inner_line(model, pdg);
                let edge = builder
                    .add_edge(vertices[from], vertices[to], line)
                    .unwrap();
                if (from, pdg) == (0, 37) {
                    first_of_hp = Some(edge);
                }
            }
        }
        let first_of_hp = first_of_hp.unwrap();
        let (of_hm, scalar) = (vertices[3 - of_hp], inner_line(model, 25));
        let between = builder.add_edge(of_hm, vertices[of_hp], scalar).unwrap();
        let diagram = builder.build().unwrap();
        let (right, left) = diagram.half_edges().partition(|half_edge| {
            let node = diagram
                .underlying()
                .node_id(diagram.half_edge_id(*half_edge).unwrap());
            [vertices[0], vertices[near]].contains(&VertexId(node.0))
        });
        let mu = Minkowski {}
            .new_rep(4)
            .to_symbolic([feynkit_graph::symbols::vertex_index().call((0, 9))]);
        let momentum = |edge: EdgeId| {
            FunctionBuilder::new(kinematics_symbols::momentum())
                .add_arg(edge.0 as i64)
                .add_arg(mu.clone())
                .finish()
        };
        diagram
            .with_loop_momentum_edges(&[first_of_hp, between])
            .unwrap()
            .with_cut_partitions(vec![(left, right)])
            .unwrap()
            .with_numerator(SymbolicTensor::infer(momentum(first_of_hp) * momentum(beam)).unwrap())
            .unwrap()
            .with_overall_factor(Atom::one())
    }

    /// Both diagrams route the same propagators. The first two are cut through different ones, the
    /// second line of `hp` with the first of `hm` against the first of `hp` with the second of
    /// `hm`. The other two are one graph with the vertices 1 and 2 exchanged.
    #[test]
    fn a_cut_follows_the_denominators_of_its_lines() {
        let model = model_with_charged_lines(
            ["N"; 3],
            [Some("P^2-M^2"), Some("P^2-M^2+1𝑖*M*N"), Some("P^2-M^2")],
        );
        let sampled = GraphGroupingOptions {
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        for options in [sampled, exact_options()] {
            let grouping = Grouping::UpToScalar(options);
            for symmetrize_left_right in [false, true] {
                let shapes = |other: (usize, usize)| {
                    let diagrams = [(1, 1), other].map(|(hp, near)| sewn_ladder(&model, hp, near));
                    group_shapes(&model, diagrams.into(), &grouping, symmetrize_left_right)
                };
                assert_eq!(shapes((2, 1)), [(1, 1), (1, 1)], "{symmetrize_left_right}");
                assert_eq!(shapes((2, 2)), [(2, 1)], "{symmetrize_left_right}");
            }
        }
    }

    #[test]
    fn numerator_matches_require_the_same_physical_cut_inventory() {
        let model = Arc::new(model());
        // Identical propagators, but cut filtering left the first diagram only the A-B cut
        // and the second only the B-C cut. Between the thresholds 2M and M+N only the second
        // contributes, so neither a cancellation nor a doubled union of both cuts is the sum
        // of the two. Scalar rescaling certifies the same ratios.
        let mut shapes = Vec::new();
        for grouping in [
            Grouping::UpToSign(exact_options()),
            Grouping::UpToScalar(exact_options()),
        ] {
            for symmetrize_left_right in [false, true] {
                for sign in [1, -1] {
                    shapes.push(group_shapes(
                        &model,
                        vec![
                            serial_bubbles(&model, false, false, true, Atom::one()),
                            serial_bubbles(&model, false, false, false, Atom::num(sign)),
                        ],
                        &grouping,
                        symmetrize_left_right,
                    ));
                }
            }
        }
        assert!(
            shapes.iter().all(|shape| *shape == [(1, 1), (1, 1)]),
            "{shapes:?}"
        );
        // The same cut in both still groups, and opposite signs still cancel.
        let same_cut = |sign| {
            group_shapes(
                &model,
                vec![
                    serial_bubbles(&model, false, false, true, Atom::one()),
                    serial_bubbles(&model, false, false, true, Atom::num(sign)),
                ],
                &Grouping::UpToSign(exact_options()),
                true,
            )
        };
        assert_eq!((same_cut(1), same_cut(-1)), ([(2, 1)].to_vec(), Vec::new()));
    }

    #[test]
    fn numerator_matches_require_the_same_threshold_records() {
        // The same physical cut in both diagrams; only the first records it as a topology
        // threshold candidate as well.
        let model = Arc::new(model());
        let with_threshold = |diagram: FeynmanDiagram| {
            let cut = diagram.cuts()[0].clone();
            diagram
                .with_topology_threshold_partitions(vec![(
                    cut.left.half_edges,
                    cut.right.half_edges,
                )])
                .unwrap()
        };
        let plain = || serial_bubbles(&model, false, false, true, Atom::one());
        let grouping = Grouping::UpToSign(exact_options());
        assert_eq!(
            group_shapes(
                &model,
                vec![with_threshold(plain()), plain()],
                &grouping,
                false
            ),
            [(1, 1), (1, 1)]
        );
        assert_eq!(
            group_shapes(
                &model,
                vec![with_threshold(plain()), with_threshold(plain())],
                &grouping,
                false
            ),
            [(2, 1)]
        );
    }

    /// Two vertices sewn by one carrier from A to B, joined by one closed loop of each of
    /// `loops`: a line of that particle from A to B and one from B to A. Numerator one,
    /// the cut through every loop line with B on the left.
    fn closed_loops_bubble(model: &Arc<Model>, loops: &[i64]) -> FeynmanDiagram {
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "closed-loops");
        let mut vertex = |name: &str| {
            builder.add_vertex(DiagramVertex {
                name: name.to_owned(),
                interaction: None,
                numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
            })
        };
        let (a, b) = (vertex("A"), vertex("B"));
        let mut carrier = DiagramEdge::new(particle(model, 21), false);
        carrier.external = Some(ExternalLeg {
            name: "incoming".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        builder.add_edge(a, b, carrier).unwrap();
        for pdg in loops {
            let directed = !model.particle_is_self_conjugate(particle(model, *pdg));
            for (from, to) in [(a, b), (b, a)] {
                builder
                    .add_edge(from, to, DiagramEdge::new(particle(model, *pdg), directed))
                    .unwrap();
            }
        }
        let diagram = builder.build().unwrap();
        let (left, right) = diagram.half_edges().partition(|half_edge| {
            diagram
                .underlying()
                .node_id(diagram.half_edge_id(*half_edge).unwrap())
                .0
                == b.0
        });
        let mut internal = diagram
            .edges()
            .filter(|(_, _, edge)| edge.external.is_none())
            .map(|(edge, _, _)| edge)
            .collect::<Vec<_>>();
        internal.pop();
        diagram
            .with_cut_partitions(vec![(left, right)])
            .unwrap()
            .with_loop_momentum_edges(&internal)
            .unwrap()
            .with_numerator(SymbolicTensor::infer(Atom::one()).unwrap())
            .unwrap()
            .with_overall_factor(Atom::one())
    }

    /// `diagram` with every line of particle `from` carrying `to` instead.
    fn with_particle(
        model: &Model,
        diagram: &FeynmanDiagram,
        from: i64,
        to: i64,
    ) -> FeynmanDiagram {
        diagram
            .map_data(
                |_, vertex| vertex.clone(),
                |_, _, edge| {
                    let mut edge = edge.clone();
                    if edge.particle == particle(model, from) {
                        edge.particle = particle(model, to);
                    }
                    edge
                },
            )
            .unwrap()
    }

    #[test]
    fn numerator_matches_require_the_same_final_state_particles() {
        // phi and chi have the same mass and spin, so under the mass/spin grouping class the
        // topology and numerator of the two closed loops agree; only the particles crossing
        // the cut tell them apart, and observables and selectors see the particle.
        let model = Arc::new(model());
        let sources = vec![
            closed_loops_bubble(&model, &[25]),
            closed_loops_bubble(&model, &[35]),
        ];
        let mut shapes = Vec::new();
        for differentiate_particle_masses_only in [false, true] {
            let options = GraphGroupingOptions {
                differentiate_particle_masses_only,
                ..exact_options()
            };
            for symmetrize_left_right in [false, true] {
                shapes.push(group_shapes(
                    &model,
                    sources.clone(),
                    &Grouping::Identical(options.clone()),
                    symmetrize_left_right,
                ));
            }
        }
        assert!(
            shapes.iter().all(|shape| *shape == [(1, 1), (1, 1)]),
            "{shapes:?}"
        );
    }

    /// The groups of `master` with `member`, whose numerator is one or minus one, in sign
    /// and in scalar mode.
    fn charge_exchange_shapes(
        model: &Arc<Model>,
        master: &FeynmanDiagram,
        member: &FeynmanDiagram,
    ) -> Vec<Vec<(usize, usize)>> {
        let options = GraphGroupingOptions {
            differentiate_particle_masses_only: true,
            ..exact_options()
        };
        let mut shapes = Vec::new();
        for grouping in [
            Grouping::UpToSign(options.clone()),
            Grouping::UpToScalar(options),
        ] {
            for sign in [1, -1] {
                let member = member
                    .clone()
                    .with_numerator(SymbolicTensor::infer(Atom::num(sign)).unwrap())
                    .unwrap();
                shapes.push(group_shapes(
                    model,
                    vec![master.clone(), member],
                    &grouping,
                    false,
                ));
            }
        }
        shapes
    }

    #[test]
    fn charge_blind_cut_labels_are_grouped_as_on_main() {
        // Known behaviour (#351). The member's closed loops are reversed: at the same lines,
        // it puts the antiparticle where the representative puts the particle. The final
        // states agree only up to these exchanges, which the agreement check accepts as main
        // does, in every mode and for both weight signs: equal weights give one group with
        // the representative's labels, opposite weights cancel. An observable that the
        // relabeling changes can therefore differ.
        let model = Arc::new(model());
        let master = closed_loops_bubble(&model, &[37]);
        let reversed = with_particle(&model, &master, 37, -37);
        master.validate().unwrap();
        reversed.validate().unwrap();
        // With two charged loops, reversing only the second keeps an observable that is even
        // under a global charge conjugation, such as the product of the two charge
        // asymmetries, from being the same for the two diagrams.
        let two_loops = closed_loops_bubble(&model, &[37, 38]);
        let one_reversed = with_particle(&model, &two_loops, 38, -38);
        two_loops.validate().unwrap();
        one_reversed.validate().unwrap();
        let shapes = [
            charge_exchange_shapes(&model, &master, &reversed),
            charge_exchange_shapes(&model, &two_loops, &one_reversed),
        ];
        let accepted = [[(2, 1)].to_vec(), Vec::new(), [(2, 1)].to_vec(), Vec::new()].to_vec();
        assert_eq!(shapes, [accepted.clone(), accepted]);
    }

    #[test]
    fn distinct_cut_inventories_keep_their_own_groups() {
        // Bookkeeping only: both diagrams have numerator one and identical propagators, but
        // each keeps a cut through a different single line. The group weight multiplies every
        // cut of the representative, so one group would carry both cuts with weight two.
        // Production cut filtering discards one-line cuts; the physics witness is the
        // two-particle cut pair of `numerator_matches_require_the_same_physical_cut_inventory`.
        let model = Arc::new(model());
        let diagrams = [cut_diagram(&model, false), cut_diagram(&model, true)];
        let grouped = group_diagrams(
            diagrams.iter().cloned().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
        assert_eq!(grouped.diagrams.len(), 2);
        for ((source, output), group) in diagrams.iter().zip(&grouped.diagrams).zip(&grouped.groups)
        {
            output.validate().unwrap();
            assert_eq!(group.members.len(), 1);
            assert_eq!(output.cuts(), source.cuts());
        }
    }

    #[test]
    fn distinct_spectator_inventories_keep_their_own_groups() {
        // Selection provenance: a merged selection-only representative would be selected by
        // a spectator cut that one of its sources never had.
        let model = Arc::new(model());
        let diagrams = [spectator_diagram(&model, 1), spectator_diagram(&model, 2)];
        assert_ne!(diagrams[0].spectator_cuts(), diagrams[1].spectator_cuts());
        let grouped = group_diagrams(
            diagrams.iter().cloned().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
        for ((source, output), group) in diagrams.iter().zip(&grouped.diagrams).zip(&grouped.groups)
        {
            output.validate().unwrap();
            assert!(output.is_selection_only());
            assert_eq!(group.members.len(), 1);
            assert_eq!(output.spectator_cuts(), source.spectator_cuts());
        }
    }

    #[test]
    fn spectator_cuts_transport_through_permuted_ids_and_the_global_swap() {
        let model = Arc::new(model());
        // (member uses permuted IDs, member is globally swapped, symmetrize).
        for (permuted_ids, global_left_right_swap, symmetrize) in
            [(true, false, false), (true, true, true)]
        {
            let master = spectator_partitioned_diagram(&model, "master", false, false);
            let member = spectator_partitioned_diagram(
                &model,
                "member",
                permuted_ids,
                global_left_right_swap,
            );
            let expected = master.spectator_cuts().to_vec();
            let grouped = group_diagrams(
                vec![master, member]
                    .into_iter()
                    .map(DiagramPair::Shared)
                    .collect(),
                &model,
                &Grouping::Identical(exact_options()),
                symmetrize,
                &Run::default(),
                false,
                DiagramLabels::default(),
            )
            .unwrap();

            assert_eq!(grouped.groups.len(), 1);
            assert_eq!(grouped.groups[0].members.len(), 2);
            let master = &grouped.diagrams[0];
            master.validate().unwrap();
            // The member's record, crossing the parallel edges and naming the same
            // connection on both sides, lands exactly on the master's.
            assert_eq!(
                master.spectator_cuts(),
                expected,
                "swap {global_left_right_swap}: the transported record must coincide"
            );
            assert_eq!(master.spectator_cuts()[0].cut.len(), 2);
            assert_eq!(master.spectator_cuts()[0].left_spectators, [0]);
            assert_eq!(master.spectator_cuts()[0].right_spectators, [0]);
        }
    }

    #[test]
    fn grouped_partitions_are_remapped_from_permuted_member_ids() {
        let model = Arc::new(model());
        let master = partitioned_diagram(&model, "master", false, false);
        let member = partitioned_diagram(&model, "member", true, false);
        assert_ne!(
            master.cuts()[0].left.half_edges,
            member.cuts()[0].left.half_edges,
            "the regression requires different stable half-edge frames"
        );
        let expected_cuts = master.cuts().to_vec();
        let expected_candidates = master.topology_threshold_candidates().to_vec();

        let grouped = group_diagrams(
            vec![master, member]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();

        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members.len(), 2);
        assert_eq!(grouped.diagrams[0].cuts(), expected_cuts);
        assert_eq!(
            grouped.diagrams[0].topology_threshold_candidates(),
            expected_candidates
        );
        grouped.diagrams[0].validate().unwrap();
    }

    #[test]
    fn grouped_partitions_preserve_source_side_across_global_left_right_swap() {
        let model = Arc::new(model());
        let master = partitioned_diagram(&model, "master", false, false);
        let member = partitioned_diagram(&model, "member", true, true);
        let expected_cuts = master.cuts().to_vec();
        let expected_candidates = master.topology_threshold_candidates().to_vec();

        let grouped = group_diagrams(
            vec![master, member]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            true,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();

        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members.len(), 2);
        assert_eq!(grouped.diagrams[0].cuts(), expected_cuts);
        assert_eq!(
            grouped.diagrams[0].topology_threshold_candidates(),
            expected_candidates,
            "the globally swapped member must not add an opposite-shift candidate"
        );
        grouped.diagrams[0].validate().unwrap();
    }

    #[test]
    fn only_one_global_left_right_swap_is_in_the_grouping_orbit() {
        let model = Arc::new(model());
        let identity = left_right_diagram(&model, LeftRightAttachment::Identity);
        let global = left_right_diagram(&model, LeftRightAttachment::GlobalSwap);
        let partial = left_right_diagram(&model, LeftRightAttachment::PartialSwap);

        let grouped = group_diagrams(
            vec![identity.clone(), global]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            true,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.groups[0].members.len(), 2);

        let grouped = group_diagrams(
            vec![identity, partial]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::Identical(exact_options()),
            true,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 2);
    }

    #[test]
    fn removes_only_proven_zero_numerators_and_preserves_source_indices() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![
                diagram(&model, "g0", "x-x", 25, 25),
                diagram(&model, "g1", "1", 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 1);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(grouped.groups[0].members[0].diagram, 0);
        assert_eq!(grouped.groups[0].members[0].source_diagram, 1);
        assert_eq!(grouped.diagrams[0].name(), Some("g1"));
    }

    #[test]
    fn cancelling_weighted_groups_preserve_surviving_source_identity() {
        let model = Arc::new(model());
        let survivor = diagram(&model, "survivor", "(x+y)^7", 45, 25);
        let numerator = survivor.numerator().unwrap().clone();
        let grouped = group_diagrams(
            vec![
                diagram(&model, "half", "x+y", 25, 25).with_overall_factor(Atom::num((1, 2))),
                diagram(&model, "minus_quarter", "2*x+2*y", 25, 25)
                    .with_overall_factor(Atom::num((-1, 4))),
                survivor,
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::UpToScalar(exact_options()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(grouped.groups.len(), 1);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(grouped.diagrams[0].name(), Some("survivor"));
        assert_eq!(grouped.diagrams[0].numerator().unwrap(), &numerator);
        assert_eq!(grouped.groups[0].master, 0);
        assert_eq!(grouped.groups[0].members[0].diagram, 0);
        assert_eq!(grouped.groups[0].members[0].source_diagram, 2);
    }

    #[test]
    fn grouped_scalar_weights_cancel_after_rational_rescaling() {
        let model = Arc::new(model());
        // The independently checked FullSM two-loop GL51--56 scalar class.
        // Its normalization vanishes only after combining rational weights.
        let ratio = test_atom(
            "(-5/3*UFO::cw^(-1)*UFO::sw+UFO::cw*UFO::sw^(-1))^(-1)*1/3*UFO::cw*UFO::sw^(-1)
            +(-5/3*UFO::cw^(-1)*UFO::sw+UFO::cw*UFO::sw^(-1))^(-1)*1/3*UFO::cw^(-1)*UFO::sw",
        );
        let opposite = test_atom(
            "(-5/3*UFO::cw^(-1)*UFO::sw+UFO::cw*UFO::sw^(-1))^(-1)*-1*UFO::cw*UFO::sw^(-1)
            +(-5/3*UFO::cw^(-1)*UFO::sw+UFO::cw*UFO::sw^(-1))^(-1)*1/3*UFO::cw^(-1)*UFO::sw",
        );
        let cancelling_classes = [
            vec![
                Atom::one(),
                ratio.clone(),
                ratio.clone(),
                ratio,
                opposite.clone(),
                opposite,
            ],
            // The charged-ghost/G0 tadpole normalization in the same model.
            vec![Atom::one(), test_atom("-(1/2)^(1/2)*2^(1/2)")],
        ];
        for (weights, scale) in cancelling_classes.iter().flat_map(|weights| {
            [Atom::one(), test_atom("UFO::ee^2/UFO::G^2")]
                .into_iter()
                .map(move |scale| (weights, scale))
        }) {
            for residual in [Atom::Zero, Atom::num((-1, 2))] {
                let diagrams = weights
                    .iter()
                    .chain([&residual])
                    .enumerate()
                    .map(|(index, weight)| {
                        diagram(&model, &format!("g{index}"), "(x+y)^7", 25, 25)
                            .with_overall_factor(weight * &scale)
                    })
                    .collect::<Vec<_>>();
                let grouped = group_diagrams(
                    diagrams.into_iter().map(DiagramPair::Shared).collect(),
                    &model,
                    &Grouping::UpToScalar(exact_options()),
                    false,
                    &Run::default(),
                    false,
                    DiagramLabels::default(),
                )
                .unwrap();
                if residual.is_zero() {
                    assert!(grouped.diagrams.is_empty());
                    assert!(grouped.groups.is_empty());
                } else {
                    assert_eq!(grouped.diagrams.len(), 1);
                    assert_eq!(
                        grouped.diagrams[0].numerator().unwrap().expression(),
                        &test_atom("(x+y)^7")
                    );
                    assert!(
                        expressions::evaluate_overall_factor(
                            grouped.diagrams[0].overall_factor().as_view()
                        )
                        .check_equal_with(
                            &residual * &scale,
                            &symbolica::atom::ZeroTestSettings::default()
                                .finite_field_samples(0)
                                .numerical_samples(0)
                                .exact_fallback(true),
                        )
                        .is_true()
                    );
                }
            }
        }
    }

    #[test]
    fn completed_samples_can_certify_a_factorized_scalar_zero() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![
                diagram(&model, "zero", "(M+N)^2-M^2-2*M*N-N^2", 25, 25),
                diagram(&model, "survivor", "(M+N)^7", 45, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::UpToScalar(GraphGroupingOptions {
                check_canonical_numerator: false,
                number_of_numerical_samples: 2,
                ..GraphGroupingOptions::default()
            }),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 1);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(grouped.diagrams[0].name(), Some("survivor"));
        assert_eq!(
            grouped.diagrams[0].numerator().unwrap().expression(),
            &test_atom("(M+N)^7")
        );
        assert_eq!(grouped.groups[0].members[0].source_diagram, 1);
    }

    #[test]
    fn unproved_distributive_zero_numerators_remain_factorized_and_retained() {
        let model = Arc::new(model());
        let input = diagram(&model, "unproved-zero", "(x+y)^2-x^2-2*x*y-y^2", 25, 25);
        let numerator = input.numerator().unwrap().clone();
        assert!(!numerator.is_zero());
        let grouped = group_diagrams(
            vec![input].into_iter().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 0);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(grouped.diagrams[0].numerator().unwrap(), &numerator);
        assert_eq!(grouped.groups[0].members[0].source_diagram, 0);
    }

    #[test]
    fn zero_projectors_are_removed_before_grouping() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![diagram_with_projector(&model, "zero", "1", "0", 25, 25)]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();

        assert_eq!(grouped.zero_numerator_count, 1);
        assert!(grouped.diagrams.is_empty());
        assert!(grouped.groups.is_empty());
    }

    #[test]
    fn coupling_definitions_are_applied_before_zero_detection() {
        let model = Arc::new(model());
        let grouped = group_diagrams(
            vec![diagram(&model, "coupling-zero", "UFO::GC-1", 25, 25)]
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();

        assert_eq!(grouped.zero_numerator_count, 1);
        assert!(grouped.diagrams.is_empty());
    }

    #[test]
    fn zero_detection_reduces_color_and_preserves_factorized_survivors() {
        let model = Arc::new(model());
        let [a, b, c, d, e] =
            [1, 2, 3, 4, 5].map(|index| ColorAdjoint {}.new_rep(8).to_symbolic([Atom::num(index)]));
        let bubble = idenso::color_f!(&a, &b, &c) * idenso::color_f!(&a, &b, &d);
        let zero = &bubble * idenso::color_f!(&c, &d, &e);
        assert!(!zero.is_zero());
        let spectator = test_atom("(x+y)^30");
        let inputs = vec![
            diagram_with_atoms(&model, "color-zero", zero * &spectator, Atom::one(), 25, 25),
            diagram_with_atoms(&model, "nonzero", bubble * &spectator, Atom::one(), 25, 25),
            diagram(&model, "unproved", "(x+y)^2-x^2-2*x*y-y^2", 25, 25),
        ];
        let expected = inputs[1..]
            .iter()
            .map(|diagram| diagram.numerator().unwrap().clone())
            .collect::<Vec<_>>();
        let unfiltered = group_diagrams(
            inputs
                .clone()
                .into_iter()
                .map(DiagramPair::Shared)
                .collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(unfiltered.zero_numerator_count, 0);
        assert_eq!(unfiltered.diagrams.len(), inputs.len());
        for (original, retained) in inputs.iter().zip(&unfiltered.diagrams) {
            assert_eq!(original.to_json().unwrap(), retained.to_json().unwrap());
        }
        let grouped = group_diagrams(
            inputs.into_iter().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 1);
        assert_eq!(
            grouped
                .diagrams
                .iter()
                .map(|diagram| diagram.numerator().unwrap().clone())
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(
            grouped
                .groups
                .iter()
                .map(|group| group.members[0].source_diagram)
                .collect::<Vec<_>>(),
            vec![1, 2]
        );
    }

    #[test]
    fn zero_detection_closes_wildcard_colour_metrics() {
        let model = Arc::new(model());
        let slot = ColorAdjoint {}
            .new_rep(8)
            .to_symbolic([Atom::var(symbol!("feynkit_grouping_test::colour_trace_"))]);
        let metric = ETS.metric(&slot, &slot);
        let zero = &metric - 8;
        assert!(!zero.is_zero());
        let lorentz = Minkowski {}.new_rep(4);
        let spectator = ETS.metric(
            lorentz.to_symbolic([Atom::num(17)]),
            lorentz.to_symbolic([Atom::num(18)]),
        );
        let grouped = group_diagrams(
            [
                diagram_with_atoms(&model, "scalar-zero", zero.clone(), Atom::one(), 25, 25),
                diagram_with_atoms(&model, "tensor-zero", zero, spectator.clone(), 25, 25),
                diagram_with_atoms(&model, "nonzero", metric - 7, spectator, 25, 25),
            ]
            .into_iter()
            .map(DiagramPair::Shared)
            .collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 2);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(grouped.diagrams[0].name(), Some("nonzero"));
    }

    #[test]
    fn zero_detection_combines_reduced_color_coefficients_and_tensor_powers() {
        let model = Arc::new(model());
        let [a, b, c, d] =
            [1, 2, 3, 4].map(|index| ColorAdjoint {}.new_rep(8).to_symbolic([Atom::num(index)]));
        let bubble = idenso::color_f!(&a, &b, &c) * idenso::color_f!(&a, &b, &d);
        let metric = function!(spenso::network::library::symbolic::ETS.metric, &c, &d);
        let lorentz = Minkowski {}.new_rep(4);
        let lorentz_metric = function!(
            spenso::network::library::symbolic::ETS.metric,
            lorentz.to_symbolic([Atom::num(1)]),
            lorentz.to_symbolic([Atom::num(2)])
        );
        let spectator = test_atom("(x+y)^30") * &lorentz_metric;
        // These zeros need actual color identities, beyond odd graph symmetries.
        // Different Lorentz coefficients of one color structure must combine
        // after reduction, while repeated color tensors must not be skipped.
        let mixed = &bubble * &spectator - Atom::num(3) * &metric * &spectator;
        // The coefficient sum and its individual terms receive different
        // aliases. Recollection must still expose their cancellation when the
        // definitions are resolved after the color rewrite.
        let other = test_atom("(u+v)^30") * lorentz_metric;
        let aliased =
            &bubble / Atom::num(3) * (&spectator + &other) - &metric * &spectator - &metric * other;
        let power = idenso::color_f!(&a, &b, &c).pow(Atom::num(2)) - Atom::num(24);
        let nonzero = &bubble * &spectator - Atom::num(2) * &metric * &spectator;
        let inputs = vec![
            diagram_with_atoms(&model, "mixed-zero", mixed, Atom::one(), 25, 25),
            diagram_with_atoms(&model, "power-zero", power, Atom::one(), 25, 25),
            diagram_with_atoms(&model, "alias-zero", aliased, Atom::one(), 25, 25),
            diagram_with_atoms(&model, "nonzero", nonzero.clone(), Atom::one(), 25, 25),
        ];
        let grouped = group_diagrams(
            inputs.into_iter().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.zero_numerator_count, 3);
        assert_eq!(grouped.diagrams.len(), 1);
        assert_eq!(
            grouped.diagrams[0].numerator().unwrap().expression(),
            &nonzero
        );
        assert_eq!(grouped.groups[0].members[0].source_diagram, 3);
    }

    #[test]
    fn zero_detection_does_not_depend_on_index_labels() {
        let model = Arc::new(model());
        // Index payloads are cooked to symbols in the order a process first
        // meets them; for generated half-edge labels that order changes from
        // process to process. Relabelling the dummies of a color zero must not
        // change its proof, also beside an indexed momentum spectator. Each
        // copy uses fresh labels, cooked in its own term order.
        let numerator = |labels: [i64; 6]| {
            let index = |label: i64| function!(symbol!("feynkit_grouping_test::label"), label);
            let [a, b, c, d, e] = [0, 1, 2, 3, 4].map(|position| {
                ColorAdjoint {}
                    .new_rep(8)
                    .to_symbolic([index(labels[position])])
            });
            let lorentz = Minkowski {}.new_rep(4).to_symbolic([index(labels[5])]);
            let momentum = |edge: i64| {
                FunctionBuilder::new(kinematics_symbols::momentum())
                    .add_arg(edge)
                    .add_arg(&lorentz)
                    .finish()
            };
            idenso::color_f!(&a, &b, &c)
                * idenso::color_f!(&a, &b, &d)
                * idenso::color_f!(&c, &d, &e)
                * momentum(0)
                * momentum(2)
        };
        let inputs = (0..6)
            .flat_map(|shift| [(shift, false), (shift, true)])
            .map(|(shift, reversed)| {
                // Rotations and reflections of one label order.
                let offset = 1000 + 10 * (2 * shift + i64::from(reversed));
                let labels = [0, 1, 2, 3, 4, 5].map(|position| {
                    let position = (position + shift) % 6;
                    offset + if reversed { 5 - position } else { position }
                });
                diagram_with_atoms(
                    &model,
                    &format!("relabelled-{shift}-{reversed}"),
                    numerator(labels),
                    Atom::one(),
                    25,
                    25,
                )
            })
            .collect::<Vec<_>>();
        let grouped = group_diagrams(
            inputs.into_iter().map(DiagramPair::Shared).collect(),
            &model,
            &Grouping::None,
            false,
            &Run::default(),
            true,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(
            grouped
                .diagrams
                .iter()
                .map(|diagram| diagram.name().unwrap())
                .collect::<Vec<_>>(),
            Vec::<&str>::new()
        );
        assert_eq!(grouped.zero_numerator_count, 12);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn parallel_zero_detection_preserves_input_order_and_progress() {
        let model = Arc::new(model());
        let inputs = (0..32)
            .map(|index| {
                diagram(
                    &model,
                    &format!("g{index}"),
                    if index % 3 == 0 { "0" } else { "(x+y)^30" },
                    25,
                    25,
                )
            })
            .collect::<Vec<_>>();
        let expected_sources = (0..32).filter(|index| index % 3 != 0).collect::<Vec<_>>();
        for threads in [1, 4] {
            let updates = Arc::new(Mutex::new(Vec::new()));
            let captured = updates.clone();
            let options = Run::default().progress(move |snapshot| {
                captured.lock().unwrap().push(snapshot);
                crate::GenerationControl::Continue
            });
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let grouped = pool
                .install(|| {
                    group_diagrams(
                        inputs
                            .clone()
                            .into_iter()
                            .map(DiagramPair::Shared)
                            .collect(),
                        &model,
                        &Grouping::None,
                        false,
                        &options,
                        true,
                        DiagramLabels::default(),
                    )
                })
                .unwrap();
            assert_eq!(grouped.zero_numerator_count, 11);
            assert_eq!(
                grouped
                    .groups
                    .iter()
                    .map(|group| group.members[0].source_diagram)
                    .collect::<Vec<_>>(),
                expected_sources
            );
            for (diagram, &source) in grouped.diagrams.iter().zip(&expected_sources) {
                assert_eq!(diagram.name(), inputs[source].name());
                assert_eq!(
                    diagram.numerator().unwrap(),
                    inputs[source].numerator().unwrap()
                );
            }
            assert_eq!(
                updates
                    .lock()
                    .unwrap()
                    .iter()
                    .map(|progress| (
                        progress.stage,
                        usize::try_from(&progress.completed).unwrap(),
                        progress.total.as_ref().map(|n| usize::try_from(n).unwrap())
                    ))
                    .collect::<Vec<_>>(),
                (0..=32)
                    .map(|count| (crate::Stage::ZeroColor, count, Some(32)))
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn neutral_vector_forward_numerator_groups_chiral_vertices() {
        let mut model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        model.simplify_zero_values().unwrap();
        let model = Arc::new(model);
        let process = Process::new([23_i64], [1_i64, -1]);
        let run = Run::default().threads(1);
        let generate = |grouping: Grouping| {
            process
                .clone()
                .cross_section(crate::Loops::forward(1..=1))
                .with_topology(crate::TopologyRules::new().with_max_vertices(2))
                .generate(Arc::clone(&model), &run)
                .unwrap()
                .build(
                    &crate::NumeratorOptions::default().with_naming(crate::Naming::prefix("GL")),
                    &run,
                )
                .unwrap()
                .group(&grouping, &run)
                .unwrap()
        };
        let raw = generate(Grouping::None);
        let grouped = generate(Grouping::UpToScalar(Default::default()));
        assert_eq!(raw.diagrams().len(), 1);
        assert_eq!(grouped.diagrams().len(), 1);
        assert_eq!(
            grouped.diagrams()[0].numerator().unwrap(),
            raw.diagrams()[0].numerator().unwrap()
        );
        assert_eq!(
            grouped.diagrams()[0].projector(),
            raw.diagrams()[0].projector()
        );
        assert_eq!(grouped.diagrams()[0].cuts(), raw.diagrams()[0].cuts());
    }
    #[test]
    #[ignore = "explicit original-pair certificate and production fallback matrix"]
    fn vacuum_group28_original_pair_identity() {
        let mut model = Model::standard_model();
        let card = ParameterCard::from_path(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../assets/models/json/sm/restrict_default.json"
        ))
        .unwrap();
        model.apply_parameter_card(&card).unwrap();
        model.simplify_zero_values().unwrap();
        let model = Arc::new(model);
        let dots = [
            include_str!("../tests/fixtures/vacuum_b2/GL028.dot"),
            include_str!("../tests/fixtures/vacuum_b2/GL034.dot"),
        ];
        // The frozen sources of #209, written once with the current annotated writer after
        // binding their legacy `Q` and `edge` spellings and model identity to this model.
        let diagrams = dots.map(|dot| FeynmanDiagram::from_dot(Arc::clone(&model), dot).unwrap());
        let originals = diagrams.each_ref().map(|diagram| {
            // These frozen sources have unit projectors and prefactors; assert
            // that precondition instead of invoking any extra tensor algebra.
            assert!(diagram.numerator_prefactor().expression().is_one());
            assert!(diagram.projector().expression().is_one());
            let complete = diagram.numerator().unwrap();
            let complete = complete
                .with_checked_expression(model.expand_couplings(complete.expression()))
                .unwrap();
            super::normalize_momentum_routing(diagram, &complete).unwrap()
        });
        // Only color heads are selected: the propagator sums are immutable
        // Lorentz spectators. Reconstruct the source product syntactically.
        let library: GroupingTensorLibrary = hep_lib::hep_lib_atom();
        let functions = Panic::new_lib();
        let parsing = TensorParseSettings {
            shorthand_parsing: ShorthandParsing::expand_schoonschip_only(),
            ..Default::default()
        };
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let sectors = originals.each_ref().map(|source| {
            let mut sectors = source
                .coefficient_list(TensorCollectFilter::Reps([
                    ColorAdjoint {}.into(),
                    ColorFundamental {}.into(),
                    ColorSextet {}.into(),
                ]))
                .unwrap();
            assert_eq!(sectors.len(), 1);
            let (color, lorentz) = sectors.pop().unwrap();
            assert_eq!(
                (color.expression() * lorentz.expression()).collect_factors(),
                source.expression().collect_factors()
            );
            let lowered: Canonicalized<GroupingTensorNetwork> = color
                .into_network(&library, &functions, &parsing, Some(&cooking))
                .unwrap();
            let (mut network, layout) = lowered.into_parts();
            assert_eq!(layout.order(), 0);
            network
                .execute::<Sequential, MinResultRank, _, _, _>(&library, &functions)
                .unwrap();
            let color: Atom = network.result_scalar().unwrap().into();
            (color.together(), lorentz)
        });
        eprintln!(
            "isolated finite SU(3) color factors: {}, {}",
            sectors[0].0, sectors[1].0
        );

        assert_eq!(sectors[0].0, Atom::num(7) / Atom::num(3));
        assert_eq!(sectors[1].0, -Atom::num(2) / Atom::num(3));

        // Verify C^2=-I and C gamma^T C=gamma using exact finite matrix
        // components, with every Lorentz component checked (no momentum point).
        let gamma_key = AGS.gamma_strct::<GroupingIndex>(4);
        let gamma_layout = TensorDataLayout::from_canonicalized(&gamma_key).unwrap();
        let gamma = hep_lib::gamma_data_weyl(gamma_key, 1_i32, 0_i32);
        let component = |row, column, mu| {
            let indices = gamma_layout
                .logical_expanded_to_storage_expanded(&[row, column, mu])
                .unwrap();
            let value = gamma.canonical().smart_get(&indices).unwrap();
            Atom::num(value.re) + Atom::i() * Atom::num(value.im)
        };
        let charge = |row, column| {
            CHARGE_CONJUGATION_WEYL_COMPONENTS
                .iter()
                .find_map(|(indices, sign)| (*indices == [row, column]).then_some(Atom::num(*sign)))
                .unwrap_or(Atom::Zero)
        };
        for row in 0..4 {
            for column in 0..4 {
                assert_eq!(charge(row, column), -charge(column, row));
                let square = Atom::sum((0..4).map(|a| charge(row, a) * charge(a, column)));
                assert_eq!(
                    square,
                    if row == column {
                        -Atom::one()
                    } else {
                        Atom::Zero
                    }
                );
                for mu in 0..4 {
                    let sandwich = Atom::sum((0..4).flat_map(|a| {
                        (0..4)
                            .map(move |b| charge(row, a) * component(b, a, mu) * charge(b, column))
                    }));
                    assert_eq!(sandwich, component(row, column, mu));
                }
            }
        }
        // Vertices 1,2,3 and edges 3,4,6 form one closed top loop.
        // Applying the same similarity C^-1 A C to every local matrix
        // preserves its trace and never opens a propagator sum.
        let loop_vertices = BTreeSet::from([VertexId(1), VertexId(2), VertexId(3)]);
        let mut spinor_slots = BTreeSet::new();
        let mut loop_vertex_gammas = 0;
        for (id, vertex) in diagrams[0].vertices() {
            if !loop_vertices.contains(&id) {
                continue;
            }
            vertex.numerator.expression().visitor(&mut |part| {
                if let AtomView::Fun(matrix) = part
                    && matrix.get_symbol() == AGS.gamma
                {
                    loop_vertex_gammas += 1;
                    spinor_slots.extend(matrix.iter().take(2).map(|slot| slot.to_owned()));
                }
                true
            });
        }
        assert_eq!(loop_vertex_gammas, 3);
        assert_eq!(spinor_slots.len(), 6);
        let loop_edges = diagrams[0]
            .edges()
            .filter(|(_, _, edge)| model.particle_by_id(edge.particle).unwrap().is_fermion())
            .filter(|(_, endpoints, _)| {
                endpoints.source.is_some_and(|v| loop_vertices.contains(&v))
                    || endpoints.target.is_some_and(|v| loop_vertices.contains(&v))
            })
            .map(|(id, endpoints, _)| {
                assert!(endpoints.source.is_some_and(|v| loop_vertices.contains(&v)));
                assert!(endpoints.target.is_some_and(|v| loop_vertices.contains(&v)));
                id
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(
            loop_edges,
            BTreeSet::from([EdgeId(3), EdgeId(4), EdgeId(6)])
        );
        // Audit the similarity's entire matrix domain: only four-dimensional
        // gammas and identities occur, including all three mass alternatives.
        let mut loop_identities = 0;
        let mut gamma_slot_uses = BTreeMap::<Atom, usize>::new();
        let mut identity_slot_uses = BTreeMap::<Atom, usize>::new();
        sectors[0].1.expression().visitor(&mut |part| {
            if let AtomView::Fun(matrix) = part {
                let args = matrix.iter().collect::<Vec<_>>();
                if args
                    .iter()
                    .any(|arg| spinor_slots.contains(&arg.to_owned()))
                {
                    assert!(spinor_slots.contains(&args[0].to_owned()));
                    assert!(spinor_slots.contains(&args[1].to_owned()));
                    if matrix.get_symbol() == AGS.gamma {
                        for slot in &args[..2] {
                            *gamma_slot_uses.entry(slot.to_owned()).or_default() += 1;
                        }
                        assert_eq!(args.len(), 3);
                        let AtomView::Fun(lorentz_slot) = args[2] else {
                            panic!("gamma Lorentz slot")
                        };
                        assert_eq!(lorentz_slot.iter().next().unwrap(), Atom::num(4).as_view());
                    } else {
                        assert_eq!(matrix.get_symbol(), ETS.metric);
                        assert_eq!(args.len(), 2);
                        loop_identities += 1;
                        for slot in &args[..2] {
                            *identity_slot_uses.entry(slot.to_owned()).or_default() += 1;
                        }
                    }
                }
            }
            true
        });
        assert_eq!(loop_identities, 3);
        for slot in &spinor_slots {
            assert_eq!(gamma_slot_uses[slot], 2);
            assert_eq!(identity_slot_uses[slot], 1);
            let AtomView::Fun(slot) = slot.as_view() else {
                panic!("bispinor slot")
            };
            assert_eq!(slot.iter().next().unwrap(), Atom::num(4).as_view());
        }
        let mut transformed_gammas = 0;
        let transformed = sectors[0].1.expression().replace_map(|part, _, out| {
            let AtomView::Fun(matrix) = part else {
                return;
            };
            if matrix.get_symbol() != AGS.gamma {
                return;
            }
            let args = matrix.iter().collect::<Vec<_>>();
            if !spinor_slots.contains(&args[0].to_owned()) {
                return;
            }
            assert!(spinor_slots.contains(&args[1].to_owned()));
            transformed_gammas += 1;
            **out = -FunctionBuilder::new(AGS.gamma)
                .add_arg(args[1])
                .add_arg(args[0])
                .add_arg(args[2])
                .finish();
        });
        assert_eq!(transformed_gammas, 6);
        let normalize = |expression: Atom| {
            let expression = collect_nested_numeric_content(&expression).collect_factors();
            // Pure graph/dummy relabelling: no tensor finisher, contraction,
            // Dirac identities, or algebra prerequisites are enabled here.
            expression
                .canonize::<AbstractIndex>(AbstractIndex::Dummy)
                .unwrap()
        };
        let transformed = normalize(transformed);
        let master = normalize(-sectors[1].1.expression());
        assert_eq!(
            transformed, master,
            "closed-loop similarity must give L28=-L34 without distributing source factors"
        );
        let ratio = -(&sectors[0].0 / &sectors[1].0).together();
        assert_eq!(ratio, Atom::num(7) / Atom::num(2));
        eprintln!("factor-preserving original-pair identity: N28=(7/2)*N34");
        let sample_sources = sectors.map(|(color, lorentz)| {
            lorentz
                .with_checked_expression(lorentz.expression() * color)
                .unwrap()
        });
        let exact_only = GraphGroupingOptions {
            check_canonical_numerator: true,
            number_of_numerical_samples: 0,
            ..Default::default()
        };
        let source_indices = [34, 28];
        let exact_inputs = dots
            .iter()
            .rev()
            .map(|dot| {
                let diagram = FeynmanDiagram::from_dot(Arc::clone(&model), dot).unwrap();
                DiagramPair::Shared(diagram)
            })
            .collect();
        let exact_grouped = group_diagrams(
            exact_inputs,
            &model,
            &Grouping::UpToScalar(exact_only),
            false,
            &Run::default().threads(1),
            false,
            DiagramLabels {
                source_indices: Some(&source_indices),
                ..Default::default()
            },
        )
        .unwrap();
        // The actual frozen pair is not merged by the production exact path.
        // Pin both singleton owners, their unit ratios and their scalar weights;
        // a dropped source is not a successful zero-sample control.
        assert_eq!(exact_grouped.zero_numerator_count, 0);
        assert_eq!(exact_grouped.diagrams.len(), 2);
        assert_eq!(exact_grouped.groups.len(), 2);
        for (index, group) in exact_grouped.groups.iter().enumerate() {
            assert_eq!(group.master, index);
            assert_eq!(group.members.len(), 1);
            let member = &group.members[0];
            assert_eq!(member.source_diagram, source_indices[index]);
            assert_eq!(member.diagram, index);
            assert_eq!(member.ratio, Atom::one());
            let original = &diagrams[1 - index];
            assert_eq!(&member.overall_factor, original.overall_factor());
            assert_eq!(exact_grouped.diagrams[index].name(), original.name());
            assert_eq!(
                exact_grouped.diagrams[index].numerator().unwrap(),
                original.numerator().unwrap()
            );
            assert_eq!(
                evaluate_overall_factor(exact_grouped.diagrams[index].overall_factor().as_view()),
                evaluate_overall_factor(original.overall_factor().as_view())
            );
        }
        assert_eq!(
            exact_grouped
                .groups
                .iter()
                .flat_map(|group| group.members.iter().map(|member| member.source_diagram))
                .collect::<BTreeSet<_>>(),
            BTreeSet::from(source_indices)
        );
        eprintln!(
            "production samples=0 retains both original singleton owners; samples=5 below must merge through fallback"
        );
        for seed in [3, 7, 11] {
            for canonical in [false, true] {
                let options = GraphGroupingOptions {
                    numerical_sample_seed: seed,
                    check_canonical_numerator: canonical,
                    ..Default::default()
                };
                // Feed original local factors through the production owner,
                // master first, matching the GL034 -> GL028 direction.
                let inputs = dots
                    .iter()
                    .rev()
                    .map(|dot| {
                        let diagram = FeynmanDiagram::from_dot(Arc::clone(&model), dot).unwrap();
                        DiagramPair::Shared(diagram)
                    })
                    .collect();
                let grouping = Grouping::UpToScalar(options);
                let grouped = group_diagrams(
                    inputs,
                    &model,
                    &grouping,
                    false,
                    &Run::default().threads(1),
                    false,
                    DiagramLabels {
                        source_indices: Some(&source_indices),
                        ..Default::default()
                    },
                )
                .unwrap();
                assert_eq!(
                    grouped.groups.len(),
                    1,
                    "seed={seed}, canonical={canonical}"
                );
                assert_eq!(grouped.groups[0].members.len(), 2);
                assert_eq!(grouped.groups[0].master, 0);
                assert_eq!(grouped.zero_numerator_count, 0);
                assert_eq!(grouped.diagrams.len(), 1);
                assert_eq!(
                    grouped.groups[0]
                        .members
                        .iter()
                        .map(|member| member.source_diagram)
                        .collect::<Vec<_>>(),
                    source_indices
                );
                assert_eq!(grouped.groups[0].members[0].ratio, Atom::one());
                for member in &grouped.groups[0].members {
                    assert_eq!(member.diagram, 0);
                    assert_eq!(
                        &member.overall_factor,
                        diagrams[match member.source_diagram {
                            28 => 0,
                            34 => 1,
                            _ => panic!("unknown source identity"),
                        }]
                        .overall_factor()
                    );
                }
                let expected_weight =
                    evaluate_overall_factor(diagrams[1].overall_factor().as_view())
                        + &ratio * evaluate_overall_factor(diagrams[0].overall_factor().as_view());
                assert_eq!(expected_weight, Atom::num(3) / Atom::num(4));
                assert_eq!(
                    evaluate_overall_factor(grouped.diagrams[0].overall_factor().as_view())
                        .together(),
                    expected_weight
                );

                let stored = &grouped.groups[0].members[1].ratio;
                let Grouping::UpToScalar(options) = &grouping else {
                    unreachable!()
                };
                // The stored ratio is the exact 7/2, not a seed-dependent quotient.
                assert_eq!(*stored, ratio, "seed={seed}, canonical={canonical}");
                // Check the accepted stored ratio against both original sources at unused points.
                for sample in [7, 13] {
                    let candidate = super::evaluate_tensor_sample(
                        &sample_sources[0],
                        &diagrams[0],
                        options,
                        sample,
                    )
                    .unwrap();
                    let master = super::evaluate_tensor_sample(
                        &sample_sources[1],
                        &diagrams[1],
                        options,
                        sample,
                    )
                    .unwrap();
                    assert!(
                        PreparedNumerator::finite_samples_equal(
                            candidate.expression(),
                            &(stored * master.expression())
                        ),
                        "seed={seed}, sample={sample}, canonical={canonical}"
                    );
                }
            }
        }
    }
    #[test]
    fn grouping_scopes_independent_prefactor_projector_and_fragment_contractions() {
        let model = Arc::new(model());
        let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]);
        let closed = feynkit_graph::NumeratorInterface::admit(
            symbolica::function!(kinematics_symbols::momentum(), 0, &slot)
                * symbolica::function!(kinematics_symbols::momentum(), 1, &slot),
            None,
        )
        .unwrap();
        // Typed composition renames the repeated closed pair apart as well.
        assert!(closed.try_mul(&closed).unwrap().is_scalar());

        let build = |name: &str| {
            let interaction = model.vertex_rule_id("V").unwrap();
            let mut left = DiagramVertex::interaction("left", interaction);
            left.numerator = Arc::new(closed.clone());
            let mut builder = FixtureBuilder::new(
                FeynmanDiagram::builder(Arc::clone(&model), name)
                    .numerator_prefactor(closed.clone())
                    .projector(closed.clone()),
            );
            let left = builder.add_vertex(left);
            let right = builder.add_vertex(DiagramVertex::interaction("right", interaction));
            builder.add_leg(
                left,
                Flow::Sink,
                DiagramEdge::new(particle(&model, 25), false),
                leg("in", 0, ExternalState::Incoming, 0),
            );
            builder.add_edge(left, right, DiagramEdge::new(particle(&model, 25), false));
            builder.add_leg(
                right,
                Flow::Source,
                DiagramEdge::new(particle(&model, 25), false),
                leg("out", 1, ExternalState::Outgoing, 1),
            );
            builder.builder.build().unwrap()
        };

        for options in [exact_options(), GraphGroupingOptions::default()] {
            assert_eq!(
                group_shapes(
                    &model,
                    vec![build("first"), build("second")],
                    &Grouping::Identical(options),
                    true,
                ),
                [(2, 0)],
            );
        }
    }

    /// Build a copy of `GROUPING_MODEL` with two directed equal-mass, equal-spin
    /// complex scalars (`hp`/`hm` PDG ±37 and `lp`/`lm` PDG ±39, both mass `M`,
    /// spin 1) carrying the given chemical potential parameter definitions.
    fn model_with_two_chemical_potentials(
        extra_parameters: serde_json::Value,
        hp_mu: Option<&str>,
        hm_mu: Option<&str>,
        lp_mu: Option<&str>,
        lm_mu: Option<&str>,
    ) -> Model {
        let mut definition: serde_json::Value = serde_json::from_str(GROUPING_MODEL).unwrap();
        let parameters = definition["parameters"].as_array_mut().unwrap();
        for parameter in extra_parameters.as_array().unwrap() {
            parameters.push(parameter.clone());
        }
        let particles = definition["particles"].as_array_mut().unwrap();
        for particle in particles.iter_mut() {
            match particle["pdg_code"].as_i64().unwrap() {
                37 => {
                    if let Some(mu) = hp_mu {
                        particle["chemical_potential"] = json!(mu);
                    }
                }
                -37 => {
                    if let Some(mu) = hm_mu {
                        particle["chemical_potential"] = json!(mu);
                    }
                }
                _ => {}
            }
        }
        let mut lp = json!({
            "pdg_code": 39, "name": "lp", "antiname": "lm", "spin": 1, "color": 1,
            "mass": "M", "width": "ZERO", "texname": "lp", "antitexname": "lm",
            "charge": 1.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0
        });
        let mut lm = json!({
            "pdg_code": -39, "name": "lm", "antiname": "lp", "spin": 1, "color": 1,
            "mass": "M", "width": "ZERO", "texname": "lm", "antitexname": "lp",
            "charge": -1.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0
        });
        if let Some(mu) = lp_mu {
            lp["chemical_potential"] = json!(mu);
        }
        if let Some(mu) = lm_mu {
            lm["chemical_potential"] = json!(mu);
        }
        particles.push(lp);
        particles.push(lm);
        Model::from_json(&definition.to_string()).unwrap()
    }

    #[test]
    fn medium_grouping_separates_equal_mass_equal_spin_species_with_distinct_chemical_potentials() {
        let model = Arc::new(model_with_two_chemical_potentials(
            json!([
                {"name":"mu1","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null},
                {"name":"mu1bar","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[-1.0,0.0],"expression":"-1*UFO::mu1"},
                {"name":"mu2","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[2.0,0.0],"expression":null},
                {"name":"mu2bar","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[-2.0,0.0],"expression":"-1*UFO::mu2"}
            ]),
            Some("mu1"),
            Some("mu1bar"),
            Some("mu2"),
            Some("mu2bar"),
        ));
        let hp = diagram(&model, "hp_bubble", "1", 37, 25);
        let lp = diagram(&model, "lp_bubble", "1", 39, 25);

        // Vacuum default identifies equal denominators and merges the two species.
        let vacuum = GraphGroupingOptions::default();
        let grouped_vacuum = group_diagrams(
            vec![
                DiagramPair::Shared(hp.clone()),
                DiagramPair::Shared(lp.clone()),
            ],
            &model,
            &Grouping::UpToScalar(vacuum),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped_vacuum.groups.len(), 1);

        // Disabling `identify_equal_denominators` (medium mode) separates equal-mass,
        // equal-spin species whenever their canonical chemical potentials differ, even
        // while `differentiate_particle_masses_only` remains true.
        let medium = GraphGroupingOptions {
            identify_equal_denominators: false,
            differentiate_particle_masses_only: true,
            ..GraphGroupingOptions::default()
        };
        assert_ne!(
            canonical_topology(&hp, &model, &medium, false).unwrap().key,
            canonical_topology(&lp, &model, &medium, false).unwrap().key,
        );
        assert_ne!(
            routed_denominators(&hp, &model, &medium, false).unwrap(),
            routed_denominators(&lp, &model, &medium, false).unwrap(),
        );
        let grouped_medium = group_diagrams(
            vec![DiagramPair::Shared(hp), DiagramPair::Shared(lp)],
            &model,
            &Grouping::UpToScalar(medium),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped_medium.groups.len(), 2);
    }

    #[test]
    fn medium_grouping_merges_equal_mass_equal_spin_species_with_equivalent_chemical_potentials() {
        let mut model = model_with_two_chemical_potentials(
            json!([
                {"name":"muB","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[3.0,0.0],"expression":null},
                {"name":"muQ","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[0.0,0.0],"expression":null},
                {"name":"muu","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[1.0,0.0],"expression":"1/3*UFO::muB + 2/3*UFO::muQ"},
                {"name":"muubar","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[-1.0,0.0],"expression":"-1*UFO::muu"},
                {"name":"mud","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[1.0,0.0],"expression":"1/3*UFO::muB - 1/3*UFO::muQ"},
                {"name":"mudbar","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[-1.0,0.0],"expression":"-1*UFO::mud"}
            ]),
            Some("muu"),
            Some("muubar"),
            Some("mud"),
            Some("mudbar"),
        );
        let medium = GraphGroupingOptions {
            identify_equal_denominators: false,
            differentiate_particle_masses_only: true,
            ..GraphGroupingOptions::default()
        };

        // Before simplifying `muQ = 0`, `muQ` is still an adjustable live parameter,
        // so `muu` and `mud` expand to distinct expressions and stay separate.
        let unsimplified = Arc::new(model.clone());
        let grouped_live = group_diagrams(
            vec![
                DiagramPair::Shared(diagram(&unsimplified, "u", "1", 37, 25)),
                DiagramPair::Shared(diagram(&unsimplified, "d", "1", 39, 25)),
            ],
            &unsimplified,
            &Grouping::UpToScalar(medium.clone()),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped_live.groups.len(), 2);

        // After exact zero simplification (`muQ -> ZERO`), both expand to `1/3*UFO::muB`
        // and group cleanly even in medium mode.
        model.simplify_zero_values().unwrap();
        let simplified = Arc::new(model);
        let grouped_simplified = group_diagrams(
            vec![
                DiagramPair::Shared(diagram(&simplified, "u", "1", 37, 25)),
                DiagramPair::Shared(diagram(&simplified, "d", "1", 39, 25)),
            ],
            &simplified,
            &Grouping::UpToScalar(medium),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped_simplified.groups.len(), 1);
    }

    #[test]
    fn medium_grouping_preserves_directed_chemical_potential_orientation() {
        let model = Arc::new(model_with_two_chemical_potentials(
            json!([
                {"name":"mu1","lhablock":null,"lhacode":null,"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null},
                {"name":"mu1bar","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[-1.0,0.0],"expression":"-1*UFO::mu1"}
            ]),
            Some("mu1"),
            Some("mu1bar"),
            None,
            None,
        ));
        let build_directed_loop = |name: &str, reversed: bool| {
            let mut builder =
                FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(&model), name));
            let interaction = model.vertex_rule_id("V").unwrap();
            let a = builder.add_vertex(DiagramVertex::interaction("a", interaction));
            let b = builder.add_vertex(DiagramVertex::interaction("b", interaction));
            let c = builder.add_vertex(DiagramVertex::interaction("c", interaction));
            let ext = || DiagramEdge::new(particle(&model, 25), false);
            builder.add_leg(
                a,
                Flow::Sink,
                ext(),
                leg("in0", 0, ExternalState::Incoming, 0),
            );
            builder.add_leg(
                b,
                Flow::Source,
                ext(),
                leg("out1", 1, ExternalState::Outgoing, 1),
            );
            builder.add_leg(
                c,
                Flow::Source,
                ext(),
                leg("out2", 2, ExternalState::Outgoing, 2),
            );
            let directed = || DiagramEdge::new(particle(&model, 37), true);
            let e0 = if reversed {
                let e = builder.add_edge(b, a, directed());
                builder.add_edge(a, c, directed());
                builder.add_edge(c, b, directed());
                e
            } else {
                let e = builder.add_edge(a, b, directed());
                builder.add_edge(b, c, directed());
                builder.add_edge(c, a, directed());
                e
            };
            let component = FunctionBuilder::new(kinematics_symbols::momentum())
                .add_arg(e0.0 as i64)
                .add_arg(AIND_SYMBOLS.cind.call_args([0_i64]))
                .finish();
            let built = builder
                .builder
                .numerator(NumeratorInterface::admit(component, None).unwrap())
                .build()
                .unwrap();
            let loop_edge = built
                .edges()
                .find(|(_, _, edge)| edge.external.is_none())
                .unwrap()
                .0;
            built.with_loop_momentum_edges(&[loop_edge]).unwrap()
        };

        let clockwise = build_directed_loop("cw", false);
        let counter = build_directed_loop("ccw", true);
        let medium = GraphGroupingOptions {
            identify_equal_denominators: false,
            check_canonical_numerator: false,
            number_of_numerical_samples: 2,
            ..GraphGroupingOptions::default()
        };
        assert_ne!(
            canonical_topology(&clockwise, &model, &medium, false)
                .unwrap()
                .key,
            canonical_topology(&counter, &model, &medium, false)
                .unwrap()
                .key,
        );
        // The odd vacuum-bubble self-relabelling `k -> -k` must NOT drop a directed
        // `mu != 0` loop whose reversed momentum flips `mu -> -mu`.
        let mut builder =
            FixtureBuilder::new(FeynmanDiagram::builder(Arc::clone(&model), "odd_mu"));
        let interaction = model.vertex_rule_id("V").unwrap();
        let a = builder.add_vertex(DiagramVertex::interaction("a", interaction));
        let b = builder.add_vertex(DiagramVertex::interaction("b", interaction));
        let e0 = builder.add_edge(a, b, DiagramEdge::new(particle(&model, 37), true));
        builder.add_edge(b, a, DiagramEdge::new(particle(&model, 37), true));
        let k0 = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(e0.0 as i64)
            .add_arg(AIND_SYMBOLS.cind.call_args([0_i64]))
            .finish();
        let odd_mu = builder
            .builder
            .numerator(NumeratorInterface::admit(k0, None).unwrap())
            .build()
            .unwrap();
        let loop_edge = odd_mu.edges().next().unwrap().0;
        let odd_mu = odd_mu.with_loop_momentum_edges(&[loop_edge]).unwrap();
        let own = RoutedPropagators::of(&odd_mu, &model, &medium).unwrap();
        assert_eq!(own.relabellings_onto(&own).len(), 1);
        let grouped = group_diagrams(
            vec![DiagramPair::Shared(odd_mu)],
            &model,
            &Grouping::UpToSign(medium),
            false,
            &Run::default(),
            false,
            DiagramLabels::default(),
        )
        .unwrap();
        assert_eq!(grouped.groups.len(), 1);
    }
}
