//! DOT import: a finalized diagram together with the input data it does not store.

use super::{
    Arc, Atom, BTreeMap, BTreeSet, DiagramError, DiagramNumerator, DiagramSourceMap, DotGraph,
    DotGraphSet, EdgeId, FeynmanDiagram, IoWrite, Model, NumeratorInterface, NumeratorSource,
    PartialStructure, SourceNotationCache, SymbolicTensor, VertexId,
};
use serde::de::DeserializeOwned;
use std::str::FromStr;

/// DOT attributes of a graph and of each of its vertices and edges, after defaults and
/// invisible-node attributes have been merged into every statement.
///
/// The maps are indexed by the finalized [`VertexId`] and [`EdgeId`]. An application can
/// read its own attributes from them, for example evaluator settings that FeynKit does
/// not interpret.
///
/// For the [`DotDialect::Annotated`] dialect they hold only the statements FeynKit did
/// not consume: every key of [`DotDiagram::ANNOTATED_KEYS`] is removed, so each layer
/// reads its own keys and finds only the rest. For [`DotDialect::Compact`] they hold
/// every statement, since an application shares some keys with FeynKit there (see
/// [`DotDiagram::COMPACT_KEYS`]). Sewing merges the two legs of a cross-section initial
/// state into one edge; the incoming leg's values take precedence.
///
/// ```
/// # use feynkit_graph::{DiagramError, DotDiagram, FeynmanDiagram};
/// # fn example(diagram: &FeynmanDiagram) -> Result<(), DiagramError> {
/// let mut annotated = diagram.to_dot_graph()?;
/// annotated.global_data.statements.insert("tool".into(), "x".into());
/// let dot = DotDiagram::from_dot_graph(diagram.model_arc(), annotated)?;
/// // Only the statement FeynKit does not own is left for the application.
/// assert_eq!(dot.attributes.graph.keys().collect::<Vec<_>>(), ["tool"]);
/// # Ok(()) }
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DotAttributes {
    pub graph: BTreeMap<String, String>,
    pub vertices: Vec<BTreeMap<String, String>>,
    pub edges: Vec<BTreeMap<String, String>>,
}

impl DotAttributes {
    /// The statements of `parsed` whose keys `owned` does not list, indexed by DOT node
    /// and edge.
    pub(crate) fn unconsumed(parsed: &DotGraph, owned: &DotKeys) -> Self {
        let unowned = |statements: &BTreeMap<String, String>, entity| {
            statements
                .iter()
                .filter(|(key, _)| owned.get(entity, key).is_none())
                .map(|(key, value)| (key.clone(), value.clone()))
                .collect()
        };
        Self {
            graph: unowned(&parsed.global_data.statements, DotEntity::Graph),
            vertices: parsed
                .iter_nodes()
                .map(|(_, _, data)| unowned(&data.statements, DotEntity::Vertex))
                .collect(),
            edges: parsed
                .iter_edges()
                .map(|(_, _, data)| unowned(&data.data.statements, DotEntity::Edge))
                .collect(),
        }
    }
}

/// The part of a DOT graph a statement belongs to.
///
/// ```
/// # use feynkit_graph::{DotDiagram, DotEntity, DotKeys};
/// let keys = DotDiagram::COMPACT_KEYS;
/// assert!(keys.get(DotEntity::Edge, DotKeys::IS_CUT).is_some());
/// assert!(keys.get(DotEntity::Vertex, DotKeys::IS_CUT).is_none());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DotEntity {
    Graph,
    Vertex,
    Edge,
}

/// Whether FeynKit's compact reader rebuilds a key that a DOT input leaves out, and so
/// whether a short (compact) export may omit it.
///
/// The classification of an annotated key says whether the short level needs to carry
/// its information; that of a compact key, whether the short level writes it.
///
/// ```
/// # use feynkit_graph::{DotDiagram, DotEntity, DotKeyInference, DotKeys};
/// let numerator = DotDiagram::COMPACT_KEYS.get(DotEntity::Vertex, DotKeys::NUM).unwrap();
/// assert_eq!(numerator.inference, DotKeyInference::Conditional);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DotKeyInference {
    /// The compact reader cannot rebuild the value, so the short level always writes it.
    Required,
    /// The compact reader rebuilds some values: a default, the model's rule, the only
    /// matching interaction of role `tree`, or the enumerated cuts or loop basis. The short
    /// level writes the key only when the rebuilt value would differ from the diagram's.
    Conditional,
    /// The compact reader always rebuilds the value from the other keys and the model,
    /// so the short level omits the key.
    Inferred,
}

/// One key FeynKit owns, with whether the compact reader rebuilds it.
///
/// ```
/// # use feynkit_graph::{DotKey, DotKeyInference, DotKeys};
/// let key = DotKey::inferred(DotKeys::LOOP_MOMENTUM_BASIS);
/// assert_eq!(key.inference, DotKeyInference::Inferred);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DotKey {
    pub name: &'static str,
    pub inference: DotKeyInference,
}

impl DotKey {
    /// A key the compact reader cannot rebuild; see [`DotKeyInference::Required`].
    ///
    /// ```
    /// # use feynkit_graph::{DotKey, DotKeyInference, DotKeys};
    /// assert_eq!(DotKey::required(DotKeys::PARTICLE).inference, DotKeyInference::Required);
    /// ```
    #[must_use]
    pub const fn required(name: &'static str) -> Self {
        Self {
            name,
            inference: DotKeyInference::Required,
        }
    }

    /// A key the compact reader rebuilds for some values; see
    /// [`DotKeyInference::Conditional`].
    ///
    /// ```
    /// # use feynkit_graph::{DotKey, DotKeyInference, DotKeys};
    /// assert_eq!(DotKey::conditional(DotKeys::CUTS).inference, DotKeyInference::Conditional);
    /// ```
    #[must_use]
    pub const fn conditional(name: &'static str) -> Self {
        Self {
            name,
            inference: DotKeyInference::Conditional,
        }
    }

    /// A key the compact reader always rebuilds; see [`DotKeyInference::Inferred`].
    ///
    /// ```
    /// # use feynkit_graph::{DotKey, DotKeyInference, DotKeys};
    /// assert_eq!(DotKey::inferred(DotKeys::PDG).inference, DotKeyInference::Inferred);
    /// ```
    #[must_use]
    pub const fn inferred(name: &'static str) -> Self {
        Self {
            name,
            inference: DotKeyInference::Inferred,
        }
    }
}

/// The DOT statement keys FeynKit owns in one dialect, for the graph, its vertices and
/// its edges.
///
/// Every key name is defined once, as an associated constant of this type. The dialect
/// registries [`DotDiagram::ANNOTATED_KEYS`] and [`DotDiagram::COMPACT_KEYS`] list them
/// with their [`DotKeyInference`], and FeynKit's DOT writer and readers use the same
/// constants. Keys of the DOT syntax that linnet consumes (`id`, `dir`, `source`,
/// `sink`, invisible endpoints) are not FeynKit's and are not listed.
///
/// ```
/// # use feynkit_graph::{DotDiagram, DotEntity, DotKeys};
/// let annotated = DotDiagram::ANNOTATED_KEYS;
/// assert!(annotated.get(DotEntity::Graph, DotKeys::MODEL_FINGERPRINT).is_some());
/// let compact = DotDiagram::COMPACT_KEYS;
/// assert!(compact.get(DotEntity::Edge, DotKeys::PARTICLE_ID).is_none());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DotKeys {
    pub graph: &'static [DotKey],
    pub vertex: &'static [DotKey],
    pub edge: &'static [DotKey],
}

impl DotKeys {
    /// Annotated graph and vertex: the graph's JSON optional name, or the vertex name.
    pub const FEYNKIT_NAME: &'static str = "feynkit_name";
    /// Annotated graph: the structure fingerprint of the model the diagram is bound to.
    pub const MODEL_FINGERPRINT: &'static str = "model_fingerprint";
    /// Annotated graph: the integer symmetry factor.
    pub const SYMMETRY_FACTOR: &'static str = "symmetry_factor";
    /// Graph, both dialects: the overall factor expression.
    pub const OVERALL_FACTOR: &'static str = "overall_factor";
    /// Annotated graph, vertex and edge: a numerator expression.
    pub const NUMERATOR: &'static str = "numerator";
    /// Annotated graph: whether the graph numerator is `derived` or `explicit`.
    pub const NUMERATOR_SOURCE: &'static str = "numerator_source";
    /// Annotated graph, vertex and edge, and compact vertex and edge: the tensor ports
    /// of the numerator.
    pub const NUM_INTERFACE: &'static str = "num_interface";
    /// Annotated graph: the numerator prefactor expression.
    pub const NUMERATOR_PREFACTOR: &'static str = "numerator_prefactor";
    /// Graph, both dialects: the tensor ports of the numerator prefactor.
    pub const NUMERATOR_PREFACTOR_INTERFACE: &'static str = "numerator_prefactor_interface";
    /// Graph, both dialects: the projector expression.
    pub const PROJECTOR: &'static str = "projector";
    /// Graph, both dialects: the tensor ports of the projector.
    pub const PROJECTOR_INTERFACE: &'static str = "projector_interface";
    /// Annotated graph: the comma-separated loop momentum edges.
    pub const LOOP_MOMENTUM_EDGES: &'static str = "loop_momentum_edges";
    /// Annotated graph: the JSON loop momentum basis.
    pub const LOOP_MOMENTUM_BASIS: &'static str = "loop_momentum_basis";
    /// Compact graph: the JSON half-edge order, stated when the initial-state tags do not
    /// give it. The annotated dialect carries the order in its ports and accepts this key
    /// only when it states the same order.
    pub const HALF_EDGE_ORDER: &'static str = "half_edge_order";
    /// Annotated graph: the JSON cuts.
    pub const CUTS: &'static str = "cuts";
    /// Annotated graph: the JSON topology threshold candidates.
    pub const TOPOLOGY_THRESHOLD_CANDIDATES: &'static str = "topology_threshold_candidates";
    /// Annotated graph: the JSON spectator cuts of a selection-only diagram.
    pub const SPECTATOR_CUTS: &'static str = "spectator_cuts";
    /// Annotated vertex: the model index of the vertex rule.
    pub const INTERACTION_ID: &'static str = "interaction_id";
    /// Annotated vertex: the name of the vertex rule, written for readers of the file.
    /// Import takes the rule from [`Self::INTERACTION_ID`].
    pub const INTERACTION: &'static str = "interaction";
    /// Annotated vertex of an earlier dialect that stored external legs as vertices.
    /// Import refuses such a vertex; FeynKit never writes it, so the registries do not
    /// list it.
    pub const EXTERNAL_STATE: &'static str = "external_state";
    /// Annotated vertex of the earlier dialect of [`Self::EXTERNAL_STATE`].
    pub const EXTERNAL_INDEX: &'static str = "external_index";
    /// Annotated vertex of the earlier dialect of [`Self::EXTERNAL_STATE`].
    pub const EXTERNAL_CONNECTION: &'static str = "external_connection";
    /// Annotated edge: the model index of the particle.
    pub const PARTICLE_ID: &'static str = "particle_id";
    /// Edge, both dialects: the particle's PDG code.
    pub const PDG: &'static str = "pdg";
    /// Edge, both dialects: the particle's name.
    pub const PARTICLE: &'static str = "particle";
    /// Annotated edge: whether the edge is directed.
    pub const DIRECTED: &'static str = "directed";
    /// Annotated edge: the vertex slot of the source endpoint.
    pub const SOURCE_SLOT: &'static str = "source_slot";
    /// Annotated edge: the vertex slot of the target endpoint.
    pub const TARGET_SLOT: &'static str = "target_slot";
    /// Annotated edge: the JSON optional external leg.
    pub const EXTERNAL: &'static str = "external";
    /// Edge, both dialects: whether the edge is a dummy edge.
    pub const IS_DUMMY: &'static str = "is_dummy";
    /// Compact graph, vertex and edge: a numerator expression.
    pub const NUM: &'static str = "num";
    /// Compact graph: the final states that select cross-section cuts.
    pub const FINAL_STATE: &'static str = "final_state";
    /// Compact vertex: the name of the requested vertex rule.
    pub const INT_ID: &'static str = "int_id";
    /// Compact edge: the tag pairing the legs of a cross-section initial state.
    pub const IS_CUT: &'static str = "is_cut";
    /// Compact edge: the loop momentum slot of the edge.
    pub const LMB_ID: &'static str = "lmb_id";
    /// Compact edge, shared: FeynKit names an external leg after it; an application may
    /// read it as the edge's name.
    pub const NAME: &'static str = "name";
    /// Edge, both dialects: a symbolic mass replacing the particle's model mass in the
    /// propagator denominator and in a numerator the model's rules fill in
    /// ([`DiagramEdge::mass`](crate::DiagramEdge::mass)). An edge with a mass but no
    /// particle is refused.
    pub const MASS: &'static str = "mass";

    /// The keys of `entity`.
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, DotEntity};
    /// let keys = DotDiagram::ANNOTATED_KEYS;
    /// assert_eq!(keys.for_entity(DotEntity::Edge), keys.edge);
    /// ```
    #[must_use]
    pub const fn for_entity(&self, entity: DotEntity) -> &'static [DotKey] {
        match entity {
            DotEntity::Graph => self.graph,
            DotEntity::Vertex => self.vertex,
            DotEntity::Edge => self.edge,
        }
    }

    /// The key of `entity` named `name`, if this dialect owns it.
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, DotEntity, DotKeyInference, DotKeys};
    /// let interaction = DotDiagram::ANNOTATED_KEYS
    ///     .get(DotEntity::Vertex, DotKeys::INTERACTION)
    ///     .unwrap();
    /// assert_eq!(interaction.inference, DotKeyInference::Conditional);
    /// ```
    #[must_use]
    pub fn get(&self, entity: DotEntity, name: &str) -> Option<&'static DotKey> {
        self.for_entity(entity).iter().find(|key| key.name == name)
    }
}

/// An annotated key that the compact reader accepts in place of the compact key carrying
/// the same information. When a graph carries both, they must agree.
///
/// ```
/// # use feynkit_graph::{DotDiagram, DotEntity, DotKeys};
/// let lmb = DotDiagram::COMPACT_SPELLINGS
///     .iter()
///     .find(|spelling| spelling.annotated == DotKeys::LOOP_MOMENTUM_EDGES)
///     .unwrap();
/// assert_eq!((lmb.compact_entity, lmb.compact), (DotEntity::Edge, DotKeys::LMB_ID));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DotSpelling {
    pub entity: DotEntity,
    pub annotated: &'static str,
    pub compact_entity: DotEntity,
    pub compact: &'static str,
}

impl DotSpelling {
    const fn same(entity: DotEntity, annotated: &'static str, compact: &'static str) -> Self {
        Self {
            entity,
            annotated,
            compact_entity: entity,
            compact,
        }
    }
}

/// The DOT dialect a [`DotDiagram`] was read from.
///
/// ```
/// # use feynkit_graph::{DotDiagram, DotDialect};
/// assert_eq!(DotDialect::Annotated.keys(), &DotDiagram::ANNOTATED_KEYS);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DotDialect {
    /// The dialect of [`FeynmanDiagram::to_dot`], which records a finalized diagram.
    Annotated,
    /// Compact, model-aware physics DOT.
    Compact,
}

impl DotDialect {
    /// The dialect of `parsed`: annotated when its graph carries
    /// [`DotKeys::MODEL_FINGERPRINT`], which binds the file to a model structure, and
    /// compact otherwise.
    ///
    /// No other key selects the dialect. The compact reader consumes every other key
    /// of the annotated dialect too, so a compact graph may carry any of them; see
    /// [`DotDiagram::COMPACT_KEYS`] and [`DotDiagram::COMPACT_SPELLINGS`].
    ///
    /// ```
    /// # use feynkit_graph::DotDialect;
    /// # use linnet::parser::DotGraph;
    /// let compact = DotGraph::from_string("digraph { a [interaction_id=0]; a -> b; }").unwrap();
    /// assert_eq!(DotDialect::of(&compact), DotDialect::Compact);
    /// let annotated = DotGraph::from_string("digraph { model_fingerprint=x; a -> b; }").unwrap();
    /// assert_eq!(DotDialect::of(&annotated), DotDialect::Annotated);
    /// ```
    #[must_use]
    pub fn of(parsed: &DotGraph) -> Self {
        if (parsed.global_data.statements).contains_key(DotKeys::MODEL_FINGERPRINT) {
            Self::Annotated
        } else {
            Self::Compact
        }
    }

    /// The keys FeynKit owns in this dialect.
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, DotDialect};
    /// assert_eq!(DotDialect::Compact.keys(), &DotDiagram::COMPACT_KEYS);
    /// ```
    #[must_use]
    pub const fn keys(self) -> &'static DotKeys {
        match self {
            Self::Annotated => &DotDiagram::ANNOTATED_KEYS,
            Self::Compact => &DotDiagram::COMPACT_KEYS,
        }
    }

    /// Every key of `entity` that FeynKit's reader for this dialect consumes: its
    /// [keys](Self::keys) and, for the compact dialect, the annotated spellings of
    /// [`DotDiagram::COMPACT_SPELLINGS`].
    ///
    /// ```
    /// # use feynkit_graph::{DotDialect, DotEntity, DotKeys};
    /// let read = |dialect: DotDialect| dialect.read_keys(DotEntity::Vertex).collect::<Vec<_>>();
    /// assert!(read(DotDialect::Compact).contains(&DotKeys::NUMERATOR));
    /// assert!(!read(DotDialect::Compact).contains(&DotKeys::MODEL_FINGERPRINT));
    /// ```
    pub fn read_keys(self, entity: DotEntity) -> impl Iterator<Item = &'static str> {
        let spellings = match self {
            Self::Annotated => &[][..],
            Self::Compact => DotDiagram::COMPACT_SPELLINGS,
        };
        (self.keys().for_entity(entity).iter().map(|key| key.name)).chain(
            spellings
                .iter()
                .filter(move |spelling| spelling.entity == entity)
                .map(|spelling| spelling.annotated),
        )
    }
}

/// The local numerator fragments and the projector a DOT input wrote explicitly.
///
/// Every other fragment is one, and an omitted projector is one, until the model's
/// Feynman rules fill them in. The annotated dialect of [`FeynmanDiagram::to_dot`]
/// records a finalized diagram, so all of its factors are explicit.
///
/// [`FeynmanDiagram::to_compact_dot_graph`] takes the same record: the factors it
/// writes, because the model's rules would not rebuild them.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ExplicitFactors {
    pub vertices: BTreeSet<VertexId>,
    pub edges: BTreeSet<EdgeId>,
    /// The explicit edges of a compact input whose numerator states its
    /// [`DotKeys::NUM_INTERFACE`], also when it declares no port. FeynKit's generator
    /// completes the colour identity only on an explicit compact edge numerator without
    /// a stated interface, so a short export states the interface of these edges, also
    /// when it is empty, and of no other edge whose ports the reader infers alike.
    pub stated_edge_interfaces: BTreeSet<EdgeId>,
    pub projector: bool,
}

/// The aggregate numerator a compact input wrote with [`DotKeys::NUMERATOR`].
///
/// It refers to every local fragment, including those the model's Feynman rules fill in
/// after reading, so it is checked once they have: [`Self::apply`].
#[derive(Debug, Clone)]
pub enum DotNumerator {
    /// `numerator_source="derived"`: the product of the fragments, which stays derived.
    Derived(SymbolicTensor<PartialStructure>),
    /// `numerator_source="explicit"`, or no source in compact DOT: the diagram's explicit
    /// aggregate.
    Explicit(SymbolicTensor<PartialStructure>),
}

impl DotNumerator {
    /// Check this numerator against the fragments of `diagram`, the diagram read with it
    /// once its fragments are complete, and install an explicit one.
    ///
    /// ```
    /// # use std::sync::Arc;
    /// # use feynkit_graph::{DiagramError, DotDiagram, NumeratorSource};
    /// # use feynkit_model::Model;
    /// # fn main() -> Result<(), DiagramError> {
    /// let model = Arc::new(Model::from_json(include_str!(
    ///     "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
    /// ))?);
    /// let input = r#"digraph { graph [numerator="6"]; ext [style=invis];
    ///     a [num="2"]; b [num="3"]; ext -> a [particle=scalar_1];
    ///     a -> b [particle=scalar_1]; a -> b [particle=scalar_1];
    ///     b -> ext [particle=scalar_1]; }"#;
    /// let dot = DotDiagram::from_dot(model, input)?;
    /// let diagram = dot.numerator.as_ref().unwrap().apply(dot.diagram)?;
    /// assert_eq!(diagram.numerator_source(), NumeratorSource::Explicit);
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// Returns [`DiagramError::NumeratorFragmentMismatch`] when the numerator differs from
    /// the product of the fragments.
    pub fn apply(&self, diagram: FeynmanDiagram) -> Result<FeynmanDiagram, DiagramError> {
        match self {
            Self::Derived(numerator) => {
                FeynmanDiagram::validate_numerator_summary(diagram.numerator()?, numerator)?;
                Ok(diagram)
            }
            Self::Explicit(numerator) => diagram.with_explicit_numerator(numerator.clone()),
        }
    }
}

/// A diagram read from DOT, with the attributes and explicit factors of its input.
#[derive(Debug, Clone)]
pub struct DotDiagram {
    pub diagram: FeynmanDiagram,
    /// The dialect of the input, which decides what [`Self::attributes`] holds.
    pub dialect: DotDialect,
    pub attributes: DotAttributes,
    pub explicit: ExplicitFactors,
    /// The aggregate numerator of a compact input, to [apply](DotNumerator::apply) once
    /// the model's rules have completed the fragments. The annotated dialect stores it
    /// in [`Self::diagram`].
    pub numerator: Option<DotNumerator>,
    /// The finalized vertex and edge of each DOT vertex and edge.
    pub source_map: DiagramSourceMap,
}

impl DotDiagram {
    /// The keys of the annotated dialect of [`FeynmanDiagram::to_dot`]. Import consumes
    /// all of them, so none reaches the [`DotAttributes`] of an annotated input.
    ///
    /// Their [`DotKeyInference`] says what a short (compact) export must carry:
    ///
    /// | Entity | Key | Inference | Compact reader |
    /// |---|---|---|---|
    /// | graph | `feynkit_name` | required | the digraph name |
    /// | graph | `model_fingerprint` | required | none: the importer supplies the model |
    /// | graph | `symmetry_factor` | conditional | always one |
    /// | graph | `overall_factor`, `numerator_prefactor` | conditional | `overall_factor`, `num`; one when absent |
    /// | graph | `numerator`, `numerator_source`, `num_interface` | conditional | the product of the fragments when `derived`; an `explicit` numerator has no compact spelling |
    /// | graph | `projector`, `projector_interface`, `numerator_prefactor_interface` | conditional | the model's projector; an interface beside an explicit expression |
    /// | graph | `loop_momentum_edges` | conditional | edge `lmb_id`, else the canonical basis |
    /// | graph | `loop_momentum_basis` | inferred | from the loop edges |
    /// | graph | `half_edge_order` | inferred | the ports; never written, and a stated order must equal theirs |
    /// | graph | `cuts`, `topology_threshold_candidates` | conditional | the cut enumeration, with `final_state` |
    /// | graph | `spectator_cuts` | required | none |
    /// | vertex | `feynkit_name` | required | the node name |
    /// | vertex | `interaction_id`, `interaction` | conditional | the only matching interaction of role `tree`, else `int_id` |
    /// | vertex, edge | `numerator`, `num_interface` | conditional | the model's rule, else `num` |
    /// | edge | `particle` | required | `particle` |
    /// | edge | `mass` | conditional | the particle's model mass |
    /// | edge | `particle_id`, `pdg`, `directed`, `source_slot`, `target_slot` | inferred | `particle` and the matched rule |
    /// | edge | `external` | inferred | dangling or `is_cut` edges, `name` |
    /// | edge | `is_dummy` | conditional | `is_dummy`; false when absent |
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, DotEntity, DotKeyInference, DotKeys};
    /// let keys = DotDiagram::ANNOTATED_KEYS;
    /// let basis = keys.get(DotEntity::Graph, DotKeys::LOOP_MOMENTUM_BASIS).unwrap();
    /// assert_eq!(basis.inference, DotKeyInference::Inferred);
    /// ```
    pub const ANNOTATED_KEYS: DotKeys = DotKeys {
        graph: &[
            DotKey::required(DotKeys::FEYNKIT_NAME),
            DotKey::required(DotKeys::MODEL_FINGERPRINT),
            DotKey::conditional(DotKeys::SYMMETRY_FACTOR),
            DotKey::conditional(DotKeys::OVERALL_FACTOR),
            DotKey::conditional(DotKeys::NUMERATOR),
            DotKey::conditional(DotKeys::NUMERATOR_SOURCE),
            DotKey::conditional(DotKeys::NUM_INTERFACE),
            DotKey::conditional(DotKeys::NUMERATOR_PREFACTOR),
            DotKey::conditional(DotKeys::NUMERATOR_PREFACTOR_INTERFACE),
            DotKey::conditional(DotKeys::PROJECTOR),
            DotKey::conditional(DotKeys::PROJECTOR_INTERFACE),
            DotKey::conditional(DotKeys::LOOP_MOMENTUM_EDGES),
            DotKey::inferred(DotKeys::LOOP_MOMENTUM_BASIS),
            DotKey::inferred(DotKeys::HALF_EDGE_ORDER),
            DotKey::conditional(DotKeys::CUTS),
            DotKey::conditional(DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES),
            DotKey::required(DotKeys::SPECTATOR_CUTS),
        ],
        vertex: &[
            DotKey::required(DotKeys::FEYNKIT_NAME),
            DotKey::conditional(DotKeys::INTERACTION_ID),
            DotKey::conditional(DotKeys::INTERACTION),
            DotKey::conditional(DotKeys::NUMERATOR),
            DotKey::conditional(DotKeys::NUM_INTERFACE),
        ],
        edge: &[
            DotKey::inferred(DotKeys::PARTICLE_ID),
            DotKey::inferred(DotKeys::PDG),
            DotKey::required(DotKeys::PARTICLE),
            DotKey::conditional(DotKeys::MASS),
            DotKey::inferred(DotKeys::DIRECTED),
            DotKey::inferred(DotKeys::SOURCE_SLOT),
            DotKey::inferred(DotKeys::TARGET_SLOT),
            DotKey::inferred(DotKeys::EXTERNAL),
            DotKey::conditional(DotKeys::IS_DUMMY),
            DotKey::conditional(DotKeys::NUMERATOR),
            DotKey::conditional(DotKeys::NUM_INTERFACE),
        ],
    };

    /// The keys FeynKit reads from compact DOT, besides the annotated spellings of
    /// [`Self::COMPACT_SPELLINGS`]. It shares the edge key [`DotKeys::NAME`] with the
    /// application, so the [`DotAttributes`] of a compact input keep every statement.
    ///
    /// Their [`DotKeyInference`] says when a short export
    /// ([`FeynmanDiagram::to_compact_dot_graph`]) writes them. The keys below the
    /// line are those of the annotated dialect that have no compact spelling; a compact
    /// input may give them to state what the compact reader would otherwise rebuild.
    ///
    /// | Entity | Key | Inference | Compact reader without it |
    /// |---|---|---|---|
    /// | graph | `num`, `overall_factor` | conditional | one |
    /// | graph | `projector` | conditional | the model's projector |
    /// | graph | `numerator_prefactor_interface`, `projector_interface` | conditional | needed only beside an explicit expression |
    /// | graph | `final_state` | conditional | keeps every separating cut |
    /// | vertex, edge | `num`, `num_interface` | conditional | the model's rule |
    /// | vertex | `int_id` | conditional | the only matching interaction of role `tree` |
    /// | edge | `particle` | required | `pdg` instead |
    /// | edge | `pdg` | inferred | `particle` |
    /// | edge | `mass` | conditional | the particle's model mass |
    /// | edge | `is_cut` | required | no sewn initial state |
    /// | edge | `is_dummy` | conditional | false |
    /// | edge | `lmb_id` | conditional | the canonical loop basis |
    /// | edge | `name` | conditional | the leg name `ext{index}` |
    /// | — | — | — | — |
    /// | graph | `feynkit_name` | conditional | the digraph name |
    /// | graph | `symmetry_factor` | conditional | one |
    /// | graph | `numerator`, `numerator_source`, `num_interface` | conditional | the product of the fragments; see [`DotNumerator`] |
    /// | graph | `loop_momentum_basis` | inferred | the routing of the `lmb_id` edges, else the canonical basis |
    /// | graph | `half_edge_order` | conditional | the port order, with the incoming half-edges of initial states by connection |
    /// | graph | `cuts`, `topology_threshold_candidates` | conditional | the cut enumeration, with `final_state` |
    /// | graph | `spectator_cuts` | conditional | none: the diagram has physical cuts |
    /// | vertex | `feynkit_name` | conditional | the node name |
    /// | edge | `external` | conditional | the leg of a dangling or `is_cut` edge |
    /// | edge | `directed` | conditional | whether the particle differs from its antiparticle |
    /// | edge | `source_slot`, `target_slot` | conditional | the matched interaction's leg order |
    ///
    /// Keys that refer to edges and half-edges by index (`cuts`,
    /// `topology_threshold_candidates`, `spectator_cuts`, `loop_momentum_basis`,
    /// `half_edge_order`, the graph `numerator` and `num_interface`, and the edge keys
    /// `external`, `source_slot` and `target_slot`) need the DOT frame to be the
    /// diagram's: a cross section written with dangling `is_cut` legs, which sewing
    /// renumbers, refuses them.
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, DotEntity, DotKeys};
    /// let keys = DotDiagram::COMPACT_KEYS;
    /// assert!(keys.get(DotEntity::Vertex, DotKeys::INT_ID).is_some());
    /// assert!(keys.get(DotEntity::Graph, DotKeys::SPECTATOR_CUTS).is_some());
    /// ```
    pub const COMPACT_KEYS: DotKeys = DotKeys {
        graph: &[
            DotKey::conditional(DotKeys::NUM),
            DotKey::conditional(DotKeys::NUMERATOR_PREFACTOR_INTERFACE),
            DotKey::conditional(DotKeys::PROJECTOR),
            DotKey::conditional(DotKeys::PROJECTOR_INTERFACE),
            DotKey::conditional(DotKeys::OVERALL_FACTOR),
            DotKey::conditional(DotKeys::FINAL_STATE),
            DotKey::conditional(DotKeys::FEYNKIT_NAME),
            DotKey::conditional(DotKeys::SYMMETRY_FACTOR),
            DotKey::conditional(DotKeys::NUMERATOR),
            DotKey::conditional(DotKeys::NUMERATOR_SOURCE),
            DotKey::conditional(DotKeys::NUM_INTERFACE),
            DotKey::inferred(DotKeys::LOOP_MOMENTUM_BASIS),
            DotKey::conditional(DotKeys::HALF_EDGE_ORDER),
            DotKey::conditional(DotKeys::CUTS),
            DotKey::conditional(DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES),
            DotKey::conditional(DotKeys::SPECTATOR_CUTS),
        ],
        vertex: &[
            DotKey::conditional(DotKeys::NUM),
            DotKey::conditional(DotKeys::NUM_INTERFACE),
            DotKey::conditional(DotKeys::INT_ID),
            DotKey::conditional(DotKeys::FEYNKIT_NAME),
        ],
        edge: &[
            DotKey::required(DotKeys::PARTICLE),
            DotKey::inferred(DotKeys::PDG),
            DotKey::conditional(DotKeys::MASS),
            DotKey::conditional(DotKeys::NUM),
            DotKey::conditional(DotKeys::NUM_INTERFACE),
            DotKey::required(DotKeys::IS_CUT),
            DotKey::conditional(DotKeys::IS_DUMMY),
            DotKey::conditional(DotKeys::LMB_ID),
            DotKey::conditional(DotKeys::NAME),
            DotKey::conditional(DotKeys::EXTERNAL),
            DotKey::conditional(DotKeys::DIRECTED),
            DotKey::conditional(DotKeys::SOURCE_SLOT),
            DotKey::conditional(DotKeys::TARGET_SLOT),
        ],
    };

    /// The annotated keys the compact reader accepts in place of a compact key. A short
    /// export writes the compact key.
    ///
    /// | Annotated key | Compact key |
    /// |---|---|
    /// | graph `numerator_prefactor` | graph `num` |
    /// | vertex `numerator`, edge `numerator` | `num` of the same entity |
    /// | vertex `interaction_id` (model index), `interaction` (name) | vertex `int_id` (name) |
    /// | graph `loop_momentum_edges` (edge indices, in slot order) | edge `lmb_id` |
    /// | edge `particle_id` (model index), only beside `particle` or `pdg` | edge `particle` |
    ///
    /// Every annotated key except [`DotKeys::MODEL_FINGERPRINT`] is thus either a compact
    /// key or listed here.
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, DotEntity, DotKeys};
    /// assert!(DotDiagram::COMPACT_SPELLINGS.iter().any(|spelling| {
    ///     spelling.entity == DotEntity::Vertex && spelling.annotated == DotKeys::NUMERATOR
    /// }));
    /// ```
    pub const COMPACT_SPELLINGS: &'static [DotSpelling] = &[
        DotSpelling::same(DotEntity::Graph, DotKeys::NUMERATOR_PREFACTOR, DotKeys::NUM),
        DotSpelling::same(DotEntity::Vertex, DotKeys::NUMERATOR, DotKeys::NUM),
        DotSpelling::same(DotEntity::Edge, DotKeys::NUMERATOR, DotKeys::NUM),
        DotSpelling::same(DotEntity::Vertex, DotKeys::INTERACTION_ID, DotKeys::INT_ID),
        DotSpelling::same(DotEntity::Vertex, DotKeys::INTERACTION, DotKeys::INT_ID),
        DotSpelling {
            entity: DotEntity::Graph,
            annotated: DotKeys::LOOP_MOMENTUM_EDGES,
            compact_entity: DotEntity::Edge,
            compact: DotKeys::LMB_ID,
        },
        DotSpelling::same(DotEntity::Edge, DotKeys::PARTICLE_ID, DotKeys::PARTICLE),
    ];

    /// Parse compact model-aware DOT or the annotated dialect emitted by
    /// [`FeynmanDiagram::to_dot`].
    pub fn from_dot(model: impl Into<Arc<Model>>, input: &str) -> Result<Self, DiagramError> {
        let parsed: DotGraph = DotGraph::from_string(input)
            .map_err(|error| DiagramError::DotParse(error.to_string()))?;
        Self::from_dot_graph(model.into(), parsed)
    }

    /// Parse every graph of one DOT document, in document order.
    ///
    /// Each graph may use either dialect. Annotated exports must carry the
    /// fingerprint of `model`.
    pub fn from_dot_set(
        model: impl Into<Arc<Model>>,
        input: &str,
    ) -> Result<Vec<Self>, DiagramError> {
        let model = model.into();
        let parsed = DotGraphSet::from_string(input)
            .map_err(|error| DiagramError::DotParse(error.to_string()))?;
        parsed
            .set
            .into_iter()
            .zip(parsed.global_data)
            .map(|(graph, global_data)| {
                Self::from_dot_graph(Arc::clone(&model), DotGraph { graph, global_data })
            })
            .collect()
    }

    /// The diagram as read, for a caller that completes no fragments: with the
    /// aggregate [`Self::numerator`] of its input applied to the fragments it wrote.
    ///
    /// The model's Feynman rules fill in the fragments a compact input leaves out; use
    /// `FeynmanDiagramRulesExt::apply_feynman_rules` of `feynkit-generator` for that.
    ///
    /// ```
    /// # use feynkit_graph::{DotDiagram, FeynmanDiagram};
    /// # use feynkit_model::Model;
    /// let model = Model::from_json(include_str!(
    ///     "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
    /// ))
    /// .unwrap();
    /// let input = r#"digraph { graph [numerator="7"]; ext [style=invis];
    ///     a [num="2"]; ext -> a [particle=scalar_1]; a -> ext [particle=scalar_1];
    ///     a -> ext [particle=scalar_1]; }"#;
    /// // The stated aggregate contradicts the only fragment, so reading fails.
    /// assert!(DotDiagram::from_dot(model, input).unwrap().into_diagram().is_err());
    /// ```
    ///
    /// # Errors
    /// Returns [`DiagramError::NumeratorFragmentMismatch`] when the aggregate differs
    /// from the product of the fragments.
    pub fn into_diagram(self) -> Result<FeynmanDiagram, DiagramError> {
        match &self.numerator {
            Some(numerator) => numerator.apply(self.diagram),
            None => Ok(self.diagram),
        }
    }

    /// Read one parsed DOT graph in its dialect, as [`Self::from_dot`] does.
    ///
    /// An application can rewrite its own attributes of a parsed graph before
    /// FeynKit reads it.
    ///
    /// ```no_run
    /// # use std::sync::Arc;
    /// # use feynkit_graph::{DiagramError, DotDiagram};
    /// # use feynkit_model::Model;
    /// # use linnet::parser::DotGraph;
    /// # fn example(model: Arc<Model>, input: &str) -> Result<(), DiagramError> {
    /// let parsed = DotGraph::from_string(input)
    ///     .map_err(|error| DiagramError::DotParse(error.to_string()))?;
    /// let diagram = DotDiagram::from_dot_graph(model, parsed)?;
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// Returns the dialect's model, attribute or finalization error.
    pub fn from_dot_graph(model: Arc<Model>, parsed: DotGraph) -> Result<Self, DiagramError> {
        match DotDialect::of(&parsed) {
            DotDialect::Annotated => FeynmanDiagram::from_annotated_dot(model, parsed),
            DotDialect::Compact => FeynmanDiagram::from_compact_dot(model, parsed),
        }
    }
}

/// Streaming writer for multi-graph DOT documents compatible with
/// [`FeynmanDiagram::from_dot_set`] and [`DotDiagram::from_dot_set`].
///
/// Shares one [`SourceNotationCache`] across written diagrams and streams each graph
/// directly to the underlying writer without buffering the full document in memory.
pub struct DotSetWriter<W: IoWrite> {
    writer: W,
    cache: SourceNotationCache,
    count: usize,
}

impl<W: IoWrite> DotSetWriter<W> {
    /// Wrap `writer` with a fresh [`SourceNotationCache`].
    pub fn new(writer: W) -> Self {
        Self::with_cache(writer, SourceNotationCache::default())
    }

    /// Wrap `writer` with an existing [`SourceNotationCache`].
    pub fn with_cache(writer: W, cache: SourceNotationCache) -> Self {
        Self {
            writer,
            cache,
            count: 0,
        }
    }

    /// Write one pre-built [`DotGraph`] into the document, separating consecutive graphs
    /// cleanly for [`FeynmanDiagram::from_dot_set`].
    pub fn write_dot_graph(&mut self, dot: &DotGraph) -> Result<(), DiagramError> {
        if self.count > 0 {
            writeln!(self.writer)?;
        }
        dot.write_io(&mut self.writer)?;
        self.count += 1;
        Ok(())
    }

    /// Write one diagram in FeynKit's annotated DOT dialect, reusing the shared cache.
    pub fn write_annotated(&mut self, diagram: &FeynmanDiagram) -> Result<(), DiagramError> {
        let dot = diagram.to_dot_graph_with(&mut self.cache)?;
        self.write_dot_graph(&dot)
    }

    /// Write one diagram in FeynKit's compact (short) DOT dialect, reusing the shared
    /// cache.
    pub fn write_compact(
        &mut self,
        diagram: &FeynmanDiagram,
        explicit: &ExplicitFactors,
    ) -> Result<(), DiagramError> {
        let dot = diagram.to_compact_dot_graph_with(explicit, &mut self.cache)?;
        self.write_dot_graph(&dot)
    }

    /// Number of graphs written so far.
    #[must_use]
    pub fn count(&self) -> usize {
        self.count
    }

    /// Borrow the shared fragment export cache.
    #[must_use]
    pub fn cache(&self) -> &SourceNotationCache {
        &self.cache
    }

    /// Mutably borrow the shared fragment export cache.
    pub fn cache_mut(&mut self) -> &mut SourceNotationCache {
        &mut self.cache
    }

    /// Flush the underlying writer.
    pub fn flush(&mut self) -> Result<(), DiagramError> {
        self.writer.flush()?;
        Ok(())
    }

    /// Flush the underlying writer and return it.
    pub fn finish(mut self) -> Result<W, DiagramError> {
        self.writer.flush()?;
        Ok(self.writer)
    }

    /// Unwrap the underlying writer without flushing.
    pub fn into_inner(self) -> W {
        self.writer
    }
}

impl FeynmanDiagram {
    /// This diagram with `numerator` as its explicit aggregate, which must agree with the
    /// product of its fragments.
    fn with_explicit_numerator(
        mut self,
        numerator: SymbolicTensor<PartialStructure>,
    ) -> Result<Self, DiagramError> {
        self.numerator = DiagramNumerator::Explicit(numerator);
        self.validation.take();
        self.validate()?;
        Ok(self)
    }
}

impl FeynmanDiagram {
    /// The aggregate numerator a DOT graph states with [`DotKeys::NUMERATOR`], its
    /// [`DotKeys::NUMERATOR_SOURCE`] and [`DotKeys::NUM_INTERFACE`], or none without
    /// [`DotKeys::NUMERATOR`]. A numerator without a source is explicit: the compact
    /// dialect treats a stated aggregate as explicit, and the annotated reader requires
    /// the source before calling this.
    pub(crate) fn dot_numerator(
        model: &Model,
        statements: &BTreeMap<String, String>,
    ) -> Result<Option<DotNumerator>, DiagramError> {
        let source = statements
            .get(DotKeys::NUMERATOR_SOURCE)
            .map(|value| value.parse::<NumeratorSource>())
            .transpose()?;
        let Some(value) = statements.get(DotKeys::NUMERATOR) else {
            if statements.contains_key(DotKeys::NUM_INTERFACE)
                || source == Some(NumeratorSource::Explicit)
            {
                return Err(DiagramError::MissingDotAttribute {
                    target: "graph".into(),
                    attribute: DotKeys::NUMERATOR,
                });
            }
            return Ok(None);
        };
        let numerator = Self::ported_expression(
            model,
            statements,
            Self::parse_expression(Some(model), "numerator", value.clone())?,
            DotKeys::NUM_INTERFACE,
        )?;
        Ok(Some(match source.unwrap_or(NumeratorSource::Explicit) {
            NumeratorSource::Explicit => DotNumerator::Explicit(numerator),
            NumeratorSource::Derived => DotNumerator::Derived(numerator),
        }))
    }

    /// The comma-separated edge indices of `key` on the graph, if present.
    pub(crate) fn listed_edges(
        statements: &BTreeMap<String, String>,
        key: &'static str,
    ) -> Result<Option<Vec<usize>>, DiagramError> {
        statements
            .get(key)
            .map(|listed| {
                (listed
                    .split(',')
                    .map(str::trim)
                    .filter(|edge| !edge.is_empty()))
                .map(|edge| {
                    edge.parse().map_err(|_| DiagramError::InvalidDotAttribute {
                        target: "graph".into(),
                        attribute: key,
                        value: listed.clone(),
                    })
                })
                .collect()
            })
            .transpose()
    }

    /// `expression` with the tensor ports that `statements` declare under `interface`.
    pub(crate) fn ported_expression(
        model: &Model,
        statements: &BTreeMap<String, String>,
        expression: Atom,
        interface: &'static str,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let ports = (statements.get(interface))
            .map(|value| NumeratorInterface::parse_with_model(value, model))
            .transpose()?;
        NumeratorInterface::admit(expression, ports)
    }

    /// The JSON value of `key`, if present.
    pub(crate) fn json_attribute<T: DeserializeOwned>(
        statements: &BTreeMap<String, String>,
        target: &str,
        key: &'static str,
    ) -> Result<Option<T>, DiagramError> {
        statements
            .get(key)
            .map(|value| {
                serde_json::from_str(value).map_err(|error| DiagramError::InvalidDotAttribute {
                    target: target.to_owned(),
                    attribute: key,
                    value: format!("{value}: {error}"),
                })
            })
            .transpose()
    }

    /// The value of `key`, which `target` must state.
    pub(crate) fn required_attribute<'a>(
        statements: &'a BTreeMap<String, String>,
        target: &str,
        key: &'static str,
    ) -> Result<&'a String, DiagramError> {
        statements
            .get(key)
            .ok_or_else(|| DiagramError::MissingDotAttribute {
                target: target.to_owned(),
                attribute: key,
            })
    }

    /// The value of `key`, which `target` must state, parsed as `T`.
    pub(crate) fn parsed_attribute<T: FromStr>(
        statements: &BTreeMap<String, String>,
        target: &str,
        key: &'static str,
    ) -> Result<T, DiagramError> {
        let value = Self::required_attribute(statements, target, key)?;
        value
            .parse()
            .map_err(|_| DiagramError::InvalidDotAttribute {
                target: target.to_owned(),
                attribute: key,
                value: value.clone(),
            })
    }

    /// The JSON value of `key`, which `target` must state.
    pub(crate) fn required_json<T: DeserializeOwned>(
        statements: &BTreeMap<String, String>,
        target: &str,
        key: &'static str,
    ) -> Result<T, DiagramError> {
        Self::json_attribute(statements, target, key)?.ok_or_else(|| {
            DiagramError::MissingDotAttribute {
                target: target.to_owned(),
                attribute: key,
            }
        })
    }
}
