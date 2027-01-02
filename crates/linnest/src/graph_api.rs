use std::collections::{BTreeMap, HashMap, HashSet};

use cgmath::{Point2, Rad, Vector2};
use linnet::half_edge::builder::{HedgeData, HedgeGraphBuilder};
use linnet::half_edge::involution::{
    ArchivedOrientation, EdgeData, EdgeIndex, Flow, Hedge, HedgePair, HedgeVec, Involution,
    InvolutiveMapping, Orientation,
};
use linnet::half_edge::layout::impred::{ImpredConfig, ImpredLayout};
use linnet::half_edge::layout::spring::{Constraint, LayoutPointIndex, PointConstraint};
use linnet::half_edge::nodestore::NodeForest;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike};
use linnet::half_edge::NodeIndex;
use linnet::parser::{
    ArchivedDotEdgeView, ArchivedDotEndpointView, ArchivedDotGraphView, ArchivedDotVertexView,
    CompassPt, DotEdgeData, DotGraph, DotHedgeData, DotVertexData, GlobalData,
};
use serde::{Deserialize, Deserializer, Serialize};

use crate::geom::GeomError;
use crate::{
    is_edge_placement_key, parse_compass, remove_dot_statement, LayoutConfig, PinConstraint,
    TypstEdge, TypstGraph, TypstHedge, TypstNode,
};

type DotBuilder = HedgeGraphBuilder<DotEdgeData, DotVertexData, DotHedgeData>;
const TYPST_EDGE_NAME_KEY: &str = "__linnest-edge-name";

fn normalize_statement_key(key: &str) -> String {
    key.trim().trim_matches('"').to_string()
}

fn statement_map_value<'a>(
    statements: &'a BTreeMap<String, String>,
    key: &str,
) -> Option<&'a String> {
    statements
        .get(key)
        .or_else(|| statements.get(&format!("\"{key}\"")))
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstDotGraphInfo {
    pub name: String,
    pub data: Option<Vec<u8>>,
    pub global_statements: BTreeMap<String, String>,
    pub default_edge_statements: BTreeMap<String, String>,
    pub default_node_statements: BTreeMap<String, String>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
pub struct TypstPoint {
    #[serde(deserialize_with = "crate::deserialize_f64")]
    pub x: f64,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    pub y: f64,
}

#[derive(
    Debug,
    Serialize,
    Deserialize,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Default,
    rkyv::Archive,
    rkyv::Serialize,
    rkyv::Deserialize,
)]
#[serde(rename_all = "lowercase")]
enum PlacementMode {
    Start,
    #[default]
    Pin,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case", deny_unknown_fields)]
pub struct TypstPlacementSpec {
    // Structural maps merge supplied axes; constructor placements replace XY.
    #[serde(default)]
    merge_axes: bool,
    #[serde(default)]
    mode: PlacementMode,
    #[serde(default)]
    x_mode: Option<PlacementMode>,
    #[serde(default)]
    y_mode: Option<PlacementMode>,
    #[serde(default)]
    z_mode: Option<PlacementMode>,
    #[serde(default)]
    x: Option<TypstPlacementCoord>,
    #[serde(default)]
    y: Option<TypstPlacementCoord>,
    #[serde(default)]
    z: Option<TypstNumber>,
    #[serde(default, rename = "ref")]
    reference: Option<usize>,
    #[serde(default, deserialize_with = "deserialize_optional_f64")]
    dx: Option<f64>,
    #[serde(default, deserialize_with = "deserialize_optional_f64")]
    dy: Option<f64>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(untagged)]
enum TypstPlacementCoord {
    Number(TypstNumber),
    Group(TypstPlacementGroup),
}

#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq)]
#[serde(untagged)]
enum TypstNumber {
    Float(f64),
    Signed(i64),
    Unsigned(u64),
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
struct TypstPlacementGroup {
    kind: String,
    name: String,
    #[serde(default)]
    side: Option<String>,
    #[serde(default)]
    start: Option<TypstNumber>,
}

#[derive(Debug, Clone, Copy, Default, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize)]
pub struct ResolvedPoint {
    x: f64,
    y: f64,
    x_set: bool,
    y_set: bool,
}

#[derive(Debug, Clone)]
struct ResolvedPlacement {
    merge_axes: bool,
    point: Option<ResolvedPoint>,
    z: Option<(f64, PlacementMode)>,
    pin: Option<String>,
    mode: PlacementMode,
    group_start_x: bool,
    group_start_y: bool,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
pub struct TypstDotNode {
    pub node: usize,
    pub name: Option<String>,
    pub data: Option<Vec<u8>>,
    pub pos: Option<TypstPoint>,
    #[serde(rename = "pos-x-set")]
    pub pos_x_set: bool,
    #[serde(rename = "pos-y-set")]
    pub pos_y_set: bool,
    pub shift: Option<TypstPoint>,
    pub statements: BTreeMap<String, String>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstDotEndpoint {
    pub node: usize,
    pub hedge: usize,
    pub data: Option<Vec<u8>>,
    pub statement: Option<String>,
    pub port_label: Option<String>,
    pub compass: Option<String>,
    pub route_points: Vec<TypstPoint>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstDotEdge {
    pub edge: usize,
    pub name: Option<String>,
    pub data: Option<Vec<u8>>,
    pub orientation: String,
    pub source: Option<TypstDotEndpoint>,
    pub sink: Option<TypstDotEndpoint>,
    pub pos: Option<TypstPoint>,
    pub pos_x_set: bool,
    pub pos_y_set: bool,
    pub shift: Option<TypstPoint>,
    pub label_pos: Option<TypstPoint>,
    /// Whether `label_pos` was authored rather than computed by layout.
    #[serde(default)]
    pub label_pos_set: bool,
    pub label_angle: Option<f64>,
    pub bend: Option<f64>,
    pub statements: BTreeMap<String, String>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstGraphSpec {
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub data: Option<Vec<u8>>,
    #[serde(default)]
    pub statements: BTreeMap<String, String>,
    #[serde(default)]
    pub default_edge_statements: BTreeMap<String, String>,
    #[serde(default)]
    pub default_node_statements: BTreeMap<String, String>,
    #[serde(default)]
    pub nodes: Vec<TypstNodeSpec>,
    #[serde(default)]
    pub edges: Vec<TypstEdgeSpec>,
}

impl TypstGraphSpec {
    /// The half-edges at the source and sink of every edge, as the graph built
    /// from this specification numbers them: explicit endpoint IDs stay, and the
    /// other endpoints take the unused IDs in source/sink input order.
    pub(crate) fn half_edge_ids(&self) -> Vec<[Option<Hedge>; 2]> {
        // The same ID completion as DotGraph.
        let mut ids: HedgeVec<Option<Hedge>> = self
            .edges
            .iter()
            .flat_map(|edge| edge.source.iter().chain(edge.sink.iter()))
            .map(|endpoint| endpoint.id.map(Hedge))
            .collect();
        let used = ids.iter().filter_map(|(_, id)| *id).collect::<HashSet<_>>();
        ids.fill_in(|id| used.contains(id));
        let mut ids = ids.into_iter().map(|(_, id)| id);
        self.edges
            .iter()
            .map(|edge| {
                [&edge.source, &edge.sink]
                    .map(|end| end.as_ref().and_then(|_| ids.next()).flatten())
            })
            .collect()
    }
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
pub struct TypstNodeSpec {
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub index: Option<usize>,
    #[serde(default)]
    pub data: Option<Vec<u8>>,
    #[serde(default)]
    pub pos: Option<TypstPlacementSpec>,
    #[serde(default)]
    pub statements: BTreeMap<String, String>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstEdgeSpec {
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub source: Option<TypstEndpointSpec>,
    #[serde(default)]
    pub sink: Option<TypstEndpointSpec>,
    #[serde(default)]
    pub data: Option<Vec<u8>>,
    #[serde(default)]
    pub orientation: Option<String>,
    #[serde(default)]
    pub flow: Option<String>,
    #[serde(default)]
    pub id: Option<usize>,
    #[serde(default)]
    pub pos: Option<TypstPlacementSpec>,
    #[serde(default)]
    pub statements: BTreeMap<String, String>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstEndpointSpec {
    pub node: usize,
    #[serde(default)]
    pub statement: Option<String>,
    #[serde(default)]
    pub id: Option<usize>,
    #[serde(default)]
    pub data: Option<Vec<u8>>,
    #[serde(default)]
    pub port_label: Option<String>,
    #[serde(default)]
    pub compass: Option<String>,
    #[serde(default)]
    pub in_subgraph: bool,
    /// Ordered interior points from this endpoint's node toward the edge anchor.
    #[serde(default)]
    pub route_points: Vec<TypstPoint>,
}

pub const GRAPH_SPEC_SCHEMA: &str = "linnest-graph-spec";
pub const GRAPH_SPEC_VERSION: u32 = 1;

/// Versioned wire envelope shared by native renderers and the Typst plugin.
#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct TypstGraphSpecEnvelope {
    pub schema: String,
    pub version: u32,
    pub graph: TypstGraphSpec,
}

#[derive(Serialize)]
struct TypstGraphSpecRefEnvelope<'a> {
    schema: &'static str,
    version: u32,
    graph: &'a TypstGraphSpec,
}

impl TypstGraphSpecEnvelope {
    pub fn new(graph: TypstGraphSpec) -> Self {
        Self {
            schema: GRAPH_SPEC_SCHEMA.to_owned(),
            version: GRAPH_SPEC_VERSION,
            graph,
        }
    }

    fn into_graph(self) -> Result<TypstGraphSpec, String> {
        if self.schema != GRAPH_SPEC_SCHEMA {
            return Err(format!(
                "Invalid graph spec schema {:?}; expected {GRAPH_SPEC_SCHEMA:?}",
                self.schema
            ));
        }
        if self.version != GRAPH_SPEC_VERSION {
            return Err(format!(
                "Unsupported graph spec version {}; expected {GRAPH_SPEC_VERSION}",
                self.version
            ));
        }
        Ok(self.graph)
    }
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub struct TypstGraphDataPatch {
    #[serde(default)]
    pub data: Option<Vec<u8>>,
    #[serde(default)]
    pub nodes: Vec<TypstIndexedDataPatch>,
    #[serde(default)]
    pub edges: Vec<TypstEdgeDataPatch>,
    #[serde(default)]
    pub hedges: Vec<TypstIndexedDataPatch>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
struct TypstGraphStructuralPatch {
    #[serde(default)]
    pub nodes: Vec<TypstNodeStructuralPatch>,
    #[serde(default)]
    pub edges: Vec<TypstEdgeStructuralPatch>,
    #[serde(default)]
    pub hedges: Vec<TypstHedgeStructuralPatch>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
struct TypstNodeStructuralPatch {
    pub index: usize,
    #[serde(default)]
    pub pos: Option<TypstPlacementSpec>,
    #[serde(default)]
    pub shift: Option<TypstPointSpec>,
    /// Statements to set; a `null` value removes its statement.
    #[serde(default)]
    pub statements: BTreeMap<String, Option<String>>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
struct TypstEdgeStructuralPatch {
    pub index: usize,
    #[serde(default)]
    pub pos: Option<TypstPlacementSpec>,
    #[serde(default)]
    pub shift: Option<TypstPointSpec>,
    /// An omitted key keeps the label position; `null` clears it.
    #[serde(default, deserialize_with = "deserialize_present")]
    pub label_pos: Option<Option<TypstPointSpec>>,
    #[serde(default, deserialize_with = "deserialize_optional_f64")]
    pub label_angle: Option<f64>,
    #[serde(default, deserialize_with = "deserialize_optional_f64")]
    pub bend: Option<f64>,
    /// Statements to set; a `null` value removes its statement.
    #[serde(default)]
    pub statements: BTreeMap<String, Option<String>>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
struct TypstHedgeStructuralPatch {
    pub index: usize,
    #[serde(default)]
    pub statement: Option<String>,
    #[serde(default)]
    pub port_label: Option<String>,
    #[serde(default)]
    pub compass: Option<String>,
    #[serde(default)]
    pub route_points: Option<Vec<TypstPoint>>,
}

#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum TypstPointSpec {
    Point { x: TypstNumber, y: TypstNumber },
    Tuple(TypstNumber, TypstNumber),
    Text(String),
}

#[derive(Debug, Deserialize)]
pub struct TypstIndexedDataPatch {
    pub index: usize,
    #[serde(default)]
    pub data: Option<Vec<u8>>,
}

#[derive(Debug, Deserialize)]
pub struct TypstEdgeDataPatch {
    pub index: usize,
    #[serde(default)]
    pub data: Option<Vec<u8>>,
    #[serde(default)]
    pub source: Option<Vec<u8>>,
    #[serde(default)]
    pub sink: Option<Vec<u8>>,
}

#[derive(Debug, Deserialize)]
pub struct TypstNamedDataPatch {
    pub name: String,
    pub data: Vec<u8>,
}

#[derive(Debug, Deserialize)]
pub struct TypstJoinSpec {
    pub key: String,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstJoinOrigin {
    #[serde(default)]
    pub left: Option<usize>,
    #[serde(default)]
    pub right: Option<usize>,
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub struct TypstJoinResult {
    pub graph: Vec<u8>,
    pub nodes: Vec<TypstJoinOrigin>,
    pub edges: Vec<TypstJoinOrigin>,
    pub hedges: Vec<TypstJoinOrigin>,
}

pub fn encode_cbor<T: Serialize>(value: &T) -> Result<Vec<u8>, String> {
    let mut buffer = Vec::new();
    ciborium::ser::into_writer(value, &mut buffer).map_err(|err| err.to_string())?;
    Ok(buffer)
}

fn to_rkyv_bytes<T, const N: usize>(value: &T) -> Result<Vec<u8>, String>
where
    T: rkyv::Serialize<rkyv::ser::serializers::AllocSerializer<N>>,
{
    rkyv::to_bytes::<_, N>(value)
        .map(|bytes| bytes.to_vec())
        .map_err(|err| err.to_string())
}

fn decode_cbor<T: for<'de> Deserialize<'de>>(arg: &[u8], name: &str) -> Result<T, String> {
    ciborium::de::from_reader(arg).map_err(|err| format!("Failed to deserialize {name}: {err}"))
}

fn decode_subgraph(arg: &[u8]) -> Result<SuBitGraph, String> {
    let bytes = aligned_copy(arg);
    rkyv::from_bytes::<SuBitGraph>(&bytes)
        .map_err(|err| format!("Failed to deserialize archived subgraph: {err}"))
}

pub(crate) fn decode_typst_graph(arg: &[u8]) -> Result<TypstGraph, String> {
    let bytes = aligned_copy(arg);
    rkyv::from_bytes::<TypstGraph>(&bytes)
        .map_err(|err| format!("Failed to deserialize archived Typst graph: {err}"))
}

fn aligned_copy(bytes: &[u8]) -> rkyv::AlignedVec {
    let mut aligned = rkyv::AlignedVec::with_capacity(bytes.len());
    aligned.extend_from_slice(bytes);
    aligned
}

fn encode_typst_graph(graph: &TypstGraph) -> Result<Vec<u8>, String> {
    to_rkyv_bytes::<_, 4096>(graph)
}

/// Export the measured graph through serde rather than the build-specific archive.
/// The host computes a layout without taking ownership of Typst content or styles.
pub fn graph_layout_snapshot_bytes(arg: &[u8], options: &[u8]) -> Result<Vec<u8>, String> {
    use figment::providers::Serialized;
    use figment::{Figment, Profile};

    let mut graph = decode_typst_graph(arg)?;
    let options: ciborium::Value = decode_cbor(options, "layout options")?;
    graph.layout_config = Figment::from(Serialized::from(options, Profile::Default))
        .extract()
        .map_err(|error| format!("Invalid layout snapshot options: {error}"))?;
    graph.validate_layout()?;
    encode_cbor(&graph)
}

impl TypstGraph {
    /// Decode a measured snapshot. The node store serializes word-size
    /// independent labels, so WASM and native snapshots are interchangeable.
    pub fn from_layout_snapshot(snapshot: &serde_json::Value) -> Result<Self, String> {
        Self::deserialize(snapshot).map_err(|error| format!("Invalid layout snapshot: {error}"))
    }
}

/// Return the physical incidence passed to `graph_impred_seed`.
pub fn graph_impred_diagram_bytes(snapshot: &[u8]) -> Result<Vec<u8>, String> {
    let snapshot: serde_json::Value = decode_cbor(snapshot, "ImPrEd graph snapshot")?;
    let graph = TypstGraph::from_layout_snapshot(&snapshot)?;
    let diagram = graph.impred_diagram().map_err(|error| error.to_string())?;
    serde_json::to_vec(&diagram).map_err(|error| error.to_string())
}

/// Embedding-constrained seed for the JSON request `{diagram, scale,
/// external_sides}` built from `graph_impred_diagram`.
pub fn graph_impred_seed_bytes(request: &[u8]) -> Result<Vec<u8>, String> {
    let request: crate::SeedRequest = serde_json::from_slice(request)
        .map_err(|error| format!("Invalid embedding request JSON: {error}"))?;
    let seed = request.initialize()?;
    serde_json::to_vec(&seed).map_err(|error| error.to_string())
}

/// Relax a certified EC carrier while retaining native graph ownership.
/// The complete physical routes accompany the archived graph so Hobby never
/// interpolates an extra bookkeeping point at the half-edge storage boundary.
pub fn graph_impred_layout_bytes(
    snapshot: &[u8],
    seed: &[u8],
    options: &[u8],
) -> Result<Vec<u8>, String> {
    ImpredRun::start(snapshot, seed, options)?.result_bytes()
}

/// A native ImPrEd layout kept with its session, so a host can refine it in
/// warm passes, for example around measured label boxes.
pub struct ImpredRun {
    pub session: crate::impred_projection::ProjectionSession,
    pub layout: ImpredLayout,
    pub config: ImpredConfig,
}

impl ImpredRun {
    /// Project the snapshot onto the EC seed and solve with the Typst options.
    pub fn start(snapshot: &[u8], seed: &[u8], options: &[u8]) -> Result<Self, String> {
        let snapshot: serde_json::Value = decode_cbor(snapshot, "ImPrEd graph snapshot")?;
        let graph = TypstGraph::from_layout_snapshot(&snapshot)?;
        let options: serde_json::Value = decode_cbor(options, "ImPrEd layout options")?;
        let seed = serde_json::from_slice(seed)
            .map_err(|error| format!("Invalid EC layout seed: {error}"))?;
        Self::new(graph, seed, &options)
    }

    /// Seed the graph with its embedding-constrained drawing at the `impred-spacing`
    /// scale, as the Typst layout does, then solve.
    #[cfg(feature = "svg")]
    pub(crate) fn seeded(graph: TypstGraph, options: &serde_json::Value) -> Result<Self, String> {
        Self::seeded_impl(graph, options, None, |_, _| Ok(()))
    }

    /// Seed and solve ImPrEd while observing intermediate frames every `progress_every`
    /// solver iterations (plus step `0` and the final settled frame).
    #[cfg(feature = "svg")]
    pub(crate) fn seeded_with_progress(
        graph: TypstGraph,
        options: &serde_json::Value,
        progress_every: usize,
        progress: impl FnMut(usize, &ImpredLayout) -> Result<(), String>,
    ) -> Result<Self, String> {
        Self::seeded_impl(graph, options, Some(progress_every.max(1)), progress)
    }

    /// Seed the graph with its embedding-constrained drawing and return the
    /// prepared [`ImpredRun`] *before* running the solver (used by live
    /// [`crate::ImpredStream`] sessions).
    #[cfg(feature = "svg")]
    pub fn prepare_seeded(
        mut graph: TypstGraph,
        options: &serde_json::Value,
    ) -> Result<Self, String> {
        use crate::impred_projection::ProjectionSession;

        graph.layout_config = serde_json::from_value(options.clone())
            .map_err(|error| format!("invalid layout options: {error}"))?;
        let (config, attachment) = Self::options(options)?;
        graph.layout_config.spring.external_pull_attachment = attachment;
        if graph.layout_initialized {
            let session =
                ProjectionSession::from_layout(graph).map_err(|error| error.to_string())?;
            let layout = session.impred_layout().map_err(|error| error.to_string())?;
            return Ok(Self {
                session,
                layout,
                config,
            });
        }
        let diagram = graph.impred_diagram().map_err(|error| error.to_string())?;
        let request = crate::SeedRequest {
            diagram: serde_json::from_value(diagram).map_err(|error| error.to_string())?,
            scale: options
                .get("impred-spacing")
                .map_or(
                    Some(ImpredConfig::default().target),
                    serde_json::Value::as_f64,
                )
                .ok_or("ImPrEd spacing must be numeric")?,
            external_sides: true,
        };
        let seed =
            serde_json::to_value(request.initialize()?).map_err(|error| error.to_string())?;
        let (session, _) =
            ProjectionSession::initialize(graph, seed).map_err(|error| error.to_string())?;
        let layout = session.impred_layout().map_err(|error| error.to_string())?;
        Ok(Self {
            session,
            layout,
            config,
        })
    }

    #[cfg(feature = "svg")]
    fn seeded_impl(
        graph: TypstGraph,
        options: &serde_json::Value,
        progress_every: Option<usize>,
        mut progress: impl FnMut(usize, &ImpredLayout) -> Result<(), String>,
    ) -> Result<Self, String> {
        let mut prepared = Self::prepare_seeded(graph, options)?;
        prepared.config.progress_every = progress_every;
        prepared
            .layout
            .solve_with_progress(prepared.config, &mut progress)?;
        Ok(prepared)
    }

    /// Project the graph onto an EC seed and solve with `impred-*` options.
    fn new(
        graph: TypstGraph,
        seed: serde_json::Value,
        options: &serde_json::Value,
    ) -> Result<Self, String> {
        Self::new_with_progress(graph, seed, options, None, |_, _| Ok(()))
    }

    fn new_with_progress(
        mut graph: TypstGraph,
        seed: serde_json::Value,
        options: &serde_json::Value,
        progress_every: Option<usize>,
        mut progress: impl FnMut(usize, &ImpredLayout) -> Result<(), String>,
    ) -> Result<Self, String> {
        use crate::impred_projection::ProjectionSession;

        let (mut config, attachment) = Self::options(options)?;
        config.progress_every = progress_every;
        graph.layout_config.spring.external_pull_attachment = attachment;
        let (session, _) =
            ProjectionSession::initialize(graph, seed).map_err(|error| error.to_string())?;
        let mut layout = session.impred_layout().map_err(|error| error.to_string())?;
        layout.solve_with_progress(config, &mut progress)?;
        Ok(Self {
            session,
            layout,
            config,
        })
    }

    fn options(options: &serde_json::Value) -> Result<(ImpredConfig, f64), String> {
        let mut settings =
            serde_json::to_value(ImpredConfig::default()).map_err(|error| error.to_string())?;
        for (option, field) in [
            ("steps", "steps"),
            ("step-scale", "step_scale"),
            ("spacing", "target"),
            ("repulsion", "repulsion"),
            ("attraction", "attraction"),
            ("parallel-balance", "parallel_attraction_balance"),
            ("pull", "pull"),
            ("pull-balance", "pull_balance"),
            ("external-length", "external_length"),
            ("external-max-points", "external_max_points"),
            ("split-length-ratio", "split_length_ratio"),
            ("contract-chord-ratio", "contract_chord_ratio"),
            ("edge-clearance", "edge_clearance"),
            ("node-edge-strength", "node_edge_strength"),
            ("edge-repulsion", "edge_repulsion"),
            ("labels", "labels"),
            ("level", "level"),
        ] {
            if let Some(value) = options.get(format!("impred-{option}")) {
                settings[field] = value.clone();
            }
        }
        let config: ImpredConfig = serde_json::from_value(settings)
            .map_err(|error| format!("Invalid ImPrEd options: {error}"))?;
        let attachment = match options.get("impred-pull-attachment") {
            Some(value) => value
                .as_f64()
                .ok_or("ImPrEd attachment pull must be numeric")?,
            None => 4.0,
        };
        if !attachment.is_finite() || attachment < 0.0 {
            return Err("ImPrEd attachment pull must be finite and nonnegative".to_owned());
        }
        config.validate()?;
        Ok((config, attachment))
    }

    /// Continue from the current geometry without creating a new EC seed.
    #[cfg(feature = "svg")]
    pub(crate) fn refine(&mut self, options: &serde_json::Value) -> Result<(), String> {
        let mut graph = self
            .session
            .apply_impred_layout(&self.layout)
            .map_err(|error| error.to_string())?;
        graph.layout_initialized = true;
        *self = Self::seeded(graph, options)?;
        Ok(())
    }

    /// The layout graph and complete carriers, as `graph_impred_layout` returns.
    pub fn result_bytes(&self) -> Result<Vec<u8>, String> {
        let graph = self
            .session
            .apply_impred_layout(&self.layout)
            .map_err(|error| error.to_string())?;
        let carriers: Vec<Vec<_>> = self
            .layout
            .routes
            .iter()
            .map(|route| {
                route
                    .iter()
                    .map(|&point| self.layout.positions[point])
                    .collect()
            })
            .collect();
        #[derive(Serialize)]
        struct ResultGeometry {
            graph: Vec<u8>,
            carriers: Vec<Vec<[f64; 2]>>,
        }
        let result = ResultGeometry {
            graph: encode_typst_graph(&graph)?,
            carriers,
        };
        let mut bytes = Vec::new();
        ciborium::into_writer(&result, &mut bytes).map_err(|error| error.to_string())?;
        Ok(bytes)
    }
}

fn typst_graph_from_dot(dot: DotGraph) -> TypstGraph {
    TypstGraph::from_dot_with_layout_config(dot, LayoutConfig::default())
}

fn dot_bytes_from_typst_graph(graph: &TypstGraph) -> Result<rkyv::AlignedVec, String> {
    graph.to_dot_graph().to_rkyv_bytes::<4096>()
}

fn with_dot_view<T>(
    graph: &TypstGraph,
    callback: impl FnOnce(&ArchivedDotGraphView<'_>) -> Result<T, String>,
) -> Result<T, String> {
    let dot_bytes = dot_bytes_from_typst_graph(graph)?;
    let dot = DotGraph::archived_view(&dot_bytes)?;
    callback(&dot)
}

fn encode_subgraph(subgraph: &SuBitGraph) -> Result<Vec<u8>, String> {
    to_rkyv_bytes::<_, 256>(subgraph)
}

pub fn graph_from_spec_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let envelope: TypstGraphSpecEnvelope = ciborium::de::from_reader(arg)
        .map_err(|err| format!("Failed to deserialize graph spec: {err}"))?;
    encode_typst_graph(&TypstGraph::from_spec(envelope.into_graph()?)?)
}

impl TypstGraph {
    /// Build the graph a spec describes, as `graph.build` does in Typst.
    pub(crate) fn from_spec(spec: TypstGraphSpec) -> Result<Self, String> {
        let ids = spec.half_edge_ids();
        let routes = spec
            .edges
            .iter()
            .flat_map(|edge| edge.source.iter().chain(edge.sink.iter()))
            .map(|endpoint| {
                endpoint
                    .route_points
                    .iter()
                    .map(|point| {
                        if !point.x.is_finite() || !point.y.is_finite() {
                            return Err("route-points coordinates must be finite".to_string());
                        }
                        Ok(Point2::new(point.x, point.y))
                    })
                    .collect::<Result<Vec<_>, String>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut graph = typst_graph_from_dot(graph_from_spec(spec)?);
        for (id, route) in ids.into_iter().flatten().flatten().zip(routes) {
            graph.graph[id].route_points = route;
        }
        Ok(graph)
    }

    /// Node records in index order, as `graph.nodes` returns them.
    pub(crate) fn node_records(&self) -> Result<Vec<TypstDotNode>, String> {
        with_dot_view(self, |graph| {
            Ok(graph.vertex_data().map(node_view_to_output).collect())
        })
    }

    /// Edge records in index order, as `graph.edges` returns them.
    pub(crate) fn edge_records(&self) -> Result<Vec<TypstDotEdge>, String> {
        let edges = with_dot_view(self, |graph| {
            Ok(graph
                .edge_data()
                .map(|edge| edge_view_to_output(graph, edge))
                .collect::<Vec<_>>())
        })?;
        Ok(edges_with_route_points(self, edges))
    }
}

pub fn encode_graph_spec_bytes(spec: &TypstGraphSpec) -> Result<Vec<u8>, String> {
    encode_cbor(&TypstGraphSpecRefEnvelope {
        schema: GRAPH_SPEC_SCHEMA,
        version: GRAPH_SPEC_VERSION,
        graph: spec,
    })
}

pub fn graph_with_data_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let mut graph = decode_typst_graph(arg)?;
    let patch: TypstGraphDataPatch = decode_cbor(arg2, "graph data patch")?;
    apply_graph_data_patch(&mut graph, patch)?;
    encode_typst_graph(&graph)
}

pub fn graph_node_data_by_name_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let name: String = decode_cbor(arg2, "node name")?;
    let graph = decode_typst_graph(arg)?;
    let data = with_dot_view(&graph, |graph| {
        Ok(graph
            .vertex_data()
            .find(|node| {
                node.data
                    .name
                    .as_ref()
                    .is_some_and(|value| value.as_str() == name)
            })
            .ok_or_else(|| format!("No node named {name:?}"))?
            .data
            .payload
            .as_ref()
            .map(|value| value.to_vec()))
    })?;
    encode_cbor(&data)
}

pub fn graph_edge_data_by_name_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let name: String = decode_cbor(arg2, "edge name")?;
    let graph = decode_typst_graph(arg)?;
    let data = with_dot_view(&graph, |graph| {
        Ok(graph
            .edge_data()
            .find(|edge| archived_edge_name(*edge).as_deref() == Some(name.as_str()))
            .ok_or_else(|| format!("No edge named {name:?}"))?
            .data
            .payload
            .as_ref()
            .map(|value| value.to_vec()))
    })?;
    encode_cbor(&data)
}

pub fn graph_set_node_data_by_name_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let mut graph = decode_typst_graph(arg)?;
    let patch: TypstNamedDataPatch = decode_cbor(arg2, "named node data patch")?;
    let node = graph
        .graph
        .iter_nodes()
        .find_map(|(index, _, data)| {
            (data.name.as_deref() == Some(patch.name.as_str())).then_some(index)
        })
        .ok_or_else(|| format!("No node named {:?}", patch.name))?;
    graph.graph[node].data = Some(patch.data);
    encode_typst_graph(&graph)
}

pub fn graph_set_edge_data_by_name_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let mut graph = decode_typst_graph(arg)?;
    let patch: TypstNamedDataPatch = decode_cbor(arg2, "named edge data patch")?;
    let edge = graph
        .graph
        .iter_edges()
        .find_map(|(_, index, data)| {
            (data
                .data
                .statements
                .get(TYPST_EDGE_NAME_KEY)
                .map(String::as_str)
                == Some(patch.name.as_str()))
            .then_some(index)
        })
        .ok_or_else(|| format!("No edge named {:?}", patch.name))?;
    graph.graph[edge].data = Some(patch.data);
    encode_typst_graph(&graph)
}

pub fn graph_apply_structural_patches_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let mut graph = decode_typst_graph(arg)?;
    let patch: TypstGraphStructuralPatch = decode_cbor(arg2, "graph structural patch")?;
    apply_typst_graph_structural_patch(&mut graph, patch)?;
    encode_typst_graph(&graph)
}

fn apply_typst_graph_structural_patch(
    graph: &mut TypstGraph,
    patch: TypstGraphStructuralPatch,
) -> Result<(), String> {
    let mut node_positions = typst_node_positions(graph);
    let original_node_positions = node_positions.clone();
    let original_edge_positions = (0..graph.graph.n_edges())
        .map(|index| graph.graph[EdgeIndex(index)].pos)
        .collect::<Vec<_>>();
    let mut patched_node_positions = vec![false; graph.graph.node_bound()];
    let mut patched_edge_positions = vec![false; graph.graph.n_edges()];
    let mut refresh_positions = false;

    for node in patch.nodes {
        if node.index >= graph.graph.node_bound() {
            return Err(format!(
                "Node structural patch index {} is out of bounds for graph with {} nodes",
                node.index,
                graph.graph.node_bound()
            ));
        }

        let index = NodeIndex(node.index);
        if let Some(pos) = node.pos {
            let placement = pos.resolve(&node_positions, "node structural patch")?;
            if let Some(point) = placement.point {
                refresh_positions = true;
                patched_node_positions[node.index] = true;
                let previous = node_positions[node.index];
                node_positions[node.index] = if placement.merge_axes {
                    ResolvedPoint {
                        x: if point.x_set { point.x } else { previous.x },
                        y: if point.y_set { point.y } else { previous.y },
                        x_set: point.x_set || previous.x_set,
                        y_set: point.y_set || previous.y_set,
                    }
                } else {
                    point
                };
            }
            let statements = std::mem::take(&mut graph.graph[index].statements);
            graph.graph[index].statements =
                apply_placement_statements(statements, Some(&placement));
        }
        if let Some(shift) = node.shift {
            graph.graph[index]
                .statements
                .insert("shift".to_string(), shift.to_statement()?);
        }
        if point_statements_changed(&node.statements) {
            refresh_positions = true;
            patched_node_positions[node.index] = true;
        }
        let removed = patch_statements(&mut graph.graph[index].statements, node.statements);
        if removed.iter().any(|key| key == "shift") {
            graph.graph[index].shift = None;
        }
        if let Some((x, y)) = statement_point(&graph.graph[index].statements, "shift") {
            graph.graph[index].shift = Some(Vector2::new(x, y));
        }
    }

    for edge in patch.edges {
        if edge.index >= graph.graph.n_edges() {
            return Err(format!(
                "Edge structural patch index {} is out of bounds for graph with {} edges",
                edge.index,
                graph.graph.n_edges()
            ));
        }

        let index = EdgeIndex(edge.index);
        // Only fields this patch supplies are re-read from statements below:
        // the others keep their current values, which a layout may have
        // computed since their statements were authored.
        let patches_statement = |key: &str| {
            edge.statements
                .keys()
                .any(|existing| normalize_statement_key(existing) == key)
        };
        let shift_patched = edge.shift.is_some() || patches_statement("shift");
        let label_pos_patched = edge.label_pos.is_some() || patches_statement("label-pos");
        let label_pos_set_patched = patches_statement("label-pos-set");
        let label_angle_patched = edge.label_angle.is_some() || patches_statement("label-angle");
        let bend_patched = edge.bend.is_some() || patches_statement("bend");
        if let Some(pos) = edge.pos {
            let placement = pos.resolve(&node_positions, "edge structural patch")?;
            if placement.point.is_some() {
                refresh_positions = true;
                patched_edge_positions[edge.index] = true;
            }
            let statements = std::mem::take(&mut graph.graph[index].statements);
            graph.graph[index].statements =
                apply_placement_statements(statements, Some(&placement));
        }
        if let Some(shift) = edge.shift {
            graph.graph[index]
                .statements
                .insert("shift".to_string(), shift.to_statement()?);
        }
        // A patched label position is authored and a removed one is gone, so a
        // recorded layout-computed flag no longer applies to either, unless the
        // patch records one itself.
        if label_pos_patched {
            remove_dot_statement(&mut graph.graph[index].statements, "label-pos-set");
        }
        match edge.label_pos {
            Some(Some(label_pos)) => {
                graph.graph[index]
                    .statements
                    .insert("label-pos".to_string(), label_pos.to_statement()?);
            }
            Some(None) => graph.graph[index].replace_label_pos(None),
            None => {}
        }
        if let Some(label_angle) = edge.label_angle {
            graph.graph[index]
                .statements
                .insert("label-angle".to_string(), format!("{label_angle}rad"));
        }
        if let Some(bend) = edge.bend {
            graph.graph[index]
                .statements
                .insert("bend".to_string(), format!("{bend}rad"));
        }
        if point_statements_changed(&edge.statements) {
            refresh_positions = true;
            patched_edge_positions[edge.index] = true;
        }
        let removed = patch_statements(&mut graph.graph[index].statements, edge.statements);
        let data = &mut graph.graph[index];
        for key in &removed {
            clear_edge_statement_field(data, key);
        }
        if shift_patched {
            if let Some((x, y)) = statement_point(&data.statements, "shift") {
                data.shift = Some(Vector2::new(x, y));
            }
        }
        if label_pos_patched {
            refresh_label_pos_from_statements(data);
        } else if label_pos_set_patched && data.label_pos.is_some() {
            // A flag alone re-marks the current label position.
            if let Some(explicit) = statement_label_pos_set(&data.statements) {
                data.label_pos_explicit = explicit;
            }
        }
        if label_angle_patched {
            if let Some(angle) = statement_radians(&data.statements, "label-angle") {
                data.label_angle = Some(angle);
            }
        }
        if bend_patched {
            if let Some(bend) = statement_radians(&data.statements, "bend") {
                data.bend = Ok(Rad(bend));
                data.bend_explicit = true;
            }
        }
    }

    for hedge in patch.hedges {
        if hedge.index >= graph.graph.n_hedges() {
            return Err(format!(
                "Half-edge structural patch index {} is out of bounds for graph with {} half-edges",
                hedge.index,
                graph.graph.n_hedges()
            ));
        }

        let data = &mut graph.graph[Hedge(hedge.index)];
        if let Some(statement) = hedge.statement {
            data.statement = Some(statement);
        }
        if let Some(port_label) = hedge.port_label {
            data.port_label = Some(port_label);
        }
        if let Some(compass) = hedge.compass {
            data.compasspt = parse_compass(&compass)?.map(|compass| compass.to_string());
        }
        if let Some(points) = hedge.route_points {
            data.route_points = points
                .into_iter()
                .map(|point| {
                    if !point.x.is_finite() || !point.y.is_finite() {
                        return Err("route-points coordinates must be finite".to_string());
                    }
                    Ok(Point2::new(point.x, point.y))
                })
                .collect::<Result<_, String>>()?;
        }
    }

    if refresh_positions {
        refresh_structural_state_from_statements(graph);
        // Constraint metadata may still contain pre-layout seeds; only patched
        // points should replace their current solved coordinates.
        for (index, position) in original_node_positions.into_iter().enumerate() {
            if !patched_node_positions[index] {
                graph.graph[NodeIndex(index)].pos = Point2::new(position.x, position.y);
            }
        }
        for (index, position) in original_edge_positions.into_iter().enumerate() {
            if !patched_edge_positions[index] {
                graph.graph[EdgeIndex(index)].pos = position;
            }
        }
    }
    Ok(())
}

/// Sets each patched statement; a `None` value removes it instead. Returns the
/// normalized keys of the removed statements.
fn patch_statements(
    statements: &mut BTreeMap<String, String>,
    patch: BTreeMap<String, Option<String>>,
) -> Vec<String> {
    let mut removed = Vec::new();
    for (key, value) in patch {
        match value {
            Some(value) => {
                statements.insert(key, value);
            }
            None => {
                let key = normalize_statement_key(&key);
                remove_dot_statement(statements, &key);
                removed.push(key);
            }
        }
    }
    removed
}

/// Drops the edge geometry cached from a removed structural statement, so it
/// is not re-emitted by `to_dot` or edge records.
fn clear_edge_statement_field(edge: &mut TypstEdge, key: &str) {
    match key {
        "shift" => edge.shift = None,
        "label-pos" => edge.replace_label_pos(None),
        "label-angle" => edge.label_angle = None,
        "bend" => {
            edge.bend = Err(GeomError::NotComputed);
            edge.bend_explicit = false;
        }
        _ => {}
    }
}

/// Reads an edge's `label-pos-set` statement, if it records a flag.
fn statement_label_pos_set(statements: &BTreeMap<String, String>) -> Option<bool> {
    statement_map_value(statements, "label-pos-set")
        .and_then(|value| value.trim().trim_matches('"').parse::<bool>().ok())
}

/// Re-reads an edge's label position statement and whether it was authored.
fn refresh_label_pos_from_statements(edge: &mut TypstEdge) {
    if let Some((x, y)) = statement_point(&edge.statements, "label-pos") {
        edge.label_pos = Some(Point2::new(x, y));
        // Authored unless `to_dot` recorded a layout-computed position.
        edge.label_pos_explicit = statement_label_pos_set(&edge.statements).unwrap_or(true);
    }
}

fn point_statements_changed<V>(statements: &BTreeMap<String, V>) -> bool {
    statements.keys().any(|key| {
        matches!(
            normalize_statement_key(key).as_str(),
            "pos"
                | "pin"
                | "pos-x-set"
                | "pos-y-set"
                | "pos-mode"
                | "group-start-x"
                | "group-start-y"
        )
    })
}

fn typst_node_positions(graph: &TypstGraph) -> Vec<ResolvedPoint> {
    let mut positions = vec![ResolvedPoint::default(); graph.graph.node_bound()];
    for (index, _, node) in graph.graph.iter_nodes() {
        positions[index.0] = ResolvedPoint {
            x: node.pos.x,
            y: node.pos.y,
            x_set: true,
            y_set: true,
        };
    }
    positions
}

/// Re-solves point placements and constraints from statements. Shifts, label
/// positions, label angles, and bends are re-read only by the patches that
/// supply them.
fn refresh_structural_state_from_statements(graph: &mut TypstGraph) {
    let mut group_map = HashMap::new();
    for index in 0..graph.graph.node_bound() {
        let index = NodeIndex(index);
        let node = &mut graph.graph[index];
        let statements = node.statements.clone();
        refresh_point_state(
            LayoutPointIndex::Node(index),
            &statements,
            &mut node.pos,
            &mut node.constraints,
            &mut node.start_x,
            &mut node.start_y,
            &mut group_map,
        );
    }

    for index in 0..graph.graph.n_edges() {
        let index = EdgeIndex(index);
        let edge = &mut graph.graph[index];
        let statements = edge.statements.clone();
        refresh_point_state(
            LayoutPointIndex::Edge(index),
            &statements,
            &mut edge.pos,
            &mut edge.constraints,
            &mut edge.start_x,
            &mut edge.start_y,
            &mut group_map,
        );
    }
}

fn refresh_point_state(
    index: LayoutPointIndex,
    statements: &BTreeMap<String, String>,
    point: &mut Point2<f64>,
    constraints: &mut PointConstraint,
    start_x: &mut bool,
    start_y: &mut bool,
    group_map: &mut HashMap<String, LayoutPointIndex>,
) {
    let position = parse_statement_point(statements, "pos");
    let pin = statement_map_value(statements, "pin").and_then(|value| PinConstraint::parse(value));

    match pin {
        Some(pin) => {
            let (mut pin_point, pin_constraints) = pin.point_constraint(index, group_map);
            if let Some(position) = position {
                if !matches!(pin_constraints.x, Constraint::Fixed) && position.x_set {
                    pin_point.x = position.x;
                }
                if !matches!(pin_constraints.y, Constraint::Fixed) && position.y_set {
                    pin_point.y = position.y;
                }
                *start_x = position.x_set;
                *start_y = position.y_set;
            } else {
                *start_x = false;
                *start_y = false;
            }
            *point = pin_point;
            *constraints = pin_constraints;
        }
        None => {
            if let Some(position) = position {
                *point = Point2::new(position.x, position.y);
                // Parsed group placements keep their constraints in the graph
                // while exposing only the resolved point to structural maps.
                if statement_map_value(statements, "pos-mode")
                    .is_none_or(|mode| mode.trim().trim_matches('"') != "pin")
                {
                    *constraints = PointConstraint::default();
                }
                *start_x = position.x_set;
                *start_y = position.y_set;
            }
        }
    }
}

fn statement_point(statements: &BTreeMap<String, String>, key: &str) -> Option<(f64, f64)> {
    statement_map_value(statements, key).and_then(|value| parse_point_text(value))
}

fn statement_radians(statements: &BTreeMap<String, String>, key: &str) -> Option<f64> {
    statement_map_value(statements, key).and_then(|value| {
        value
            .trim()
            .trim_matches('"')
            .trim_end_matches("rad")
            .trim()
            .parse::<f64>()
            .ok()
    })
}

fn apply_graph_data_patch(
    graph: &mut TypstGraph,
    patch: TypstGraphDataPatch,
) -> Result<(), String> {
    if let Some(data) = patch.data {
        graph.data = Some(data);
    }

    for node in patch.nodes {
        if node.index >= graph.graph.node_bound() {
            return Err(format!(
                "Node data patch index {} is out of bounds for graph with {} nodes",
                node.index,
                graph.graph.node_bound()
            ));
        }
        if let Some(data) = node.data {
            graph.graph[NodeIndex(node.index)].data = Some(data);
        }
    }

    for edge in patch.edges {
        if edge.index >= graph.graph.n_edges() {
            return Err(format!(
                "Edge data patch index {} is out of bounds for graph with {} edges",
                edge.index,
                graph.graph.n_edges()
            ));
        }
        let edge_index = EdgeIndex(edge.index);
        let pair = graph
            .graph
            .iter_edges()
            .find_map(|(pair, index, _)| (index == edge_index).then_some(pair))
            .ok_or_else(|| format!("Edge data patch index {} could not be resolved", edge.index))?;

        if let Some(data) = edge.data {
            graph.graph[edge_index].data = Some(data);
        }
        if let Some(data) = edge.source {
            let hedge = endpoint_hedge(pair, Flow::Source, edge.index)?;
            graph.graph[hedge].data = Some(data);
        }
        if let Some(data) = edge.sink {
            let hedge = endpoint_hedge(pair, Flow::Sink, edge.index)?;
            graph.graph[hedge].data = Some(data);
        }
    }

    for hedge in patch.hedges {
        if hedge.index >= graph.graph.n_hedges() {
            return Err(format!(
                "Half-edge data patch index {} is out of bounds for graph with {} half-edges",
                hedge.index,
                graph.graph.n_hedges()
            ));
        }
        if let Some(data) = hedge.data {
            graph.graph[Hedge(hedge.index)].data = Some(data);
        }
    }

    Ok(())
}

fn endpoint_hedge(pair: HedgePair, side: Flow, edge_index: usize) -> Result<Hedge, String> {
    match (pair, side) {
        (HedgePair::Paired { source, .. } | HedgePair::Split { source, .. }, Flow::Source) => {
            Ok(source)
        }
        (HedgePair::Paired { sink, .. } | HedgePair::Split { sink, .. }, Flow::Sink) => Ok(sink),
        (HedgePair::Unpaired { hedge, flow }, side) if flow == side => Ok(hedge),
        (HedgePair::Unpaired { flow, .. }, side) => Err(format!(
            "Edge {edge_index} has only a {flow:?} endpoint, cannot patch {side:?} data"
        )),
    }
}

pub fn decode_graph_bytes_list(arg: &[u8]) -> Result<Vec<Vec<u8>>, String> {
    ciborium::de::from_reader(arg)
        .map_err(|err| format!("Failed to deserialize graph bytes list: {err}"))
}

pub fn graph_info_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let mut info = with_dot_view(&graph, |graph| Ok(graph_info(graph)))?;
    // DOT export omits layout keys and placement defaults; inspection retains
    // the parsed statements.
    info.global_statements = graph.global_statements;
    info.default_edge_statements = graph.default_edge_statements;
    info.default_node_statements = graph.default_node_statements;
    encode_cbor(&info)
}

pub fn graph_dot_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    encode_cbor(&graph.to_dot_graph().debug_dot())
}

pub fn graph_nodes_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    encode_cbor(&decode_typst_graph(arg)?.node_records()?)
}

pub fn graph_nodes_of_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let nodes = with_dot_view(&graph, |graph| {
        let subgraph = decode_subgraph_spec(graph, arg2)?;
        Ok(graph
            .vertex_data_of(&subgraph)
            .map(node_view_to_output)
            .collect::<Vec<_>>())
    })?;
    encode_cbor(&nodes)
}

pub fn graph_edges_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    encode_cbor(&decode_typst_graph(arg)?.edge_records()?)
}

pub fn graph_edges_of_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let edges = with_dot_view(&graph, |graph| {
        let subgraph = decode_subgraph_spec(graph, arg2)?;
        Ok(graph
            .edge_data_of(&subgraph)
            .map(|edge| edge_view_to_output(graph, edge))
            .collect::<Vec<_>>())
    })?;
    encode_cbor(&edges_with_route_points(&graph, edges))
}

pub fn graph_nodes_of_archived_subgraph_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let subgraph = decode_subgraph(arg2)?;
    if subgraph.size() != graph.n_hedges() {
        return Err(format!(
            "Archived subgraph has {} bits, but graph has {} half-edges; sizes must match",
            subgraph.size(),
            graph.n_hedges()
        ));
    }
    let nodes = with_dot_view(&graph, |graph| {
        Ok(graph
            .vertex_data_of(&subgraph)
            .map(node_view_to_output)
            .collect::<Vec<_>>())
    })?;
    encode_cbor(&nodes)
}

pub fn graph_edges_of_archived_subgraph_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let subgraph = decode_subgraph(arg2)?;
    if subgraph.size() != graph.n_hedges() {
        return Err(format!(
            "Archived subgraph has {} bits, but graph has {} half-edges; sizes must match",
            subgraph.size(),
            graph.n_hedges()
        ));
    }
    let edges = with_dot_view(&graph, |graph| {
        Ok(graph
            .edge_data_of(&subgraph)
            .map(|edge| edge_view_to_output(graph, edge))
            .collect::<Vec<_>>())
    })?;
    encode_cbor(&edges_with_route_points(&graph, edges))
}

pub fn graph_subgraph_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let subgraph = with_dot_view(&graph, |graph| decode_subgraph_spec(graph, arg2))?;
    encode_cbor(&subgraph.string_label())
}

pub fn graph_archived_subgraph_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let subgraph = with_dot_view(&graph, |graph| decode_subgraph_spec(graph, arg2))?;
    encode_subgraph(&subgraph)
}

pub fn graph_compass_subgraph_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let compass = decode_compass(arg2)?;
    let label = graph
        .to_dot_graph()
        .compass_subgraph::<SuBitGraph>(compass)
        .string_label();
    encode_cbor(&label)
}

pub fn graph_archived_compass_subgraph_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?;
    let compass = decode_compass(arg2)?;
    encode_subgraph(&graph.to_dot_graph().compass_subgraph::<SuBitGraph>(compass))
}

#[cfg(any(test, all(target_arch = "wasm32", feature = "typst-plugin")))]
pub(crate) fn subgraph_size_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let subgraph = decode_subgraph(arg)?;
    encode_cbor(&subgraph.size())
}

pub fn subgraph_label_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let subgraph = decode_subgraph(arg)?;
    encode_cbor(&subgraph.string_label())
}

pub fn subgraph_hedges_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let subgraph = decode_subgraph(arg)?;
    encode_cbor(
        &subgraph
            .included_iter()
            .map(|hedge| hedge.0)
            .collect::<Vec<_>>(),
    )
}

pub fn subgraph_contains_hedge_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
    let subgraph = decode_subgraph(arg)?;
    let hedge: usize = decode_cbor(arg2, "hedge index")?;
    encode_cbor(&subgraph.includes(&Hedge(hedge)))
}

pub fn graph_cycle_basis_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?.to_dot_graph();
    let (cycles, _) = graph.cycle_basis();
    let archived = cycles
        .into_iter()
        .map(|cycle| encode_subgraph(&cycle.filter))
        .collect::<Result<Vec<_>, _>>()?;
    encode_cbor(&archived)
}

pub fn graph_spanning_forests_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let graph = decode_typst_graph(arg)?.to_dot_graph();
    let forests = graph.all_spanning_forests_of(&graph.full_filter());
    let archived = forests
        .into_iter()
        .map(|forest| encode_subgraph(&forest))
        .collect::<Result<Vec<_>, _>>()?;
    encode_cbor(&archived)
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct TypstCutEntry {
    left: usize,
    right: usize,
    winding: usize,
}

#[derive(Debug, Serialize, Deserialize, PartialEq, Eq)]
struct TypstCutEdgeOrigin {
    edge: usize,
    segment: Option<usize>,
    winding: usize,
}

#[derive(Debug, Serialize, Deserialize, PartialEq, Eq)]
struct TypstCutBoundary {
    edge: usize,
    node: Option<usize>,
    hedge: usize,
    side: String,
    crossing: usize,
}

#[derive(Debug, Serialize, Deserialize)]
struct TypstCutResult {
    graph: Vec<u8>,
    nodes: Vec<Option<usize>>,
    edges: Vec<TypstCutEdgeOrigin>,
    hedges: Vec<Option<usize>>,
    boundaries: Vec<TypstCutBoundary>,
}

impl TypstEdge {
    fn cut_payload(&self) -> Option<ciborium::Value> {
        let mut bytes = self.data.as_deref()?;
        let value = ciborium::de::from_reader(&mut bytes).ok()?;
        bytes.is_empty().then_some(value)
    }

    fn cut_name(&self) -> Result<Option<String>, String> {
        let statement = statement_map_value(&self.statements, TYPST_EDGE_NAME_KEY);
        let mut name = statement.cloned();
        if let Some(ciborium::Value::Map(fields)) = self.cut_payload() {
            for (key, value) in fields {
                if key.as_text() != Some("name") || value == ciborium::Value::Null {
                    continue;
                }
                let value = value
                    .as_text()
                    .ok_or("Cut edge payload name must be text")?;
                if name.as_deref().is_some_and(|name| name != value) {
                    return Err("Conflicting cut edge names in statements and payload".into());
                }
                name = Some(value.to_owned());
            }
        }
        Ok(name)
    }

    fn cut_fragment(&self, name: String) -> Result<Self, String> {
        let mut statements = self.statements.clone();
        statements.retain(|key, _| {
            !is_edge_placement_key(key) && normalize_statement_key(key) != TYPST_EDGE_NAME_KEY
        });
        statements.insert(TYPST_EDGE_NAME_KEY.into(), name.clone());
        // Payloads are otherwise opaque. Only rewrite an existing CBOR name;
        // sidecar data keys and every other field retain their input meanings.
        let mut data = self.data.clone();
        if let Some(ciborium::Value::Map(mut fields)) = self.cut_payload() {
            let mut renamed = false;
            for (key, value) in &mut fields {
                if key.as_text() == Some("name") {
                    *value = ciborium::Value::Text(name.clone());
                    renamed = true;
                }
            }
            if renamed {
                data = Some(encode_cbor(&ciborium::Value::Map(fields))?);
            }
        }
        Ok(Self {
            data,
            statements,
            ..Self::default()
        })
    }
}

impl TypstCutEntry {
    fn endpoints(&self, graph: &TypstGraph) -> Result<(Hedge, Hedge, EdgeIndex), String> {
        if self.winding == 0 {
            return Err("Cut winding must be positive".into());
        }
        if self.left >= graph.n_hedges() || self.right >= graph.n_hedges() {
            return Err(format!(
                "Cut hedge pair ({}, {}) is out of bounds",
                self.left, self.right
            ));
        }
        let (left, right) = (Hedge(self.left), Hedge(self.right));
        if left == right || graph.inv(left) != right || graph.inv(right) != left {
            return Err(format!(
                "Cut hedges ({left}, {right}) must be paired inverses"
            ));
        }
        let (source, sink) = match graph.underlying_hedge_orientation(left) {
            Flow::Source => (left, right),
            Flow::Sink => (right, left),
        };
        Ok((source, sink, graph[&source]))
    }

    fn boundary(
        &self,
        edge: usize,
        node: Option<usize>,
        hedge: Hedge,
        crossing: usize,
    ) -> TypstCutBoundary {
        TypstCutBoundary {
            edge,
            node,
            hedge: hedge.0,
            side: if hedge.0 == self.left {
                "left"
            } else {
                "right"
            }
            .into(),
            crossing,
        }
    }
}

impl TypstGraph {
    fn validate_cut_topology(&self) -> Result<(), String> {
        // rkyv checks the archive's memory representation, not cross-index
        // invariants. Validate these before calling Linnet's indexing APIs.
        let invalid = || "Invalid cut input graph topology".to_string();
        let involution: &Involution = self.graph.as_ref();
        let mappings: Vec<_> = involution.iter().map(|(_, mapping)| mapping).collect();
        if mappings.len() != self.n_hedges()
            || self.iter_hedges().count() != self.n_hedges()
            || self.graph.node_store.n_hedges() != self.n_hedges()
        {
            return Err(invalid());
        }
        let mut edges = vec![false; self.n_edges()];
        for (index, mapping) in mappings.iter().enumerate() {
            let hedge = Hedge(index);
            let data = match mapping {
                InvolutiveMapping::Identity { data, .. } => data,
                InvolutiveMapping::Source { data, sink_idx } => {
                    if !matches!(mappings.get(sink_idx.0), Some(InvolutiveMapping::Sink { source_idx }) if *source_idx == hedge)
                    {
                        return Err(invalid());
                    }
                    data
                }
                InvolutiveMapping::Sink { source_idx } => {
                    if !matches!(mappings.get(source_idx.0), Some(InvolutiveMapping::Source { sink_idx, .. }) if *sink_idx == hedge)
                    {
                        return Err(invalid());
                    }
                    continue;
                }
            };
            let seen = edges.get_mut(data.data.0).ok_or_else(invalid)?;
            if std::mem::replace(seen, true) {
                return Err(invalid());
            }
        }
        if edges.contains(&false) {
            return Err(invalid());
        }
        self.check().map_err(|err| err.to_string())?;
        let mut hedges = vec![false; self.n_hedges()];
        for (node, neighbors, _) in self.iter_nodes() {
            for hedge in neighbors {
                let seen = hedges.get_mut(hedge.0).ok_or_else(invalid)?;
                if std::mem::replace(seen, true) || self.node_id(hedge) != node {
                    return Err(invalid());
                }
            }
        }
        if hedges.contains(&false) {
            return Err(invalid());
        }
        Ok(())
    }

    /// Cut each selected paired edge into source/sink stubs and `winding - 1`
    /// disconnected middle edges. All origins refer to the immediate input graph,
    /// indexed by output IDs. Segment/crossing order follows underlying flow, not
    /// superficial orientation or the caller's choice of left/right.
    /// Requests are capped at 64 MiB of graph bytes and 1 MiB of cut CBOR;
    /// nonempty cuts also bound each output ID space to 65,536 entries and
    /// estimated expanded storage (including node bitsets) to 64 MiB.
    pub fn cut_bytes(arg: &[u8], arg2: &[u8]) -> Result<Vec<u8>, String> {
        const MAX_BYTES: usize = 64 * 1024 * 1024;
        const MAX_ITEMS: usize = 65_536;
        let too_large = || "Cut exceeds topology or allocation limits".to_string();
        if arg.len() > MAX_BYTES || arg2.len() > 1024 * 1024 {
            return Err(too_large());
        }
        let mut remaining = arg2;
        let entries: Vec<TypstCutEntry> = ciborium::de::from_reader(&mut remaining)
            .map_err(|err| format!("Failed to deserialize cut entries: {err}"))?;
        if !remaining.is_empty() {
            return Err("Trailing bytes after cut entries CBOR array".into());
        }
        let mut graph = decode_typst_graph(arg)?;
        graph.validate_cut_topology()?;
        let (node_bound, n_edges, n_hedges) =
            (graph.node_bound(), graph.n_edges(), graph.n_hedges());
        let mut result = TypstCutResult {
            graph: Vec::new(),
            nodes: (0..node_bound).map(Some).collect(),
            edges: (0..n_edges)
                .map(|edge| TypstCutEdgeOrigin {
                    edge,
                    segment: None,
                    winding: 0,
                })
                .collect(),
            hedges: (0..n_hedges).map(Some).collect(),
            boundaries: Vec::new(),
        };
        if entries.is_empty() {
            result.graph = arg.to_vec();
            return encode_cbor(&result);
        }
        if entries.len() > n_edges {
            return Err("Cut selects more entries than input edges".into());
        }

        let mut selected = HashSet::new();
        let mut windings = 0usize;
        let mut estimated_bytes = arg.len();
        // Preflight before splitting or allocating in proportion to a winding.
        for entry in &entries {
            let (source, sink, edge) = entry.endpoints(&graph)?;
            if !selected.insert(edge) {
                return Err(format!("Duplicate cut selection for edge {edge}"));
            }
            windings = windings
                .checked_add(entry.winding)
                .filter(|n| *n <= MAX_ITEMS)
                .ok_or_else(too_large)?;
            let fragment_bytes = to_rkyv_bytes::<_, 256>(&graph[edge])?.len()
                + to_rkyv_bytes::<_, 256>(&graph[source])?.len()
                + to_rkyv_bytes::<_, 256>(&graph[sink])?.len()
                + 1024;
            estimated_bytes = entry
                .winding
                .checked_mul(fragment_bytes)
                .and_then(|bytes| estimated_bytes.checked_add(bytes))
                .filter(|bytes| *bytes <= MAX_BYTES)
                .ok_or_else(too_large)?;
        }
        let extra_endpoints = 2 * (windings - entries.len());
        let output_nodes = node_bound
            .checked_add(extra_endpoints)
            .filter(|n| *n <= MAX_ITEMS)
            .ok_or_else(too_large)?;
        let output_hedges = n_hedges
            .checked_add(extra_endpoints)
            .filter(|n| *n <= MAX_ITEMS)
            .ok_or_else(too_large)?;
        n_edges
            .checked_add(windings)
            .filter(|n| *n <= MAX_ITEMS)
            .ok_or_else(too_large)?;
        // The default vector node store uses one hedge bitset per node.
        let node_storage_bytes = output_nodes * output_hedges.div_ceil(8);
        if estimated_bytes
            .checked_add(node_storage_bytes)
            .is_none_or(|bytes| bytes > MAX_BYTES)
        {
            return Err(too_large());
        }

        let mut names: HashSet<String> = graph
            .iter_nodes()
            .filter_map(|(_, _, node)| node.name.clone())
            .collect();
        let mut edge_names = Vec::with_capacity(n_edges);
        for (_, edge, data) in graph.iter_edges() {
            let name = data.data.cut_name()?;
            names.extend(name.clone());
            edge_names.push(name.unwrap_or_else(|| format!("__linnest_cut_edge_{}", edge.0)));
        }
        let mut builder = HedgeGraphBuilder::<TypstEdge, TypstNode, TypstHedge>::new();
        let mut middle_origins = Vec::with_capacity(windings - entries.len());
        for entry in entries {
            let (source, sink, edge) = entry.endpoints(&graph)?;
            let original = graph[edge].clone();
            let orientation = graph.get_edge_data_full(source).orientation;
            graph.graph[source].route_points.clear();
            graph.graph[sink].route_points.clear();
            for segment in 0..=entry.winding {
                let name = format!("{}.{segment}", edge_names[edge.0]);
                if !names.insert(name.clone()) {
                    return Err(format!("Cut generated name collision: {name:?}"));
                }
                let mut fragment = original.cut_fragment(name)?;
                let origin = TypstCutEdgeOrigin {
                    edge: edge.0,
                    segment: Some(segment),
                    winding: entry.winding,
                };
                if segment == 0 {
                    fragment.from = Some((graph.node_id(source), source));
                    graph.graph[edge] = fragment;
                    result.edges[edge.0] = origin;
                    result
                        .boundaries
                        .push(entry.boundary(edge.0, None, source, 0));
                    continue;
                }
                if segment == entry.winding {
                    let last_edge = graph.n_edges();
                    fragment.to = Some((graph.node_id(sink), sink));
                    graph
                        .graph
                        .split_edge(sink, EdgeData::new(fragment, orientation))
                        .map_err(|err| err.to_string())?;
                    result.edges.push(origin);
                    result
                        .boundaries
                        .push(entry.boundary(last_edge, None, sink, segment - 1));
                    continue;
                }
                let middle_edge = n_edges + selected.len() + middle_origins.len();
                // Crossing endpoints carry the opposite original hedge's data:
                // a middle source continues the original sink's side of the previous
                // crossing, and its sink ends at the original source's side of the next.
                let [source_endpoint, sink_endpoint] =
                    [("source", sink), ("sink", source)].map(|(role, origin)| {
                        let name = format!("__linnest_cut_{}_{segment}_{role}", edge.0);
                        if !names.insert(name.clone()) {
                            return Err(format!("Cut generated name collision: {name:?}"));
                        }
                        let node = builder.add_node(TypstNode {
                            name: Some(name),
                            ..TypstNode::default()
                        });
                        let output_node = NodeIndex(result.nodes.len());
                        let output_hedge = Hedge(result.hedges.len());
                        result.nodes.push(None);
                        result.hedges.push(Some(origin.0));
                        let endpoint = Some((output_node, output_hedge));
                        let crossing = if role == "source" {
                            fragment.from = endpoint;
                            segment - 1
                        } else {
                            fragment.to = endpoint;
                            segment
                        };
                        result.boundaries.push(entry.boundary(
                            middle_edge,
                            Some(output_node.0),
                            origin,
                            crossing,
                        ));
                        let mut data = graph[origin].clone();
                        data.id = None;
                        data.from = 0;
                        data.to = 0;
                        Ok(HedgeData {
                            node,
                            data,
                            is_in_subgraph: false,
                        })
                    });
                builder.add_edge(source_endpoint?, sink_endpoint?, fragment, orientation);
                middle_origins.push(origin);
            }
        }
        if !middle_origins.is_empty() {
            graph
                .graph
                .append_disconnected_mut(builder.build())
                .map_err(|err| err.to_string())?;
        }
        result.edges.extend(middle_origins);
        result.graph = encode_typst_graph(&graph)?;
        encode_cbor(&result)
    }
}

pub fn graph_join_by_edge_key_bytes(
    arg: &[u8],
    arg2: &[u8],
    arg3: &[u8],
) -> Result<Vec<u8>, String> {
    let left_typst = decode_typst_graph(arg)?;
    let left_layout_config = left_typst.layout_config.clone();
    let left = left_typst.to_dot_graph();
    let right = decode_typst_graph(arg2)?.to_dot_graph();
    let spec: TypstJoinSpec = decode_cbor(arg3, "join spec")?;
    if spec.key.is_empty() {
        return Err("graph.join: key must not be empty".into());
    }
    validate_join_identities(&left.graph, &spec.key, false)?;
    validate_join_identities(&right.graph, &spec.key, false)?;
    validate_join_names(&left.graph, &right.graph)?;
    let left_nodes = left.graph.node_bound();
    let left_hedges = left.graph.iter_hedges().count();
    let left_map = edge_origin_map(&left.graph);
    let right_map = edge_origin_map(&right.graph);
    let mut global_data = left.global_data.clone();
    merge_global_data(&mut global_data, &right.global_data);
    let graph = left
        .graph
        .join(
            right.graph,
            |left_flow, left_data, right_flow, right_data| {
                left_flow == -right_flow
                    && statement_value(left_data, &spec.key)
                        .zip(statement_value(right_data, &spec.key))
                        .is_some_and(|(left, right)| left == right)
            },
            |left_flow, left_data, right_flow, right_data| {
                (
                    left_flow,
                    merge_edge_data(left_data, right_flow, right_data),
                )
            },
        )
        .map_err(|err| err.to_string())?;
    let graph = TypstGraph::from_dot_with_layout_config(
        DotGraph { global_data, graph },
        left_layout_config,
    );
    encode_join_result(graph, left_nodes, left_hedges, &left_map, &right_map)
}

pub fn graph_join_by_hedge_key_bytes(
    arg: &[u8],
    arg2: &[u8],
    arg3: &[u8],
) -> Result<Vec<u8>, String> {
    let left_typst = decode_typst_graph(arg)?;
    let left_layout_config = left_typst.layout_config.clone();
    let left = left_typst.to_dot_graph();
    let right = decode_typst_graph(arg2)?.to_dot_graph();
    let spec: TypstJoinSpec = decode_cbor(arg3, "join spec")?;
    validate_hedge_key(&spec.key)?;
    validate_join_identities(&left.graph, &spec.key, true)?;
    validate_join_identities(&right.graph, &spec.key, true)?;
    validate_join_names(&left.graph, &right.graph)?;
    let left_nodes = left.graph.node_bound();
    let left_hedges = left.graph.iter_hedges().count();
    let left_map = edge_origin_map(&left.graph);
    let right_map = edge_origin_map(&right.graph);
    let mut global_data = left.global_data.clone();
    merge_global_data(&mut global_data, &right.global_data);
    let graph = left
        .graph
        .join_with_hedge_data(
            right.graph,
            |_, left_flow, _, left_hedge, _, right_flow, _, right_hedge| {
                left_flow == -right_flow
                    && hedge_value(left_hedge, &spec.key)
                        .zip(hedge_value(right_hedge, &spec.key))
                        .is_some_and(|(left, right)| left == right)
            },
            |left_flow, left_data, right_flow, right_data| {
                (
                    left_flow,
                    merge_edge_data(left_data, right_flow, right_data),
                )
            },
        )
        .map_err(|err| err.to_string())?;
    let graph = TypstGraph::from_dot_with_layout_config(
        DotGraph { global_data, graph },
        left_layout_config,
    );
    encode_join_result(graph, left_nodes, left_hedges, &left_map, &right_map)
}

fn merge_edge_data(
    left: EdgeData<DotEdgeData>,
    _right_flow: Flow,
    right: EdgeData<DotEdgeData>,
) -> EdgeData<DotEdgeData> {
    let mut data = right.data;
    if left.data.payload.is_some() {
        data.payload = left.data.payload;
    }
    for (key, value) in left.data.statements {
        data.statements.insert(key, value);
    }
    for (key, value) in left.data.local_statements {
        data.local_statements.insert(key, value);
    }
    if left.data.edge_id.is_some() {
        data.edge_id = left.data.edge_id;
    }
    EdgeData::new(data, left.orientation)
}

fn merge_global_data(left: &mut GlobalData, right: &GlobalData) {
    if left.payload.is_none() {
        left.payload = right.payload.clone();
    }
    for (k, v) in &right.statements {
        left.statements
            .entry(k.clone())
            .or_insert_with(|| v.clone());
    }
    for (k, v) in &right.edge_statements {
        left.edge_statements
            .entry(k.clone())
            .or_insert_with(|| v.clone());
    }
    for (k, v) in &right.node_statements {
        left.node_statements
            .entry(k.clone())
            .or_insert_with(|| v.clone());
    }
}

fn validate_hedge_key(key: &str) -> Result<(), String> {
    matches!(key, "statement" | "compass" | "port-label" | "id")
        .then_some(())
        .ok_or_else(|| format!("graph.join: unsupported hedge key {key:?}"))
}

fn validate_join_identities(
    graph: &linnet::half_edge::HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
    key: &str,
    hedge_key: bool,
) -> Result<(), String> {
    let mut seen = HashSet::new();
    for (pair, _, data) in graph.iter_edges() {
        let HedgePair::Unpaired { hedge, flow } = pair else {
            continue;
        };
        let value = if hedge_key {
            hedge_value(&graph[hedge], key)
        } else {
            statement_value(data, key).map(str::to_owned)
        };
        let Some(value) = value else {
            continue;
        };
        if !seen.insert((flow, value.clone())) {
            return Err(format!(
                "graph.join: duplicate dangling identity ({flow:?}, {value:?})"
            ));
        }
    }
    Ok(())
}

fn validate_join_names(
    left: &linnet::half_edge::HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
    right: &linnet::half_edge::HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
) -> Result<(), String> {
    let names: HashSet<_> = left.iter_nodes().filter_map(|(_, _, n)| n.name()).collect();
    for (_, _, n) in right.iter_nodes() {
        if let Some(name) = n.name() {
            if names.contains(name) {
                return Err(format!("graph.join: duplicate node label {name:?}"));
            }
        }
    }
    let names: HashSet<_> = left
        .iter_edges()
        .filter_map(|(_, _, e)| {
            e.data
                .statements
                .get(TYPST_EDGE_NAME_KEY)
                .map(String::as_str)
        })
        .collect();
    for (_, _, e) in right.iter_edges() {
        if let Some(name) = e
            .data
            .statements
            .get(TYPST_EDGE_NAME_KEY)
            .map(String::as_str)
        {
            if names.contains(name) {
                return Err(format!("graph.join: duplicate edge label {name:?}"));
            }
        }
    }
    Ok(())
}

fn edge_origin_map(
    graph: &linnet::half_edge::HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
) -> HashMap<Hedge, usize> {
    let mut map = HashMap::new();
    for (pair, index, _) in graph.iter_edges() {
        match pair {
            HedgePair::Unpaired { hedge, .. } => {
                map.insert(hedge, index.0);
            }
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                map.insert(source, index.0);
                map.insert(sink, index.0);
            }
        }
    }
    map
}

fn encode_join_result(
    graph: TypstGraph,
    left_nodes: usize,
    left_hedges: usize,
    left_map: &HashMap<Hedge, usize>,
    right_map: &HashMap<Hedge, usize>,
) -> Result<Vec<u8>, String> {
    let graph_bytes = encode_typst_graph(&graph)?;
    let dot = graph.to_dot_graph();
    let nodes = (0..dot.node_bound())
        .map(|i| TypstJoinOrigin {
            left: (i < left_nodes).then_some(i),
            right: if i >= left_nodes {
                Some(i - left_nodes)
            } else {
                None
            },
        })
        .collect();
    let hedges = dot
        .iter_hedges()
        .map(|(h, _)| TypstJoinOrigin {
            left: (h.0 < left_hedges).then_some(h.0),
            right: if h.0 >= left_hedges {
                Some(h.0 - left_hedges)
            } else {
                None
            },
        })
        .collect();
    let edges = dot
        .iter_edges()
        .map(|(pair, _, _)| {
            let hs: Vec<_> = match pair {
                HedgePair::Unpaired { hedge, .. } => vec![hedge],
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    vec![source, sink]
                }
            };
            let li = hs
                .iter()
                .filter(|h| h.0 < left_hedges)
                .find_map(|h| left_map.get(h))
                .copied();
            let ri = hs
                .iter()
                .filter(|h| h.0 >= left_hedges)
                .find_map(|h| right_map.get(&Hedge(h.0 - left_hedges)))
                .copied();
            match (li, ri) {
                (Some(left), Some(right)) => TypstJoinOrigin {
                    left: Some(left),
                    right: Some(right),
                },
                (Some(index), None) => TypstJoinOrigin {
                    left: Some(index),
                    right: None,
                },
                (None, Some(index)) => TypstJoinOrigin {
                    left: None,
                    right: Some(index),
                },
                (None, None) => TypstJoinOrigin {
                    left: None,
                    right: None,
                },
            }
        })
        .collect();
    encode_cbor(&TypstJoinResult {
        graph: graph_bytes,
        nodes,
        edges,
        hedges,
    })
}

fn graph_info(graph: &ArchivedDotGraphView<'_>) -> TypstDotGraphInfo {
    let global_data = graph.global_data();
    TypstDotGraphInfo {
        name: global_data.name.as_str().to_string(),
        data: global_data.payload.as_ref().map(|value| value.to_vec()),
        global_statements: global_data
            .statements
            .iter()
            .map(|(key, value)| {
                (
                    normalize_statement_key(key.as_str()),
                    value.as_str().to_string(),
                )
            })
            .collect(),
        default_edge_statements: global_data
            .edge_statements
            .iter()
            .map(|(key, value)| {
                (
                    normalize_statement_key(key.as_str()),
                    value.as_str().to_string(),
                )
            })
            .collect(),
        default_node_statements: global_data
            .node_statements
            .iter()
            .map(|(key, value)| {
                (
                    normalize_statement_key(key.as_str()),
                    value.as_str().to_string(),
                )
            })
            .collect(),
    }
}

fn archived_edge_name(edge: ArchivedDotEdgeView<'_>) -> Option<String> {
    edge.data.statements.iter().find_map(|(key, value)| {
        (key.as_str() == TYPST_EDGE_NAME_KEY).then(|| value.as_str().to_string())
    })
}

fn graph_from_spec(spec: TypstGraphSpec) -> Result<DotGraph, String> {
    let node_count = spec.nodes.len();
    let mut builder = HedgeGraphBuilder::<DotEdgeData, DotVertexData, DotHedgeData>::new();
    let mut node_positions = Vec::with_capacity(node_count);
    let global_data = global_data_from_parts(
        spec.name,
        spec.data,
        spec.statements,
        spec.default_edge_statements,
        spec.default_node_statements,
    );

    for (node_index, node) in spec.nodes.into_iter().enumerate() {
        let placement = resolve_placement(node.pos.as_ref(), &node_positions, "node")?;
        let node_data = node_data_from_spec(&global_data, node, node_index, placement.as_ref());
        node_positions.push(
            placement
                .as_ref()
                .and_then(|placement| placement.point)
                .unwrap_or_else(|| resolved_point_from_statements(&node_data.statements)),
        );
        builder.add_node(node_data);
    }

    for edge in spec.edges {
        add_edge_to_builder(
            &global_data,
            &mut builder,
            node_count,
            &node_positions,
            edge,
        )?;
    }

    let mut graph = DotGraph {
        global_data,
        graph: builder.build::<NodeForest>(),
    };
    graph
        .apply_explicit_id_ordering()
        .map_err(|error| error.to_string())?;
    Ok(graph)
}

fn add_edge_to_builder(
    global_data: &GlobalData,
    builder: &mut DotBuilder,
    node_count: usize,
    node_positions: &[ResolvedPoint],
    edge: TypstEdgeSpec,
) -> Result<(), String> {
    let orientation = edge
        .orientation
        .as_deref()
        .map(parse_orientation)
        .transpose()?
        .unwrap_or(Orientation::Default);
    let has_statement_position = statement_map_value(&edge.statements, "pos").is_some()
        || statement_map_value(&global_data.edge_statements, "pos").is_some();
    let placement = resolve_placement(edge.pos.as_ref(), node_positions, "edge")?;
    let mut local_statements = apply_placement_statements(edge.statements, placement.as_ref());
    let midpoint = edge
        .source
        .as_ref()
        .zip(edge.sink.as_ref())
        .and_then(|(source, sink)| {
            if has_statement_position || placement.as_ref().is_some_and(|p| p.point.is_some()) {
                return None;
            }
            let (source, sink) = (
                node_positions.get(source.node)?,
                node_positions.get(sink.node)?,
            );
            (source.x_set && source.y_set && sink.x_set && sink.y_set).then_some(
                ResolvedPlacement {
                    merge_axes: false,
                    point: Some(ResolvedPoint {
                        x: (source.x + sink.x) / 2.0,
                        y: (source.y + sink.y) / 2.0,
                        x_set: false,
                        y_set: false,
                    }),
                    z: None,
                    pin: None,
                    mode: PlacementMode::Start,
                    group_start_x: false,
                    group_start_y: false,
                },
            )
        });
    local_statements = apply_placement_statements(local_statements, midpoint.as_ref());
    if let Some(name) = edge.name {
        local_statements.insert(TYPST_EDGE_NAME_KEY.to_owned(), name);
    }
    let edge_data = DotEdgeData {
        payload: edge.data,
        statements: merged_statements(&global_data.edge_statements, &local_statements),
        local_statements,
        edge_id: edge.id.map(linnet::half_edge::involution::EdgeIndex::from),
    };

    match (edge.source, edge.sink) {
        (Some(source), Some(sink)) => {
            let source = endpoint_spec_to_hedge_data(source, node_count)?;
            let sink = endpoint_spec_to_hedge_data(sink, node_count)?;
            builder.add_edge(source, sink, edge_data, orientation);
        }
        (Some(source), None) => {
            let source = endpoint_spec_to_hedge_data(source, node_count)?;
            let flow = edge
                .flow
                .as_deref()
                .map(parse_flow)
                .transpose()?
                .unwrap_or(Flow::Source);
            builder.add_external_edge(source, edge_data, orientation, flow);
        }
        (None, Some(sink)) => {
            let sink = endpoint_spec_to_hedge_data(sink, node_count)?;
            let flow = edge
                .flow
                .as_deref()
                .map(parse_flow)
                .transpose()?
                .unwrap_or(Flow::Sink);
            builder.add_external_edge(sink, edge_data, orientation, flow);
        }
        (None, None) => return Err("Graph edge must have a source or sink endpoint".into()),
    }

    Ok(())
}

fn global_data_from_parts(
    name: Option<String>,
    data: Option<Vec<u8>>,
    statements: BTreeMap<String, String>,
    edge_statements: BTreeMap<String, String>,
    node_statements: BTreeMap<String, String>,
) -> GlobalData {
    GlobalData {
        name: name.unwrap_or_else(|| "constructed".to_string()),
        payload: data,
        statements,
        edge_statements,
        node_statements,
    }
}

fn resolve_placement(
    placement: Option<&TypstPlacementSpec>,
    references: &[ResolvedPoint],
    context: &str,
) -> Result<Option<ResolvedPlacement>, String> {
    placement
        .map(|placement| placement.resolve(references, context))
        .transpose()
}

fn apply_placement_statements(
    mut statements: BTreeMap<String, String>,
    placement: Option<&ResolvedPlacement>,
) -> BTreeMap<String, String> {
    let Some(placement) = placement else {
        return statements;
    };

    if let Some((z, mode)) = placement.z {
        statements.remove("\"pos-z\"");
        statements.remove("\"pos-z-mode\"");
        statements.insert("pos-z".to_string(), z.to_string());
        statements.insert(
            "pos-z-mode".to_string(),
            match mode {
                PlacementMode::Start => "start",
                PlacementMode::Pin => "pin",
            }
            .to_string(),
        );
    }
    let Some(mut point) = placement.point else {
        return statements;
    };
    let mut pin = placement.pin.clone();
    let mut group_start = [placement.group_start_x, placement.group_start_y];
    if placement.merge_axes && (point.x_set || point.y_set) {
        let previous = resolved_point_from_statements(&statements);
        let previous_pin = statement_map_value(&statements, "pin")
            .and_then(|value| PinConstraint::parse(value))
            .map(|pin| match pin {
                PinConstraint::Fixed(x, y) => format!("x:{x},y:{y}"),
                PinConstraint::LinkBoth(group) => format!("x:@{group},y:@{group}"),
                pin => pin.to_string(),
            })
            .unwrap_or_default();
        let axes = [("x", point.x_set), ("y", point.y_set)];
        if !point.x_set {
            point.x = previous.x;
            point.x_set = previous.x_set;
            group_start[0] = parse_bool_statement(&statements, "group-start-x").unwrap_or(false);
        }
        if !point.y_set {
            point.y = previous.y;
            point.y_set = previous.y_set;
            group_start[1] = parse_bool_statement(&statements, "group-start-y").unwrap_or(false);
        }
        let mut pins = Vec::new();
        for (axis, supplied) in axes {
            let source = if supplied {
                pin.as_deref().unwrap_or_default()
            } else {
                &previous_pin
            };
            pins.extend(
                source
                    .split(',')
                    .filter(|part| part.starts_with(&format!("{axis}:")))
                    .map(str::to_owned),
            );
        }
        pin = (!pins.is_empty()).then(|| pins.join(","));
    }

    // Explicit XY placement replaces old pins, retaining omitted axes for maps;
    // inferred midpoints and Z-only patches must leave them intact.
    if point.x_set || point.y_set {
        statements.remove("pin");
        statements.remove("\"pin\"");
    }
    statements.insert("pos".to_string(), format!("{},{}", point.x, point.y));
    statements.insert("pos-x-set".to_string(), point.x_set.to_string());
    statements.insert("pos-y-set".to_string(), point.y_set.to_string());
    statements.insert(
        "pos-mode".to_string(),
        if pin.is_some() || placement.mode == PlacementMode::Pin {
            "pin"
        } else {
            "start"
        }
        .to_string(),
    );
    for (axis, starts_group) in ["x", "y"].into_iter().zip(group_start) {
        let key = format!("group-start-{axis}");
        statements.remove(&key);
        if starts_group {
            statements.insert(key, "true".to_string());
        }
    }
    if let Some(pin) = pin {
        statements.insert("pin".to_string(), pin);
    }

    statements
}

fn resolved_point_from_statements(statements: &BTreeMap<String, String>) -> ResolvedPoint {
    parse_statement_point(statements, "pos").unwrap_or_default()
}

fn parse_statement_point(
    statements: &BTreeMap<String, String>,
    attr: &str,
) -> Option<ResolvedPoint> {
    let value = statements.get(attr)?;
    let unquoted = value.trim().trim_matches('"');
    let cleaned = unquoted.trim().trim_matches(|c| c == '(' || c == ')');
    let parts: Vec<&str> = cleaned
        .split([',', ' '])
        .filter(|part| !part.is_empty())
        .collect();

    if parts.len() != 2 {
        return None;
    }

    let x = parts[0].trim().parse::<f64>().ok()?;
    let y = parts[1].trim().parse::<f64>().ok()?;
    Some(ResolvedPoint {
        x,
        y,
        x_set: parse_bool_statement(statements, "pos-x-set").unwrap_or(true),
        y_set: parse_bool_statement(statements, "pos-y-set").unwrap_or(true),
    })
}

fn parse_bool_statement(statements: &BTreeMap<String, String>, key: &str) -> Option<bool> {
    statements
        .get(key)
        .and_then(|value| value.trim().trim_matches('"').parse::<bool>().ok())
}

impl TypstPlacementSpec {
    fn resolve(
        &self,
        references: &[ResolvedPoint],
        context: &str,
    ) -> Result<ResolvedPlacement, String> {
        let z = self.z.map(TypstNumber::as_f64);
        if z.is_some_and(|z| !z.is_finite()) {
            return Err(format!("{context} placement z must be a finite number"));
        }
        let mut point = if let Some(reference) = self.reference {
            let reference = references.get(reference).ok_or_else(|| {
                format!("{context} placement references node {reference}, but it is not available")
            })?;
            ResolvedPoint {
                x: reference.x + self.dx.unwrap_or(0.0),
                y: reference.y + self.dy.unwrap_or(0.0),
                x_set: true,
                y_set: true,
            }
        } else {
            ResolvedPoint {
                x: self.dx.unwrap_or(0.0),
                y: self.dy.unwrap_or(0.0),
                x_set: self.dx.is_some(),
                y_set: self.dy.is_some(),
            }
        };

        let x_mode = self.x_mode.unwrap_or(self.mode);
        let y_mode = self.y_mode.unwrap_or(self.mode);
        let group_start_x = matches!(
            &self.x,
            Some(TypstPlacementCoord::Group(group)) if group.start.is_some() || point.x_set
        );
        let group_start_y = matches!(
            &self.y,
            Some(TypstPlacementCoord::Group(group)) if group.start.is_some() || point.y_set
        );
        let x_pin = self
            .x
            .as_ref()
            .map(|coord| coord.resolve("x", x_mode, &mut point))
            .transpose()?
            .flatten();
        let y_pin = self
            .y
            .as_ref()
            .map(|coord| coord.resolve("y", y_mode, &mut point))
            .transpose()?
            .flatten();

        let mut parts = Vec::new();
        if let Some(x_pin) = x_pin {
            parts.push(x_pin);
        } else if x_mode == PlacementMode::Pin && point.x_set {
            parts.push(format!("x:{}", point.x));
        }
        if let Some(y_pin) = y_pin {
            parts.push(y_pin);
        } else if y_mode == PlacementMode::Pin && point.y_set {
            parts.push(format!("y:{}", point.y));
        }

        let pin = if parts.is_empty() {
            if self.mode == PlacementMode::Pin
                && self.x_mode.is_none()
                && self.y_mode.is_none()
                && z.is_none()
            {
                return Err(format!(
                    "{context} pin placement must constrain x, y, z, or ref"
                ));
            }
            None
        } else {
            Some(parts.join(","))
        };

        let mode = if pin.is_some() {
            PlacementMode::Pin
        } else {
            PlacementMode::Start
        };

        Ok(ResolvedPlacement {
            merge_axes: self.merge_axes,
            // Depth-only placements must not synthesize or refresh XY state.
            point: (z.is_none() || point.x_set || point.y_set).then_some(point),
            z: z.map(|z| (z, self.z_mode.unwrap_or(self.mode))),
            pin,
            mode,
            group_start_x,
            group_start_y,
        })
    }
}

impl TypstPlacementCoord {
    fn resolve(
        &self,
        axis: &str,
        _mode: PlacementMode,
        point: &mut ResolvedPoint,
    ) -> Result<Option<String>, String> {
        match self {
            TypstPlacementCoord::Number(value) => {
                let value = value.as_f64();
                if axis == "x" {
                    point.x = value;
                    point.x_set = true;
                } else {
                    point.y = value;
                    point.y_set = true;
                }
                Ok(None)
            }
            TypstPlacementCoord::Group(group) => {
                if group.kind != "group" {
                    return Err(format!(
                        "placement {axis} coordinate expected graph.group(...), got kind {:?}",
                        group.kind
                    ));
                }
                if let Some(start) = group.start {
                    if axis == "x" {
                        point.x = start.as_f64();
                    } else {
                        point.y = start.as_f64();
                    }
                }
                if axis == "x" {
                    point.x_set = true;
                } else {
                    point.y_set = true;
                }
                Ok(Some(format!("{axis}:{}", group.pin_token()?)))
            }
        }
    }
}

impl TypstNumber {
    fn as_f64(self) -> f64 {
        match self {
            TypstNumber::Float(value) => value,
            TypstNumber::Signed(value) => value as f64,
            TypstNumber::Unsigned(value) => value as f64,
        }
    }
}

impl TypstPointSpec {
    fn to_statement(&self) -> Result<String, String> {
        match self {
            TypstPointSpec::Point { x, y } => Ok(format!("{},{}", x.as_f64(), y.as_f64())),
            TypstPointSpec::Tuple(x, y) => Ok(format!("{},{}", x.as_f64(), y.as_f64())),
            TypstPointSpec::Text(value) => {
                let value = value.trim();
                if parse_point_text(value).is_some() {
                    Ok(value.to_string())
                } else {
                    Err(format!(
                        "point value {value:?} must contain two numeric coordinates"
                    ))
                }
            }
        }
    }
}

fn parse_point_text(value: &str) -> Option<(f64, f64)> {
    let cleaned = value
        .trim()
        .trim_matches('"')
        .trim_matches(|c| c == '(' || c == ')');
    let parts: Vec<&str> = cleaned
        .split([',', ' '])
        .filter(|part| !part.is_empty())
        .collect();
    if parts.len() != 2 {
        return None;
    }
    Some((parts[0].parse().ok()?, parts[1].parse().ok()?))
}

impl TypstPlacementGroup {
    fn pin_token(&self) -> Result<String, String> {
        match self.side.as_deref() {
            None => Ok(format!("@{}", self.name)),
            Some("+") | Some("positive") => Ok(format!("@+{}", self.name)),
            Some("-") | Some("negative") => Ok(format!("@-{}", self.name)),
            Some(side) => Err(format!(
                "graph.group side must be none, \"+\", \"-\", \"positive\", or \"negative\", got {side:?}"
            )),
        }
    }
}

/// Deserializes a present key, including an explicit `null`, as `Some`, so
/// `#[serde(default)]` keeps "omitted" distinct from "cleared".
fn deserialize_present<'de, D, T>(deserializer: D) -> Result<Option<T>, D::Error>
where
    D: Deserializer<'de>,
    T: Deserialize<'de>,
{
    T::deserialize(deserializer).map(Some)
}

fn deserialize_optional_f64<'de, D>(deserializer: D) -> Result<Option<f64>, D::Error>
where
    D: Deserializer<'de>,
{
    Option::<TypstNumber>::deserialize(deserializer).map(|value| value.map(TypstNumber::as_f64))
}

fn node_data_from_spec(
    global_data: &GlobalData,
    node: TypstNodeSpec,
    default_index: usize,
    placement: Option<&ResolvedPlacement>,
) -> DotVertexData {
    DotVertexData {
        name: node.name,
        index: node.index.map(NodeIndex).or(Some(NodeIndex(default_index))),
        payload: node.data,
        statements: merged_statements(
            &global_data.node_statements,
            &apply_placement_statements(node.statements, placement),
        ),
    }
}

fn merged_statements(
    defaults: &BTreeMap<String, String>,
    local: &BTreeMap<String, String>,
) -> BTreeMap<String, String> {
    let mut statements = defaults.clone();
    statements.extend(local.clone());
    statements
}

fn endpoint_spec_to_hedge_data(
    endpoint: TypstEndpointSpec,
    node_count: usize,
) -> Result<HedgeData<DotHedgeData>, String> {
    if endpoint.node >= node_count {
        return Err(format!(
            "Endpoint references node {}, but graph has {node_count} nodes",
            endpoint.node
        ));
    }

    Ok(HedgeData {
        data: DotHedgeData {
            statement: endpoint.statement,
            id: endpoint.id.map(Hedge),
            payload: endpoint.data,
            port_label: endpoint.port_label,
            compasspt: endpoint
                .compass
                .as_deref()
                .map(parse_compass)
                .transpose()?
                .flatten(),
        },
        is_in_subgraph: endpoint.in_subgraph,
        node: NodeIndex(endpoint.node),
    })
}

fn parse_orientation(value: &str) -> Result<Orientation, String> {
    match value.trim().to_ascii_lowercase().as_str() {
        "default" | "forward" | "source" => Ok(Orientation::Default),
        "reversed" | "reverse" | "back" | "sink" => Ok(Orientation::Reversed),
        "undirected" | "none" => Ok(Orientation::Undirected),
        other => Err(format!("Invalid edge orientation: {other}")),
    }
}

fn parse_flow(value: &str) -> Result<Flow, String> {
    match value.trim().to_ascii_lowercase().as_str() {
        "source" | "out" | "outgoing" => Ok(Flow::Source),
        "sink" | "in" | "incoming" => Ok(Flow::Sink),
        other => Err(format!("Invalid external edge flow: {other}")),
    }
}

fn statement_value<'a>(data: EdgeData<&'a DotEdgeData>, key: &str) -> Option<&'a str> {
    data.data.statements.get(key).map(String::as_str)
}

fn hedge_value(data: &DotHedgeData, key: &str) -> Option<String> {
    match key {
        "statement" => data.statement.clone(),
        "port-label" => data.port_label.clone(),
        "compass" => data.compasspt.map(|compass| compass.to_string()),
        "id" => data.id.map(|id| id.0.to_string()),
        _ => None,
    }
}

fn node_view_to_output(vertex: ArchivedDotVertexView<'_>) -> TypstDotNode {
    let raw_statements = vertex
        .data
        .statements
        .iter()
        .map(|(key, value)| {
            (
                normalize_statement_key(key.as_str()),
                value.as_str().to_string(),
            )
        })
        .collect::<BTreeMap<_, _>>();

    TypstDotNode {
        node: vertex.node.0,
        name: vertex
            .data
            .name
            .as_ref()
            .map(|value| value.as_str().to_string()),
        data: vertex.data.payload.as_ref().map(|value| value.to_vec()),
        pos: parse_point(&raw_statements, "pos"),
        pos_x_set: parse_bool_statement(&raw_statements, "pos-x-set").unwrap_or(false),
        pos_y_set: parse_bool_statement(&raw_statements, "pos-y-set").unwrap_or(false),
        shift: parse_point(&raw_statements, "shift"),
        statements: public_statements(raw_statements),
    }
}

fn edge_view_to_output(
    graph: &ArchivedDotGraphView<'_>,
    edge: ArchivedDotEdgeView<'_>,
) -> TypstDotEdge {
    let raw_statements = edge
        .data
        .statements
        .iter()
        .map(|(key, value)| {
            (
                normalize_statement_key(key.as_str()),
                value.as_str().to_string(),
            )
        })
        .collect::<BTreeMap<_, _>>();
    let endpoints = graph.endpoints_of_edge(&edge);
    let label_pos = parse_point(&raw_statements, "label-pos");
    // Authored unless `to_dot` recorded a layout-computed position.
    let label_pos_set = label_pos.is_some()
        && parse_bool_statement(&raw_statements, "label-pos-set").unwrap_or(true);

    TypstDotEdge {
        edge: edge.edge.0,
        name: archived_edge_name(edge),
        data: edge.data.payload.as_ref().map(|value| value.to_vec()),
        orientation: orientation_to_string(edge.orientation).to_string(),
        source: endpoints.source.map(endpoint_to_output),
        sink: endpoints.sink.map(endpoint_to_output),
        pos: parse_point(&raw_statements, "pos"),
        pos_x_set: parse_bool_statement(&raw_statements, "pos-x-set").unwrap_or(false),
        pos_y_set: parse_bool_statement(&raw_statements, "pos-y-set").unwrap_or(false),
        shift: parse_point(&raw_statements, "shift"),
        label_pos,
        label_pos_set,
        label_angle: parse_rad(&raw_statements, "label-angle"),
        bend: parse_rad(&raw_statements, "bend"),
        statements: public_statements(raw_statements),
    }
}

fn public_statements(mut statements: BTreeMap<String, String>) -> BTreeMap<String, String> {
    for key in [
        "pos",
        "pos-x-set",
        "pos-y-set",
        "pos-mode",
        "group-start-x",
        "group-start-y",
        "pin",
        "label-pos-set",
        TYPST_EDGE_NAME_KEY,
    ] {
        statements.remove(key);
    }
    statements
}

fn endpoint_to_output(endpoint: ArchivedDotEndpointView<'_>) -> TypstDotEndpoint {
    TypstDotEndpoint {
        node: endpoint.node.0,
        hedge: endpoint.hedge.0,
        data: endpoint.data.payload.as_ref().map(|value| value.to_vec()),
        statement: endpoint
            .data
            .statement
            .as_ref()
            .map(|value| value.as_str().to_string()),
        port_label: endpoint
            .data
            .port_label
            .as_ref()
            .map(|value| value.as_str().to_string()),
        compass: endpoint
            .data
            .compasspt
            .as_ref()
            .copied()
            .map(compass_to_string),
        route_points: Vec::new(),
    }
}

fn edges_with_route_points(graph: &TypstGraph, mut edges: Vec<TypstDotEdge>) -> Vec<TypstDotEdge> {
    for edge in &mut edges {
        if let Some(source) = &mut edge.source {
            source.route_points = route_points_for_hedge(graph, source.hedge);
        }
        if let Some(sink) = &mut edge.sink {
            sink.route_points = route_points_for_hedge(graph, sink.hedge);
        }
    }
    edges
}

fn route_points_for_hedge(graph: &TypstGraph, hedge: usize) -> Vec<TypstPoint> {
    graph.graph[Hedge(hedge)]
        .route_points
        .iter()
        .map(|point| TypstPoint {
            x: point.x,
            y: point.y,
        })
        .collect()
}

fn decode_subgraph_spec(
    graph: &ArchivedDotGraphView<'_>,
    arg: &[u8],
) -> Result<linnet::half_edge::subgraph::SuBitGraph, String> {
    if let Ok(bits) = ciborium::de::from_reader::<Vec<bool>, _>(arg) {
        return graph.subgraph_from_bools(bits);
    }

    if let Ok(label) = ciborium::de::from_reader::<String, _>(arg) {
        return graph.subgraph_from_base62(&label);
    }

    let label = std::str::from_utf8(arg).map_err(|_| {
        "Subgraph must be provided as a CBOR-encoded bool list, a CBOR string, or UTF-8 bytes"
            .to_string()
    })?;
    graph.subgraph_from_base62(label)
}

fn decode_compass(arg: &[u8]) -> Result<Option<CompassPt>, String> {
    if let Ok(value) = ciborium::de::from_reader::<Option<String>, _>(arg) {
        let compass = match value {
            Some(value) => parse_compass(&value)?,
            None => None,
        };
        return Ok(compass);
    }

    if let Ok(value) = ciborium::de::from_reader::<String, _>(arg) {
        return parse_compass(&value);
    }

    let value = std::str::from_utf8(arg)
        .map_err(|_| "Compass must be provided as a CBOR string, CBOR none, or UTF-8 bytes")?;
    parse_compass(value)
}

fn parse_point(statements: &BTreeMap<String, String>, key: &str) -> Option<TypstPoint> {
    let value = statement_map_value(statements, key)?;
    let cleaned = value
        .trim()
        .trim_matches('"')
        .trim_matches(|c| c == '(' || c == ')');
    let parts: Vec<_> = cleaned
        .split([',', ' '])
        .filter(|part| !part.is_empty())
        .collect();

    if parts.len() != 2 {
        return None;
    }

    let x = parts[0].trim().parse::<f64>().ok()?;
    let y = parts[1].trim().parse::<f64>().ok()?;
    Some(TypstPoint { x, y })
}

fn parse_rad(statements: &BTreeMap<String, String>, key: &str) -> Option<f64> {
    statement_map_value(statements, key).and_then(|value| {
        value
            .trim()
            .trim_matches('"')
            .trim_end_matches("rad")
            .trim()
            .parse::<f64>()
            .ok()
    })
}

fn orientation_to_string(orientation: &ArchivedOrientation) -> &'static str {
    match orientation {
        ArchivedOrientation::Default => "default",
        ArchivedOrientation::Reversed => "reversed",
        ArchivedOrientation::Undirected => "undirected",
    }
}

/// Spells an archived compass byte, or `?` for an invalid one.
fn compass_to_string(compass: u8) -> String {
    CompassPt::try_from(compass).map_or_else(|_| "?".to_owned(), |compass| compass.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api;
    use crate::default_figment;
    use ciborium::Value;
    use serde_json::json;

    #[test]
    fn layout_snapshot_preserves_constraints_and_measured_fields() {
        let graph =
            TypstGraph::parse("digraph { a [pos=\"1,2!\",\"layout-width\"=3]; a -> b [id=0]; }")
                .unwrap();
        let bytes = encode_typst_graph(&graph).unwrap();
        let options =
            BTreeMap::from([("layout-algo", "impred"), ("external-pull-attachment", "4")]);
        let snapshot =
            graph_layout_snapshot_bytes(&bytes, &encode_cbor(&options).unwrap()).unwrap();
        let mut restored: TypstGraph = decode_cbor(&snapshot, "snapshot").unwrap();
        assert!(matches!(
            restored.layout_config.layout_algo,
            crate::LayoutAlgo::Impred
        ));
        assert_eq!(restored.layout_config.spring.external_pull_attachment, 4.0);
        assert_eq!(
            encode_cbor(&restored.graph).unwrap(),
            encode_cbor(&graph.graph).unwrap()
        );
        assert!(restored
            .layout_with_subgraph(None)
            .unwrap_err()
            .contains("shared Typst pipeline to prepare a constrained EC seed"));
    }

    #[test]
    fn layout_snapshot_is_word_size_independent() {
        let source = format!("digraph {{ {} }}", "a -> b;".repeat(36));
        let graph = TypstGraph::parse(&source).unwrap();
        let snapshot = serde_json::to_value(&graph).unwrap();
        // Bitvec's serde form embeds its storage word width, which differs
        // between WASM and native builds; the node store must not use it.
        assert!(!snapshot["graph"]["node_store"]
            .to_string()
            .contains("bitvec"));
        let restored = TypstGraph::from_layout_snapshot(&snapshot).unwrap();
        assert_eq!(
            encode_cbor(&restored).unwrap(),
            encode_cbor(&graph).unwrap()
        );
        let mut corrupt = snapshot;
        corrupt["graph"]["node_store"]["topology"]["label"][0] = json!(99);
        assert!(TypstGraph::from_layout_snapshot(&corrupt)
            .unwrap_err()
            .contains("Invalid layout snapshot"));
    }

    fn cut_fixture(orientation: Orientation) -> TypstGraph {
        let mut builder = DotBuilder::new();
        for (index, name) in ["b", "c", "isolated"].into_iter().enumerate() {
            builder.add_node(
                TypstNode {
                    name: Some(name.into()),
                    index: Some(NodeIndex(index)),
                    data: Some(vec![index as u8, 255]),
                    pos: Point2::new(index as f64, 4.0),
                    constraints: PointConstraint {
                        x: Constraint::Fixed,
                        y: Constraint::Fixed,
                    },
                    statements: BTreeMap::from([("pin".into(), "x:1,y:4".into())]),
                    ..TypstNode::default()
                }
                .to_dot(),
            );
        }
        for (index, name) in ["k", "uncut"].into_iter().enumerate() {
            let mut endpoints = [HedgeData::from(NodeIndex(0)), HedgeData::from(NodeIndex(1))];
            for (side, endpoint) in endpoints.iter_mut().enumerate() {
                endpoint.data = TypstHedge {
                    id: Some(2 * index + side),
                    data: Some(vec![index as u8, side as u8, 255]),
                    statement: Some(format!("weight={}", side + 2)),
                    port_label: Some(format!("port-{side}")),
                    compasspt: Some(if side == 0 { "ne" } else { "sw" }.into()),
                    ..TypstHedge::default()
                }
                .to_dot();
            }
            let [source, sink] = endpoints;
            let payload = BTreeMap::from([
                ("name", Value::Text(name.into())),
                ("data-key", Value::Integer((17 + index).into())),
                (
                    "nested",
                    Value::Array(vec![Value::Bytes(vec![0, 255]), Value::Bool(true)]),
                ),
            ]);
            let data = TypstEdge {
                data: Some(encode_cbor(&payload).unwrap()),
                pos: Point2::new(2.0, 3.0),
                start_x: true,
                start_y: true,
                shift: Some(Vector2::new(0.2, 0.3)),
                bend: Ok(Rad(0.4)),
                label_pos: Some(Point2::new(5.0, 6.0)),
                label_angle: Some(0.7),
                statements: BTreeMap::from([
                    (TYPST_EDGE_NAME_KEY.into(), name.into()),
                    ("pin".into(), "x:2,y:3".into()),
                    ("\"pos-z\"".into(), "5".into()),
                    ("pos-z-mode".into(), "pin".into()),
                    ("pos-mode".into(), "pin".into()),
                    ("group-start-x".into(), "true".into()),
                    ("group-start-y".into(), "true".into()),
                    ("route-points".into(), "stale".into()),
                    ("\"layout-label-gap\"".into(), "0.7".into()),
                    ("spring-length".into(), "2.5".into()),
                    ("source-color".into(), "red".into()),
                    ("sink-color".into(), "blue".into()),
                    ("custom".into(), "keep".into()),
                ]),
                ..TypstEdge::default()
            }
            .to_dot();
            builder.add_edge(source, sink, data, orientation);
        }
        builder.add_external_edge(
            NodeIndex(0),
            TypstEdge {
                data: Some(vec![255, 0, 128]),
                pos: Point2::new(7.0, 8.0),
                ..TypstEdge::default()
            }
            .to_dot(),
            Orientation::Reversed,
            Flow::Sink,
        );
        let global_data = global_data_from_parts(
            Some("cut-test".into()),
            Some(vec![128, 0, 255]),
            BTreeMap::from([
                ("eval".into(), "global".into()),
                ("custom".into(), "graph".into()),
            ]),
            BTreeMap::from([
                ("pin".into(), "x:9".into()),
                ("spring-length".into(), "2.5".into()),
            ]),
            BTreeMap::from([
                ("pin".into(), "y:8".into()),
                ("label".into(), "default".into()),
            ]),
        );
        let mut graph = typst_graph_from_dot(DotGraph {
            global_data,
            graph: builder.build(),
        });
        graph.layout_config =
            LayoutConfig::from_figment(&default_figment().merge(("viewport-w", 23.0))).unwrap();
        for index in 0..graph.n_hedges() {
            graph.graph[Hedge(index)].route_points = vec![Point2::new(index as f64, 1.0)];
            graph.graph[Hedge(index)].weight = index as f64 + 1.0;
        }
        graph
    }

    fn cut_result(graph: &TypstGraph, entries: &[TypstCutEntry]) -> Result<TypstCutResult, String> {
        let bytes = TypstGraph::cut_bytes(&encode_typst_graph(graph)?, &encode_cbor(&entries)?)?;
        decode_cbor(&bytes, "cut result")
    }

    #[test]
    fn weighted_cut_windings_orientations_payloads_and_origins() {
        for orientation in [
            Orientation::Default,
            Orientation::Reversed,
            Orientation::Undirected,
        ] {
            for winding in 1..=3 {
                for source_is_left in [false, true] {
                    let graph = cut_fixture(orientation);
                    let entry = TypstCutEntry {
                        left: usize::from(!source_is_left),
                        right: usize::from(source_is_left),
                        winding,
                    };
                    let result = cut_result(&graph, &[entry]).unwrap();
                    let output = decode_typst_graph(&result.graph).unwrap();
                    output.check().unwrap();
                    assert_eq!(output.n_live(), 3 + 2 * (winding - 1));
                    assert_eq!(output.n_edges(), 3 + winding);
                    assert_eq!(output.n_hedges(), 5 + 2 * (winding - 1));
                    assert_eq!(result.nodes.len(), output.node_bound());
                    assert_eq!(result.edges.len(), output.n_edges());
                    assert_eq!(result.hedges.len(), output.n_hedges());
                    assert_eq!(output.name, graph.name);
                    assert_eq!(output.data, graph.data);
                    assert_eq!(output.global_eval, graph.global_eval);
                    assert_eq!(output.global_statements, graph.global_statements);
                    assert_eq!(
                        output.default_node_statements,
                        graph.default_node_statements
                    );
                    assert_eq!(
                        output.default_edge_statements,
                        graph.default_edge_statements
                    );
                    assert_eq!(
                        encode_cbor(&output.layout_config).unwrap(),
                        encode_cbor(&graph.layout_config).unwrap()
                    );
                    assert_eq!(&result.nodes[..3], &[Some(0), Some(1), Some(2)]);
                    assert_eq!(
                        &result.hedges[..5],
                        &[Some(0), Some(1), Some(2), Some(3), Some(4)]
                    );
                    for (node, neighbors, data) in output.iter_nodes() {
                        if node.0 < 3 {
                            assert_eq!(
                                encode_cbor(data).unwrap(),
                                encode_cbor(&graph[node]).unwrap()
                            );
                            if node.0 == 2 {
                                assert_eq!(neighbors.count(), 0);
                            }
                        } else {
                            assert_eq!(result.nodes[node.0], None);
                            assert_eq!(neighbors.count(), 1);
                            assert!(data.data.is_none());
                            assert!(data.statements.is_empty());
                            assert!(data.index.is_none());
                        }
                    }
                    for (pair, edge, data) in output.iter_edges() {
                        let origin = &result.edges[edge.0];
                        if let Some(segment) = origin.segment {
                            assert_eq!(origin.edge, 0);
                            assert_eq!(origin.winding, winding);
                            assert_eq!(data.orientation, orientation);
                            let name = format!("k.{segment}");
                            assert_eq!(
                                data.data.cut_name().unwrap().as_deref(),
                                Some(name.as_str())
                            );
                            assert_eq!(data.data.statements[TYPST_EDGE_NAME_KEY], name);
                            let mut expected: BTreeMap<String, Value> =
                                decode_cbor(graph[EdgeIndex(0)].data.as_ref().unwrap(), "payload")
                                    .unwrap();
                            expected.insert("name".into(), Value::Text(name));
                            let actual: BTreeMap<String, Value> =
                                decode_cbor(data.data.data.as_ref().unwrap(), "payload").unwrap();
                            assert_eq!(actual, expected);
                            assert_eq!(data.data.statements.len(), 5);
                            // Seam stubs use the default clearance, not the
                            // parent edge's layout gap.
                            assert!(
                                statement_map_value(&data.data.statements, "layout-label-gap")
                                    .is_none()
                            );
                            for key in ["spring-length", "source-color", "sink-color", "custom"] {
                                assert_eq!(
                                    data.data.statements[key],
                                    graph[EdgeIndex(0)].statements[key]
                                );
                            }
                            assert!(matches!(data.data.constraints.x, Constraint::Free));
                            assert!(matches!(data.data.constraints.y, Constraint::Free));
                            assert_eq!(data.data.pos, Point2::new(0.0, 0.0));
                            assert!(
                                !data.data.start_x
                                    && !data.data.start_y
                                    && !data.data.bend_explicit
                            );
                            assert!(data.data.bend.is_err());
                            assert!(
                                data.data.shift.is_none()
                                    && data.data.label_pos.is_none()
                                    && data.data.label_angle.is_none()
                            );
                            if segment == 0 {
                                assert_eq!(edge.0, 0);
                                assert_eq!(
                                    pair,
                                    HedgePair::Unpaired {
                                        hedge: Hedge(0),
                                        flow: Flow::Source
                                    }
                                );
                                assert_eq!(data.data.from, Some((NodeIndex(0), Hedge(0))));
                                assert_eq!(data.data.to, None);
                            } else if segment == winding {
                                assert_eq!(edge.0, 3);
                                assert_eq!(
                                    pair,
                                    HedgePair::Unpaired {
                                        hedge: Hedge(1),
                                        flow: Flow::Sink
                                    }
                                );
                                assert_eq!(data.data.from, None);
                                assert_eq!(data.data.to, Some((NodeIndex(1), Hedge(1))));
                            } else {
                                assert_eq!(edge.0, 3 + segment);
                                let source = Hedge(5 + 2 * (segment - 1));
                                let sink = Hedge(source.0 + 1);
                                assert_eq!(pair, HedgePair::Paired { source, sink });
                                assert_eq!(data.data.from, Some((output.node_id(source), source)));
                                assert_eq!(data.data.to, Some((output.node_id(sink), sink)));
                                assert_eq!(result.hedges[source.0], Some(1));
                                assert_eq!(result.hedges[sink.0], Some(0));
                            }
                        } else {
                            assert_eq!(origin.edge, edge.0);
                            assert_eq!(origin.winding, 0);
                            assert_eq!(
                                encode_cbor(data.data).unwrap(),
                                encode_cbor(&graph[edge]).unwrap()
                            );
                        }
                    }
                    for (hedge, data) in output.iter_hedges() {
                        let mut expected = graph[Hedge(result.hedges[hedge.0].unwrap())].clone();
                        if hedge.0 < 2 || hedge.0 >= 5 {
                            expected.route_points.clear();
                        }
                        if hedge.0 >= 5 {
                            expected.id = None;
                            expected.from = 0;
                            expected.to = 0;
                        }
                        assert_eq!(encode_cbor(data).unwrap(), encode_cbor(&expected).unwrap());
                        if hedge.0 < 5 {
                            assert_eq!(output.node_id(hedge), graph.node_id(hedge));
                        }
                    }
                    let source_side = if source_is_left { "left" } else { "right" };
                    let sink_side = if source_is_left { "right" } else { "left" };
                    let mut expected = vec![(0, None, 0, source_side, 0)];
                    for segment in 1..winding {
                        expected.push((
                            3 + segment,
                            Some(3 + 2 * (segment - 1)),
                            1,
                            sink_side,
                            segment - 1,
                        ));
                        expected.push((
                            3 + segment,
                            Some(4 + 2 * (segment - 1)),
                            0,
                            source_side,
                            segment,
                        ));
                    }
                    expected.push((3, None, 1, sink_side, winding - 1));
                    let boundaries: Vec<_> = result
                        .boundaries
                        .iter()
                        .map(|b| (b.edge, b.node, b.hedge, b.side.as_str(), b.crossing))
                        .collect();
                    assert_eq!(boundaries, expected);
                    assert_eq!(boundaries.len(), 2 * winding);
                    let edges: Vec<TypstDotEdge> =
                        decode_cbor(&graph_edges_bytes(&result.graph).unwrap(), "edges").unwrap();
                    assert_eq!(edges.len(), result.edges.len());
                }
            }
        }
    }

    #[test]
    fn weighted_cut_can_be_relaid_out() {
        let graph = TypstGraph::parse(
            r#"digraph {
            a [pos="-2,0" pin="x:-2,y:0"]
            b [pos="2,0" pin="x:2,y:0"]
            a -> b [pos="0,0" pin="x:0,y:0" bend=0.3 "spring-length"=2]
        }"#,
        )
        .unwrap();
        let cut = cut_result(
            &graph,
            &[TypstCutEntry {
                left: 1,
                right: 0,
                winding: 3,
            }],
        )
        .unwrap();
        let before = decode_typst_graph(&cut.graph).unwrap();
        for algorithm in ["stable-layered", "force"] {
            let settings = encode_cbor(&BTreeMap::from([("layout-algo", algorithm)])).unwrap();
            let bytes = crate::api::layout_parsed_graph_bytes(&cut.graph, &settings).unwrap();
            let after = decode_typst_graph(&bytes).unwrap();
            after.check().unwrap();
            assert_eq!(after.n_live(), before.n_live());
            assert_eq!(after.n_hedges(), before.n_hedges());
            assert_eq!(after.n_edges(), before.n_edges());
            for ((pair, edge, data), (original_pair, original_edge, _)) in
                after.iter_edges().zip(before.iter_edges())
            {
                assert_eq!((pair, edge), (original_pair, original_edge));
                assert!(data.data.pos.x.is_finite() && data.data.pos.y.is_finite());
                assert_eq!(data.data.statements["spring-length"], "2");
            }
        }
    }

    #[test]
    fn weighted_cut_empty_spec_and_wire_shape() {
        for graph in [
            cut_fixture(Orientation::Default),
            TypstGraph::parse("digraph { isolated }").unwrap(),
            TypstGraph::parse("digraph {}").unwrap(),
        ] {
            let bytes = encode_typst_graph(&graph).unwrap();
            let wire =
                TypstGraph::cut_bytes(&bytes, &encode_cbor(&Vec::<TypstCutEntry>::new()).unwrap())
                    .unwrap();
            let fields: BTreeMap<String, Value> = decode_cbor(&wire, "wire fields").unwrap();
            assert_eq!(
                fields.keys().map(String::as_str).collect::<Vec<_>>(),
                ["boundaries", "edges", "graph", "hedges", "nodes"]
            );
            assert!(fields["graph"].is_array());
            let result: TypstCutResult = decode_cbor(&wire, "cut").unwrap();
            assert_eq!(result.graph, bytes);
            assert_eq!(
                result.nodes,
                (0..graph.node_bound()).map(Some).collect::<Vec<_>>()
            );
            assert_eq!(
                result.hedges,
                (0..graph.n_hedges()).map(Some).collect::<Vec<_>>()
            );
            assert!(result.boundaries.is_empty());
            for (edge, origin) in result.edges.iter().enumerate() {
                assert_eq!(
                    origin,
                    &TypstCutEdgeOrigin {
                        edge,
                        segment: None,
                        winding: 0
                    }
                );
            }
        }
    }

    #[test]
    fn weighted_cut_mixed_entries_and_immediate_origins() {
        let graph = cut_fixture(Orientation::Reversed);
        let result = cut_result(
            &graph,
            &[
                TypstCutEntry {
                    left: 2,
                    right: 3,
                    winding: 3,
                },
                TypstCutEntry {
                    left: 1,
                    right: 0,
                    winding: 2,
                },
            ],
        )
        .unwrap();
        let output = decode_typst_graph(&result.graph).unwrap();
        output.check().unwrap();
        let origins: Vec<_> = result
            .edges
            .iter()
            .map(|o| (o.edge, o.segment, o.winding))
            .collect();
        assert_eq!(
            origins,
            [
                (0, Some(0), 2),
                (1, Some(0), 3),
                (2, None, 0),
                (1, Some(3), 3),
                (0, Some(2), 2),
                (1, Some(1), 3),
                (1, Some(2), 3),
                (0, Some(1), 2),
            ]
        );
        assert_eq!(
            &result.hedges[5..],
            &[Some(3), Some(2), Some(3), Some(2), Some(1), Some(0)]
        );
        assert_eq!(result.boundaries.len(), 10);
        let pair = output[EdgeIndex(5)].from.unwrap().1;
        let recut = cut_result(
            &output,
            &[TypstCutEntry {
                left: pair.0,
                right: output.inv(pair).0,
                winding: 1,
            }],
        )
        .unwrap();
        let recut_graph = decode_typst_graph(&recut.graph).unwrap();
        assert_eq!(recut.edges[5].edge, 5);
        assert_eq!(recut.edges.last().unwrap().edge, 5);
        assert_eq!(
            recut_graph[EdgeIndex(5)].cut_name().unwrap().as_deref(),
            Some("uncut.1.0")
        );
        assert_eq!(
            recut.hedges,
            (0..output.n_hedges()).map(Some).collect::<Vec<_>>()
        );
        assert_eq!(
            recut.nodes,
            (0..output.node_bound()).map(Some).collect::<Vec<_>>()
        );
    }

    #[test]
    fn archived_subgraph_size_requires_exact_mask_length() {
        let graph = cut_fixture(Orientation::Default);
        let graph_bytes = encode_typst_graph(&graph).unwrap();
        let n_hedges = graph.n_hedges();
        for size in [0, 1, n_hedges - 1, n_hedges, n_hedges + 1, 64, 65] {
            let mask = SuBitGraph::empty(size);
            let bytes = encode_subgraph(&mask).unwrap();
            let size_bytes = subgraph_size_bytes(&bytes).unwrap();
            assert_eq!(
                decode_cbor::<usize>(&size_bytes, "subgraph size").unwrap(),
                size
            );
            for read in [
                graph_nodes_of_archived_subgraph_bytes,
                graph_edges_of_archived_subgraph_bytes,
            ] {
                let result = read(&graph_bytes, &bytes);
                if size == n_hedges {
                    let selected: Vec<Value> = decode_cbor(&result.unwrap(), "selection").unwrap();
                    assert!(selected.is_empty());
                } else {
                    assert_eq!(
                        result.unwrap_err(),
                        format!(
                            "Archived subgraph has {size} bits, but graph has {n_hedges} half-edges; sizes must match"
                        )
                    );
                }
            }
        }
        assert!(subgraph_size_bytes(&[255]).is_err());
    }

    #[test]
    fn weighted_cut_rejects_trailing_cbor() {
        let graph = encode_typst_graph(&cut_fixture(Orientation::Default)).unwrap();
        let specs = [
            encode_cbor(&Vec::<TypstCutEntry>::new()).unwrap(),
            encode_cbor(&[TypstCutEntry {
                left: 0,
                right: 1,
                winding: 2,
            }])
            .unwrap(),
            vec![0x9f, 0xff],
        ];
        for spec in specs {
            assert!(TypstGraph::cut_bytes(&graph, &spec).is_ok());
            for trailing in [0x00, 0x80, 0xf6, 0xff] {
                let mut bytes = spec.clone();
                bytes.push(trailing);
                assert_eq!(
                    TypstGraph::cut_bytes(&graph, &bytes).unwrap_err(),
                    "Trailing bytes after cut entries CBOR array"
                );
            }
        }
    }

    #[test]
    fn weighted_cut_invalid_specs_are_errors() {
        let graph = cut_fixture(Orientation::Default);
        for (left, right, winding, message) in [
            (0, 1, 0, "positive"),
            (0, 0, 1, "paired inverses"),
            (0, 3, 1, "paired inverses"),
            (4, 4, 1, "paired inverses"),
            (0, 5, 1, "out of bounds"),
            (usize::MAX, 1, 1, "out of bounds"),
            (0, 1, usize::MAX, "limits"),
            (0, 1, 65_536, "limits"),
            (0, 1, 20_000, "limits"),
        ] {
            let error = cut_result(
                &graph,
                &[TypstCutEntry {
                    left,
                    right,
                    winding,
                }],
            )
            .unwrap_err();
            assert!(error.contains(message), "{error}");
        }
        let error = cut_result(
            &graph,
            &[
                TypstCutEntry {
                    left: 0,
                    right: 1,
                    winding: 1,
                },
                TypstCutEntry {
                    left: 1,
                    right: 0,
                    winding: 2,
                },
            ],
        )
        .unwrap_err();
        assert!(error.contains("Duplicate"), "{error}");
        let bytes = encode_typst_graph(&graph).unwrap();
        for value in [
            Value::Null,
            Value::Map(vec![]),
            Value::Array(vec![Value::Null]),
            Value::Array(vec![Value::Map(vec![])]),
        ] {
            assert!(TypstGraph::cut_bytes(&bytes, &encode_cbor(&value).unwrap()).is_err());
        }
        for value in [
            Value::Integer((-1).into()),
            Value::Float(1.5),
            Value::Text("2".into()),
            Value::Null,
        ] {
            let entries = [BTreeMap::from([
                ("left", Value::Integer(0.into())),
                ("right", Value::Integer(1.into())),
                ("winding", value),
            ])];
            assert!(TypstGraph::cut_bytes(&bytes, &encode_cbor(&entries).unwrap()).is_err());
        }
        assert!(
            TypstGraph::cut_bytes(&bytes, &[0x9b, 255, 255, 255, 255, 255, 255, 255, 255]).is_err()
        );
        assert!(TypstGraph::cut_bytes(&bytes, &[255]).is_err());
        assert!(TypstGraph::cut_bytes(&[255], &[0x80]).is_err());
    }

    #[test]
    fn weighted_cut_rejects_malformed_archived_topology() {
        for field in ["source_idx", "sink_idx", "source", "sink", "edge-index"] {
            let graph = cut_fixture(Orientation::Default);
            let mut value: Value = decode_cbor(&encode_cbor(&graph).unwrap(), "graph").unwrap();
            let mut pending = vec![&mut value];
            let mut changed = false;
            while let Some(value) = pending.pop() {
                match value {
                    Value::Map(fields) => {
                        let edge_data = fields
                            .iter()
                            .any(|(key, _)| key.as_text() == Some("orientation"));
                        for (key, value) in fields {
                            if key.as_text() == Some(field)
                                || (field == "edge-index"
                                    && edge_data
                                    && key.as_text() == Some("data")
                                    && value.is_integer())
                            {
                                *value = Value::Integer(u64::MAX.into());
                                changed = true;
                            } else {
                                pending.push(value);
                            }
                        }
                    }
                    Value::Array(values) => pending.extend(values),
                    _ => {}
                }
            }
            assert!(changed, "No serialized {field} found");
            let graph: TypstGraph =
                decode_cbor(&encode_cbor(&value).unwrap(), "corrupt graph").unwrap();
            assert!(cut_result(
                &graph,
                &[TypstCutEntry {
                    left: 0,
                    right: 1,
                    winding: 2
                }]
            )
            .is_err());
        }
        let mut graph = cut_fixture(Orientation::Default);
        graph.graph.node_store = HedgeGraphBuilder::<TypstEdge, TypstNode, TypstHedge>::new()
            .build::<NodeForest>()
            .node_store;
        assert!(cut_result(
            &graph,
            &[TypstCutEntry {
                left: 0,
                right: 1,
                winding: 2
            }]
        )
        .is_err());
    }

    #[test]
    fn weighted_cut_names_do_not_overwrite_user_names() {
        for collision in 0..5 {
            let mut graph = cut_fixture(Orientation::Default);
            match collision {
                0 => {
                    graph.graph[NodeIndex(2)].name = Some("k.2".into());
                }
                1 => {
                    graph.graph[NodeIndex(2)].name = Some("__linnest_cut_0_1_source".into());
                }
                2 => {
                    graph.graph[EdgeIndex(1)].data = None;
                    graph.graph[EdgeIndex(1)]
                        .statements
                        .insert(TYPST_EDGE_NAME_KEY.into(), "k.0".into());
                }
                3 => {
                    graph.graph[EdgeIndex(1)]
                        .statements
                        .remove(TYPST_EDGE_NAME_KEY);
                    graph.graph[EdgeIndex(1)].data =
                        Some(encode_cbor(&BTreeMap::from([("name", "k.1")])).unwrap());
                }
                _ => {
                    graph.graph[EdgeIndex(0)].data =
                        Some(encode_cbor(&BTreeMap::from([("name", "different")])).unwrap());
                }
            }
            let error = cut_result(
                &graph,
                &[TypstCutEntry {
                    left: 0,
                    right: 1,
                    winding: 2,
                }],
            )
            .unwrap_err();
            assert!(
                error.contains(if collision == 4 {
                    "Conflicting"
                } else {
                    "collision"
                }),
                "{error}"
            );
        }
        for payload_only in [false, true] {
            let mut graph = cut_fixture(Orientation::Default);
            if payload_only {
                graph.graph[EdgeIndex(0)]
                    .statements
                    .remove(TYPST_EDGE_NAME_KEY);
            } else {
                graph.graph[EdgeIndex(0)].data = Some(vec![255, 0, 128]);
            }
            let result = cut_result(
                &graph,
                &[TypstCutEntry {
                    left: 0,
                    right: 1,
                    winding: 2,
                }],
            )
            .unwrap();
            let output = decode_typst_graph(&result.graph).unwrap();
            for edge in [0, 3, 4] {
                assert!(output[EdgeIndex(edge)]
                    .cut_name()
                    .unwrap()
                    .unwrap()
                    .starts_with("k."));
                if !payload_only {
                    assert_eq!(output[EdgeIndex(edge)].data, graph[EdgeIndex(0)].data);
                }
            }
        }
    }

    #[test]
    fn weighted_cut_preserves_opaque_and_unnamed_payloads() {
        let mut trailing = encode_cbor(&BTreeMap::from([("name", "opaque-prefix")])).unwrap();
        trailing.push(255);
        for payload in [
            None,
            Some(vec![255]),
            Some(trailing),
            Some(encode_cbor(&vec![1, 2, 3]).unwrap()),
        ] {
            let mut graph = cut_fixture(Orientation::Undirected);
            graph.graph[EdgeIndex(0)]
                .statements
                .remove(TYPST_EDGE_NAME_KEY);
            graph.graph[EdgeIndex(0)].data = payload.clone();
            let result = cut_result(
                &graph,
                &[TypstCutEntry {
                    left: 0,
                    right: 1,
                    winding: 2,
                }],
            )
            .unwrap();
            let output = decode_typst_graph(&result.graph).unwrap();
            for edge in [0, 3, 4] {
                let segment = result.edges[edge].segment.unwrap();
                assert_eq!(
                    output[EdgeIndex(edge)].cut_name().unwrap(),
                    Some(format!("__linnest_cut_edge_0.{segment}"))
                );
                assert_eq!(output[EdgeIndex(edge)].data, payload);
            }
        }
    }

    #[test]
    fn weighted_cut_self_loop_and_reordered_hedges() {
        let mut dot = TypstGraph::parse("digraph { a -> a }")
            .unwrap()
            .to_dot_graph();
        dot.graph[Hedge(0)].id = Some(Hedge(1));
        dot.graph[Hedge(1)].id = Some(Hedge(0));
        dot.apply_explicit_id_ordering().unwrap();
        let graph = typst_graph_from_dot(dot);
        let (pair, edge, _) = graph.iter_edges().next().unwrap();
        let HedgePair::Paired { source, sink } = pair else {
            panic!("Expected self-loop");
        };
        assert_eq!((source, sink), (Hedge(1), Hedge(0)));
        let result = cut_result(
            &graph,
            &[TypstCutEntry {
                left: sink.0,
                right: source.0,
                winding: 3,
            }],
        )
        .unwrap();
        let output = decode_typst_graph(&result.graph).unwrap();
        output.check().unwrap();
        assert_eq!(output[edge].from, Some((NodeIndex(0), source)));
        assert_eq!(output[EdgeIndex(1)].to, Some((NodeIndex(0), sink)));
        assert_eq!(result.nodes[0], Some(0));
        assert!(output[edge].cut_name().unwrap().unwrap().ends_with(".0"));
    }

    #[test]
    fn layered_routes_and_positions_survive_serialized_zero_step_force_passes() {
        for shifted in [false, true] {
            let mut graph = TypstGraph::parse(
                "digraph { a -> b; b -> c; c -> d; a -> d; ext [style=invis]; ext -> a; d -> ext; }",
            )
            .unwrap();
            graph.layout_config.layout_algo = crate::LayoutAlgo::Dot;
            graph.layout_config.label_steps = 0;
            if shifted {
                graph.graph[NodeIndex(1)].shift = Some(Vector2::new(0.375, -0.625));
                for index in 0..graph.n_edges() {
                    graph.graph[EdgeIndex(index)].shift = Some(Vector2::new(-0.25, 0.5));
                }
            }
            graph.layout_with_subgraph(None).unwrap();
            let positions = |graph: &TypstGraph| {
                let nodes = (0..graph.node_bound())
                    .map(|index| graph.graph[NodeIndex(index)].pos)
                    .collect::<Vec<_>>();
                let edges = (0..graph.n_edges())
                    .map(|index| graph.graph[EdgeIndex(index)].pos)
                    .collect::<Vec<_>>();
                let routes = (0..graph.n_hedges())
                    .map(|index| graph.graph[Hedge(index)].route_points.clone())
                    .collect::<Vec<_>>();
                (nodes, edges, routes)
            };
            let expected = positions(&graph);
            assert!(expected.2.iter().any(|route| !route.is_empty()));
            // The initialized state must survive the same archive boundary used
            // by consecutive public Typst layout calls.
            for _ in 0..2 {
                graph = decode_typst_graph(&encode_typst_graph(&graph).unwrap()).unwrap();
                graph.layout_config.layout_algo = crate::LayoutAlgo::Force;
                graph.layout_config.schedule.steps = 0;
                graph.layout_config.depth_scale = 0.0;
                graph.layout_with_subgraph(None).unwrap();
                let actual = positions(&graph);
                assert_eq!(
                    actual.2.iter().map(Vec::len).collect::<Vec<_>>(),
                    expected.2.iter().map(Vec::len).collect::<Vec<_>>()
                );
                for (actual, expected) in actual
                    .0
                    .iter()
                    .chain(&actual.1)
                    .chain(actual.2.iter().flatten())
                    .zip(
                        expected
                            .0
                            .iter()
                            .chain(&expected.1)
                            .chain(expected.2.iter().flatten()),
                    )
                {
                    assert!(
                        (actual.x - expected.x).abs() < 1e-12
                            && (actual.y - expected.y).abs() < 1e-12,
                        "shifted={shifted}: expected {expected:?}, got {actual:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn route_points_survive_graph_spec_ordering_and_payload_updates() {
        let integer_point: TypstPoint = decode_cbor(
            &encode_cbor(&BTreeMap::from([("x", 1), ("y", -2)])).unwrap(),
            "route point",
        )
        .unwrap();
        assert_eq!(integer_point, TypstPoint { x: 1.0, y: -2.0 });
        let endpoint = |node, id, x| TypstEndpointSpec {
            node,
            id,
            statement: None,
            data: None,
            port_label: None,
            compass: None,
            in_subgraph: false,
            route_points: vec![TypstPoint { x, y: 0.5 }],
        };
        let edge = |name: &str, source, sink| TypstEdgeSpec {
            name: Some(name.to_owned()),
            source,
            sink,
            data: None,
            orientation: None,
            flow: None,
            id: None,
            pos: None,
            statements: BTreeMap::new(),
        };
        let spec = TypstGraphSpec {
            name: None,
            data: None,
            statements: BTreeMap::new(),
            default_edge_statements: BTreeMap::new(),
            default_node_statements: BTreeMap::new(),
            nodes: (0..2)
                .map(|index| TypstNodeSpec {
                    name: Some(format!("n{index}")),
                    index: Some(index),
                    data: None,
                    pos: None,
                    statements: BTreeMap::new(),
                })
                .collect(),
            edges: vec![
                edge(
                    "paired",
                    Some(endpoint(0, Some(3), 10.0)),
                    Some(endpoint(1, Some(1), 11.0)),
                ),
                edge("dangling", Some(endpoint(0, None, 12.0)), None),
                edge(
                    "loop",
                    Some(endpoint(1, None, 13.0)),
                    Some(endpoint(1, None, 14.0)),
                ),
            ],
        };
        let bytes = graph_from_spec_bytes(&encode_graph_spec_bytes(&spec).unwrap()).unwrap();
        let expected = [12.0, 11.0, 13.0, 10.0, 14.0];
        let check = |bytes: &[u8]| {
            let graph = decode_typst_graph(bytes).unwrap();
            for (id, x) in expected.into_iter().enumerate() {
                assert_eq!(
                    graph.graph[Hedge(id)].route_points,
                    vec![Point2::new(x, 0.5)]
                );
            }
            let exported: Vec<TypstDotEdge> =
                decode_cbor(&graph_edges_bytes(bytes).unwrap(), "edges").unwrap();
            for endpoint in exported
                .iter()
                .flat_map(|edge| edge.source.iter().chain(edge.sink.iter()))
            {
                assert_eq!(
                    endpoint.route_points,
                    vec![TypstPoint {
                        x: expected[endpoint.hedge],
                        y: 0.5
                    }]
                );
            }
        };
        check(&bytes);
        let bytes = graph_with_data_bytes(
            &bytes,
            &encode_cbor(&BTreeMap::from([("data", vec![1u8, 2])])).unwrap(),
        )
        .unwrap();
        check(&bytes);
        for (name, update) in [
            (
                "n0",
                graph_set_node_data_by_name_bytes as fn(&[u8], &[u8]) -> Result<Vec<u8>, String>,
            ),
            ("paired", graph_set_edge_data_by_name_bytes),
        ] {
            let patch = ciborium::Value::Map(vec![
                ("name".into(), name.into()),
                ("data".into(), ciborium::Value::Bytes(vec![3, 4])),
            ]);
            check(&update(&bytes, &encode_cbor(&patch).unwrap()).unwrap());
        }
        let mut invalid = spec;
        invalid.edges[0].source.as_mut().unwrap().route_points[0].x = f64::NAN;
        assert!(
            graph_from_spec_bytes(&encode_graph_spec_bytes(&invalid).unwrap())
                .unwrap_err()
                .contains("finite")
        );
    }

    #[test]
    fn auxiliary_z_modes_preserve_xy_statements() {
        let mut spec: TypstPlacementSpec = decode_cbor(
            &encode_cbor(&BTreeMap::from([("z", -2.5)])).unwrap(),
            "placement",
        )
        .unwrap();
        let xy = BTreeMap::from([
            ("pos".into(), "3,4".into()),
            ("pos-x-set".into(), "true".into()),
            ("pos-y-set".into(), "false".into()),
            ("pos-mode".into(), "pin".into()),
            ("pin".into(), "x:@column".into()),
            ("group-start-x".into(), "true".into()),
            ("label".into(), "unchanged".into()),
            ("\"pos-z\"".into(), "9".into()),
            ("\"pos-z-mode\"".into(), "start".into()),
        ]);
        for mode in [PlacementMode::Pin, PlacementMode::Start] {
            for z_mode in [None, Some(PlacementMode::Pin), Some(PlacementMode::Start)] {
                spec.mode = mode;
                spec.z_mode = z_mode;
                let decoded: TypstPlacementSpec =
                    decode_cbor(&encode_cbor(&spec).unwrap(), "placement").unwrap();
                assert_eq!(decoded, spec);
                let resolved = decoded.resolve(&[], "test").unwrap();
                assert!(resolved.point.is_none());
                assert!(resolved.pin.is_none());
                let mut statements = apply_placement_statements(xy.clone(), Some(&resolved));
                assert_eq!(statements.remove("pos-z").as_deref(), Some("-2.5"));
                assert_eq!(
                    statements.remove("pos-z-mode").as_deref(),
                    Some(match z_mode.unwrap_or(mode) {
                        PlacementMode::Pin => "pin",
                        PlacementMode::Start => "start",
                    })
                );
                let mut expected = xy.clone();
                expected.remove("\"pos-z\"");
                expected.remove("\"pos-z-mode\"");
                assert_eq!(statements, expected);
            }
        }

        let statements = apply_placement_statements(xy, Some(&spec.resolve(&[], "test").unwrap()));
        spec.z = None;
        spec.x = Some(TypstPlacementCoord::Number(TypstNumber::Signed(7)));
        let statements =
            apply_placement_statements(statements, Some(&spec.resolve(&[], "test").unwrap()));
        assert_eq!(statements["pos-z"], "-2.5");
        assert_eq!(statements["pos-z-mode"], "start");
        assert_eq!(statements["pos-x-set"], "true");
        assert_eq!(statements["pos-y-set"], "false");
    }

    #[test]
    fn auxiliary_z_requires_finite_numeric_coordinates() {
        for z in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let spec: TypstPlacementSpec = decode_cbor(
                &encode_cbor(&BTreeMap::from([("z", z)])).unwrap(),
                "placement",
            )
            .unwrap();
            assert!(spec
                .resolve(&[], "test")
                .unwrap_err()
                .contains("finite number"));
        }
        for z in [
            Value::Integer((-3).into()),
            Value::Integer(u64::MAX.into()),
            Value::Float(f64::MAX),
        ] {
            let spec: TypstPlacementSpec = decode_cbor(
                &encode_cbor(&BTreeMap::from([("z", z)])).unwrap(),
                "placement",
            )
            .unwrap();
            let statements = apply_placement_statements(
                BTreeMap::new(),
                Some(&spec.resolve(&[], "test").unwrap()),
            );
            assert!(statements["pos-z"].parse::<f64>().unwrap().is_finite());
            assert_eq!(statements["pos-z-mode"], "pin");
            assert_eq!(statements.len(), 2);
        }
        for (key, value) in [
            ("z", Value::Text("2".into())),
            (
                "z",
                Value::Map(vec![(
                    Value::Text("kind".into()),
                    Value::Text("group".into()),
                )]),
            ),
            ("dz", Value::Integer(1.into())),
            ("ref-depth", Value::Integer(0.into())),
            ("z-mode", Value::Text("group".into())),
        ] {
            assert!(decode_cbor::<TypstPlacementSpec>(
                &encode_cbor(&BTreeMap::from([(key, value)])).unwrap(),
                "placement",
            )
            .is_err());
        }
    }

    #[test]
    fn auxiliary_z_build_keeps_defaults_and_edge_midpoint_seeds() {
        let mut spec: TypstGraphSpec = decode_cbor(
            &encode_cbor(&BTreeMap::from([(
                "nodes",
                vec![
                    BTreeMap::from([("name", "a")]),
                    BTreeMap::from([("name", "b")]),
                ],
            )]))
            .unwrap(),
            "graph",
        )
        .unwrap();
        spec.nodes[1].pos = Some(
            decode_cbor(
                &encode_cbor(&BTreeMap::from([("x", 8), ("y", 10)])).unwrap(),
                "placement",
            )
            .unwrap(),
        );
        spec.edges.push(
            decode_cbor(
                &encode_cbor(&BTreeMap::from([
                    ("source", BTreeMap::from([("node", 0)])),
                    ("sink", BTreeMap::from([("node", 1)])),
                ]))
                .unwrap(),
                "edge",
            )
            .unwrap(),
        );
        let z: TypstPlacementSpec = decode_cbor(
            &encode_cbor(&BTreeMap::from([("z", 3)])).unwrap(),
            "placement",
        )
        .unwrap();

        for with_defaults in [false, true] {
            if with_defaults {
                spec.default_node_statements = BTreeMap::from([
                    ("pos".into(), "2,4".into()),
                    ("pos-z".into(), "9".into()),
                    ("pos-z-mode".into(), "start".into()),
                ]);
            }
            for edge_pos in [None, Some("11,12")] {
                spec.default_edge_statements = edge_pos
                    .map(|pos| BTreeMap::from([("pos".into(), pos.into())]))
                    .unwrap_or_default();
                let baseline = graph_from_spec(spec.clone()).unwrap();
                let mut placed = spec.clone();
                placed.nodes[0].pos = Some(z.clone());
                placed.edges[0].pos = Some(z.clone());
                let graph = graph_from_spec(placed.clone()).unwrap();
                for (actual, expected) in [
                    (
                        &graph.graph[NodeIndex(0)].statements,
                        &baseline.graph[NodeIndex(0)].statements,
                    ),
                    (
                        &graph.graph[EdgeIndex(0)].statements,
                        &baseline.graph[EdgeIndex(0)].statements,
                    ),
                ] {
                    let mut expected = expected.clone();
                    expected.insert("pos-z".into(), "3".into());
                    expected.insert("pos-z-mode".into(), "pin".into());
                    assert_eq!(actual, &expected);
                }
                if with_defaults && edge_pos.is_none() {
                    assert_eq!(graph.graph[EdgeIndex(0)].statements["pos"], "5,7");
                    assert_eq!(graph.graph[EdgeIndex(0)].statements["pos-x-set"], "false");
                    assert_eq!(graph.graph[EdgeIndex(0)].statements["pos-y-set"], "false");
                }
                assert_eq!(
                    graph.graph[NodeIndex(1)].statements,
                    baseline.graph[NodeIndex(1)].statements
                );
                let bytes =
                    graph_from_spec_bytes(&encode_graph_spec_bytes(&placed).unwrap()).unwrap();
                let nodes: Vec<TypstDotNode> =
                    decode_cbor(&graph_nodes_bytes(&bytes).unwrap(), "nodes").unwrap();
                let edges: Vec<TypstDotEdge> =
                    decode_cbor(&graph_edges_bytes(&bytes).unwrap(), "edges").unwrap();
                assert_eq!(nodes[0].statements["pos-z"], "3");
                assert_eq!(edges[0].statements["pos-z-mode"], "pin");
                if with_defaults && edge_pos.is_none() {
                    assert_eq!(edges[0].pos, Some(TypstPoint { x: 5.0, y: 7.0 }));
                    assert!(!edges[0].pos_x_set && !edges[0].pos_y_set);
                }
            }
        }
    }

    #[test]
    fn auxiliary_z_structural_patches_preserve_xy_state_and_metadata() {
        for dot in [
            "digraph { a; b; a -> b; }",
            "digraph { a [pos=\"x:4!\"]; b [pos=\"x:@column!,y:8\"]; a -> b [pos=\"x:3,y:5!\"]; }",
        ] {
            let graphs = crate::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
            let graph = decode_graph_bytes_list(&graphs).unwrap().remove(0);
            let before = decode_typst_graph(&graph).unwrap();
            let z_patch = BTreeMap::from([
                ("index", Value::Integer(0.into())),
                (
                    "pos",
                    Value::Map(vec![
                        (Value::Text("z".into()), Value::Integer(6.into())),
                        (Value::Text("z-mode".into()), Value::Text("start".into())),
                    ]),
                ),
            ]);
            let patch =
                BTreeMap::from([("nodes", vec![z_patch.clone()]), ("edges", vec![z_patch])]);
            let patched =
                graph_apply_structural_patches_bytes(&graph, &encode_cbor(&patch).unwrap())
                    .unwrap();
            let after = decode_typst_graph(&patched).unwrap();
            for (actual, expected) in [
                (
                    &after.graph[NodeIndex(0)].statements,
                    &before.graph[NodeIndex(0)].statements,
                ),
                (
                    &after.graph[EdgeIndex(0)].statements,
                    &before.graph[EdgeIndex(0)].statements,
                ),
            ] {
                let mut expected = expected.clone();
                expected.insert("pos-z".into(), "6".into());
                expected.insert("pos-z-mode".into(), "start".into());
                assert_eq!(actual, &expected);
            }
            assert_eq!(
                after.graph[NodeIndex(0)].pos,
                before.graph[NodeIndex(0)].pos
            );
            assert_eq!(
                after.graph[EdgeIndex(0)].pos,
                before.graph[EdgeIndex(0)].pos
            );
            assert_eq!(
                encode_cbor(&after.graph[NodeIndex(0)].constraints).unwrap(),
                encode_cbor(&before.graph[NodeIndex(0)].constraints).unwrap(),
            );
            assert_eq!(
                encode_cbor(&after.graph[EdgeIndex(0)].constraints).unwrap(),
                encode_cbor(&before.graph[EdgeIndex(0)].constraints).unwrap(),
            );
            let old_nodes: Vec<TypstDotNode> =
                decode_cbor(&graph_nodes_bytes(&graph).unwrap(), "nodes").unwrap();
            let mut nodes: Vec<TypstDotNode> =
                decode_cbor(&graph_nodes_bytes(&patched).unwrap(), "nodes").unwrap();
            let old_edges: Vec<TypstDotEdge> =
                decode_cbor(&graph_edges_bytes(&graph).unwrap(), "edges").unwrap();
            let mut edges: Vec<TypstDotEdge> =
                decode_cbor(&graph_edges_bytes(&patched).unwrap(), "edges").unwrap();
            for statements in [&mut nodes[0].statements, &mut edges[0].statements] {
                assert_eq!(statements.remove("pos-z").as_deref(), Some("6"));
                assert_eq!(statements.remove("pos-z-mode").as_deref(), Some("start"));
            }
            assert_eq!(nodes, old_nodes);
            assert_eq!(edges, old_edges);

            let xy_patch = BTreeMap::from([
                ("index", Value::Integer(0.into())),
                (
                    "pos",
                    Value::Map(vec![(Value::Text("x".into()), Value::Integer(7.into()))]),
                ),
            ]);
            let patch =
                BTreeMap::from([("nodes", vec![xy_patch.clone()]), ("edges", vec![xy_patch])]);
            let patched =
                graph_apply_structural_patches_bytes(&patched, &encode_cbor(&patch).unwrap())
                    .unwrap();
            let after = decode_typst_graph(&patched).unwrap();
            for statements in [
                &after.graph[NodeIndex(0)].statements,
                &after.graph[EdgeIndex(0)].statements,
            ] {
                assert_eq!(statements["pos-z"], "6");
                assert_eq!(statements["pos-z-mode"], "start");
                assert_eq!(statements["pos-x-set"], "true");
                assert_eq!(statements["pos-y-set"], "false");
            }
        }
    }

    #[test]
    fn auxiliary_z_patch_keeps_xy_references_in_the_same_batch() {
        let graphs =
            crate::parse_dot_graphs_bytes(b"digraph { a [pos=\"4,5\"]; b; a -> b; }").unwrap();
        let graph = decode_graph_bytes_list(&graphs).unwrap().remove(0);
        let patch = BTreeMap::from([(
            "nodes",
            vec![
                BTreeMap::from([
                    ("index", Value::Integer(0.into())),
                    (
                        "pos",
                        Value::Map(vec![(Value::Text("z".into()), Value::Integer(9.into()))]),
                    ),
                ]),
                BTreeMap::from([
                    ("index", Value::Integer(1.into())),
                    (
                        "pos",
                        Value::Map(vec![
                            (Value::Text("ref".into()), Value::Integer(0.into())),
                            (Value::Text("dx".into()), Value::Integer(2.into())),
                            (Value::Text("z".into()), Value::Integer((-3).into())),
                        ]),
                    ),
                ]),
            ],
        )]);
        let patched =
            graph_apply_structural_patches_bytes(&graph, &encode_cbor(&patch).unwrap()).unwrap();
        let nodes: Vec<TypstDotNode> =
            decode_cbor(&graph_nodes_bytes(&patched).unwrap(), "nodes").unwrap();
        assert_eq!(nodes[0].pos, Some(TypstPoint { x: 4.0, y: 5.0 }));
        assert_eq!(nodes[1].pos, Some(TypstPoint { x: 6.0, y: 5.0 }));
        assert_eq!(nodes[0].statements["pos-z"], "9");
        assert_eq!(nodes[1].statements["pos-z"], "-3");
    }

    #[test]
    fn structural_patches_clear_label_positions_and_statements_only_when_null() {
        let dot = "digraph { a; b; a -> b [\"label-pos\"=\"3,2\" \"label-anchor\"=\"east\"]; }";
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        let graph = decode_graph_bytes_list(&graphs).unwrap().remove(0);
        let edges = |bytes: &[u8]| -> Vec<TypstDotEdge> {
            decode_cbor(&graph_edges_bytes(bytes).unwrap(), "edges").unwrap()
        };
        let apply = |patch: Value| {
            let patch = Value::Map(vec![("edges".into(), Value::Array(vec![patch]))]);
            graph_apply_structural_patches_bytes(&graph, &encode_cbor(&patch).unwrap()).unwrap()
        };
        let before = edges(&graph).remove(0);
        assert_eq!(before.label_pos, Some(TypstPoint { x: 3.0, y: 2.0 }));
        assert_eq!(before.statements["label-anchor"], "east");

        // Omitted keys leave the label position and statements unchanged.
        let untouched = edges(&apply(Value::Map(vec![
            ("index".into(), Value::Integer(0.into())),
            (
                "statements".into(),
                Value::Map(vec![("other".into(), Value::Text("1".into()))]),
            ),
        ])))
        .remove(0);
        assert_eq!(untouched.label_pos, before.label_pos);
        assert_eq!(untouched.statements["label-pos"], "3,2");
        assert_eq!(untouched.statements["label-anchor"], "east");
        assert_eq!(untouched.statements["other"], "1");

        // Explicit nulls clear them, as `overlays.to-annulus` requests.
        let cleared = edges(&apply(Value::Map(vec![
            ("index".into(), Value::Integer(0.into())),
            ("label-pos".into(), Value::Null),
            (
                "statements".into(),
                Value::Map(vec![("label-anchor".into(), Value::Null)]),
            ),
        ])))
        .remove(0);
        assert_eq!(cleared.label_pos, None);
        assert!(!cleared.statements.contains_key("label-pos"));
        assert!(!cleared.statements.contains_key("label-anchor"));
    }

    #[test]
    fn removed_structural_statements_clear_their_cached_geometry() {
        let dot = "digraph { a [shift=\"1,1\"]; b; a -> b [\"label-pos\"=\"3,2\" \
                   shift=\"0.5,0\" \"label-angle\"=\"0.3rad\" bend=\"0.4rad\"]; }";
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        let graph = decode_graph_bytes_list(&graphs).unwrap().remove(0);
        let before = decode_typst_graph(&graph).unwrap();
        let edge = &before.graph[EdgeIndex(0)];
        assert!(edge.label_pos.is_some() && edge.label_pos_explicit);
        assert!(edge.shift.is_some() && edge.label_angle.is_some() && edge.bend_explicit);
        assert!(before.graph[NodeIndex(0)].shift.is_some());

        let removals = |keys: &[&str]| {
            Value::Map(
                keys.iter()
                    .map(|key| (Value::Text((*key).into()), Value::Null))
                    .collect(),
            )
        };
        let patch = Value::Map(vec![
            (
                "nodes".into(),
                Value::Array(vec![Value::Map(vec![
                    ("index".into(), Value::Integer(0.into())),
                    ("statements".into(), removals(&["shift"])),
                ])]),
            ),
            (
                "edges".into(),
                Value::Array(vec![Value::Map(vec![
                    ("index".into(), Value::Integer(0.into())),
                    (
                        "statements".into(),
                        removals(&["label-pos", "shift", "label-angle", "bend"]),
                    ),
                ])]),
            ),
        ]);
        let patched =
            graph_apply_structural_patches_bytes(&graph, &encode_cbor(&patch).unwrap()).unwrap();

        let after = decode_typst_graph(&patched).unwrap();
        let edge = &after.graph[EdgeIndex(0)];
        assert!(edge.label_pos.is_none() && !edge.label_pos_explicit);
        assert!(edge.shift.is_none() && edge.label_angle.is_none());
        assert!(edge.bend.is_err() && !edge.bend_explicit);
        assert!(after.graph[NodeIndex(0)].shift.is_none());

        // Neither the mapped edge record nor its DOT export re-emits them.
        let record =
            decode_cbor::<Vec<TypstDotEdge>>(&graph_edges_bytes(&patched).unwrap(), "edges")
                .unwrap()
                .remove(0);
        assert_eq!((record.label_pos, record.shift), (None, None));
        assert_eq!((record.label_angle, record.bend), (None, None));
        assert!(!record.label_pos_set);
        let node = decode_cbor::<Vec<TypstDotNode>>(&graph_nodes_bytes(&patched).unwrap(), "nodes")
            .unwrap()
            .remove(0);
        assert_eq!(node.shift, None);
        let dot: String = decode_cbor(&graph_dot_bytes(&patched).unwrap(), "dot").unwrap();
        for key in ["label-pos", "shift", "label-angle", "bend"] {
            assert!(!dot.contains(key), "{key} in {dot}");
        }
    }

    /// Reparses the DOT export of an archived Typst graph.
    fn dot_round_trip(bytes: &[u8]) -> Vec<u8> {
        let dot: String = decode_cbor(&graph_dot_bytes(bytes).unwrap(), "dot").unwrap();
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        decode_graph_bytes_list(&graphs).unwrap().remove(0)
    }

    /// Each edge's label position and whether it was authored.
    fn label_authorship(bytes: &[u8]) -> Vec<(Option<Point2<f64>>, bool)> {
        let graph = decode_typst_graph(bytes).unwrap();
        graph
            .iter_edges()
            .map(|(_, _, data)| (data.data.label_pos, data.data.label_pos_explicit))
            .collect()
    }

    #[test]
    fn cleared_default_label_positions_stay_cleared_through_dot() {
        let dot = "digraph { edge [\"label-pos\"=\"99,98\"]; \
                   a [pos=\"0,0!\"]; b [pos=\"2,0!\"]; a -> b [id=0]; b -> a [id=1]; }";
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        let graph = decode_graph_bytes_list(&graphs).unwrap().remove(0);
        let authored = (Some(Point2::new(99.0, 98.0)), true);
        assert_eq!(label_authorship(&graph), [authored, authored]);

        // Clearing one edge's position leaves its untouched sibling authored.
        let patch = Value::Map(vec![(
            "edges".into(),
            Value::Array(vec![Value::Map(vec![
                ("index".into(), Value::Integer(0.into())),
                ("label-pos".into(), Value::Null),
            ])]),
        )]);
        let cleared =
            graph_apply_structural_patches_bytes(&graph, &encode_cbor(&patch).unwrap()).unwrap();
        for bytes in [cleared.clone(), dot_round_trip(&cleared)] {
            assert_eq!(label_authorship(&bytes), [(None, false), authored]);
        }

        // DOT layout clears every position, and reparsing restores none of them.
        let options = encode_cbor(&BTreeMap::from([
            ("layout-algo", "dot"),
            ("layout-nodes", "fixed"),
        ]))
        .unwrap();
        let relaid = api::layout_parsed_graph_bytes(&graph, &options).unwrap();
        for bytes in [relaid.clone(), dot_round_trip(&relaid)] {
            assert_eq!(label_authorship(&bytes), [(None, false), (None, false)]);
        }
    }

    #[test]
    fn cut_fragments_do_not_regain_default_label_placement_through_dot() {
        let dot = "digraph { edge [\"layout-label-gap\"=\"0.7\", \"label-pos\"=\"99,98\", \
                   color=blue]; a; b; a -> b [id=0]; b -> a [id=1]; }";
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        let graph =
            decode_typst_graph(&decode_graph_bytes_list(&graphs).unwrap().remove(0)).unwrap();
        let (Some((_, left)), Some((_, right))) =
            (graph.graph[EdgeIndex(0)].from, graph.graph[EdgeIndex(0)].to)
        else {
            panic!("edge 0 is paired");
        };
        let entry = TypstCutEntry {
            left: left.0,
            right: right.0,
            winding: 1,
        };
        let result = cut_result(&graph, &[entry]).unwrap();
        let placement = |bytes: &[u8]| -> Vec<(bool, Option<Point2<f64>>, bool)> {
            decode_typst_graph(bytes)
                .unwrap()
                .iter_edges()
                .map(|(_, _, data)| {
                    let statements = &data.data.statements;
                    assert_eq!(statement_map_value(statements, "color").unwrap(), "blue");
                    (
                        statement_map_value(statements, "layout-label-gap").is_some(),
                        data.data.label_pos,
                        data.data.label_pos_explicit,
                    )
                })
                .collect()
        };
        let cut = placement(&result.graph);
        let uncut = (true, Some(Point2::new(99.0, 98.0)), true);
        let fragment = (false, None, false);
        assert_eq!(cut.iter().filter(|edge| **edge == uncut).count(), 1);
        assert_eq!(cut.iter().filter(|edge| **edge == fragment).count(), 2);
        assert_eq!(placement(&dot_round_trip(&result.graph)), cut);
    }

    #[test]
    fn cut_fragments_do_not_regain_default_pins_through_dot() {
        let dot = "digraph { edge [pin=\"7,8\", \"group-start-x\"=true, color=blue]; \
                   a; b; a -> b [id=0]; b -> a [id=1]; }";
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        let graph =
            decode_typst_graph(&decode_graph_bytes_list(&graphs).unwrap().remove(0)).unwrap();
        let (Some((_, left)), Some((_, right))) =
            (graph.graph[EdgeIndex(0)].from, graph.graph[EdgeIndex(0)].to)
        else {
            panic!("edge 0 is paired");
        };
        let entry = TypstCutEntry {
            left: left.0,
            right: right.0,
            winding: 1,
        };
        let result = cut_result(&graph, &[entry]).unwrap();
        let placement = |bytes: &[u8]| -> Vec<(bool, bool, Point2<f64>)> {
            decode_typst_graph(bytes)
                .unwrap()
                .iter_edges()
                .map(|(_, _, data)| {
                    let statements = &data.data.statements;
                    assert_eq!(statement_map_value(statements, "color").unwrap(), "blue");
                    (
                        statement_map_value(statements, "pin").is_some(),
                        statement_map_value(statements, "group-start-x").is_some(),
                        data.data.pos,
                    )
                })
                .collect()
        };
        let cut = placement(&result.graph);
        let uncut = (true, true, Point2::new(7.0, 8.0));
        let fragment = (false, false, Point2::new(0.0, 0.0));
        assert_eq!(cut.iter().filter(|edge| **edge == uncut).count(), 1);
        assert_eq!(cut.iter().filter(|edge| **edge == fragment).count(), 2);
        assert_eq!(placement(&dot_round_trip(&result.graph)), cut);
    }

    #[test]
    fn dot_export_omits_every_placement_default() {
        let dot = "digraph { \
                   edge [pin=\"7,8\", z=1, \"z-mode\"=pin, \"pos-z\"=2, \"route-points\"=stale, \
                         \"group-start-y\"=true, \"label-angle\"=0.3, color=blue]; \
                   node [pin=\"1,2\", z=1, \"z-mode\"=pin, \"pos-z\"=2, \
                         \"group-start-x\"=true, color=red]; \
                   a -> b; }";
        let graphs = api::parse_dot_graphs_bytes(dot.as_bytes()).unwrap();
        let graph = decode_graph_bytes_list(&graphs).unwrap().remove(0);
        let exported = decode_typst_graph(&dot_round_trip(&graph)).unwrap();
        let keys = |statements: &BTreeMap<String, String>| -> Vec<String> {
            statements
                .keys()
                .map(|key| normalize_statement_key(key))
                .collect()
        };
        assert_eq!(keys(&exported.default_edge_statements), ["color"]);
        assert_eq!(keys(&exported.default_node_statements), ["color"]);
    }
}
