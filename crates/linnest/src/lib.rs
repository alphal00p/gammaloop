mod api;
mod ec_seed;
pub use ec_seed::{Diagram, Seed, SeedRequest};
pub mod geom;
mod graph_api;
pub mod impred_projection;
mod label_placement;
pub mod overlays;
#[cfg(feature = "svg")]
pub mod svg;
pub use label_placement::{
    attachment_offset_bytes as label_attachment_offset_bytes,
    candidates_bytes as label_candidates_bytes, first_bytes as label_first_bytes,
    obstacle_boxes_bytes as label_obstacle_boxes_bytes, path_lines_bytes as label_path_lines_bytes,
    search_bytes as label_search_bytes, stroke_lines_bytes as label_stroke_lines_bytes,
};
mod pin;
mod streaming;
pub use streaming::{
    AnySteerable, BasinHoppingAlgorithm, BasinHoppingStream, ForceAlgorithm, ForceLayoutStream,
    ImpredStream, LayoutFrame, SteerableAlgorithm, SteeredLayoutStream, StochasticFireAlgorithm,
    StochasticFireStream,
};
#[cfg(test)]
mod tests;
#[cfg(all(target_arch = "wasm32", feature = "browser-impred"))]
mod wasm_impred;
#[cfg(all(target_arch = "wasm32", feature = "browser-playground"))]
mod wasm_playground;
#[cfg(all(
    target_arch = "wasm32",
    any(feature = "typst-plugin", feature = "browser-playground")
))]
mod wasm_random;

pub use api::{
    layout_graph_bytes, layout_parsed_graph_bytes, layout_parsed_graphs_bytes,
    parse_dot_graphs_bytes,
};
pub use graph_api::{
    encode_graph_spec_bytes, graph_apply_structural_patches_bytes,
    graph_archived_compass_subgraph_bytes, graph_archived_subgraph_bytes,
    graph_compass_subgraph_bytes, graph_cycle_basis_bytes, graph_dot_bytes,
    graph_edge_data_by_name_bytes, graph_edges_bytes, graph_edges_of_archived_subgraph_bytes,
    graph_edges_of_bytes, graph_from_spec_bytes, graph_impred_diagram_bytes,
    graph_impred_layout_bytes, graph_impred_seed_bytes, graph_info_bytes,
    graph_join_by_edge_key_bytes, graph_join_by_hedge_key_bytes, graph_layout_snapshot_bytes,
    graph_node_data_by_name_bytes, graph_nodes_bytes, graph_nodes_of_archived_subgraph_bytes,
    graph_nodes_of_bytes, graph_set_edge_data_by_name_bytes, graph_set_node_data_by_name_bytes,
    graph_spanning_forests_bytes, graph_subgraph_bytes, graph_with_data_bytes,
    subgraph_contains_hedge_bytes, subgraph_hedges_bytes, subgraph_label_bytes, ImpredRun,
    TypstDotEdge, TypstDotEndpoint, TypstDotGraphInfo, TypstDotNode, TypstEdgeSpec,
    TypstEndpointSpec, TypstGraphSpec, TypstGraphSpecEnvelope, TypstNodeSpec, TypstPlacementSpec,
    TypstPoint, GRAPH_SPEC_SCHEMA, GRAPH_SPEC_VERSION,
};
pub use pin::PinConstraint;

use cgmath::{EuclideanSpace, InnerSpace, Point2, Rad, Vector2, Zero};
use figment::providers::Serialized;
use figment::{Figment, Profile};
use linnet::half_edge::involution::{
    EdgeData, EdgeIndex, EdgeVec, Flow, Hedge, HedgePair, HedgeVec, Involution,
};
use linnet::half_edge::layout::force::{ForceLayoutConfig, ForceLayoutSession};
use linnet::half_edge::layout::layered::{
    LayeredConfig, LayeredEdgeRoute, LayeredGeometry, LayeredOutput, LayeredProfile,
    LayeredRankAlign, LayeredRouteExit,
};
use linnet::half_edge::layout::simulatedanneale::{BasinHoppingConfig, BasinHoppingSession};
use linnet::half_edge::layout::spring::{
    Constraint, HasPointConstraint, LayoutPointIndex, LayoutState, ParamTuning, PointConstraint,
    ShiftDirection, SpringChargeEnergy,
};
use linnet::half_edge::layout::stochastic_fire::{StochasticFireConfig, StochasticFireSession};
use linnet::half_edge::nodestore::{NodeForest, NodeStore, Topology};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use linnet::half_edge::swap::Swap;
use linnet::half_edge::{EdgeAccessors, HedgeGraph, NodeIndex, NodeVec};
use linnet::parser::{
    CompassPt, DotEdgeData, DotGraph, DotHedgeData, DotVertexData, GlobalData, HedgeParseError,
};

use rkyv::with::{ArchiveWith, DeserializeWith, SerializeWith};
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::BufWriter;
use std::ops::{Deref, IndexMut};
use std::path::Path;

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
use wasm_minimal_protocol::{initiate_protocol, wasm_func};

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
initiate_protocol!();

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_candidates(arg: &[u8]) -> Result<Vec<u8>, String> {
    label_candidates_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_obstacle_boxes(arg: &[u8]) -> Result<Vec<u8>, String> {
    label_obstacle_boxes_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_path_lines(arg: &[u8]) -> Result<Vec<u8>, String> {
    label_path_lines_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_stroke_lines(arg: &[u8]) -> Result<Vec<u8>, String> {
    label_stroke_lines_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_attachment_offset(arg: &[u8]) -> Result<Vec<u8>, String> {
    label_attachment_offset_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_first(arg: &[u8]) -> Result<Vec<u8>, String> {
    label_first_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn label_search(arg: &[u8], math: &[u8]) -> Result<Vec<u8>, String> {
    label_search_bytes(arg, math)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn overlays_annulus_transform(arg: &[u8]) -> Result<Vec<u8>, String> {
    overlays::overlays_annulus_transform_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn overlays_cut_geometry(arg: &[u8]) -> Result<Vec<u8>, String> {
    overlays::overlays_cut_geometry_bytes(arg)
}

#[cfg(all(target_arch = "wasm32", feature = "typst-plugin"))]
#[wasm_func]
pub fn overlays_rounded_hull(arg: &[u8]) -> Result<Vec<u8>, String> {
    overlays::overlays_rounded_hull_bytes(arg)
}

// Custom getrandom implementation for WASM
#[cfg(all(
    target_arch = "wasm32",
    any(feature = "typst-plugin", feature = "browser-playground")
))]
use getrandom::register_custom_getrandom;
#[cfg(all(
    target_arch = "wasm32",
    any(feature = "typst-plugin", feature = "browser-playground")
))]
use wasm_random::custom_getrandom;

use crate::geom::{tangent_angle_toward_c_side, GeomError};

#[cfg(all(
    target_arch = "wasm32",
    any(feature = "typst-plugin", feature = "browser-playground")
))]
register_custom_getrandom!(custom_getrandom);

fn dot_statement_value<'a>(
    statements: &'a BTreeMap<String, String>,
    key: &str,
) -> Option<&'a String> {
    statements
        .get(key)
        .or_else(|| statements.get(&format!("\"{key}\"")))
}

/// Removes a statement under its bare or quoted key.
pub(crate) fn remove_dot_statement(statements: &mut BTreeMap<String, String>, key: &str) {
    statements.retain(|existing, _| existing.trim().trim_matches('"') != key);
}

/// Whether the bare or quoted node statement `key` places one node: positions
/// (`pos`, `pos-*`), pins, depth, shifts and grouped-start flags. Every node
/// carries its own copy of a graph default, so exporting these as a default as
/// well would restore them on reparsing to nodes whose layout cleared them.
fn is_node_placement_key(key: &str) -> bool {
    let key = key.trim().trim_matches('"');
    key == "pos"
        || key.starts_with("pos-")
        || matches!(
            key,
            "pin" | "z" | "z-mode" | "shift" | "group-start-x" | "group-start-y"
        )
}

/// Whether the bare or quoted edge statement `key` places one edge or its
/// label. Cutting an edge clears exactly these keys from its fragments, and
/// DOT export omits them from graph defaults so that reparsing cannot restore
/// them; see [`is_node_placement_key`].
pub(crate) fn is_edge_placement_key(key: &str) -> bool {
    is_node_placement_key(key)
        || matches!(
            key.trim().trim_matches('"'),
            "bend"
                | "label-pos"
                | "label-pos-set"
                | "label-angle"
                | "layout-label-gap"
                | "route-points"
        )
}

/// The graph defaults in `defaults` other than placement keys.
fn defaults_without_placement(
    defaults: &BTreeMap<String, String>,
    is_placement_key: fn(&str) -> bool,
) -> BTreeMap<String, String> {
    defaults
        .iter()
        .filter(|(key, _)| !is_placement_key(key))
        .map(|(key, value)| (key.clone(), value.clone()))
        .collect()
}

struct Point2Rkyv;

impl ArchiveWith<Point2<f64>> for Point2Rkyv {
    type Archived = rkyv::Archived<(f64, f64)>;
    type Resolver = rkyv::Resolver<(f64, f64)>;

    unsafe fn resolve_with(
        field: &Point2<f64>,
        pos: usize,
        resolver: Self::Resolver,
        out: *mut Self::Archived,
    ) {
        rkyv::Archive::resolve(&(field.x, field.y), pos, resolver, out);
    }
}

impl<S: rkyv::Fallible + ?Sized> SerializeWith<Point2<f64>, S> for Point2Rkyv
where
    (f64, f64): rkyv::Serialize<S>,
{
    fn serialize_with(field: &Point2<f64>, serializer: &mut S) -> Result<Self::Resolver, S::Error> {
        rkyv::Serialize::serialize(&(field.x, field.y), serializer)
    }
}

impl<D: rkyv::Fallible + ?Sized> DeserializeWith<rkyv::Archived<(f64, f64)>, Point2<f64>, D>
    for Point2Rkyv
where
    rkyv::Archived<(f64, f64)>: rkyv::Deserialize<(f64, f64), D>,
{
    fn deserialize_with(
        field: &rkyv::Archived<(f64, f64)>,
        deserializer: &mut D,
    ) -> Result<Point2<f64>, D::Error> {
        let (x, y) = rkyv::Deserialize::deserialize(field, deserializer)?;
        Ok(Point2::new(x, y))
    }
}

struct Vector2Rkyv;

impl ArchiveWith<Vector2<f64>> for Vector2Rkyv {
    type Archived = rkyv::Archived<(f64, f64)>;
    type Resolver = rkyv::Resolver<(f64, f64)>;

    unsafe fn resolve_with(
        field: &Vector2<f64>,
        pos: usize,
        resolver: Self::Resolver,
        out: *mut Self::Archived,
    ) {
        rkyv::Archive::resolve(&(field.x, field.y), pos, resolver, out);
    }
}

impl<S: rkyv::Fallible + ?Sized> SerializeWith<Vector2<f64>, S> for Vector2Rkyv
where
    (f64, f64): rkyv::Serialize<S>,
{
    fn serialize_with(
        field: &Vector2<f64>,
        serializer: &mut S,
    ) -> Result<Self::Resolver, S::Error> {
        rkyv::Serialize::serialize(&(field.x, field.y), serializer)
    }
}

impl<D: rkyv::Fallible + ?Sized> DeserializeWith<rkyv::Archived<(f64, f64)>, Vector2<f64>, D>
    for Vector2Rkyv
where
    rkyv::Archived<(f64, f64)>: rkyv::Deserialize<(f64, f64), D>,
{
    fn deserialize_with(
        field: &rkyv::Archived<(f64, f64)>,
        deserializer: &mut D,
    ) -> Result<Vector2<f64>, D::Error> {
        let (x, y) = rkyv::Deserialize::deserialize(field, deserializer)?;
        Ok(Vector2::new(x, y))
    }
}

struct BendRkyv;

impl ArchiveWith<Result<Rad<f64>, GeomError>> for BendRkyv {
    type Archived = rkyv::Archived<Result<f64, GeomError>>;
    type Resolver = rkyv::Resolver<Result<f64, GeomError>>;

    unsafe fn resolve_with(
        field: &Result<Rad<f64>, GeomError>,
        pos: usize,
        resolver: Self::Resolver,
        out: *mut Self::Archived,
    ) {
        rkyv::Archive::resolve(&field.map(|angle| angle.0), pos, resolver, out);
    }
}

impl<S: rkyv::Fallible + ?Sized> SerializeWith<Result<Rad<f64>, GeomError>, S> for BendRkyv
where
    Result<f64, GeomError>: rkyv::Serialize<S>,
{
    fn serialize_with(
        field: &Result<Rad<f64>, GeomError>,
        serializer: &mut S,
    ) -> Result<Self::Resolver, S::Error> {
        rkyv::Serialize::serialize(&field.map(|angle| angle.0), serializer)
    }
}

impl<D: rkyv::Fallible + ?Sized>
    DeserializeWith<rkyv::Archived<Result<f64, GeomError>>, Result<Rad<f64>, GeomError>, D>
    for BendRkyv
where
    rkyv::Archived<Result<f64, GeomError>>: rkyv::Deserialize<Result<f64, GeomError>, D>,
{
    fn deserialize_with(
        field: &rkyv::Archived<Result<f64, GeomError>>,
        deserializer: &mut D,
    ) -> Result<Result<Rad<f64>, GeomError>, D::Error> {
        Ok(rkyv::Deserialize::deserialize(field, deserializer)?.map(Rad))
    }
}

#[derive(
    Debug, Serialize, Deserialize, Clone, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
pub struct TypstNode {
    name: Option<String>,
    index: Option<NodeIndex>,
    data: Option<Vec<u8>>,
    #[with(Point2Rkyv)]
    pos: Point2<f64>,
    start_x: bool,
    start_y: bool,
    constraints: PointConstraint,
    #[with(rkyv::with::Map<Vector2Rkyv>)]
    shift: Option<Vector2<f64>>,
    statements: BTreeMap<String, String>,
    eval: Option<String>,
}

impl Default for TypstNode {
    fn default() -> Self {
        TypstNode {
            name: None,
            index: None,
            data: None,
            pos: Point2::origin(),
            start_x: false,
            start_y: false,
            constraints: PointConstraint::default(),
            shift: None,
            statements: BTreeMap::new(),
            eval: None,
        }
    }
}

impl HasPointConstraint for TypstNode {
    fn point_constraint(&self) -> &PointConstraint {
        &self.constraints
    }
}

impl TypstNode {
    /// Convert back to DotVertexData
    fn to_dot(&self) -> DotVertexData {
        let mut statements = self.statements.clone();

        // Add the position and preserve which axes were supplied explicitly.
        statements.insert("pos".to_string(), format!("{},{}", self.pos.x, self.pos.y));
        statements.insert("pos-x-set".to_string(), self.start_x.to_string());
        statements.insert("pos-y-set".to_string(), self.start_y.to_string());

        if let Some(s) = self.shift {
            statements.insert("shift".to_string(), format!("{},{}", s.x, s.y));
        }

        if let Some(eval) = &self.eval {
            statements.insert("eval".to_string(), eval.clone());
        }

        DotVertexData {
            name: self.name.clone(),
            index: self.index,
            payload: self.data.clone(),
            statements,
        }
    }

    fn parse(
        _inv: &Involution,
        nid: NodeIndex,
        data: DotVertexData,
        init_points: &NodeVec<(Point2<f64>, PointConstraint)>,
    ) -> Self {
        let shift =
            Self::parse_position(&data.statements, "shift").map(|(x, y)| Vector2::new(x, y));

        let eval: Option<String> = data.get("eval").transpose().unwrap();

        let (pos, constraints) = init_points[nid];
        let (start_x, start_y) = Self::parse_position_flags(&data.statements);

        Self {
            name: data.name,
            index: data.index,
            data: data.payload,
            statements: data.statements,
            pos,
            start_x,
            start_y,
            constraints,
            shift,
            eval,
        }
    }

    fn parse_position(
        statements: &std::collections::BTreeMap<String, String>,
        attr: &str,
    ) -> Option<(f64, f64)> {
        if let Some(value) = dot_statement_value(statements, attr) {
            // Remove outer quotes from DOT parsing: "\"1.0,2.0\"" -> "1.0,2.0"
            let unquoted = value.trim().trim_matches('"');
            // Parse formats like "1.0,2.0" or "1.0 2.0" or "(1.0,2.0)"
            let cleaned = unquoted.trim().trim_matches(|c| c == '(' || c == ')');
            let parts: Vec<&str> = cleaned
                .split([',', ' '])
                .filter(|s| !s.is_empty())
                .collect();

            if parts.len() == 2 {
                if let (Ok(x), Ok(y)) = (
                    parts[0].trim().parse::<f64>(),
                    parts[1].trim().parse::<f64>(),
                ) {
                    return Some((x, y));
                }
            }
        }
        None
    }

    fn parse_position_flags(
        statements: &std::collections::BTreeMap<String, String>,
    ) -> (bool, bool) {
        if dot_statement_value(statements, "pos").is_none() {
            return (false, false);
        }
        (
            Self::parse_bool_statement(statements, "pos-x-set").unwrap_or(true),
            Self::parse_bool_statement(statements, "pos-y-set").unwrap_or(true),
        )
    }

    fn parse_bool_statement(
        statements: &std::collections::BTreeMap<String, String>,
        key: &str,
    ) -> Option<bool> {
        dot_statement_value(statements, key)
            .and_then(|value| value.trim().trim_matches('"').parse::<bool>().ok())
    }
}

fn parse_rad_statement(value: &str) -> Option<Rad<f64>> {
    let unquoted = value.trim().trim_matches('"');
    let cleaned = unquoted.trim().trim_end_matches("rad");
    cleaned.trim().parse::<f64>().ok().map(Rad)
}

#[derive(
    Debug, Serialize, Deserialize, Clone, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
pub struct TypstEdge {
    from: Option<(NodeIndex, Hedge)>,
    to: Option<(NodeIndex, Hedge)>,
    data: Option<Vec<u8>>,
    #[with(BendRkyv)]
    bend: Result<Rad<f64>, GeomError>,
    #[with(Point2Rkyv)]
    pos: Point2<f64>,
    start_x: bool,
    start_y: bool,
    #[with(rkyv::with::Map<Point2Rkyv>)]
    label_pos: Option<Point2<f64>>,
    label_angle: Option<f64>,
    #[with(rkyv::with::Map<Vector2Rkyv>)]
    shift: Option<Vector2<f64>>,
    bend_explicit: bool,
    /// Whether `label_pos` was authored rather than computed by layout.
    label_pos_explicit: bool,
    statements: BTreeMap<String, String>,
    pub constraints: PointConstraint,
}
impl HasPointConstraint for TypstEdge {
    fn point_constraint(&self) -> &PointConstraint {
        &self.constraints
    }
}
impl Default for TypstEdge {
    fn default() -> Self {
        Self {
            from: None,
            to: None,
            data: None,
            bend: Err(GeomError::NotComputed),
            pos: Point2::origin(),
            start_x: false,
            start_y: false,
            label_pos: None,
            label_angle: None,
            shift: None,
            bend_explicit: false,
            label_pos_explicit: false,
            statements: BTreeMap::new(),
            constraints: PointConstraint::default(),
        }
    }
}

impl TypstEdge {
    fn parse<N: Topology, V>(
        _inv: &Involution,
        node_store: &NodeStore<N, V>,
        p: HedgePair,
        eid: EdgeIndex,
        data: EdgeData<DotEdgeData>,
        pin_constaints: &EdgeVec<(Point2<f64>, PointConstraint)>,
    ) -> EdgeData<Self> {
        data.map(|d| {
            let shift =
                TypstNode::parse_position(&d.statements, "shift").map(|(x, y)| Vector2::new(x, y));

            let label_pos = TypstNode::parse_position(&d.statements, "label-pos")
                .map(|(x, y)| Point2::new(x, y));
            // Authored unless `to_dot` recorded a layout-computed position.
            let label_pos_explicit = label_pos.is_some()
                && TypstNode::parse_bool_statement(&d.statements, "label-pos-set").unwrap_or(true);
            let label_angle = dot_statement_value(&d.statements, "label-angle").and_then(|value| {
                let unquoted = value.trim().trim_matches('"');
                let cleaned = unquoted.trim().trim_end_matches("rad");
                cleaned.trim().parse::<f64>().ok()
            });
            let bend = dot_statement_value(&d.statements, "bend")
                .and_then(|value| parse_rad_statement(value))
                .ok_or(GeomError::NotComputed);
            let bend_explicit = bend.is_ok();

            let mut from = None;
            let mut to = None;
            match p {
                HedgePair::Split { source, sink, .. } | HedgePair::Paired { source, sink } => {
                    from = Some((node_store.node_id(source), source));
                    to = Some((node_store.node_id(sink), sink));
                }
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                } => {
                    from = Some((node_store.node_id(hedge), hedge));
                }

                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                } => {
                    to = Some((node_store.node_id(hedge), hedge));
                }
            }

            let (pos, constraints) = pin_constaints[eid];
            let (start_x, start_y) = TypstNode::parse_position_flags(&d.statements);

            Self {
                from,
                to,
                pos,
                start_x,
                start_y,
                constraints,
                label_pos,
                label_angle,
                shift,
                bend,
                bend_explicit,
                label_pos_explicit,
                data: d.payload,
                statements: d.statements,
            }
        })
    }

    /// Replaces the label position with a layout-computed one, or none. Any
    /// authored label position statement no longer applies, so it is removed
    /// rather than left to contradict the replacement.
    pub(crate) fn replace_label_pos(&mut self, label_pos: Option<Point2<f64>>) {
        self.label_pos = label_pos;
        self.label_pos_explicit = false;
        remove_dot_statement(&mut self.statements, "label-pos");
        remove_dot_statement(&mut self.statements, "label-pos-set");
    }

    /// Convert back to DotEdgeData
    fn to_dot(&self) -> DotEdgeData {
        let mut statements = self.statements.clone();

        // Add the position and preserve which axes were supplied explicitly.
        statements.insert("pos".to_string(), format!("{},{}", self.pos.x, self.pos.y));
        statements.insert("pos-x-set".to_string(), self.start_x.to_string());
        statements.insert("pos-y-set".to_string(), self.start_y.to_string());

        // Add shift if present
        if let Some(s) = self.shift {
            statements.insert("shift".to_string(), format!("{},{}", s.x, s.y));
        }

        // Add bend if non-default
        if let Ok(b) = self.bend {
            statements.insert("bend".to_string(), format!("{}rad", b.0));
        }

        // Preserve whether the label position was authored or laid out. Without
        // a position, a leftover statement would parse back as authored.
        remove_dot_statement(&mut statements, "label-pos");
        remove_dot_statement(&mut statements, "label-pos-set");
        if let Some(p) = self.label_pos {
            statements.insert("label-pos".to_string(), format!("{},{}", p.x, p.y));
            statements.insert(
                "label-pos-set".to_string(),
                self.label_pos_explicit.to_string(),
            );
        }

        if let Some(a) = self.label_angle {
            statements.insert("label-angle".to_string(), format!("{a}rad"));
        }

        DotEdgeData {
            payload: self.data.clone(),
            local_statements: statements.clone(),
            statements,
            edge_id: None,
        }
    }
}

#[derive(
    Debug, Serialize, Deserialize, Clone, Default, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
pub struct TypstHedge {
    from: usize,
    to: usize,
    weight: f64,
    #[with(rkyv::with::Map<Point2Rkyv>)]
    route_points: Vec<Point2<f64>>,
    statement: Option<String>,
    id: Option<usize>,
    data: Option<Vec<u8>>,
    port_label: Option<String>,
    compasspt: Option<String>,
}

impl TypstHedge {
    /// Convert back to DotHedgeData
    fn to_dot(&self) -> DotHedgeData {
        let statement = if self.statement.is_some() {
            self.statement.clone()
        } else if self.weight != 0.0 {
            Some(format!("weight={}", self.weight))
        } else {
            None
        };

        DotHedgeData {
            statement,
            id: self.id.map(Hedge),
            payload: self.data.clone(),
            port_label: self.port_label.clone(),
            compasspt: self
                .compasspt
                .as_deref()
                .and_then(|value| parse_compass(value).ok())
                .flatten(),
        }
    }

    fn parse(_h: Hedge, data: DotHedgeData) -> Self {
        Self {
            statement: data.statement,
            id: data.id.map(|id| id.0),
            data: data.payload,
            port_label: data.port_label,
            compasspt: data.compasspt.map(|compass| compass.to_string()),
            ..Default::default()
        }
    }
}

/// Reads a compass point as Typst passes it: case-insensitive, with an empty
/// string or `none` for no compass point.
pub(crate) fn parse_compass(value: &str) -> Result<Option<CompassPt>, String> {
    match value.trim().to_ascii_lowercase().as_str() {
        "" | "none" => Ok(None),
        compass => compass
            .parse()
            .map(Some)
            .map_err(|_| format!("Invalid compass point: {compass}")),
    }
}

#[derive(
    Debug, Clone, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
pub struct TypstGraph {
    graph: HedgeGraph<TypstEdge, TypstNode, TypstHedge>,
    global_eval: Option<String>,
    name: String,
    data: Option<Vec<u8>>,
    global_statements: BTreeMap<String, String>,
    default_edge_statements: BTreeMap<String, String>,
    default_node_statements: BTreeMap<String, String>,
    layout_config: LayoutConfig,
    #[serde(default)]
    layout_initialized: bool,
}

impl Deref for TypstGraph {
    type Target = HedgeGraph<TypstEdge, TypstNode, TypstHedge>;
    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}

#[derive(Debug, Clone)]
enum DotPlacementExpr {
    Point {
        point: Point2<f64>,
        pinned: bool,
    },
    Ref {
        target: DotPlacementRef,
        offset: Vector2<f64>,
        pinned: bool,
    },
    Axes {
        x: Option<DotAxisPlacement>,
        y: Option<DotAxisPlacement>,
    },
}

#[derive(Debug, Clone)]
struct DotAxisPlacement {
    coord: DotAxisCoord,
    pinned: bool,
}

#[derive(Debug, Clone)]
enum DotAxisCoord {
    Number(f64),
    Group(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum DotPlacementRef {
    Node(usize),
    Edge(usize),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum DotPlacementTarget {
    Node(usize),
    Edge(usize),
}

#[derive(Debug, Clone)]
struct DotResolvedPlacement {
    point: Point2<f64>,
    x_set: bool,
    y_set: bool,
    pin: Option<PinConstraint>,
}

#[derive(Clone, Copy, Debug)]
struct LayoutRect {
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
}

#[derive(Clone, Copy, Default)]
struct LayoutAxisSelection {
    x: bool,
    y: bool,
}

impl LayoutRect {
    fn centered(center: Point2<f64>, half_width: f64, half_height: f64) -> Self {
        Self {
            min_x: center.x - half_width,
            max_x: center.x + half_width,
            min_y: center.y - half_height,
            max_y: center.y + half_height,
        }
    }

    fn overlaps(&self, other: &Self) -> bool {
        self.max_x > other.min_x
            && other.max_x > self.min_x
            && self.max_y > other.min_y
            && other.max_y > self.min_y
    }

    fn overlap_area(&self, other: &Self) -> f64 {
        let width = (self.max_x.min(other.max_x) - self.min_x.max(other.min_x)).max(0.0);
        let height = (self.max_y.min(other.max_y) - self.min_y.max(other.min_y)).max(0.0);
        width * height
    }
}

struct DotPlacementContext {
    node_exprs: HashMap<usize, DotPlacementExpr>,
    edge_exprs: HashMap<usize, DotPlacementExpr>,
    node_id_map: HashMap<usize, usize>,
    edge_id_map: HashMap<usize, usize>,
    position_flags: HashMap<DotPlacementTarget, (Option<bool>, Option<bool>)>,
    memo: HashMap<DotPlacementTarget, Option<DotResolvedPlacement>>,
    visiting: HashSet<DotPlacementTarget>,
}

impl DotPlacementContext {
    fn new(dot: &DotGraph) -> Self {
        let mut node_exprs = HashMap::new();
        let mut edge_exprs = HashMap::new();
        let mut node_id_map = HashMap::new();
        let mut edge_id_map = HashMap::new();
        let mut position_flags = HashMap::new();

        for (node_id, _, node) in dot.graph.iter_nodes() {
            if let Some(index) = node.index {
                node_id_map.insert(index.0, node_id.0);
            }
            if let Some(expr) = dot_statement_value(&node.statements, "pos").and_then(|value| {
                DotPlacementExpr::parse(value)
                    .unwrap_or_else(|err| panic!("invalid DOT node pos {value:?}: {err}"))
            }) {
                node_exprs.insert(node_id.0, expr);
            }
            let flags = (
                TypstNode::parse_bool_statement(&node.statements, "pos-x-set"),
                TypstNode::parse_bool_statement(&node.statements, "pos-y-set"),
            );
            if flags.0.is_some() || flags.1.is_some() {
                position_flags.insert(DotPlacementTarget::Node(node_id.0), flags);
            }
        }

        for (_, edge_id, edge) in dot.graph.iter_edges() {
            if let Some(index) = edge.data.edge_id {
                edge_id_map.insert(index.0, edge_id.0);
            }
            if let Some(expr) =
                dot_statement_value(&edge.data.statements, "pos").and_then(|value| {
                    DotPlacementExpr::parse(value)
                        .unwrap_or_else(|err| panic!("invalid DOT edge pos {value:?}: {err}"))
                })
            {
                edge_exprs.insert(edge_id.0, expr);
            }
            let flags = (
                TypstNode::parse_bool_statement(&edge.data.statements, "pos-x-set"),
                TypstNode::parse_bool_statement(&edge.data.statements, "pos-y-set"),
            );
            if flags.0.is_some() || flags.1.is_some() {
                position_flags.insert(DotPlacementTarget::Edge(edge_id.0), flags);
            }
        }

        Self {
            node_exprs,
            edge_exprs,
            node_id_map,
            edge_id_map,
            position_flags,
            memo: HashMap::new(),
            visiting: HashSet::new(),
        }
    }

    fn resolve_node(&mut self, node_id: NodeIndex) -> Option<DotResolvedPlacement> {
        self.resolve_target(DotPlacementTarget::Node(node_id.0))
            .unwrap_or_else(|err| panic!("{err}"))
    }

    fn resolve_edge(&mut self, edge_id: EdgeIndex) -> Option<DotResolvedPlacement> {
        self.resolve_target(DotPlacementTarget::Edge(edge_id.0))
            .unwrap_or_else(|err| panic!("{err}"))
    }

    fn resolve_target(
        &mut self,
        target: DotPlacementTarget,
    ) -> Result<Option<DotResolvedPlacement>, String> {
        if let Some(resolved) = self.memo.get(&target) {
            return Ok(resolved.clone());
        }

        if !self.visiting.insert(target) {
            return Err(format!("cyclic DOT pos reference involving {target:?}"));
        }

        let expr = match target {
            DotPlacementTarget::Node(index) => self.node_exprs.get(&index).cloned(),
            DotPlacementTarget::Edge(index) => self.edge_exprs.get(&index).cloned(),
        };

        let mut resolved = expr
            .as_ref()
            .map(|expr| self.resolve_expr(expr))
            .transpose()?;
        if let (Some(resolved), Some((x_set, y_set))) =
            (&mut resolved, self.position_flags.get(&target))
        {
            if let Some(x_set) = x_set {
                resolved.x_set = *x_set;
            }
            if let Some(y_set) = y_set {
                resolved.y_set = *y_set;
            }
        }

        self.visiting.remove(&target);
        self.memo.insert(target, resolved.clone());
        Ok(resolved)
    }

    fn resolve_expr(&mut self, expr: &DotPlacementExpr) -> Result<DotResolvedPlacement, String> {
        match expr {
            DotPlacementExpr::Point { point, pinned } => Ok(DotResolvedPlacement {
                point: *point,
                x_set: true,
                y_set: true,
                pin: pinned.then_some(PinConstraint::Fixed(point.x, point.y)),
            }),
            DotPlacementExpr::Ref {
                target,
                offset,
                pinned,
            } => {
                let reference_target = self.resolve_ref(*target)?;
                let reference = self
                    .resolve_target(reference_target)?
                    .ok_or_else(|| format!("DOT pos reference {target:?} has no position"))?;
                let point = reference.point + *offset;
                Ok(DotResolvedPlacement {
                    point,
                    x_set: true,
                    y_set: true,
                    pin: pinned.then_some(PinConstraint::Fixed(point.x, point.y)),
                })
            }
            DotPlacementExpr::Axes { x, y } => {
                let mut point = Point2::new(0.0, 0.0);
                let mut x_pin = None;
                let mut y_pin = None;

                if let Some(axis) = x {
                    point.x = axis.coord.point_value();
                    if axis.pinned {
                        x_pin = Some(axis.coord.x_pin());
                    }
                }

                if let Some(axis) = y {
                    point.y = axis.coord.point_value();
                    if axis.pinned {
                        y_pin = Some(axis.coord.y_pin());
                    }
                }

                let pin = combine_axis_pins(x_pin, y_pin);
                Ok(DotResolvedPlacement {
                    point,
                    x_set: x.is_some(),
                    y_set: y.is_some(),
                    pin,
                })
            }
        }
    }

    fn resolve_ref(&self, target: DotPlacementRef) -> Result<DotPlacementTarget, String> {
        match target {
            DotPlacementRef::Node(index) => self
                .node_id_map
                .get(&index)
                .copied()
                .map(DotPlacementTarget::Node)
                .ok_or_else(|| {
                    format!("DOT pos references node id {index}, but it does not exist")
                }),
            DotPlacementRef::Edge(index) => self
                .edge_id_map
                .get(&index)
                .copied()
                .map(DotPlacementTarget::Edge)
                .ok_or_else(|| {
                    format!("DOT pos references edge id {index}, but it does not exist")
                }),
        }
    }
}

impl DotPlacementExpr {
    fn parse(input: &str) -> Result<Option<Self>, String> {
        let input = strip_dot_quotes(input);
        if input.is_empty() {
            return Ok(None);
        }

        if let Some(expr) = Self::parse_axes(input)? {
            return Ok(Some(expr));
        }

        let (input, pinned) = input
            .strip_suffix('!')
            .map(|input| (input.trim(), true))
            .unwrap_or((input, false));

        if let Some(expr) = Self::parse_ref(input, pinned) {
            return Ok(Some(expr));
        }

        if let Some((x, y)) = parse_dot_point(input) {
            return Ok(Some(DotPlacementExpr::Point {
                point: Point2::new(x, y),
                pinned,
            }));
        }

        Ok(None)
    }

    fn parse_axes(input: &str) -> Result<Option<Self>, String> {
        if !input
            .split(',')
            .any(|part| part.trim().starts_with("x:") || part.trim().starts_with("y:"))
        {
            return Ok(None);
        }

        let mut x = None;
        let mut y = None;

        for part in input.split(',') {
            let part = part.trim();
            if part.is_empty() {
                return Err("empty axis entry in DOT pos".into());
            }

            let (axis, value) = part.split_once(':').ok_or_else(|| {
                format!("axis entry {part:?} must be written as x:<coord> or y:<coord>")
            })?;
            let target = match axis.trim() {
                "x" => &mut x,
                "y" => &mut y,
                other => return Err(format!("unknown DOT pos axis {other:?}")),
            };

            if target.is_some() {
                return Err(format!("duplicate DOT pos axis {axis:?}"));
            }

            *target = Some(parse_dot_axis_placement(value.trim())?);
        }

        Ok(Some(DotPlacementExpr::Axes { x, y }))
    }

    fn parse_ref(input: &str, pinned: bool) -> Option<Self> {
        let rest = input.strip_prefix("ref(")?;
        let close = rest.find(')')?;
        let target = Self::parse_ref_target(&rest[..close])?;
        let offset = parse_ref_offset(rest[close + 1..].trim())?;
        Some(DotPlacementExpr::Ref {
            target,
            offset,
            pinned,
        })
    }

    fn parse_ref_target(input: &str) -> Option<DotPlacementRef> {
        let (kind, index) = input.split_once(':')?;
        let index = index.trim().parse::<usize>().ok()?;
        match kind.trim() {
            "node" => Some(DotPlacementRef::Node(index)),
            "edge" => Some(DotPlacementRef::Edge(index)),
            _ => None,
        }
    }
}

impl DotAxisCoord {
    fn point_value(&self) -> f64 {
        match self {
            DotAxisCoord::Number(value) => *value,
            DotAxisCoord::Group(_) => 0.0,
        }
    }

    fn x_pin(&self) -> PinConstraint {
        match self {
            DotAxisCoord::Number(value) => PinConstraint::FixX(*value),
            DotAxisCoord::Group(group) => PinConstraint::LinkX(group.clone()),
        }
    }

    fn y_pin(&self) -> PinConstraint {
        match self {
            DotAxisCoord::Number(value) => PinConstraint::FixY(*value),
            DotAxisCoord::Group(group) => PinConstraint::LinkY(group.clone()),
        }
    }
}

fn parse_dot_axis_placement(input: &str) -> Result<DotAxisPlacement, String> {
    let (input, pinned) = input
        .strip_suffix('!')
        .map(|input| (input.trim(), true))
        .unwrap_or((input, false));

    if let Some(group) = parse_dot_link_group(input) {
        if !pinned {
            return Err(format!(
                "group coordinate {input:?} in DOT pos axis syntax must be pinned with !"
            ));
        }
        return Ok(DotAxisPlacement {
            coord: DotAxisCoord::Group(group),
            pinned,
        });
    }

    let value = input
        .parse::<f64>()
        .map_err(|_| format!("DOT pos axis coordinate {input:?} is not a number or group"))?;
    Ok(DotAxisPlacement {
        coord: DotAxisCoord::Number(value),
        pinned,
    })
}

fn parse_dot_link_group(input: &str) -> Option<String> {
    if let Some(group) = input.strip_prefix('@') {
        Some(group.to_string())
    } else if let Some(group) = input.strip_prefix("+@") {
        Some(format!("+{group}"))
    } else {
        input.strip_prefix("-@").map(|group| format!("-{group}"))
    }
}

fn combine_axis_pins(
    x_pin: Option<PinConstraint>,
    y_pin: Option<PinConstraint>,
) -> Option<PinConstraint> {
    match (x_pin, y_pin) {
        (Some(x_pin), Some(y_pin)) => {
            Some(PinConstraint::Combined(Box::new(x_pin), Box::new(y_pin)))
        }
        (Some(pin), None) | (None, Some(pin)) => Some(pin),
        (None, None) => None,
    }
}

fn parse_ref_offset(input: &str) -> Option<Vector2<f64>> {
    if input.is_empty() {
        return Some(Vector2::zero());
    }

    let input = input.strip_prefix('+').unwrap_or(input);
    let (dx, dy) = parse_dot_point(input)?;
    Some(Vector2::new(dx, dy))
}

fn strip_dot_quotes(input: &str) -> &str {
    input.trim().trim_matches('"').trim()
}

fn parse_dot_point(input: &str) -> Option<(f64, f64)> {
    let cleaned = strip_dot_quotes(input)
        .trim_matches(|c| c == '(' || c == ')')
        .trim();
    let parts: Vec<&str> = cleaned
        .split([',', ' '])
        .filter(|part| !part.is_empty())
        .collect();

    if parts.len() != 2 {
        return None;
    }

    Some((parts[0].parse().ok()?, parts[1].parse().ok()?))
}

fn apply_dot_placement_statements(
    statements: &mut BTreeMap<String, String>,
    placement: &DotResolvedPlacement,
) {
    statements.insert(
        "pos".to_string(),
        format!("{},{}", placement.point.x, placement.point.y),
    );
    statements.insert("pos-x-set".to_string(), placement.x_set.to_string());
    statements.insert("pos-y-set".to_string(), placement.y_set.to_string());
    statements.insert(
        "pos-mode".to_string(),
        if placement.pin.is_some() {
            "pin"
        } else {
            "start"
        }
        .to_string(),
    );
    if let Some(pin) = &placement.pin {
        if dot_statement_value(statements, "pin").is_none() {
            statements.insert("pin".to_string(), pin.to_string());
        }
    }
}

fn initial_point_constraint(
    index: LayoutPointIndex,
    statements: &BTreeMap<String, String>,
    placement: Option<&DotResolvedPlacement>,
    group_map: &mut HashMap<String, LayoutPointIndex>,
) -> (Point2<f64>, PointConstraint) {
    let explicit_pin =
        dot_statement_value(statements, "pin").and_then(|value| PinConstraint::parse(value));
    let pin = explicit_pin.or_else(|| placement.and_then(|placement| placement.pin.clone()));

    if let Some(pin) = pin {
        let (mut point, constraints) = pin.point_constraint(index, group_map);
        if let Some(placement) = placement {
            if !matches!(constraints.x, Constraint::Fixed) && placement.x_set {
                point.x = placement.point.x;
            }
            if !matches!(constraints.y, Constraint::Fixed) && placement.y_set {
                point.y = placement.point.y;
            }
        } else if let Some((x, y)) = TypstNode::parse_position(statements, "pos") {
            if matches!(constraints.x, Constraint::Free) {
                point.x = x;
            }
            if matches!(constraints.y, Constraint::Free) {
                point.y = y;
            }
        }
        (point, constraints)
    } else if let Some(placement) = placement {
        (placement.point, PointConstraint::default())
    } else if let Some((x, y)) = TypstNode::parse_position(statements, "pos") {
        (Point2::new(x, y), PointConstraint::default())
    } else {
        (Point2::new(0., 0.), PointConstraint::default())
    }
}

impl TypstGraph {
    /// The graph of `dot`, laid out by the settings of `figment`.
    ///
    /// # Errors
    /// Fails for settings that do not parse.
    pub fn from_dot(dot: DotGraph, figment: &Figment) -> Result<Self, String> {
        let config = LayoutConfig::from_figment(figment)?;
        Ok(Self::from_dot_with_layout_config(dot, config))
    }

    pub(crate) fn from_dot_with_layout_config(dot: DotGraph, config: LayoutConfig) -> Self {
        let mut placement_context = DotPlacementContext::new(&dot);
        let node_placements = dot
            .graph
            .new_nodevec(|nid, _, _| placement_context.resolve_node(nid));
        let edge_placements = dot
            .graph
            .new_edgevec(|_, eid, _| placement_context.resolve_edge(eid));

        let mut group_map = HashMap::new();
        let node_pin_constrains: NodeVec<(Point2<f64>, PointConstraint)> =
            dot.graph.new_nodevec(|nid, _, n| {
                initial_point_constraint(
                    LayoutPointIndex::Node(nid),
                    &n.statements,
                    node_placements[nid].as_ref(),
                    &mut group_map,
                )
            });

        let edge_pin_constrains: EdgeVec<(Point2<f64>, PointConstraint)> =
            dot.graph.new_edgevec(|e, eid, _| {
                initial_point_constraint(
                    LayoutPointIndex::Edge(eid),
                    &e.statements,
                    edge_placements[eid].as_ref(),
                    &mut group_map,
                )
            });

        let graph = dot.graph.map(
            |inv, nid, mut data| {
                if let Some(placement) = &node_placements[nid] {
                    apply_dot_placement_statements(&mut data.statements, placement);
                }
                TypstNode::parse(inv, nid, data, &node_pin_constrains)
            },
            |inv, store, p, eid, data| {
                let mut data = data;
                if let Some(placement) = &edge_placements[eid] {
                    apply_dot_placement_statements(&mut data.data.statements, placement);
                }
                TypstEdge::parse(inv, store, p, eid, data, &edge_pin_constrains)
            },
            TypstHedge::parse,
        );

        let global_eval: Option<String> = dot.global_data.statements.get("eval").cloned();

        Self {
            graph,
            global_eval,
            name: dot.global_data.name,
            data: dot.global_data.payload,
            global_statements: dot
                .global_data
                .statements
                .into_iter()
                .map(|(k, v)| {
                    let clean_key = k.trim().trim_matches('"').to_string();
                    let clean_value = v.trim().trim_matches('"').to_string();
                    (clean_key, clean_value)
                })
                .collect(),
            default_edge_statements: dot
                .global_data
                .edge_statements
                .into_iter()
                .map(|(k, v)| {
                    let clean_key = k.trim().trim_matches('"').to_string();
                    let clean_value = v.trim().trim_matches('"').to_string();
                    (clean_key, clean_value)
                })
                .collect(),
            default_node_statements: dot
                .global_data
                .node_statements
                .into_iter()
                .map(|(k, v)| {
                    let clean_key = k.trim().trim_matches('"').to_string();
                    let clean_value = v.trim().trim_matches('"').to_string();
                    (clean_key, clean_value)
                })
                .collect(),
            layout_config: config,
            layout_initialized: false,
        }
    }
}

impl TryFrom<(DotGraph, Figment)> for TypstGraph {
    type Error = String;

    fn try_from(value: (DotGraph, Figment)) -> Result<Self, String> {
        TypstGraph::from_dot(value.0, &value.1)
    }
}

/// Edges that share a starting target; see [`TypstGraph::fanned_edge_targets`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum FanKind {
    /// Parallel edges between two vertices.
    Chord,
    /// Self-loops and open legs of one vertex.
    Local,
}

#[derive(Clone, Copy)]
pub struct TreeInitCfg {
    pub dy: f64, // ≈ 1.2 * L
    pub dx: f64, // ≈ 0.9 * L
}

/// The side of its vertex that a leg leaves from in a layered layout: north
/// unless its compass port asks for south, east or west.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum LegSide {
    North,
    East,
    South,
    West,
}

impl LegSide {
    fn of(compass: Option<&str>) -> Self {
        match compass {
            Some("s") => Self::South,
            Some("e") => Self::East,
            Some("w") => Self::West,
            _ => Self::North,
        }
    }
}

/// How an iterative solver session starts from its state.
#[derive(Debug, Clone, Copy, PartialEq)]
enum SessionStart {
    /// Lay the state out afresh: place, jitter and settle it before the
    /// first step, as a batch layout does.
    Fresh,
    /// Continue the state exactly where it is, warm from schedule fraction
    /// `warm_u`, as a reheat resumes a finished session.
    Warm { warm_u: f64 },
}

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
enum LayoutAlgo {
    /// Basin hopping: Metropolis hops between relaxed spring basins.
    #[serde(alias = "basin-hopping")]
    Anneal,
    Dot,
    Force,
    Impred,
    #[serde(alias = "railroad")]
    StableLayered,
    /// Annealed Langevin FIRE with a Metropolis gate on crossings.
    StochasticFire,
    Tree,
}

impl LayoutAlgo {
    /// Whether the algorithm relaxes the spring energy step by step, so that
    /// its layouts can be streamed and steered.
    fn is_iterative(self) -> bool {
        matches!(self, Self::Anneal | Self::Force | Self::StochasticFire)
    }
}

fn default_layout_algo() -> LayoutAlgo {
    LayoutAlgo::Force
}

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "lowercase")]
enum LayoutNodeMode {
    Fixed,
    Layout,
}

fn default_layout_node_mode() -> LayoutNodeMode {
    LayoutNodeMode::Layout
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    rkyv::Archive,
    rkyv::Serialize,
    rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
enum LayoutSubgraphMode {
    FixedBoundary,
    Isolated,
}

fn default_layout_subgraph_mode() -> LayoutSubgraphMode {
    LayoutSubgraphMode::FixedBoundary
}

impl LayoutNodeMode {
    fn nodes_are_fixed(self) -> bool {
        matches!(self, LayoutNodeMode::Fixed)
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
    rkyv::Archive,
    rkyv::Serialize,
    rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
enum LayoutDirection {
    Down,
    #[serde(alias = "left-to-right", alias = "left-right", alias = "lr")]
    Right,
}

fn default_layout_direction() -> LayoutDirection {
    LayoutDirection::Down
}

impl LayoutDirection {
    fn transform_layered_point(self, point: Point2<f64>) -> Point2<f64> {
        match self {
            LayoutDirection::Down => point,
            LayoutDirection::Right => Point2::new(-point.y, point.x),
        }
    }

    fn transform_layered_output(self, output: &mut LayeredOutput) {
        if self == LayoutDirection::Down {
            return;
        }

        for (_, position) in output.node_positions.iter_mut() {
            if let Some(position) = position {
                *position = self.transform_layered_point(*position);
            }
        }
        for (_, position) in output.edge_positions.iter_mut() {
            if let Some(position) = position {
                *position = self.transform_layered_point(*position);
            }
        }
        for (_, route) in output.edge_routes.iter_mut() {
            for point in &mut route.source {
                *point = self.transform_layered_point(*point);
            }
            for point in &mut route.sink {
                *point = self.transform_layered_point(*point);
            }
        }
    }

    fn parse_route_exit(self, value: &str) -> Option<LayeredRouteExit> {
        let value = value.trim().to_ascii_lowercase();
        match value.as_str() {
            "auto" | "_" | "center" | "c" => Some(LayeredRouteExit::Auto),
            "up" | "top" | "north" | "n" => match self {
                LayoutDirection::Down => Some(LayeredRouteExit::Up),
                LayoutDirection::Right => None,
            },
            "down" | "bottom" | "south" | "s" => match self {
                LayoutDirection::Down => Some(LayeredRouteExit::Down),
                LayoutDirection::Right => None,
            },
            "left" | "west" | "w" => match self {
                LayoutDirection::Down => None,
                LayoutDirection::Right => Some(LayeredRouteExit::Up),
            },
            "right" | "east" | "e" => match self {
                LayoutDirection::Down => None,
                LayoutDirection::Right => Some(LayeredRouteExit::Down),
            },
            _ => None,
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
    rkyv::Archive,
    rkyv::Serialize,
    rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
enum LayoutRankAlign {
    Center,
    #[serde(alias = "top", alias = "north", alias = "left", alias = "west")]
    Start,
    #[serde(alias = "bottom", alias = "south", alias = "right", alias = "east")]
    End,
}

fn default_rank_align() -> LayoutRankAlign {
    LayoutRankAlign::Center
}

impl LayoutRankAlign {
    fn to_layered(self) -> LayeredRankAlign {
        match self {
            LayoutRankAlign::Center => LayeredRankAlign::Center,
            LayoutRankAlign::Start => LayeredRankAlign::Start,
            LayoutRankAlign::End => LayeredRankAlign::End,
        }
    }
}

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
enum LabelLayout {
    DanglingTangent,
    FixedLength,
    Normal,
    FixedGap,
}

fn default_label_layout() -> LabelLayout {
    LabelLayout::Normal
}

#[derive(
    Debug, Clone, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
struct LayoutConfig {
    #[serde(default = "default_viewport_w", deserialize_with = "deserialize_f64")]
    viewport_w: f64,
    #[serde(default = "default_viewport_h", deserialize_with = "deserialize_f64")]
    viewport_h: f64,
    #[serde(default = "default_tree_dy", deserialize_with = "deserialize_f64")]
    tree_dy: f64,
    #[serde(default = "default_tree_dx", deserialize_with = "deserialize_f64")]
    tree_dx: f64,
    #[serde(default = "default_step", deserialize_with = "deserialize_f64")]
    step: f64,
    #[serde(default = "default_temp", deserialize_with = "deserialize_f64")]
    temp: f64,
    #[serde(default = "default_seed", deserialize_with = "deserialize_u64")]
    seed: u64,
    #[serde(default = "default_delta", deserialize_with = "deserialize_f64")]
    delta: f64,
    #[serde(
        default = "default_directional_force",
        deserialize_with = "deserialize_f64"
    )]
    directional_force: f64,
    #[serde(default = "default_depth_scale", deserialize_with = "deserialize_f64")]
    depth_scale: f64,
    #[serde(
        default = "default_initial_repulsion",
        deserialize_with = "deserialize_f64"
    )]
    initial_repulsion: f64,
    #[serde(
        default = "default_repulsion_growth",
        deserialize_with = "deserialize_f64"
    )]
    repulsion_growth: f64,
    #[serde(
        default = "default_spring_length_scale",
        deserialize_with = "deserialize_f64"
    )]
    spring_length_scale: f64,
    #[serde(
        default = "default_spring_length_scale",
        alias = "external-length",
        deserialize_with = "deserialize_f64"
    )]
    external_length_scale: f64,
    #[serde(
        default = "default_flattening_end",
        deserialize_with = "deserialize_f64"
    )]
    flattening_end: f64,
    #[serde(
        default = "default_label_steps",
        deserialize_with = "deserialize_usize"
    )]
    label_steps: usize,
    #[serde(default = "default_label_layout")]
    label_layout: LabelLayout,
    #[serde(default = "default_label_step", deserialize_with = "deserialize_f64")]
    label_step: f64,
    #[serde(
        default = "default_label_length_scale",
        deserialize_with = "deserialize_f64"
    )]
    internal_label_length_scale: f64,
    #[serde(
        default = "default_label_length_scale",
        deserialize_with = "deserialize_f64"
    )]
    external_label_length_scale: f64,
    #[serde(default = "default_label_charge", deserialize_with = "deserialize_f64")]
    label_charge: f64,
    #[serde(default = "default_label_spring", deserialize_with = "deserialize_f64")]
    label_spring: f64,
    #[serde(
        default = "default_label_early_tol",
        deserialize_with = "deserialize_f64"
    )]
    label_early_tol: f64,
    #[serde(
        default = "default_label_max_delta_scale",
        deserialize_with = "deserialize_f64"
    )]
    label_max_delta_scale: f64,
    #[serde(default = "default_layout_algo")]
    layout_algo: LayoutAlgo,
    #[serde(default = "default_layout_node_mode")]
    layout_nodes: LayoutNodeMode,
    #[serde(default = "default_layout_subgraph_mode")]
    subgraph_mode: LayoutSubgraphMode,
    #[serde(default = "default_layout_direction")]
    layout_direction: LayoutDirection,
    #[serde(default = "default_rank_align")]
    rank_align: LayoutRankAlign,
    #[serde(default, deserialize_with = "deserialize_usize_vec")]
    layout_roots: Vec<usize>,
    #[serde(default, deserialize_with = "deserialize_string_vec")]
    rank_same: Vec<String>,
    #[serde(
        default = "default_route_edge_weight",
        deserialize_with = "deserialize_f64"
    )]
    route_edge_weight: f64,
    #[serde(
        default = "default_route_exit_weight",
        deserialize_with = "deserialize_f64"
    )]
    route_exit_weight: f64,
    #[serde(
        default = "default_route_label_width_scale",
        deserialize_with = "deserialize_f64"
    )]
    route_label_width_scale: f64,
    #[serde(
        default = "default_route_label_width_cap",
        deserialize_with = "deserialize_f64"
    )]
    route_label_width_cap: f64,
    #[serde(default, flatten)]
    spring: SpringConfig,
    #[serde(default, flatten)]
    schedule: ScheduleConfig,
}

impl Default for LayoutConfig {
    fn default() -> Self {
        Self {
            viewport_w: default_viewport_w(),
            viewport_h: default_viewport_h(),
            tree_dy: default_tree_dy(),
            tree_dx: default_tree_dx(),
            step: default_step(),
            temp: default_temp(),
            seed: default_seed(),
            delta: default_delta(),
            directional_force: default_directional_force(),
            depth_scale: default_depth_scale(),
            initial_repulsion: default_initial_repulsion(),
            repulsion_growth: default_repulsion_growth(),
            spring_length_scale: default_spring_length_scale(),
            external_length_scale: default_spring_length_scale(),
            flattening_end: default_flattening_end(),
            label_steps: default_label_steps(),
            label_layout: default_label_layout(),
            label_step: default_label_step(),
            internal_label_length_scale: default_label_length_scale(),
            external_label_length_scale: default_label_length_scale(),
            label_charge: default_label_charge(),
            label_spring: default_label_spring(),
            label_early_tol: default_label_early_tol(),
            label_max_delta_scale: default_label_max_delta_scale(),
            layout_algo: default_layout_algo(),
            layout_nodes: default_layout_node_mode(),
            subgraph_mode: default_layout_subgraph_mode(),
            layout_direction: default_layout_direction(),
            rank_align: default_rank_align(),
            layout_roots: Vec::new(),
            rank_same: Vec::new(),
            route_edge_weight: default_route_edge_weight(),
            route_exit_weight: default_route_exit_weight(),
            route_label_width_scale: default_route_label_width_scale(),
            route_label_width_cap: default_route_label_width_cap(),
            spring: SpringConfig::default(),
            schedule: ScheduleConfig::default(),
        }
    }
}

impl LayoutConfig {
    /// The settings of `figment`, with the defaults of those it leaves out.
    ///
    /// # Errors
    /// Fails for a setting that does not parse, rather than silently laying
    /// out with the defaults of every other one.
    fn from_figment(figment: &Figment) -> Result<Self, String> {
        figment
            .extract::<Self>()
            .map_err(|error| format!("invalid layout settings: {error}"))
    }

    /// Every real-valued setting, by its DOT name. A solver needs each of them
    /// finite: an infinite step or a `NaN` coupling spreads to every coordinate.
    fn real_settings(&self) -> [(&'static str, f64); 40] {
        let spring = &self.spring;
        [
            ("viewport-w", self.viewport_w),
            ("viewport-h", self.viewport_h),
            ("tree-dy", self.tree_dy),
            ("tree-dx", self.tree_dx),
            ("step", self.step),
            ("temp", self.temp),
            ("delta", self.delta),
            ("directional-force", self.directional_force),
            ("depth-scale", self.depth_scale),
            ("initial-repulsion", self.initial_repulsion),
            ("repulsion-growth", self.repulsion_growth),
            ("spring-length-scale", self.spring_length_scale),
            ("external-length-scale", self.external_length_scale),
            ("flattening-end", self.flattening_end),
            ("label-step", self.label_step),
            (
                "internal-label-length-scale",
                self.internal_label_length_scale,
            ),
            (
                "external-label-length-scale",
                self.external_label_length_scale,
            ),
            ("label-charge", self.label_charge),
            ("label-spring", self.label_spring),
            ("label-early-tol", self.label_early_tol),
            ("label-max-delta-scale", self.label_max_delta_scale),
            ("route-edge-weight", self.route_edge_weight),
            ("route-exit-weight", self.route_exit_weight),
            ("route-label-width-scale", self.route_label_width_scale),
            ("route-label-width-cap", self.route_label_width_cap),
            ("length-scale", spring.length_scale),
            ("k-spring", spring.k_spring),
            ("beta", spring.beta),
            ("gamma-dangling", spring.gamma_dangling),
            ("gamma-dangling-centroid", spring.gamma_dangling_centroid),
            ("external-pull", spring.external_pull),
            ("external-pull-balance", spring.external_pull_balance),
            ("external-pull-attachment", spring.external_pull_attachment),
            ("gamma-ev", spring.gamma_ev),
            ("gamma-ee", spring.gamma_ee),
            ("g-center", spring.g_center),
            ("crossing-penalty", spring.crossing_penalty),
            ("eps", spring.eps),
            ("cool", self.schedule.cool),
            ("early-tol", self.schedule.early_tol),
        ]
    }

    fn is_layout_statement_key(key: &str) -> bool {
        let normalized = key.replace('_', "-");
        matches!(
            normalized.as_str(),
            "beta"
                | "cool"
                | "crossing-penalty"
                | "delta"
                | "directional-force"
                | "early-tol"
                | "epochs"
                | "eps"
                | "g-center"
                | "gamma-dangling"
                | "gamma-dangling-centroid"
                | "external-pull"
                | "external-pull-balance"
                | "external-pull-attachment"
                | "gamma-ee"
                | "gamma-ev"
                | "k-spring"
                | "label-charge"
                | "label-early-tol"
                | "label-layout"
                | "internal-label-length-scale"
                | "external-label-length-scale"
                | "label-max-delta-scale"
                | "label-spring"
                | "label-step"
                | "label-steps"
                | "layout-algo"
                | "layout-direction"
                | "layout-nodes"
                | "layout-roots"
                | "length-scale"
                | "rank-align"
                | "rank-same"
                | "route-edge-weight"
                | "route-exit-weight"
                | "route-label-width-cap"
                | "route-label-width-scale"
                | "seed"
                | "sink-route-exit"
                | "source-route-exit"
                | "step"
                | "steps"
                | "subgraph-mode"
                | "temp"
                | "tree-dx"
                | "tree-dy"
                | "viewport-h"
                | "viewport-w"
                | "initial-repulsion"
                | "repulsion-growth"
                | "spring-length-scale"
                | "external-length-scale"
                | "external-length"
                | "depth-scale"
                | "flattening-end"
        )
    }
}

pub(crate) fn default_figment() -> Figment {
    Figment::from(Serialized::from(
        BTreeMap::<String, String>::new(),
        Profile::Default,
    ))
}

fn default_viewport_w() -> f64 {
    10.0
}

fn default_viewport_h() -> f64 {
    10.0
}

fn default_tree_dy() -> f64 {
    1.2
}

fn default_tree_dx() -> f64 {
    0.9
}

fn default_step() -> f64 {
    0.81
}

fn default_temp() -> f64 {
    0.3
}

fn default_seed() -> u64 {
    2
}

fn default_delta() -> f64 {
    0.4
}

fn default_directional_force() -> f64 {
    5.0
}

fn default_depth_scale() -> f64 {
    1.0
}

fn default_flattening_end() -> f64 {
    0.5
}

fn default_label_steps() -> usize {
    20
}

fn default_label_step() -> f64 {
    0.15
}

fn default_label_length_scale() -> f64 {
    0.6
}

fn default_label_charge() -> f64 {
    3.0
}

fn default_label_spring() -> f64 {
    23.0
}

fn default_label_early_tol() -> f64 {
    1e-3
}

fn default_label_max_delta_scale() -> f64 {
    0.5
}

fn default_route_edge_weight() -> f64 {
    0.15
}

fn default_route_exit_weight() -> f64 {
    4.0
}

fn default_route_label_width_scale() -> f64 {
    1.0
}

fn default_route_label_width_cap() -> f64 {
    2.0
}

fn default_crossing_penalty() -> f64 {
    30.0
}

#[derive(
    Debug, Clone, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case", default)]
struct SpringConfig {
    #[serde(default = "default_length_scale", deserialize_with = "deserialize_f64")]
    length_scale: f64,
    #[serde(default = "default_k_spring", deserialize_with = "deserialize_f64")]
    k_spring: f64,
    #[serde(default = "default_beta", deserialize_with = "deserialize_f64")]
    beta: f64,
    #[serde(
        default = "default_gamma_dangling",
        deserialize_with = "deserialize_f64"
    )]
    gamma_dangling: f64,
    #[serde(
        default = "default_gamma_dangling_centroid",
        deserialize_with = "deserialize_f64"
    )]
    gamma_dangling_centroid: f64,
    #[serde(default, deserialize_with = "deserialize_f64")]
    external_pull: f64,
    #[serde(deserialize_with = "deserialize_f64")]
    external_pull_balance: f64,
    #[serde(deserialize_with = "deserialize_f64")]
    external_pull_attachment: f64,
    #[serde(default = "default_gamma_ev", deserialize_with = "deserialize_f64")]
    gamma_ev: f64,
    #[serde(default = "default_gamma_ee", deserialize_with = "deserialize_f64")]
    gamma_ee: f64,
    #[serde(default = "default_g_center", deserialize_with = "deserialize_f64")]
    g_center: f64,
    #[serde(
        default = "default_crossing_penalty",
        deserialize_with = "deserialize_f64"
    )]
    crossing_penalty: f64,
    #[serde(default = "default_eps", deserialize_with = "deserialize_f64")]
    eps: f64,
}

impl Default for SpringConfig {
    fn default() -> Self {
        Self {
            length_scale: default_length_scale(),
            k_spring: default_k_spring(),
            beta: default_beta(),
            gamma_dangling: default_gamma_dangling(),
            gamma_dangling_centroid: default_gamma_dangling_centroid(),
            external_pull: 0.0,
            external_pull_balance: 1.0,
            external_pull_attachment: 1.0,
            gamma_ev: default_gamma_ev(),
            gamma_ee: default_gamma_ee(),
            g_center: default_g_center(),
            crossing_penalty: default_crossing_penalty(),
            eps: default_eps(),
        }
    }
}

impl From<&SpringConfig> for ParamTuning {
    fn from(cfg: &SpringConfig) -> Self {
        ParamTuning {
            length_scale: cfg.length_scale,
            k_spring: cfg.k_spring,
            beta: cfg.beta,
            gamma_dangling: cfg.gamma_dangling,
            gamma_dangling_centroid: cfg.gamma_dangling_centroid,
            external_pull: cfg.external_pull,
            external_pull_balance: cfg.external_pull_balance,
            external_pull_attachment: cfg.external_pull_attachment,
            gamma_ev: cfg.gamma_ev,
            gamma_ee: cfg.gamma_ee,
            g_center: cfg.g_center,
            crossing_penalty: cfg.crossing_penalty,
            eps: cfg.eps,
        }
    }
}

#[derive(
    Debug, Clone, Serialize, Deserialize, rkyv::Archive, rkyv::Serialize, rkyv::Deserialize,
)]
#[archive(check_bytes)]
#[serde(rename_all = "kebab-case")]
struct ScheduleConfig {
    #[serde(default = "default_steps", deserialize_with = "deserialize_usize")]
    steps: usize,
    #[serde(default = "default_epochs", deserialize_with = "deserialize_usize")]
    epochs: usize,
    #[serde(default = "default_cool", deserialize_with = "deserialize_f64")]
    cool: f64,
    #[serde(default = "default_early_tol", deserialize_with = "deserialize_f64")]
    early_tol: f64,
}

impl Default for ScheduleConfig {
    fn default() -> Self {
        Self {
            steps: default_steps(),
            epochs: default_epochs(),
            cool: default_cool(),
            early_tol: default_early_tol(),
        }
    }
}

fn default_initial_repulsion() -> f64 {
    1.0
}

fn default_repulsion_growth() -> f64 {
    0.7
}

fn default_spring_length_scale() -> f64 {
    1.0
}

fn default_length_scale() -> f64 {
    0.5
}

fn default_k_spring() -> f64 {
    11.0
}

fn default_beta() -> f64 {
    50.0
}

fn default_gamma_dangling() -> f64 {
    5.0
}

fn default_gamma_dangling_centroid() -> f64 {
    0.0
}

fn default_gamma_ev() -> f64 {
    0.01
}

fn default_gamma_ee() -> f64 {
    0.10
}

fn default_g_center() -> f64 {
    0.005
}

fn default_eps() -> f64 {
    1e-4
}

fn default_steps() -> usize {
    100
}

fn default_epochs() -> usize {
    30
}

fn default_cool() -> f64 {
    0.85
}

fn default_early_tol() -> f64 {
    1e-6
}

/// `value` with the minus sign U+2212, which Typst's `str` writes for negative
/// numbers, replaced by the ASCII hyphen-minus that Rust's number parsers read.
fn ascii_minus(value: &str) -> Cow<'_, str> {
    if value.contains('\u{2212}') {
        Cow::Owned(value.replace('\u{2212}', "-"))
    } else {
        Cow::Borrowed(value)
    }
}

fn deserialize_f64<'de, D>(deserializer: D) -> Result<f64, D::Error>
where
    D: serde::de::Deserializer<'de>,
{
    struct F64Visitor;

    impl<'de> serde::de::Visitor<'de> for F64Visitor {
        type Value = f64;

        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("a number or a numeric string")
        }

        fn visit_f64<E>(self, value: f64) -> Result<f64, E> {
            Ok(value)
        }

        fn visit_u64<E>(self, value: u64) -> Result<f64, E> {
            Ok(value as f64)
        }

        fn visit_i64<E>(self, value: i64) -> Result<f64, E> {
            Ok(value as f64)
        }

        fn visit_str<E>(self, value: &str) -> Result<f64, E>
        where
            E: serde::de::Error,
        {
            ascii_minus(value).parse().map_err(E::custom)
        }

        fn visit_string<E>(self, value: String) -> Result<f64, E>
        where
            E: serde::de::Error,
        {
            self.visit_str(&value)
        }
    }

    deserializer.deserialize_any(F64Visitor)
}

fn deserialize_u64<'de, D>(deserializer: D) -> Result<u64, D::Error>
where
    D: serde::de::Deserializer<'de>,
{
    struct U64Visitor;

    impl<'de> serde::de::Visitor<'de> for U64Visitor {
        type Value = u64;

        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("a non-negative integer or numeric string")
        }

        fn visit_u64<E>(self, value: u64) -> Result<u64, E> {
            Ok(value)
        }

        fn visit_i64<E>(self, value: i64) -> Result<u64, E>
        where
            E: serde::de::Error,
        {
            if value < 0 {
                return Err(E::custom("expected non-negative integer"));
            }
            Ok(value as u64)
        }

        fn visit_f64<E>(self, value: f64) -> Result<u64, E>
        where
            E: serde::de::Error,
        {
            if value.is_sign_negative() {
                return Err(E::custom("expected non-negative integer"));
            }
            Ok(value as u64)
        }

        fn visit_str<E>(self, value: &str) -> Result<u64, E>
        where
            E: serde::de::Error,
        {
            ascii_minus(value).parse().map_err(E::custom)
        }

        fn visit_string<E>(self, value: String) -> Result<u64, E>
        where
            E: serde::de::Error,
        {
            self.visit_str(&value)
        }
    }

    deserializer.deserialize_any(U64Visitor)
}

fn deserialize_usize<'de, D>(deserializer: D) -> Result<usize, D::Error>
where
    D: serde::de::Deserializer<'de>,
{
    struct UsizeVisitor;

    impl<'de> serde::de::Visitor<'de> for UsizeVisitor {
        type Value = usize;

        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("a non-negative integer or numeric string")
        }

        fn visit_u64<E>(self, value: u64) -> Result<usize, E> {
            Ok(value as usize)
        }

        fn visit_i64<E>(self, value: i64) -> Result<usize, E>
        where
            E: serde::de::Error,
        {
            if value < 0 {
                return Err(E::custom("expected non-negative integer"));
            }
            Ok(value as usize)
        }

        fn visit_f64<E>(self, value: f64) -> Result<usize, E>
        where
            E: serde::de::Error,
        {
            if value.is_sign_negative() {
                return Err(E::custom("expected non-negative integer"));
            }
            Ok(value as usize)
        }

        fn visit_str<E>(self, value: &str) -> Result<usize, E>
        where
            E: serde::de::Error,
        {
            ascii_minus(value).parse().map_err(E::custom)
        }

        fn visit_string<E>(self, value: String) -> Result<usize, E>
        where
            E: serde::de::Error,
        {
            self.visit_str(&value)
        }
    }

    deserializer.deserialize_any(UsizeVisitor)
}

fn deserialize_usize_vec<'de, D>(deserializer: D) -> Result<Vec<usize>, D::Error>
where
    D: serde::de::Deserializer<'de>,
{
    struct UsizeVecVisitor;

    impl<'de> serde::de::Visitor<'de> for UsizeVecVisitor {
        type Value = Vec<usize>;

        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("an array of node indices or a comma-separated index string")
        }

        fn visit_seq<A>(self, mut seq: A) -> Result<Vec<usize>, A::Error>
        where
            A: serde::de::SeqAccess<'de>,
        {
            let mut values = Vec::new();
            while let Some(value) = seq.next_element::<usize>()? {
                values.push(value);
            }
            Ok(values)
        }

        fn visit_u64<E>(self, value: u64) -> Result<Vec<usize>, E>
        where
            E: serde::de::Error,
        {
            Ok(vec![usize::try_from(value).map_err(E::custom)?])
        }

        fn visit_i64<E>(self, value: i64) -> Result<Vec<usize>, E>
        where
            E: serde::de::Error,
        {
            if value < 0 {
                return Err(E::custom("layout root indices must be non-negative"));
            }
            Ok(vec![usize::try_from(value).map_err(E::custom)?])
        }

        fn visit_str<E>(self, value: &str) -> Result<Vec<usize>, E>
        where
            E: serde::de::Error,
        {
            if value.trim().is_empty() {
                return Ok(Vec::new());
            }
            value
                .split([',', ' '])
                .filter(|part| !part.trim().is_empty())
                .map(|part| part.trim().parse().map_err(E::custom))
                .collect()
        }

        fn visit_string<E>(self, value: String) -> Result<Vec<usize>, E>
        where
            E: serde::de::Error,
        {
            self.visit_str(&value)
        }
    }

    deserializer.deserialize_any(UsizeVecVisitor)
}

fn deserialize_string_vec<'de, D>(deserializer: D) -> Result<Vec<String>, D::Error>
where
    D: serde::de::Deserializer<'de>,
{
    struct StringVecVisitor;

    impl<'de> serde::de::Visitor<'de> for StringVecVisitor {
        type Value = Vec<String>;

        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("an array of strings or a comma-separated string")
        }

        fn visit_seq<A>(self, mut seq: A) -> Result<Vec<String>, A::Error>
        where
            A: serde::de::SeqAccess<'de>,
        {
            let mut values = Vec::new();
            while let Some(value) = seq.next_element::<String>()? {
                values.push(value);
            }
            Ok(values)
        }

        fn visit_str<E>(self, value: &str) -> Result<Vec<String>, E>
        where
            E: serde::de::Error,
        {
            if value.trim().is_empty() {
                return Ok(Vec::new());
            }
            Ok(value
                .split([',', ' '])
                .filter_map(|part| {
                    let part = part.trim();
                    (!part.is_empty()).then(|| part.to_string())
                })
                .collect())
        }

        fn visit_string<E>(self, value: String) -> Result<Vec<String>, E>
        where
            E: serde::de::Error,
        {
            self.visit_str(&value)
        }
    }

    deserializer.deserialize_any(StringVecVisitor)
}

type LayoutPositions = (
    NodeVec<Point2<f64>>,
    EdgeVec<Point2<f64>>,
    HedgeVec<Vec<Point2<f64>>>,
);

impl TypstGraph {
    pub fn layout(&mut self) {
        self.layout_with_subgraph(None)
            .expect("full graph layout should not fail");
    }

    pub fn layout_with_subgraph(&mut self, subgraph: Option<&SuBitGraph>) -> Result<(), String> {
        if matches!(self.layout_config.layout_algo, LayoutAlgo::Impred) {
            return Err(
                "ImPrEd requires the shared Typst pipeline to prepare a constrained EC seed"
                    .to_owned(),
            );
        }
        self.validate_layout()?;
        if subgraph.is_some_and(SubSetLike::is_empty) {
            return Ok(());
        }

        let iterative = self.layout_config.layout_algo.is_iterative();
        let isolated = subgraph.is_some()
            && iterative
            && self.layout_config.subgraph_mode == LayoutSubgraphMode::Isolated;
        if isolated {
            self.validate_isolated_subgraph_groups(subgraph.unwrap())?;
        }
        let selected_items = isolated.then(|| self.selected_layout_items(subgraph.unwrap()));
        let node_count = selected_items.as_ref().map_or(self.n_live(), |(nodes, _)| {
            nodes.iter().filter(|(_, selected)| **selected).count()
        });
        let spring_params = ParamTuning::from(&self.layout_config.spring);
        let (tree_cfg, energy) = self.tree_init_cfg(&spring_params, node_count);
        if !iterative {
            self.clear_hedge_route_points(isolated.then(|| subgraph.unwrap()));
        }

        let fixed_nodes = self.layout_config.layout_nodes.nodes_are_fixed();
        if let Some(subgraph) = subgraph {
            let (mut vertex_points, mut edge_points, route_points) =
                match self.layout_config.layout_algo {
                    LayoutAlgo::Tree | LayoutAlgo::Dot | LayoutAlgo::StableLayered => {
                        let (nodes, edges) = if fixed_nodes {
                            let (_, selected_edges) = self.selected_layout_items(subgraph);
                            self.fixed_node_partial_layout_positions(
                                tree_cfg,
                                self.layout_config.layout_algo,
                                Some(&selected_edges),
                            )
                        } else {
                            self.partial_layout_positions(
                                tree_cfg,
                                self.layout_config.layout_algo,
                                subgraph,
                            )
                        };
                        (nodes, edges, self.layout_route_points())
                    }
                    LayoutAlgo::Anneal | LayoutAlgo::Force | LayoutAlgo::StochasticFire => {
                        self.partial_optimized_positions(tree_cfg, subgraph, &energy)
                    }
                    LayoutAlgo::Impred => unreachable!("ImPrEd seed dispatch checked above"),
                };
            self.apply_layout_constraints(&mut vertex_points, &mut edge_points);
            self.update_positions(
                vertex_points,
                edge_points,
                route_points,
                selected_items.as_ref().map(|(nodes, edges)| (nodes, edges)),
                isolated.then_some(subgraph),
            );
            if matches!(
                self.layout_config.layout_algo,
                LayoutAlgo::Dot | LayoutAlgo::StableLayered
            ) {
                self.clear_edge_label_positions();
            } else {
                self.layout_edge_labels(
                    energy.spring_length,
                    selected_items.as_ref().map(|(nodes, edges)| (nodes, edges)),
                );
            }
            return Ok(());
        }

        if matches!(
            self.layout_config.layout_algo,
            LayoutAlgo::Tree | LayoutAlgo::Dot | LayoutAlgo::StableLayered
        ) {
            let (mut vertex_points, mut edge_points) = if fixed_nodes {
                self.fixed_node_direct_layout_positions(tree_cfg, self.layout_config.layout_algo)
            } else {
                self.direct_layout_positions(tree_cfg, self.layout_config.layout_algo)
            };
            self.apply_layout_constraints(&mut vertex_points, &mut edge_points);
            self.update_positions(
                vertex_points,
                edge_points,
                self.layout_route_points(),
                None,
                None,
            );
            if matches!(
                self.layout_config.layout_algo,
                LayoutAlgo::Dot | LayoutAlgo::StableLayered
            ) {
                self.clear_edge_label_positions();
            } else {
                self.layout_edge_labels(energy.spring_length, None);
            }
            self.layout_initialized = true;
            return Ok(());
        }

        let (mut vertex_points, mut edge_points, route_points) = if fixed_nodes {
            let full = self.full_filter();
            self.partial_optimized_positions(tree_cfg, &full, &energy)
        } else {
            let (pos_n, pos_e) = self.initial_solver_positions(tree_cfg);
            self.optimized_positions(pos_n, pos_e, &energy, None, None)
        };

        self.apply_layout_constraints(&mut vertex_points, &mut edge_points);
        self.update_positions(vertex_points, edge_points, route_points, None, None);
        self.layout_edge_labels(energy.spring_length, None);
        self.layout_initialized = true;
        Ok(())
    }

    fn validate_layout(&self) -> Result<(), String> {
        if let Some((name, _)) = self
            .layout_config
            .real_settings()
            .into_iter()
            .find(|(_, value)| !value.is_finite())
        {
            return Err(format!("{name} must be a finite number"));
        }
        for (name, value) in [
            ("initial-repulsion", self.layout_config.initial_repulsion),
            ("repulsion-growth", self.layout_config.repulsion_growth),
        ] {
            if !(0.0..=1.0).contains(&value) {
                return Err(format!("{name} must be a finite fraction between 0 and 1"));
            }
        }
        if !self.layout_config.spring_length_scale.is_finite()
            || self.layout_config.spring_length_scale <= 0.0
        {
            return Err("spring-length-scale must be a positive finite multiplier".to_string());
        }
        if !self.layout_config.external_length_scale.is_finite()
            || self.layout_config.external_length_scale <= 0.0
        {
            return Err("external-length-scale must be a positive finite multiplier".to_string());
        }
        for (name, value) in [
            ("external-pull", self.layout_config.spring.external_pull),
            (
                "external-pull-balance",
                self.layout_config.spring.external_pull_balance,
            ),
            (
                "external-pull-attachment",
                self.layout_config.spring.external_pull_attachment,
            ),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(format!("{name} must be a non-negative finite number"));
            }
        }
        if !self.layout_config.depth_scale.is_finite() || self.layout_config.depth_scale < 0.0 {
            return Err("depth-scale must be a non-negative finite number".to_string());
        }
        if !(0.0..=1.0).contains(&self.layout_config.flattening_end) {
            return Err("flattening-end must be a finite fraction between 0 and 1".to_string());
        }
        if !self.layout_config.temp.is_finite() || self.layout_config.temp < 0.0 {
            return Err("temp must be a non-negative finite number".to_string());
        }
        for (kind, index, statements) in (0..self.node_bound())
            .map(|i| ("node", i, &self[NodeIndex(i)].statements))
            .chain((0..self.n_edges()).map(|i| ("edge", i, &self[EdgeIndex(i)].statements)))
        {
            if let Some(z) = dot_statement_value(statements, "pos-z") {
                if !z
                    .trim()
                    .trim_matches('"')
                    .parse::<f64>()
                    .is_ok_and(f64::is_finite)
                {
                    return Err(format!("{kind} {index}: pos-z must be a finite number"));
                }
            }
            if let Some(mode) = dot_statement_value(statements, "pos-z-mode") {
                if !matches!(mode.trim().trim_matches('"'), "pin" | "start") {
                    return Err(format!("{kind} {index}: pos-z-mode must be pin or start"));
                }
            }
        }
        for hedge in 0..self.n_hedges() {
            if self.graph[Hedge(hedge)]
                .route_points
                .iter()
                .any(|point| !point.x.is_finite() || !point.y.is_finite())
            {
                return Err(format!("half-edge {hedge}: route points must be finite"));
            }
        }
        for (_, edge, data) in self.graph.iter_edges() {
            if dot_statement_value(&data.data.statements, "spring-length").is_some()
                && !Self::positive_statement_f64(&data.data.statements, "spring-length")
                    .is_some_and(|scale| scale > 0.0)
            {
                return Err(format!(
                    "edge {edge}: spring-length must be a positive finite multiplier"
                ));
            }
        }
        // The solvers measure these settings in spring lengths, or their
        // squares, and the spring length may reach `MAX_SPRING_LENGTH`. The
        // spring settings that derive it are valid by now.
        let config = &self.layout_config;
        let (_, energy) = self.tree_init_cfg(&ParamTuning::from(&config.spring), self.n_live());
        for (name, value, power) in [
            ("delta", config.delta, 1),
            ("early-tol", config.schedule.early_tol, 1),
            ("directional-force", config.directional_force, 1),
            ("tree-dx", config.tree_dx, 1),
            ("tree-dy", config.tree_dy, 1),
            ("label-max-delta-scale", config.label_max_delta_scale, 1),
            (
                "internal-label-length-scale",
                config.internal_label_length_scale,
                1,
            ),
            (
                "external-label-length-scale",
                config.external_label_length_scale,
                1,
            ),
            ("label-charge", config.label_charge, 2),
        ] {
            if !(value * energy.spring_length.powi(power)).is_finite() {
                return Err(format!(
                    "{name} overflows once scaled by the spring length; lower it or length-scale"
                ));
            }
        }
        self.validate_tree_spread(energy.spring_length)
    }

    /// Whether the tree spacings, scaled by `spring_length`, keep every start
    /// position and every difference between two of them finite. A start places
    /// at most one rank or sibling slot per point, so spacings well below the
    /// range of `f64` over the point count pass at once. Larger ones pass only
    /// for a fresh, free start whose tree placement, the start of
    /// [`Self::new_positions`], spans a finite extent; a layered layout or a
    /// start around fixed vertices offers no such placement to measure.
    fn validate_tree_spread(&self, spring_length: f64) -> Result<(), String> {
        let config = &self.layout_config;
        let points = (self.node_bound() + self.n_edges() + 1) as f64;
        let spacing = config.tree_dx.abs().max(config.tree_dy.abs()) * spring_length;
        if (2.0 * points * spacing).is_finite() {
            return Ok(());
        }
        let measurable = !self.layout_initialized
            && !config.layout_nodes.nodes_are_fixed()
            && !matches!(
                config.layout_algo,
                LayoutAlgo::Dot | LayoutAlgo::StableLayered
            );
        let finite_extent = measurable && {
            let (nodes, edges) = self.new_positions(TreeInitCfg {
                dx: config.tree_dx * spring_length,
                dy: config.tree_dy * spring_length,
            });
            let points: Vec<_> = nodes
                .iter()
                .map(|(_, &point)| point)
                .chain(edges.iter().map(|(_, &point)| point))
                .collect();
            (0..2).all(|axis| {
                let values = || points.iter().map(|point| point[axis]);
                let low = values().fold(f64::INFINITY, f64::min);
                let high = values().fold(f64::NEG_INFINITY, f64::max);
                values().all(f64::is_finite) && (points.is_empty() || (high - low).is_finite())
            })
        };
        if finite_extent {
            Ok(())
        } else {
            Err(
                "tree-dx and tree-dy spread the start beyond the range of f64 once scaled by \
                 the spring length; lower them or length-scale"
                    .to_string(),
            )
        }
    }

    pub fn layout_energy_state(
        &self,
    ) -> (
        LayoutState<'_, TypstEdge, TypstNode, TypstHedge, NodeForest>,
        SpringChargeEnergy,
    ) {
        let spring_params = ParamTuning::from(&self.layout_config.spring);
        let (tree_cfg, energy) = self.tree_init_cfg(&spring_params, self.n_live());
        let (pos_n, pos_e) = self.initial_solver_positions(tree_cfg);
        (self.solver_state(pos_n, pos_e, &energy), energy)
    }

    /// The solver state that starts from `pos_n` and `pos_e`, with grouped
    /// coordinates aligned, the current route bends and the spring lengths of
    /// every edge.
    fn solver_state(
        &self,
        mut pos_n: NodeVec<Point2<f64>>,
        mut pos_e: EdgeVec<Point2<f64>>,
        energy: &SpringChargeEnergy,
    ) -> LayoutState<'_, TypstEdge, TypstNode, TypstHedge, NodeForest> {
        self.apply_initial_grouped_constraints(&mut pos_n, &mut pos_e);
        let spring_length = energy.spring_length;
        let mut state = self.graph.new_layout_state(
            pos_n,
            pos_e,
            self.layout_config.delta * spring_length,
            // The iterative solvers integrate forces, which scale with the
            // spring length.
            self.layout_config.directional_force
                * if self.layout_config.layout_algo.is_iterative() {
                    spring_length
                } else {
                    1.0
                },
            // The solvers evaluate whole energies, never cached deltas.
            false,
        );
        state.route_points = self.initial_solver_route_points();
        state.edge_spring_length_scales = self.new_edgevec(|edge, _, pair| {
            let external = if matches!(pair, HedgePair::Unpaired { .. }) {
                self.layout_config.external_length_scale
            } else {
                1.0
            };
            self.layout_config.spring_length_scale
                * external
                * Self::positive_statement_f64(&edge.statements, "spring-length").unwrap_or(1.0)
        });
        state
    }

    fn tree_init_cfg(
        &self,
        tune: &ParamTuning,
        node_count: usize,
    ) -> (TreeInitCfg, SpringChargeEnergy) {
        let energycfg = SpringChargeEnergy::from_graph(
            node_count,
            self.layout_config.viewport_w,
            self.layout_config.viewport_h,
            *tune,
        );

        let l = energycfg.spring_length;
        (
            TreeInitCfg {
                dy: self.layout_config.tree_dy * l,
                dx: self.layout_config.tree_dx * l,
            },
            energycfg,
        )
    }

    fn apply_grouped_constraints(
        &self,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
    ) {
        let nodes_are_fixed = self.layout_config.layout_nodes.nodes_are_fixed();
        self.apply_group_references(pos_v, pos_e, nodes_are_fixed);
        self.apply_group_directions(pos_v, pos_e, nodes_are_fixed);
    }

    fn apply_initial_grouped_constraints(
        &self,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
    ) {
        self.apply_group_starts(
            pos_v,
            pos_e,
            self.layout_config.layout_nodes.nodes_are_fixed(),
        );
        self.apply_grouped_constraints(pos_v, pos_e);
    }

    fn apply_group_starts(
        &self,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
        nodes_are_fixed: bool,
    ) {
        let mut x_starts = HashMap::<LayoutPointIndex, (f64, usize)>::new();
        let mut y_starts = HashMap::<LayoutPointIndex, (f64, usize)>::new();
        if !nodes_are_fixed {
            for i in 0..pos_v.len().0 {
                let index = NodeIndex(i);
                let node = &self[index];
                if TypstNode::parse_bool_statement(&node.statements, "group-start-x")
                    .unwrap_or(false)
                {
                    if let Constraint::Grouped(reference, _) = node.constraints.x {
                        let start = x_starts.entry(reference).or_default();
                        start.0 += pos_v[index].x;
                        start.1 += 1;
                    }
                }
                if TypstNode::parse_bool_statement(&node.statements, "group-start-y")
                    .unwrap_or(false)
                {
                    if let Constraint::Grouped(reference, _) = node.constraints.y {
                        let start = y_starts.entry(reference).or_default();
                        start.0 += pos_v[index].y;
                        start.1 += 1;
                    }
                }
            }
        }
        for i in 0..pos_e.len().0 {
            let index = EdgeIndex(i);
            let edge = &self[index];
            if TypstNode::parse_bool_statement(&edge.statements, "group-start-x").unwrap_or(false) {
                if let Constraint::Grouped(reference, _) = edge.constraints.x {
                    if !nodes_are_fixed || !matches!(reference, LayoutPointIndex::Node(_)) {
                        let start = x_starts.entry(reference).or_default();
                        start.0 += pos_e[index].x;
                        start.1 += 1;
                    }
                }
            }
            if TypstNode::parse_bool_statement(&edge.statements, "group-start-y").unwrap_or(false) {
                if let Constraint::Grouped(reference, _) = edge.constraints.y {
                    if !nodes_are_fixed || !matches!(reference, LayoutPointIndex::Node(_)) {
                        let start = y_starts.entry(reference).or_default();
                        start.0 += pos_e[index].y;
                        start.1 += 1;
                    }
                }
            }
        }

        for (reference, (sum, count)) in x_starts {
            self.set_group_coordinate(
                reference,
                true,
                sum / count as f64,
                pos_v,
                pos_e,
                nodes_are_fixed,
            );
        }
        for (reference, (sum, count)) in y_starts {
            self.set_group_coordinate(
                reference,
                false,
                sum / count as f64,
                pos_v,
                pos_e,
                nodes_are_fixed,
            );
        }
    }

    fn set_group_coordinate(
        &self,
        reference: LayoutPointIndex,
        x_axis: bool,
        value: f64,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
        nodes_are_fixed: bool,
    ) {
        if !nodes_are_fixed {
            for i in 0..pos_v.len().0 {
                let index = NodeIndex(i);
                let constraint = if x_axis {
                    self[index].constraints.x
                } else {
                    self[index].constraints.y
                };
                if matches!(constraint, Constraint::Grouped(group, _) if group == reference) {
                    if x_axis {
                        pos_v[index].x = value;
                    } else {
                        pos_v[index].y = value;
                    }
                }
            }
        }
        for i in 0..pos_e.len().0 {
            let index = EdgeIndex(i);
            let constraint = if x_axis {
                self[index].constraints.x
            } else {
                self[index].constraints.y
            };
            if matches!(constraint, Constraint::Grouped(group, _) if group == reference) {
                if x_axis {
                    pos_e[index].x = value;
                } else {
                    pos_e[index].y = value;
                }
            }
        }
    }

    fn apply_group_references(
        &self,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
        nodes_are_fixed: bool,
    ) {
        if !nodes_are_fixed {
            let node_len = pos_v.len().0;
            for i in 0..node_len {
                let idx = NodeIndex(i);
                let constraints = &self[idx].constraints;
                if let Constraint::Grouped(reference, _) = constraints.x {
                    pos_v[idx].x = Self::layout_point(reference, pos_v, pos_e).x;
                }
                if let Constraint::Grouped(reference, _) = constraints.y {
                    pos_v[idx].y = Self::layout_point(reference, pos_v, pos_e).y;
                }
            }
        }

        let edge_len = pos_e.len().0;
        for i in 0..edge_len {
            let idx = EdgeIndex(i);
            let constraints = &self[idx].constraints;
            if let Constraint::Grouped(reference, _) = constraints.x {
                pos_e[idx].x = Self::layout_point(reference, pos_v, pos_e).x;
            }
            if let Constraint::Grouped(reference, _) = constraints.y {
                pos_e[idx].y = Self::layout_point(reference, pos_v, pos_e).y;
            }
        }
    }

    fn layout_point(
        index: LayoutPointIndex,
        pos_v: &NodeVec<Point2<f64>>,
        pos_e: &EdgeVec<Point2<f64>>,
    ) -> Point2<f64> {
        match index {
            LayoutPointIndex::Node(index) => pos_v[index],
            LayoutPointIndex::Edge(index) => pos_e[index],
        }
    }

    fn apply_group_directions(
        &self,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
        nodes_are_fixed: bool,
    ) {
        if !nodes_are_fixed {
            let node_len = pos_v.len().0;
            for i in 0..node_len {
                let idx = NodeIndex(i);
                Self::apply_directional_constraint(&self[idx].constraints.x, &mut pos_v[idx].x);
                Self::apply_directional_constraint(&self[idx].constraints.y, &mut pos_v[idx].y);
            }
        }

        let edge_len = pos_e.len().0;
        for i in 0..edge_len {
            let idx = EdgeIndex(i);
            let constraints = self[idx].constraints;
            if !(nodes_are_fixed
                && matches!(
                    constraints.x,
                    Constraint::Grouped(LayoutPointIndex::Node(_), _)
                ))
            {
                Self::apply_directional_constraint(&constraints.x, &mut pos_e[idx].x);
            }
            if !(nodes_are_fixed
                && matches!(
                    constraints.y,
                    Constraint::Grouped(LayoutPointIndex::Node(_), _)
                ))
            {
                Self::apply_directional_constraint(&constraints.y, &mut pos_e[idx].y);
            }
        }
    }

    fn apply_layout_constraints(
        &self,
        pos_v: &mut NodeVec<Point2<f64>>,
        pos_e: &mut EdgeVec<Point2<f64>>,
    ) {
        self.apply_grouped_constraints(pos_v, pos_e);
    }

    fn apply_directional_constraint(constraint: &Constraint, value: &mut f64) {
        match constraint {
            Constraint::Grouped(_, ShiftDirection::PositiveOnly) if *value <= 0.0 => {
                *value = value.abs().max(f64::EPSILON);
            }
            Constraint::Grouped(_, ShiftDirection::NegativeOnly) if *value >= 0.0 => {
                *value = -value.abs().max(f64::EPSILON);
            }
            _ => {}
        }
    }

    fn optimized_positions(
        &self,
        pos_n: NodeVec<Point2<f64>>,
        pos_e: EdgeVec<Point2<f64>>,
        energy: &SpringChargeEnergy,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
        active_subgraph: Option<&SuBitGraph>,
    ) -> LayoutPositions {
        let mut state = self.solver_state(pos_n, pos_e, energy);
        if let Some(active_subgraph) = active_subgraph {
            state = state.with_active_subgraph(active_subgraph.clone());
        }

        let state = match self.layout_config.layout_algo {
            LayoutAlgo::Anneal => {
                let mut session = self.basin_hopping_session(state, energy, SessionStart::Fresh);
                session.run_to_end();
                session.into_state()
            }
            LayoutAlgo::Force => {
                let mut session = self.force_session(state, energy, selection, SessionStart::Fresh);
                session.run_to_end();
                session.into_state()
            }
            LayoutAlgo::StochasticFire => {
                let mut session =
                    self.stochastic_fire_session(state, energy, selection, SessionStart::Fresh);
                session.run_to_end();
                session.into_state()
            }
            LayoutAlgo::Dot | LayoutAlgo::StableLayered | LayoutAlgo::Tree | LayoutAlgo::Impred => {
                unreachable!("only iterative algorithms optimize positions")
            }
        };
        (state.vertex_points, state.edge_points, state.route_points)
    }

    /// The force solver on `state`, scheduled by the layout settings and started
    /// as `start` says; see [`Self::set_solver_depths`] for `selection`.
    fn force_session<'a>(
        &self,
        mut state: LayoutState<'a, TypstEdge, TypstNode, TypstHedge, NodeForest>,
        energy: &SpringChargeEnergy,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
        start: SessionStart,
    ) -> ForceLayoutSession<'a, TypstEdge, TypstNode, TypstHedge, NodeForest> {
        self.set_solver_depths(&mut state, selection);
        let spring_length = energy.spring_length;
        let cfg = ForceLayoutConfig {
            steps: self.layout_config.schedule.steps,
            epochs: self.layout_config.schedule.epochs,
            step: self.layout_config.step,
            cool: self.layout_config.schedule.cool,
            max_delta: self.layout_config.delta * spring_length,
            early_tol: self.layout_config.schedule.early_tol * spring_length,
            seed: self.layout_config.seed,
            depth_scale: self.layout_config.depth_scale,
            initial_repulsion: self.layout_config.initial_repulsion,
            repulsion_growth: self.layout_config.repulsion_growth,
            flattening_end: self.layout_config.flattening_end,
        };
        match start {
            SessionStart::Fresh => ForceLayoutSession::new(state, *energy, cfg),
            SessionStart::Warm { warm_u } => ForceLayoutSession::warm(state, *energy, cfg, warm_u),
        }
    }

    /// Basin hopping on `state`, with `steps` hops whose temperature cools by
    /// `cool` once per epoch, so `epochs` epochs span the hops. Kicks start at
    /// `step` and moves per relaxation step stay below `delta`, both in units
    /// of the spring length. Basin hopping stays on the plane, and starts as
    /// `start` says.
    fn basin_hopping_session<'a>(
        &self,
        state: LayoutState<'a, TypstEdge, TypstNode, TypstHedge, NodeForest>,
        energy: &SpringChargeEnergy,
        start: SessionStart,
    ) -> BasinHoppingSession<'a, TypstEdge, TypstNode, TypstHedge, NodeForest> {
        let schedule = &self.layout_config.schedule;
        let epochs_per_hop = schedule.epochs as f64 / schedule.steps.max(1) as f64;
        let cfg = BasinHoppingConfig {
            hops: schedule.steps,
            temp: self.layout_config.temp,
            cool: schedule.cool.powf(epochs_per_hop),
            step: self.layout_config.step,
            max_delta: self.layout_config.delta,
            seed: self.layout_config.seed,
            ..BasinHoppingConfig::default()
        };
        match start {
            SessionStart::Fresh => BasinHoppingSession::new(state, *energy, cfg),
            SessionStart::Warm { warm_u } => BasinHoppingSession::warm(state, *energy, cfg, warm_u),
        }
    }

    /// Stochastic FIRE on `state`, scheduled like [`Self::force_session`] and
    /// heated to `temp` in units of the squared spring length and started as
    /// `start` says.
    fn stochastic_fire_session<'a>(
        &self,
        mut state: LayoutState<'a, TypstEdge, TypstNode, TypstHedge, NodeForest>,
        energy: &SpringChargeEnergy,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
        start: SessionStart,
    ) -> StochasticFireSession<'a, TypstEdge, TypstNode, TypstHedge, NodeForest> {
        self.set_solver_depths(&mut state, selection);
        let spring_length = energy.spring_length;
        let mut session = StochasticFireSession::new(
            state,
            *energy,
            StochasticFireConfig {
                steps: self.layout_config.schedule.steps,
                epochs: self.layout_config.schedule.epochs,
                step: self.layout_config.step,
                cool: self.layout_config.schedule.cool,
                temp: self.layout_config.temp,
                max_delta: self.layout_config.delta * spring_length,
                early_tol: self.layout_config.schedule.early_tol * spring_length,
                seed: self.layout_config.seed,
                depth_scale: self.layout_config.depth_scale,
                flattening_end: self.layout_config.flattening_end,
            },
        );
        // Stochastic FIRE places nothing before its first step: a reheat
        // alone continues the state on the plane.
        if let SessionStart::Warm { warm_u } = start {
            session.reheat(warm_u);
        }
        session
    }

    /// Start the auxiliary depths of `state` from the `pos-z` statements, and
    /// pin the depths marked `pos-z-mode="pin"`, of fixed vertices, and of
    /// points outside `selection`.
    fn set_solver_depths(
        &self,
        state: &mut LayoutState<'_, TypstEdge, TypstNode, TypstHedge, NodeForest>,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
    ) {
        for i in 0..self.node_bound() {
            let index = NodeIndex(i);
            let statements = &self[index].statements;
            state.vertex_depths[index] = dot_statement_value(statements, "pos-z")
                .and_then(|z| z.trim().trim_matches('"').parse().ok());
            state.vertex_depth_pins[index] = self.layout_config.layout_nodes.nodes_are_fixed()
                || selection.is_some_and(|(nodes, _)| !nodes[index])
                || dot_statement_value(statements, "pos-z-mode")
                    .is_some_and(|mode| mode.trim().trim_matches('"') == "pin");
        }
        for i in 0..self.n_edges() {
            let index = EdgeIndex(i);
            let statements = &self[index].statements;
            state.edge_depths[index] = dot_statement_value(statements, "pos-z")
                .and_then(|z| z.trim().trim_matches('"').parse().ok());
            state.edge_depth_pins[index] = selection.is_some_and(|(_, edges)| !edges[index])
                || dot_statement_value(statements, "pos-z-mode")
                    .is_some_and(|mode| mode.trim().trim_matches('"') == "pin");
        }
    }

    fn directional_target(value: f64, direction: ShiftDirection, fallback: f64) -> f64 {
        match direction {
            ShiftDirection::Any => value,
            ShiftDirection::PositiveOnly if value > 0.0 => value,
            ShiftDirection::PositiveOnly => fallback.abs().max(f64::EPSILON),
            ShiftDirection::NegativeOnly if value < 0.0 => value,
            ShiftDirection::NegativeOnly => -fallback.abs().max(f64::EPSILON),
        }
    }

    pub fn update_positions(
        &mut self,
        node: NodeVec<Point2<f64>>,
        edge: EdgeVec<Point2<f64>>,
        routes: HedgeVec<Vec<Point2<f64>>>,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
        active_subgraph: Option<&SuBitGraph>,
    ) {
        node.into_iter().for_each(|(i, p)| {
            if selection.is_none_or(|(nodes, _)| nodes[i]) {
                let p = p + self[i].shift.unwrap_or(Vector2::zero());
                self.graph[i].pos = p;
            }
        });

        edge.into_iter().for_each(|(i, p)| {
            if selection.is_some_and(|(_, edges)| !edges[i]) {
                return;
            }
            let p = p + self[i].shift.unwrap_or(Vector2::zero());

            let angle = {
                let (_, pair) = &self.graph[&i];

                match pair {
                    HedgePair::Split { source, sink, .. } | HedgePair::Paired { source, sink } => {
                        let so = self.node_id(*source);
                        let a = self[so].pos;
                        let si = self.node_id(*sink);
                        let b = self[si].pos;
                        tangent_angle_toward_c_side(a, b, p)
                    }
                    _ => Ok(Rad::zero()),
                }
            };

            if !self.graph[i].bend_explicit {
                self.graph[i].bend = angle;
            }
            self.graph[i].pos = p;
        });
        for (hedge, points) in routes {
            let edge = self.graph[&hedge];
            if selection.is_none_or(|(_, edges)| edges[edge])
                && active_subgraph.is_none_or(|active| active[hedge])
            {
                let shift = self.graph[edge].shift.unwrap_or_else(Vector2::zero);
                self.graph[hedge].route_points = points.into_iter().map(|p| p + shift).collect();
            }
        }
    }

    fn layout_edge_labels(
        &mut self,
        spring_length: f64,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
    ) {
        for i in 0..self.graph.n_edges() {
            let edge = EdgeIndex(i);
            if selection.is_none_or(|(_, edges)| edges[edge]) {
                self.graph[edge].statements.remove("layout-label-gap");
            }
        }
        let cfg = &self.layout_config;
        if cfg.label_steps == 0 {
            return;
        }

        let axes: EdgeVec<Vector2<f64>> =
            self.new_edgevec(|_e, idx, pair| self.edge_label_axis(idx, pair));
        let label_lengths = self.new_edgevec(|_, idx, pair| {
            let scale = if matches!(pair, HedgePair::Unpaired { .. }) {
                cfg.external_label_length_scale
            } else {
                cfg.internal_label_length_scale
            };
            let clearance = if matches!(cfg.label_layout, LabelLayout::FixedGap)
                && !matches!(pair, HedgePair::Unpaired { .. })
            {
                let (half_width, half_height) = self.edge_label_route_half_extents(idx, 0.0);
                half_width * axes[idx].x.abs() + half_height * axes[idx].y.abs()
            } else {
                0.0
            };
            scale * spring_length + clearance
        });
        let label_charge = cfg.label_charge * spring_length.powi(2);
        let label_spring = cfg.label_spring;
        let step = cfg.label_step;
        let max_delta = cfg.label_max_delta_scale * spring_length;
        let eps = 1e-4;

        let label_radii = self.edge_label_radii();
        let node_radii = self.node_layout_radii();

        let mut labels: EdgeVec<Point2<f64>> = self.new_edgevec(|_e, idx, _pair| {
            let edge_pos = self.graph[idx].pos;
            edge_pos + axes[idx] * label_lengths[idx]
        });

        for _ in 0..cfg.label_steps {
            let mut max_move: f64 = 0.0;

            for i in 0..labels.len().0 {
                let idx = EdgeIndex(i);
                if selection.is_some_and(|(_, edges)| !edges[idx]) {
                    continue;
                }
                // Keep the initial side and clearance. The renderer slides
                // these labels along the finished curve at this fixed gap.
                if matches!(cfg.label_layout, LabelLayout::FixedGap)
                    && !matches!(self.graph[&idx].1, HedgePair::Unpaired { .. })
                {
                    continue;
                }
                let edge_pos = self.graph[idx].pos;
                let mut force = match cfg.label_layout {
                    LabelLayout::DanglingTangent | LabelLayout::Normal | LabelLayout::FixedGap => {
                        let target = edge_pos + axes[idx] * label_lengths[idx];
                        if label_spring != 0.0 {
                            (target - labels[idx]) * label_spring
                        } else {
                            Vector2::zero()
                        }
                    }
                    LabelLayout::FixedLength => Vector2::zero(),
                };

                if label_charge != 0.0 {
                    for n in 0..self.node_bound() {
                        let ni = NodeIndex(n);
                        if selection.is_some_and(|(nodes, _)| !nodes[ni]) {
                            continue;
                        }
                        let np = self[ni].pos;
                        let d = labels[idx] - np;
                        let dist = d.magnitude();
                        if dist > 1e-9 {
                            let dir = d / dist;
                            let repel_dist =
                                (dist - label_radii[idx] - node_radii[ni]).max(0.0) + eps;
                            force += dir * (label_charge / repel_dist.powi(2));
                        }
                    }

                    for e in 0..labels.len().0 {
                        let ej = EdgeIndex(e);
                        if ej == idx || selection.is_some_and(|(_, edges)| !edges[ej]) {
                            continue;
                        }
                        let ep = self.graph[ej].pos;
                        let d = labels[idx] - ep;
                        let dist = d.magnitude();
                        if dist > 1e-9 {
                            let dir = d / dist;
                            let repel_dist = (dist - label_radii[idx]).max(0.0) + eps;
                            force += dir * (label_charge / repel_dist.powi(2));
                        }
                    }

                    for e in 0..labels.len().0 {
                        let ej = EdgeIndex(e);
                        if e == i || selection.is_some_and(|(_, edges)| !edges[ej]) {
                            continue;
                        }
                        let d = labels[idx] - labels[ej];
                        let dist = d.magnitude();
                        if dist > 1e-9 {
                            let dir = d / dist;
                            let repel_dist =
                                (dist - label_radii[idx] - label_radii[ej]).max(0.0) + eps;
                            force += dir * (label_charge / repel_dist.powi(2));
                        }
                    }
                }

                let mut move_vec = match cfg.label_layout {
                    LabelLayout::DanglingTangent | LabelLayout::Normal | LabelLayout::FixedGap => {
                        force * step
                    }
                    LabelLayout::FixedLength => {
                        let offset = labels[idx] - edge_pos;
                        let radial = if offset.magnitude2() > 1e-12 {
                            offset.normalize()
                        } else {
                            axes[idx]
                        };
                        let tangent = Vector2::new(-radial.y, radial.x);
                        tangent * force.dot(tangent) * step
                    }
                };
                let mag = move_vec.magnitude();
                if max_delta > 0.0 && mag > max_delta {
                    move_vec *= max_delta / mag;
                }
                labels[idx] += move_vec;
                let offset = labels[idx] - edge_pos;
                match cfg.label_layout {
                    LabelLayout::DanglingTangent | LabelLayout::Normal | LabelLayout::FixedGap => {
                        if offset.dot(axes[idx]) < 0.0 {
                            let dist = offset.magnitude();
                            labels[idx] = edge_pos + axes[idx] * dist;
                        }
                    }
                    LabelLayout::FixedLength => {
                        let radius = label_lengths[idx].abs();
                        labels[idx] = if radius <= 1e-12 {
                            edge_pos
                        } else if offset.magnitude2() > 1e-12 {
                            edge_pos + offset.normalize() * radius
                        } else {
                            edge_pos + axes[idx] * label_lengths[idx]
                        };
                    }
                }
                max_move = max_move.max(move_vec.magnitude());
            }

            if max_move < cfg.label_early_tol {
                break;
            }
        }

        let label_gap = (spring_length * 0.08).max(0.04);
        // Resolve measured-box collisions from the relaxed positions so the
        // separation pass preserves repulsion wherever no correction is needed.
        self.separate_edge_label_positions_from_boxes(
            &mut labels,
            &axes,
            &label_lengths,
            label_gap,
            spring_length,
            selection,
        );

        for i in 0..labels.len().0 {
            let idx = EdgeIndex(i);
            if selection.is_some_and(|(_, edges)| !edges[idx]) {
                continue;
            }
            if matches!(self.layout_config.label_layout, LabelLayout::FixedGap)
                && !matches!(self.graph[&idx].1, HedgePair::Unpaired { .. })
            {
                self.graph[idx].statements.insert(
                    "layout-label-gap".into(),
                    (self.layout_config.internal_label_length_scale * spring_length).to_string(),
                );
            }
            self.graph[idx].replace_label_pos(Some(labels[idx]));
            let angle = self.edge_label_angle(idx);
            self.graph[idx].label_angle = Some(angle);
            remove_dot_statement(&mut self.graph[idx].statements, "label-angle");
        }
    }

    fn clear_edge_label_positions(&mut self) {
        for i in 0..self.graph.n_edges() {
            self.graph[EdgeIndex(i)].replace_label_pos(None);
            self.graph[EdgeIndex(i)]
                .statements
                .remove("layout-label-gap");
        }
    }

    fn layout_route_points(&self) -> HedgeVec<Vec<Point2<f64>>> {
        (0..self.n_hedges())
            .map(|h| self.graph[Hedge(h)].route_points.clone())
            .collect()
    }

    fn initial_solver_route_points(&self) -> HedgeVec<Vec<Point2<f64>>> {
        (0..self.n_hedges())
            .map(|h| {
                let hedge = Hedge(h);
                let shift = if self.layout_initialized {
                    self.graph[self.graph[&hedge]]
                        .shift
                        .unwrap_or_else(Vector2::zero)
                } else {
                    Vector2::zero()
                };
                self.graph[hedge]
                    .route_points
                    .iter()
                    .map(|point| *point - shift)
                    .collect::<Vec<_>>()
            })
            .collect()
    }

    fn clear_hedge_route_points(&mut self, subgraph: Option<&SuBitGraph>) {
        for hedge in 0..self.graph.n_hedges() {
            let hedge = Hedge(hedge);
            if subgraph.is_none_or(|subgraph| subgraph[hedge]) {
                self.graph[hedge].route_points.clear();
            }
        }
    }

    fn apply_layered_edge_routes(&mut self, output: &LayeredOutput) {
        for (edge, route) in output.edge_routes.iter() {
            self.apply_layered_edge_route(edge, route);
        }
    }

    fn apply_layered_edge_route(&mut self, edge: EdgeIndex, route: &LayeredEdgeRoute) {
        let (_, pair) = self.graph[&edge];
        match pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                self.graph[source].route_points = route.source.clone();
                self.graph[sink].route_points = route.sink.clone();
            }
            HedgePair::Unpaired {
                hedge,
                flow: Flow::Source,
            } => {
                self.graph[hedge].route_points = route.source.clone();
            }
            HedgePair::Unpaired {
                hedge,
                flow: Flow::Sink,
            } => {
                self.graph[hedge].route_points = route.sink.clone();
            }
        }
    }

    fn separate_edge_label_positions_from_boxes(
        &self,
        labels: &mut EdgeVec<Point2<f64>>,
        axes: &EdgeVec<Vector2<f64>>,
        label_lengths: &EdgeVec<f64>,
        label_gap: f64,
        spring_length: f64,
        selection: Option<(&NodeVec<bool>, &EdgeVec<bool>)>,
    ) {
        let pos_v = self.new_nodevec(|_, _, node| node.pos);
        let node_boxes =
            self.layout_node_boxes(&pos_v, label_gap, selection.map(|(nodes, _)| nodes));
        let mut ordered_labels = labels
            .iter()
            .filter_map(|(edge, &target)| {
                if selection.is_some_and(|(_, edges)| !edges[edge]) {
                    return None;
                }
                let (half_width, half_height) = self.edge_label_route_half_extents(edge, label_gap);
                (half_width > label_gap && half_height > label_gap).then_some((
                    edge,
                    target,
                    half_width,
                    half_height,
                    half_width * half_height,
                ))
            })
            .collect::<Vec<_>>();

        ordered_labels.sort_by(|left, right| {
            right
                .4
                .partial_cmp(&left.4)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| {
                    right
                        .1
                        .y
                        .partial_cmp(&left.1.y)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| {
                    left.1
                        .x
                        .partial_cmp(&right.1.x)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| left.0 .0.cmp(&right.0 .0))
        });

        let mut placed = Vec::<LayoutRect>::new();
        for (edge, base_target, half_width, half_height, _) in ordered_labels {
            if matches!(self.layout_config.label_layout, LabelLayout::FixedGap)
                && !matches!(self.graph[&edge].1, HedgePair::Unpaired { .. })
            {
                placed.push(LayoutRect::centered(base_target, half_width, half_height));
                continue;
            }
            let axis = Self::normalized_or(axes[edge], Vector2::unit_y());
            let tangent = Vector2::new(-axis.y, axis.x);
            let edge_pos = self.graph[edge].pos;
            let normal_step = (2.0 * half_height + label_gap).max(spring_length * 0.10);
            let tangent_step = (2.0 * half_width + label_gap).max(spring_length * 0.10);
            let label_length = label_lengths[edge];
            let min_axis_distance = (label_length.abs() * 0.20).min(label_length.abs());
            let candidates = Self::edge_label_collision_candidates(
                base_target,
                edge_pos,
                axis,
                tangent,
                normal_step,
                tangent_step,
                min_axis_distance,
            );

            let mut best_target = base_target;
            let mut best_score = f64::INFINITY;
            for candidate in candidates {
                let candidate_box = LayoutRect::centered(candidate, half_width, half_height);
                let overlap_score = node_boxes
                    .iter()
                    .chain(placed.iter())
                    .map(|other| candidate_box.overlap_area(other))
                    .sum::<f64>();
                if overlap_score == 0.0 {
                    best_target = candidate;
                    break;
                }

                let distance_score = (candidate - base_target).magnitude2() * 1e-3;
                let score = overlap_score + distance_score;
                if score < best_score {
                    best_score = score;
                    best_target = candidate;
                }
            }

            labels[edge] = best_target;
            placed.push(LayoutRect::centered(best_target, half_width, half_height));
        }
    }

    fn edge_label_collision_candidates(
        base_target: Point2<f64>,
        edge_pos: Point2<f64>,
        axis: Vector2<f64>,
        tangent: Vector2<f64>,
        normal_step: f64,
        tangent_step: f64,
        min_axis_distance: f64,
    ) -> Vec<Point2<f64>> {
        let mut candidates = vec![base_target];
        for normal_lane in 0..=12 {
            let normal_offset = normal_lane as f64 * normal_step;
            for tangent_lane in -12i32..=12 {
                if normal_lane == 0 && tangent_lane == 0 {
                    continue;
                }
                let tangent_offset = f64::from(tangent_lane) * tangent_step;
                let candidate = base_target + axis * normal_offset + tangent * tangent_offset;
                if (candidate - edge_pos).dot(axis) + 1e-9 >= min_axis_distance {
                    candidates.push(candidate);
                }
            }
        }
        candidates.sort_by(|left, right| {
            let left_dist = (*left - base_target).magnitude2();
            let right_dist = (*right - base_target).magnitude2();
            left_dist
                .partial_cmp(&right_dist)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        candidates
    }

    fn normalized_or(value: Vector2<f64>, fallback: Vector2<f64>) -> Vector2<f64> {
        if value.magnitude2() > 1e-12 {
            value.normalize()
        } else {
            fallback
        }
    }

    fn node_layout_radii(&self) -> NodeVec<f64> {
        let widths = self.node_layout_extents("layout-width");
        let heights = self.node_layout_extents("layout-height");
        self.new_nodevec(|node, _, _| 0.5 * widths[node].hypot(heights[node]))
    }

    fn edge_label_radii(&self) -> EdgeVec<f64> {
        self.new_edgevec(|edge, _, _pair| {
            let width =
                Self::positive_statement_f64(&edge.statements, "label-width").unwrap_or(0.0);
            let height =
                Self::positive_statement_f64(&edge.statements, "label-height").unwrap_or(0.0);
            0.5 * width.hypot(height)
        })
    }

    fn edge_label_axis(&self, edge: EdgeIndex, pair: &HedgePair) -> Vector2<f64> {
        if matches!(
            self.layout_config.label_layout,
            LabelLayout::DanglingTangent | LabelLayout::FixedGap
        ) && matches!(pair, HedgePair::Unpaired { .. })
        {
            self.edge_label_tangent(edge, pair)
        } else {
            self.edge_label_normal(edge, pair)
        }
    }

    fn edge_label_tangent(&self, edge: EdgeIndex, pair: &HedgePair) -> Vector2<f64> {
        let edge_pos = self.graph[edge].pos;
        let mut tangent = match pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                let a = self[self.node_id(*source)].pos;
                let b = self[self.node_id(*sink)].pos;
                b - a
            }
            HedgePair::Unpaired { hedge, .. } => {
                let a = self[self.node_id(*hedge)].pos;
                edge_pos - a
            }
        };

        if tangent.magnitude2() <= 1e-12 {
            tangent = Vector2::new(1.0, 0.0);
        }

        tangent.normalize()
    }

    fn edge_label_normal(&self, edge: EdgeIndex, pair: &HedgePair) -> Vector2<f64> {
        let edge_pos = self.graph[edge].pos;
        let tangent = self.edge_label_tangent(edge, pair);
        let mut normal = Vector2::new(-tangent.y, tangent.x);
        if normal.magnitude2() <= 1e-12 {
            normal = Vector2::new(0.0, 1.0);
        }

        if let HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } = pair {
            let a = self[self.node_id(*source)].pos;
            let b = self[self.node_id(*sink)].pos;
            let mid = a + (b - a) * 0.5;
            let to_ctrl = edge_pos - mid;
            let cross = tangent.x * to_ctrl.y - tangent.y * to_ctrl.x;
            if cross < 0.0 {
                normal = -normal;
            }
        }

        normal.normalize()
    }

    fn edge_label_angle(&self, edge: EdgeIndex) -> f64 {
        let (_, pair) = &self.graph[&edge];
        let mut dir = match pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                let a = self[self.node_id(*source)].pos;
                let b = self[self.node_id(*sink)].pos;
                b - a
            }
            HedgePair::Unpaired { hedge, .. } => {
                let a = self[self.node_id(*hedge)].pos;
                self.graph[edge].pos - a
            }
        };

        if dir.magnitude2() <= 1e-12 {
            dir = Vector2::new(1.0, 0.0);
        }

        let mut angle = dir.y.atan2(dir.x);
        if angle > std::f64::consts::FRAC_PI_2 {
            angle -= std::f64::consts::PI;
        } else if angle < -std::f64::consts::FRAC_PI_2 {
            angle += std::f64::consts::PI;
        }
        angle
    }

    fn apply_target_point<I, R>(
        constraints: &PointConstraint,
        start_x: bool,
        start_y: bool,
        target: Point2<f64>,
        fallback: Vector2<f64>,
        index: I,
        points: &mut R,
    ) where
        I: From<usize> + PartialEq + Copy,
        R: IndexMut<I, Output = Point2<f64>>,
    {
        if !start_x {
            match constraints.x {
                Constraint::Fixed => {}
                Constraint::Free => points[index].x = target.x,
                Constraint::Grouped(_, direction) => {
                    points[index].x = Self::directional_target(target.x, direction, fallback.x);
                }
            }
        }
        if !start_y {
            match constraints.y {
                Constraint::Fixed => {}
                Constraint::Free => points[index].y = target.y,
                Constraint::Grouped(_, direction) => {
                    points[index].y = Self::directional_target(target.y, direction, fallback.y);
                }
            }
        }
    }

    fn layout_start_flags(
        constraints: &PointConstraint,
        start_x: bool,
        start_y: bool,
        statements: &BTreeMap<String, String>,
    ) -> (bool, bool) {
        let uses_start = |constraint, start, key| {
            start
                && (!matches!(constraint, Constraint::Grouped(_, _))
                    || Self::statement_bool(statements, key).unwrap_or(false))
        };
        (
            uses_start(constraints.x, start_x, "group-start-x"),
            uses_start(constraints.y, start_y, "group-start-y"),
        )
    }

    fn selected_layout_nodes(
        &self,
        subgraph: &SuBitGraph,
        include_all_nodes: bool,
    ) -> NodeVec<bool> {
        let mut included = self.new_nodevec(|_, _, _| include_all_nodes);
        if !include_all_nodes {
            for hedge in subgraph.included_iter() {
                included[self.node_id(hedge)] = true;
            }
        }
        included
    }

    fn spanning_forest_of(&self, subgraph: &SuBitGraph) -> SuBitGraph {
        self.cycle_basis_of(subgraph).1
    }

    fn direct_layout_positions(
        &mut self,
        cfg: TreeInitCfg,
        algo: LayoutAlgo,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let full = self.full_filter();
        let layout_subgraph = match algo {
            LayoutAlgo::Tree => self.spanning_forest_of(&full),
            LayoutAlgo::Dot | LayoutAlgo::StableLayered => full.clone(),
            LayoutAlgo::Anneal
            | LayoutAlgo::Force
            | LayoutAlgo::Impred
            | LayoutAlgo::StochasticFire => unreachable!(),
        };
        self.layout_positions_for_subgraph(cfg, algo, &layout_subgraph, &full, true)
    }

    fn partial_layout_positions(
        &mut self,
        cfg: TreeInitCfg,
        algo: LayoutAlgo,
        subgraph: &SuBitGraph,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let layout_subgraph = match algo {
            LayoutAlgo::Tree => self.spanning_forest_of(subgraph),
            LayoutAlgo::Dot | LayoutAlgo::StableLayered => subgraph.clone(),
            LayoutAlgo::Anneal
            | LayoutAlgo::Force
            | LayoutAlgo::Impred
            | LayoutAlgo::StochasticFire => unreachable!(),
        };
        self.layout_positions_for_subgraph(cfg, algo, &layout_subgraph, subgraph, false)
    }

    fn fixed_node_direct_layout_positions(
        &mut self,
        cfg: TreeInitCfg,
        algo: LayoutAlgo,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        self.fixed_node_partial_layout_positions(cfg, algo, None)
    }

    fn fixed_node_partial_layout_positions(
        &mut self,
        cfg: TreeInitCfg,
        algo: LayoutAlgo,
        selected_edges: Option<&EdgeVec<bool>>,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let (mut pos_v, mut pos_e) = match algo {
            LayoutAlgo::Tree => {
                self.edge_layout_positions_from_current_nodes(cfg, selected_edges, false)
            }
            LayoutAlgo::Dot | LayoutAlgo::StableLayered => {
                self.dot_edge_layout_positions_from_current_nodes(cfg, selected_edges, false)
            }
            LayoutAlgo::Anneal
            | LayoutAlgo::Force
            | LayoutAlgo::Impred
            | LayoutAlgo::StochasticFire => unreachable!(),
        };
        self.apply_initial_grouped_constraints(&mut pos_v, &mut pos_e);
        (pos_v, pos_e)
    }

    fn partial_optimized_positions(
        &mut self,
        cfg: TreeInitCfg,
        subgraph: &SuBitGraph,
        energy: &SpringChargeEnergy,
    ) -> LayoutPositions {
        let fixed_nodes = self.layout_config.layout_nodes.nodes_are_fixed();
        let (selected_nodes, selected_edges) = self.selected_layout_items(subgraph);
        let (selected_node_axes, selected_edge_axes) =
            self.grouped_layout_selection(&selected_nodes, &selected_edges, !fixed_nodes);
        let selected_edge_points =
            self.new_edgevec(|_, edge, _| selected_edge_axes[edge].x || selected_edge_axes[edge].y);
        let (mut pos_n, mut pos_e) = if self.layout_initialized {
            self.initial_solver_positions(cfg)
        } else if fixed_nodes {
            self.edge_layout_positions_from_current_nodes(cfg, Some(&selected_edge_points), true)
        } else {
            self.partial_layout_positions(cfg, LayoutAlgo::Tree, subgraph)
        };

        for (node, selected) in selected_node_axes.iter() {
            if !selected.x {
                pos_n[node].x = self.graph[node].pos.x;
            }
            if !selected.y {
                pos_n[node].y = self.graph[node].pos.y;
            }
        }
        for (edge, selected) in selected_edge_axes.iter() {
            if !selected.x {
                pos_e[edge].x = self.graph[edge].pos.x;
            }
            if !selected.y {
                pos_e[edge].y = self.graph[edge].pos.y;
            }
        }

        let saved_node_constraints = self.new_nodevec(|_, _, node| node.constraints);
        let saved_edge_constraints = self.new_edgevec(|edge, _, _| edge.constraints);
        self.freeze_unselected_layout_axes(&selected_node_axes, &selected_edge_axes);
        let positions = self.optimized_positions(
            pos_n,
            pos_e,
            energy,
            Some((&selected_nodes, &selected_edges)),
            (self.layout_config.subgraph_mode == LayoutSubgraphMode::Isolated).then_some(subgraph),
        );
        self.restore_layout_constraints(saved_node_constraints, saved_edge_constraints);
        positions
    }

    fn selected_layout_items(&self, subgraph: &SuBitGraph) -> (NodeVec<bool>, EdgeVec<bool>) {
        let nodes = self.selected_layout_nodes(subgraph, false);
        let mut edges = self.new_edgevec(|_, _, _| false);
        for (pair, _, _) in self.iter_edges_of(subgraph) {
            edges[self[&pair.any_hedge()]] = true;
        }
        (nodes, edges)
    }

    fn validate_isolated_subgraph_groups(&self, subgraph: &SuBitGraph) -> Result<(), String> {
        let (nodes, edges) = self.selected_layout_items(subgraph);
        let selected = |point| match point {
            LayoutPointIndex::Node(node) => nodes[node],
            LayoutPointIndex::Edge(edge) => edges[edge],
        };
        let validate = |point, constraints: PointConstraint| {
            for reference in [constraints.x, constraints.y]
                .into_iter()
                .filter_map(|constraint| match constraint {
                    Constraint::Grouped(reference, _) => Some(reference),
                    Constraint::Fixed | Constraint::Free => None,
                })
            {
                if selected(point) != selected(reference) {
                    return Err(
                        "isolated subgraph layout cannot cross a grouped coordinate boundary"
                            .to_string(),
                    );
                }
            }
            Ok(())
        };
        for (node, _) in nodes.iter() {
            validate(LayoutPointIndex::Node(node), self[node].constraints)?;
        }
        for (edge, _) in edges.iter() {
            validate(LayoutPointIndex::Edge(edge), self[edge].constraints)?;
        }
        Ok(())
    }

    fn grouped_layout_selection(
        &self,
        selected_nodes: &NodeVec<bool>,
        selected_edges: &EdgeVec<bool>,
        move_nodes: bool,
    ) -> (NodeVec<LayoutAxisSelection>, EdgeVec<LayoutAxisSelection>) {
        let mut node_axes = self.new_nodevec(|node, _, _| {
            let selected = move_nodes && selected_nodes[node];
            LayoutAxisSelection {
                x: selected,
                y: selected,
            }
        });
        let mut edge_axes = self.new_edgevec(|_, edge, _| LayoutAxisSelection {
            x: selected_edges[edge],
            y: selected_edges[edge],
        });
        let mut x_groups = HashSet::new();
        let mut y_groups = HashSet::new();
        for (node, selected) in node_axes.iter() {
            let constraints = self[node].constraints;
            if selected.x {
                if let Constraint::Grouped(reference, _) = constraints.x {
                    x_groups.insert(reference);
                }
            }
            if selected.y {
                if let Constraint::Grouped(reference, _) = constraints.y {
                    y_groups.insert(reference);
                }
            }
        }
        for (edge, selected) in edge_axes.iter() {
            let constraints = self[edge].constraints;
            if selected.x {
                if let Constraint::Grouped(reference, _) = constraints.x {
                    x_groups.insert(reference);
                }
            }
            if selected.y {
                if let Constraint::Grouped(reference, _) = constraints.y {
                    y_groups.insert(reference);
                }
            }
        }

        if move_nodes {
            for (node, selected) in node_axes.iter_mut() {
                let constraints = self[node].constraints;
                selected.x |= matches!(
                    constraints.x,
                    Constraint::Grouped(reference, _) if x_groups.contains(&reference)
                );
                selected.y |= matches!(
                    constraints.y,
                    Constraint::Grouped(reference, _) if y_groups.contains(&reference)
                );
            }
        }
        for (edge, selected) in edge_axes.iter_mut() {
            let constraints = self[edge].constraints;
            selected.x |= matches!(
                constraints.x,
                Constraint::Grouped(reference, _) if x_groups.contains(&reference)
            );
            selected.y |= matches!(
                constraints.y,
                Constraint::Grouped(reference, _) if y_groups.contains(&reference)
            );
        }

        (node_axes, edge_axes)
    }

    fn freeze_unselected_layout_axes(
        &mut self,
        selected_nodes: &NodeVec<LayoutAxisSelection>,
        selected_edges: &EdgeVec<LayoutAxisSelection>,
    ) {
        for (node, selected) in selected_nodes.iter() {
            if !selected.x {
                self.graph[node].constraints.x = Constraint::Fixed;
            }
            if !selected.y {
                self.graph[node].constraints.y = Constraint::Fixed;
            }
        }
        for (edge, selected) in selected_edges.iter() {
            if !selected.x {
                self.graph[edge].constraints.x = Constraint::Fixed;
            }
            if !selected.y {
                self.graph[edge].constraints.y = Constraint::Fixed;
            }
        }
    }

    fn restore_layout_constraints(
        &mut self,
        node_constraints: NodeVec<PointConstraint>,
        edge_constraints: EdgeVec<PointConstraint>,
    ) {
        for (node, constraints) in node_constraints.into_iter() {
            self.graph[node].constraints = constraints;
        }
        for (edge, constraints) in edge_constraints.into_iter() {
            self.graph[edge].constraints = constraints;
        }
    }

    fn layout_positions_for_subgraph(
        &mut self,
        cfg: TreeInitCfg,
        algo: LayoutAlgo,
        subgraph: &SuBitGraph,
        node_subgraph: &SuBitGraph,
        include_all_nodes: bool,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        match algo {
            LayoutAlgo::Tree => {
                let targets =
                    self.tree_layout_targets(cfg, subgraph, node_subgraph, include_all_nodes);
                self.positions_from_node_targets(cfg, targets)
            }
            LayoutAlgo::Dot => self.layered_layout_positions(
                cfg,
                subgraph,
                include_all_nodes,
                LayeredProfile::Dot,
                true,
            ),
            LayoutAlgo::StableLayered => self.layered_layout_positions(
                cfg,
                subgraph,
                include_all_nodes,
                LayeredProfile::Stable,
                true,
            ),
            LayoutAlgo::Anneal
            | LayoutAlgo::Force
            | LayoutAlgo::Impred
            | LayoutAlgo::StochasticFire => unreachable!(),
        }
    }

    fn layered_layout_positions(
        &mut self,
        cfg: TreeInitCfg,
        subgraph: &SuBitGraph,
        include_all_nodes: bool,
        profile: LayeredProfile,
        route_unselected_edges: bool,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let output = self.layered_layout_output(cfg, subgraph, include_all_nodes, profile);
        self.apply_layered_edge_routes(&output);
        self.positions_from_layered_output(cfg, output, true, route_unselected_edges)
    }

    fn layered_layout_output(
        &self,
        cfg: TreeInitCfg,
        subgraph: &SuBitGraph,
        include_all_nodes: bool,
        profile: LayeredProfile,
    ) -> LayeredOutput {
        let (layer_gap, node_gap) = match self.layout_config.layout_direction {
            LayoutDirection::Down => (cfg.dy, cfg.dx),
            LayoutDirection::Right => (cfg.dx, cfg.dy),
        };
        let config = LayeredConfig {
            profile,
            layer_gap,
            node_gap,
            edge_gap: node_gap * 0.35,
            route_edge_weight: self.layout_config.route_edge_weight,
            route_exit_weight: self.layout_config.route_exit_weight,
            route_label_width_scale: self.layout_config.route_label_width_scale,
            route_label_width_cap: self.layout_config.route_label_width_cap,
            sweeps: self.layout_config.schedule.epochs.clamp(1, 24),
            roots: self
                .layout_config
                .layout_roots
                .iter()
                .copied()
                .filter(|&root| root < self.node_bound())
                .map(NodeIndex)
                .collect(),
            rank_same: self.rank_same_node_groups(),
            include_all_nodes,
            rank_align: self.layout_config.rank_align.to_layered(),
        };
        let geometry = self.layered_geometry();
        let mut output = self.graph.layered_layout(subgraph, &config, &geometry);
        self.layout_config
            .layout_direction
            .transform_layered_output(&mut output);
        output
    }

    fn layered_geometry(&self) -> LayeredGeometry {
        let node_widths = self.node_layout_extents("layout-width");
        let node_heights = self.node_layout_extents("layout-height");
        let edge_label_widths = self.edge_layout_extents("label-width");
        let edge_label_heights = self.edge_layout_extents("label-height");
        let (node_widths, node_heights, edge_label_widths, edge_label_heights) =
            match self.layout_config.layout_direction {
                LayoutDirection::Down => (
                    node_widths,
                    node_heights,
                    edge_label_widths,
                    edge_label_heights,
                ),
                LayoutDirection::Right => (
                    node_heights,
                    node_widths,
                    edge_label_heights,
                    edge_label_widths,
                ),
            };
        LayeredGeometry {
            node_ranks: self.new_nodevec(|_, _, node| {
                Self::positive_statement_usize(&node.statements, "layout-rank")
            }),
            node_widths,
            node_heights,
            edge_label_widths,
            edge_label_heights,
            edge_minlens: self.new_edgevec(|edge, _, _| {
                Self::positive_statement_usize(&edge.statements, "minlen").unwrap_or(1)
            }),
            edge_weights: self.new_edgevec(|edge, _, _| {
                Self::positive_statement_f64(&edge.statements, "weight").unwrap_or(1.0)
            }),
            edge_source_exits: self.new_edgevec(|edge, _, pair| {
                self.route_exit_statement(&edge.statements, "source-route-exit")
                    .or_else(|| self.route_exit_from_compass(pair, true))
                    .unwrap_or_default()
            }),
            edge_sink_exits: self.new_edgevec(|edge, _, pair| {
                self.route_exit_statement(&edge.statements, "sink-route-exit")
                    .or_else(|| self.route_exit_from_compass(pair, false))
                    .unwrap_or_default()
            }),
            edge_constrained: self.new_edgevec(|edge, _, _| {
                Self::statement_bool(&edge.statements, "constraint").unwrap_or(true)
            }),
        }
    }

    fn route_exit_from_compass(
        &self,
        pair: &HedgePair,
        source_side: bool,
    ) -> Option<LayeredRouteExit> {
        let hedge = match (source_side, pair) {
            (true, HedgePair::Paired { source, .. } | HedgePair::Split { source, .. }) => source,
            (false, HedgePair::Paired { sink, .. } | HedgePair::Split { sink, .. }) => sink,
            (_, HedgePair::Unpaired { .. }) => return None,
        };
        self.graph[*hedge]
            .compasspt
            .as_deref()
            .and_then(|value| self.layout_config.layout_direction.parse_route_exit(value))
    }

    fn rank_same_node_groups(&self) -> Vec<Vec<NodeIndex>> {
        self.layout_config
            .rank_same
            .iter()
            .filter_map(|label| SuBitGraph::from_base62(label, self.n_hedges()))
            .map(|subgraph| {
                let mut seen = vec![false; self.node_bound()];
                let mut nodes = Vec::new();
                for hedge in subgraph.included_iter() {
                    let node = self.node_id(hedge);
                    if !seen[node.0] {
                        seen[node.0] = true;
                        nodes.push(node);
                    }
                }
                nodes
            })
            .filter(|nodes| !nodes.is_empty())
            .collect()
    }

    fn positions_from_layered_output(
        &self,
        cfg: TreeInitCfg,
        output: LayeredOutput,
        respect_edge_start: bool,
        route_unselected_edges: bool,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let mut pos_v = self.new_nodevec(|_, _, n| n.pos);
        let mut pos_e = self.new_edgevec(|e, _, _| e.pos);

        for (node, target) in output.node_positions.iter() {
            let Some(target) = *target else {
                continue;
            };
            let (start_x, start_y) = Self::layout_start_flags(
                &self[node].constraints,
                self[node].start_x,
                self[node].start_y,
                &self[node].statements,
            );
            Self::apply_target_point(
                &self[node].constraints,
                start_x,
                start_y,
                target,
                Vector2::new(cfg.dx, cfg.dy),
                node,
                &mut pos_v,
            );
        }

        for (edge, target) in output.edge_positions.iter() {
            let Some(target) = *target else {
                continue;
            };
            let (start_x, start_y) = if respect_edge_start {
                Self::layout_start_flags(
                    &self[edge].constraints,
                    self[edge].start_x,
                    self[edge].start_y,
                    &self[edge].statements,
                )
            } else {
                (false, false)
            };
            Self::apply_target_point(
                &self[edge].constraints,
                start_x,
                start_y,
                target,
                Vector2::new(cfg.dx * 0.5, cfg.dy * 0.5),
                edge,
                &mut pos_e,
            );
        }

        if route_unselected_edges {
            let route_edges = self.new_edgevec(|_, edge, _| output.edge_positions[edge].is_none());
            let (_, routed_edges) = self.dot_edge_layout_positions_from_nodes(
                cfg,
                Some(&route_edges),
                true,
                pos_v.clone(),
            );
            for (edge, route_edge) in route_edges.iter() {
                if *route_edge {
                    pos_e[edge] = routed_edges[edge];
                }
            }
        }

        self.apply_initial_grouped_constraints(&mut pos_v, &mut pos_e);
        (pos_v, pos_e)
    }

    fn tree_layout_targets(
        &self,
        cfg: TreeInitCfg,
        subgraph: &SuBitGraph,
        node_subgraph: &SuBitGraph,
        include_all_nodes: bool,
    ) -> NodeVec<Option<Point2<f64>>> {
        let included = self.selected_layout_nodes(node_subgraph, include_all_nodes);
        let mut adjacency = self.new_nodevec(|_, _, _| Vec::<NodeIndex>::new());
        for (pair, _, _) in self.iter_edges_of(subgraph) {
            match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let source_node = self.node_id(source);
                    let sink_node = self.node_id(sink);
                    if source_node != sink_node {
                        adjacency[source_node].push(sink_node);
                        adjacency[sink_node].push(source_node);
                    }
                }
                HedgePair::Unpaired { .. } => {}
            }
        }

        let ordered_nodes = self.ordered_layout_nodes(&included);
        let order = self.layout_order_positions(&ordered_nodes);
        for (node, children) in adjacency.iter_mut() {
            if included[node] {
                children.sort_by_key(|child| order[child.0]);
            }
        }

        let mut visited = self.new_nodevec(|_, _, _| false);
        let mut depth = self.new_nodevec(|_, _, _| 0usize);
        let mut children = self.new_nodevec(|_, _, _| Vec::<NodeIndex>::new());
        let mut roots = Vec::new();

        for root_node in ordered_nodes {
            if !included[root_node] || visited[root_node] {
                continue;
            }

            let mut q = std::collections::VecDeque::new();
            visited[root_node] = true;
            q.push_back(root_node);
            roots.push(root_node);
            while let Some(v) = q.pop_front() {
                for &u in &adjacency[v] {
                    if !included[u] || visited[u] {
                        continue;
                    }
                    visited[u] = true;
                    depth[u] = depth[v] + 1;
                    children[v].push(u);
                    q.push_back(u);
                }
            }
        }

        let widths = self.node_layout_extents("layout-width");
        let heights = self.node_layout_extents("layout-height");
        let mut subtree_widths = self.new_nodevec(|_, _, _| 0.0);
        for &root in &roots {
            Self::compute_tidy_tree_width(root, &children, &widths, cfg.dx, &mut subtree_widths);
        }

        let mut x_slots = self.new_nodevec(|_, _, _| None::<f64>);
        let mut cursor = 0.0;
        for (root_index, &root) in roots.iter().enumerate() {
            if root_index > 0 {
                cursor += cfg.dx;
            }
            Self::assign_tidy_tree_x(
                root,
                &children,
                &subtree_widths,
                cfg.dx,
                cursor,
                &mut x_slots,
            );
            cursor += subtree_widths[root];
        }

        let level_y = self.layer_y_positions(&included, &depth, &heights, cfg.dy);
        let mut targets = self.new_nodevec(|_, _, _| None);
        for (node, slot) in x_slots.iter() {
            if let Some(slot) = *slot {
                targets[node] = Some(Point2::new(slot, level_y[depth[node]]));
            }
        }
        Self::center_targets_x_by_extents(&mut targets, &widths);
        targets
    }

    fn compute_tidy_tree_width(
        node: NodeIndex,
        children: &NodeVec<Vec<NodeIndex>>,
        widths: &NodeVec<f64>,
        gap: f64,
        subtree_widths: &mut NodeVec<f64>,
    ) -> f64 {
        let children_width = if children[node].is_empty() {
            0.0
        } else {
            children[node]
                .iter()
                .map(|&child| {
                    Self::compute_tidy_tree_width(child, children, widths, gap, subtree_widths)
                })
                .sum::<f64>()
                + gap * children[node].len().saturating_sub(1) as f64
        };
        let width = widths[node].max(children_width);
        subtree_widths[node] = width;
        width
    }

    fn assign_tidy_tree_x(
        node: NodeIndex,
        children: &NodeVec<Vec<NodeIndex>>,
        subtree_widths: &NodeVec<f64>,
        gap: f64,
        left: f64,
        x_slots: &mut NodeVec<Option<f64>>,
    ) -> f64 {
        let subtree_width = subtree_widths[node];
        let x = left + 0.5 * subtree_width;
        x_slots[node] = Some(x);

        if !children[node].is_empty() {
            let children_width = children[node]
                .iter()
                .map(|&child| subtree_widths[child])
                .sum::<f64>()
                + gap * children[node].len().saturating_sub(1) as f64;
            let mut child_left = left + 0.5 * (subtree_width - children_width).max(0.0);
            for &child in &children[node] {
                Self::assign_tidy_tree_x(child, children, subtree_widths, gap, child_left, x_slots);
                child_left += subtree_widths[child] + gap;
            }
        }
        x
    }

    fn layer_y_positions(
        &self,
        included: &NodeVec<bool>,
        ranks: &NodeVec<usize>,
        heights: &NodeVec<f64>,
        gap: f64,
    ) -> Vec<f64> {
        let max_rank = ranks
            .iter()
            .filter_map(|(node, rank)| included[node].then_some(*rank))
            .max()
            .unwrap_or(0);
        let mut rank_heights: Vec<f64> = vec![0.0; max_rank + 1];
        for (node, &is_included) in included.iter() {
            if is_included {
                rank_heights[ranks[node]] = rank_heights[ranks[node]].max(heights[node]);
            }
        }
        Self::layer_positions_from_heights(&rank_heights, gap)
    }

    fn layer_positions_from_heights(heights: &[f64], gap: f64) -> Vec<f64> {
        let mut positions = vec![0.0; heights.len()];
        for index in 1..heights.len() {
            positions[index] =
                positions[index - 1] - (0.5 * heights[index - 1] + gap + 0.5 * heights[index]);
        }
        positions
    }

    fn node_layout_extents(&self, key: &str) -> NodeVec<f64> {
        self.new_nodevec(|_, _, node| {
            Self::positive_statement_f64(&node.statements, key).unwrap_or(0.0)
        })
    }

    fn edge_layout_extents(&self, key: &str) -> EdgeVec<f64> {
        self.new_edgevec(|edge, _, _| {
            Self::positive_statement_f64(&edge.statements, key).unwrap_or(0.0)
        })
    }

    pub(crate) fn positive_statement_f64(
        statements: &BTreeMap<String, String>,
        key: &str,
    ) -> Option<f64> {
        let value = dot_statement_value(statements, key)?
            .trim()
            .trim_matches('"')
            .parse::<f64>()
            .ok()?;
        value.is_finite().then_some(value.max(0.0))
    }

    fn positive_statement_usize(statements: &BTreeMap<String, String>, key: &str) -> Option<usize> {
        let value = dot_statement_value(statements, key)?
            .trim()
            .trim_matches('"')
            .parse::<usize>()
            .ok()?;
        Some(value)
    }

    fn statement_bool(statements: &BTreeMap<String, String>, key: &str) -> Option<bool> {
        dot_statement_value(statements, key).and_then(|value| {
            match value.trim().trim_matches('"').to_ascii_lowercase().as_str() {
                "true" | "on" | "yes" | "1" => Some(true),
                "false" | "off" | "no" | "0" => Some(false),
                _ => None,
            }
        })
    }

    fn route_exit_statement(
        &self,
        statements: &BTreeMap<String, String>,
        key: &str,
    ) -> Option<LayeredRouteExit> {
        dot_statement_value(statements, key)
            .map(|value| value.trim().trim_matches('"'))
            .and_then(|value| self.layout_config.layout_direction.parse_route_exit(value))
    }

    fn center_targets_x_by_extents(
        targets: &mut NodeVec<Option<Point2<f64>>>,
        widths: &NodeVec<f64>,
    ) {
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        for (node, target) in targets.iter() {
            if let Some(target) = target {
                min_x = min_x.min(target.x - 0.5 * widths[node]);
                max_x = max_x.max(target.x + 0.5 * widths[node]);
            }
        }
        if !min_x.is_finite() || !max_x.is_finite() {
            return;
        }

        let center = 0.5 * (min_x + max_x);
        for (_, target) in targets.iter_mut() {
            if let Some(target) = target {
                target.x -= center;
            }
        }
    }

    fn ordered_layout_nodes(&self, included: &NodeVec<bool>) -> Vec<NodeIndex> {
        let mut seen = vec![false; included.len().0];
        let mut nodes = Vec::new();

        for &root in &self.layout_config.layout_roots {
            if root < included.len().0 {
                let node = NodeIndex(root);
                if included[node] && !seen[root] {
                    seen[root] = true;
                    nodes.push(node);
                }
            }
        }

        for (node, &is_included) in included.iter() {
            if is_included && !seen[node.0] {
                seen[node.0] = true;
                nodes.push(node);
            }
        }

        nodes
    }

    fn layout_order_positions(&self, ordered_nodes: &[NodeIndex]) -> Vec<usize> {
        let mut order = vec![usize::MAX; self.node_bound()];
        for (position, node) in ordered_nodes.iter().enumerate() {
            order[node.0] = position;
        }
        order
    }

    fn positions_from_node_targets(
        &self,
        cfg: TreeInitCfg,
        targets: NodeVec<Option<Point2<f64>>>,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let mut pos_v = self.new_nodevec(|_, _, n| n.pos);
        let mut pos_e = self.new_edgevec(|e, _, _| e.pos);

        for (node, target) in targets.iter() {
            let Some(target) = *target else {
                continue;
            };
            let (start_x, start_y) = Self::layout_start_flags(
                &self[node].constraints,
                self[node].start_x,
                self[node].start_y,
                &self[node].statements,
            );
            Self::apply_target_point(
                &self[node].constraints,
                start_x,
                start_y,
                target,
                Vector2::new(cfg.dx, cfg.dy),
                node,
                &mut pos_v,
            );
        }

        for (eid, &target) in self.fanned_edge_targets(cfg, &pos_v).iter() {
            let (start_x, start_y) = Self::layout_start_flags(
                &self[eid].constraints,
                self[eid].start_x,
                self[eid].start_y,
                &self[eid].statements,
            );
            Self::apply_target_point(
                &self[eid].constraints,
                start_x,
                start_y,
                target,
                Vector2::new(cfg.dx * 0.5, cfg.dy * 0.5),
                eid,
                &mut pos_e,
            );
        }

        self.apply_initial_grouped_constraints(&mut pos_v, &mut pos_e);
        (pos_v, pos_e)
    }

    /// Edge targets around placed vertices: the midpoint of an edge's vertices,
    /// and half a rank from the vertex of a self-loop or an open leg, on the side
    /// away from its neighbors, or below a vertex without any. Edges that would
    /// share a target fan out across it instead, a third of a column apart:
    /// parallel edges across their chord, and the loops and legs of one vertex
    /// side by side. A lone edge keeps its plain target.
    fn fanned_edge_targets(
        &self,
        cfg: TreeInitCfg,
        pos_v: &NodeVec<Point2<f64>>,
    ) -> EdgeVec<Point2<f64>> {
        let mut targets = self.new_edgevec(|_, _, _| Point2::origin());
        // Parallel edges share their vertices in index order, loops and legs
        // their vertex.
        let mut groups = BTreeMap::<(FanKind, usize, usize), Vec<EdgeIndex>>::new();
        // The sum of unit directions from each vertex to its neighbors.
        let mut toward = self.new_nodevec(|_, _, _| Vector2::zero());
        for (pair, _, _) in self.iter_edges() {
            let eid = self[&pair.any_hedge()];
            let key = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let (a, b) = (self.node_id(source), self.node_id(sink));
                    if a == b {
                        (FanKind::Local, a.0, a.0)
                    } else {
                        let chord = pos_v[b] - pos_v[a];
                        if chord.magnitude() > 0.0 {
                            toward[a] += chord.normalize();
                            toward[b] -= chord.normalize();
                        }
                        (FanKind::Chord, a.0.min(b.0), a.0.max(b.0))
                    }
                }
                HedgePair::Unpaired { hedge, .. } => {
                    let node = self.node_id(hedge).0;
                    (FanKind::Local, node, node)
                }
            };
            groups.entry(key).or_default().push(eid);
        }
        for ((kind, a, b), edges) in groups {
            let (a, b) = (NodeIndex(a), NodeIndex(b));
            let center = 0.5 * (edges.len() - 1) as f64;
            for (index, eid) in edges.into_iter().enumerate() {
                let offset = (index as f64 - center) * cfg.dx * 0.35;
                targets[eid] = match kind {
                    FanKind::Chord => {
                        let (a, b) = (pos_v[a], pos_v[b]);
                        a.midpoint(b) + Self::edge_route_normal(a, b) * offset
                    }
                    FanKind::Local => {
                        let away = if toward[a].magnitude() > 1e-9 {
                            -toward[a].normalize()
                        } else {
                            Vector2::unit_y()
                        };
                        pos_v[a] + away * (cfg.dy * 0.5) + Vector2::new(-away.y, away.x) * offset
                    }
                };
            }
        }
        targets
    }

    fn edge_layout_positions_from_current_nodes(
        &self,
        cfg: TreeInitCfg,
        selected_edges: Option<&EdgeVec<bool>>,
        respect_start: bool,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let pos_v = self.new_nodevec(|_, _, n| n.pos);
        let mut pos_e = self.new_edgevec(|e, _, _| e.pos);

        for (pair, _, _) in self.iter_edges() {
            let eid = self[&pair.any_hedge()];
            if let Some(selected_edges) = selected_edges {
                if !selected_edges[eid] {
                    continue;
                }
            }

            let target = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let a = pos_v[self.node_id(source)];
                    let b = pos_v[self.node_id(sink)];
                    a.midpoint(b)
                }
                HedgePair::Unpaired { hedge, .. } => {
                    let node = self.node_id(hedge);
                    pos_v[node] + Vector2::new(0.0, cfg.dy * 0.5)
                }
            };
            let (start_x, start_y) = if respect_start {
                Self::layout_start_flags(
                    &self[eid].constraints,
                    self[eid].start_x,
                    self[eid].start_y,
                    &self[eid].statements,
                )
            } else {
                (false, false)
            };
            Self::apply_target_point(
                &self[eid].constraints,
                start_x,
                start_y,
                target,
                Vector2::new(cfg.dx * 0.5, cfg.dy * 0.5),
                eid,
                &mut pos_e,
            );
        }

        (pos_v, pos_e)
    }

    fn dot_edge_layout_positions_from_current_nodes(
        &self,
        cfg: TreeInitCfg,
        selected_edges: Option<&EdgeVec<bool>>,
        respect_start: bool,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let pos_v = self.new_nodevec(|_, _, n| n.pos);
        self.dot_edge_layout_positions_from_nodes(cfg, selected_edges, respect_start, pos_v)
    }

    fn dot_edge_layout_positions_from_nodes(
        &self,
        cfg: TreeInitCfg,
        selected_edges: Option<&EdgeVec<bool>>,
        respect_start: bool,
        pos_v: NodeVec<Point2<f64>>,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let mut pos_e = self.new_edgevec(|e, _, _| e.pos);
        let mut targets = self.new_edgevec(|_, _, _| None::<Point2<f64>>);
        let mut paired_groups = BTreeMap::<(usize, usize), Vec<EdgeIndex>>::new();
        let mut same_rank_groups = BTreeMap::<i64, Vec<EdgeIndex>>::new();
        let mut dangling_groups = BTreeMap::<(usize, LegSide), Vec<EdgeIndex>>::new();

        for (pair, _, _) in self.iter_edges() {
            let eid = self[&pair.any_hedge()];
            if let Some(selected_edges) = selected_edges {
                if !selected_edges[eid] {
                    continue;
                }
            }

            match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let source_node = self.node_id(source);
                    let sink_node = self.node_id(sink);
                    let source_pos = pos_v[source_node];
                    let sink_pos = pos_v[sink_node];
                    if let Some(rank) = Self::same_rank_key(source_pos, sink_pos) {
                        same_rank_groups.entry(rank).or_default().push(eid);
                    } else {
                        paired_groups
                            .entry((source_node.0, sink_node.0))
                            .or_default()
                            .push(eid);
                    }
                }
                HedgePair::Unpaired { hedge, .. } => {
                    // Legs that leave from the same side share it, whatever
                    // their flow: grouped by flow, they would stack.
                    let node = self.node_id(hedge);
                    let side = LegSide::of(self.graph[hedge].compasspt.as_deref());
                    dangling_groups.entry((node.0, side)).or_default().push(eid);
                }
            }
        }

        for edges in paired_groups.values_mut() {
            edges.sort_by_key(|edge| edge.0);
            let offsets =
                self.centered_edge_label_offsets(edges, cfg.dx * 0.35, cfg.dx * 0.12, true);
            for (&eid, offset) in edges.iter().zip(offsets) {
                let (_, pair) = &self.graph[&eid];
                let (source, sink) = match pair {
                    HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                        (*source, *sink)
                    }
                    HedgePair::Unpaired { .. } => unreachable!(),
                };
                let a = pos_v[self.node_id(source)];
                let b = pos_v[self.node_id(sink)];
                let normal = Self::edge_route_normal(a, b);
                targets[eid] = Some(a.midpoint(b) + normal * offset);
            }
        }

        for edges in same_rank_groups.values_mut() {
            edges.sort_by(|a, b| {
                let ax = self.edge_midpoint(*a, &pos_v).x;
                let bx = self.edge_midpoint(*b, &pos_v).x;
                ax.partial_cmp(&bx)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then_with(|| a.0.cmp(&b.0))
            });
            let lane_gap = cfg.dx * 0.12;
            let default_spacing = cfg.dx * 0.35;
            let lane_step = self.same_rank_label_lane_step(edges, default_spacing, lane_gap);
            let mut lane_right_edges = Vec::<f64>::new();
            for &eid in edges.iter() {
                let midpoint = self.edge_midpoint(eid, &pos_v);
                let half_width = self
                    .edge_label_route_half_extent(eid, false)
                    .max(default_spacing * 0.5);
                let left = midpoint.x - half_width;
                let right = midpoint.x + half_width;
                let lane = lane_right_edges
                    .iter()
                    .position(|&lane_right| left >= lane_right + lane_gap)
                    .unwrap_or_else(|| {
                        lane_right_edges.push(f64::NEG_INFINITY);
                        lane_right_edges.len() - 1
                    });
                lane_right_edges[lane] = right;
                targets[eid] = Some(midpoint + Vector2::new(0.0, (lane + 1) as f64 * lane_step));
            }
        }

        for ((node, side), edges) in dangling_groups.iter_mut() {
            edges.sort_by_key(|edge| edge.0);
            let offsets =
                self.centered_edge_label_offsets(edges, cfg.dx * 0.35, cfg.dx * 0.12, false);
            let anchor = pos_v[NodeIndex(*node)];
            for (&eid, offset) in edges.iter().zip(offsets) {
                // A free endpoint must stay on its requested side of the
                // node, just as paired layered routes respect compass ports.
                let delta = match side {
                    LegSide::South => Vector2::new(offset, -cfg.dy * 0.5),
                    LegSide::East => Vector2::new(cfg.dy * 0.5, offset),
                    LegSide::West => Vector2::new(-cfg.dy * 0.5, offset),
                    LegSide::North => Vector2::new(offset, cfg.dy * 0.5),
                };
                targets[eid] = Some(anchor + delta);
            }
        }

        self.separate_edge_label_targets_from_boxes(&mut targets, &pos_v, cfg);

        for (eid, target) in targets.iter() {
            let Some(target) = *target else {
                continue;
            };
            let (start_x, start_y) = if respect_start {
                Self::layout_start_flags(
                    &self[eid].constraints,
                    self[eid].start_x,
                    self[eid].start_y,
                    &self[eid].statements,
                )
            } else {
                (false, false)
            };
            Self::apply_target_point(
                &self[eid].constraints,
                start_x,
                start_y,
                target,
                Vector2::new(cfg.dx * 0.5, cfg.dy * 0.5),
                eid,
                &mut pos_e,
            );
        }

        (pos_v, pos_e)
    }

    fn separate_edge_label_targets_from_boxes(
        &self,
        targets: &mut EdgeVec<Option<Point2<f64>>>,
        pos_v: &NodeVec<Point2<f64>>,
        cfg: TreeInitCfg,
    ) {
        let label_gap = (cfg.dx * 0.12).max(0.05);
        let node_boxes = self.layout_node_boxes(pos_v, label_gap, None);
        let mut placed_labels = Vec::<LayoutRect>::new();
        let mut ordered_targets = targets
            .iter()
            .filter_map(|(edge, target)| target.map(|target| (edge, target)))
            .collect::<Vec<_>>();
        ordered_targets.sort_by(|(left_edge, left), (right_edge, right)| {
            right
                .y
                .partial_cmp(&left.y)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| {
                    left.x
                        .partial_cmp(&right.x)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| left_edge.0.cmp(&right_edge.0))
        });

        for (edge, base_target) in ordered_targets {
            let (half_width, half_height) = self.edge_label_route_half_extents(edge, label_gap);
            if half_width <= label_gap && half_height <= label_gap {
                continue;
            }

            let normal = self.edge_route_normal_for_edge(edge, pos_v);
            let midpoint = self.edge_midpoint(edge, pos_v);
            let side = if (base_target - midpoint).dot(normal) < 0.0 {
                -1.0
            } else {
                1.0
            };
            let step = (2.0 * half_height + label_gap).max(cfg.dx * 0.35).max(0.1);
            let mut best_target = base_target;

            'candidates: for lane in 0..24 {
                let lane_offset = lane as f64 * step;
                let offsets = if lane == 0 {
                    vec![0.0]
                } else if side < 0.0 {
                    vec![-lane_offset, lane_offset]
                } else {
                    vec![lane_offset, -lane_offset]
                };

                for offset in offsets {
                    let candidate = base_target + normal * offset;
                    let candidate_box = LayoutRect::centered(candidate, half_width, half_height);
                    let overlaps_node = node_boxes
                        .iter()
                        .any(|node_box| candidate_box.overlaps(node_box));
                    let overlaps_label = placed_labels
                        .iter()
                        .any(|label_box| candidate_box.overlaps(label_box));
                    if !overlaps_node && !overlaps_label {
                        best_target = candidate;
                        break 'candidates;
                    }
                }
            }

            targets[edge] = Some(best_target);
            placed_labels.push(LayoutRect::centered(best_target, half_width, half_height));
        }
    }

    fn layout_node_boxes(
        &self,
        pos_v: &NodeVec<Point2<f64>>,
        padding: f64,
        selected: Option<&NodeVec<bool>>,
    ) -> Vec<LayoutRect> {
        let widths = self.node_layout_extents("layout-width");
        let heights = self.node_layout_extents("layout-height");
        widths
            .iter()
            .filter_map(|(node, &width)| {
                if selected.is_some_and(|selected| !selected[node]) {
                    return None;
                }
                let height = heights[node];
                (width > 0.0 || height > 0.0).then(|| {
                    LayoutRect::centered(pos_v[node], 0.5 * width + padding, 0.5 * height + padding)
                })
            })
            .collect()
    }

    fn same_rank_key(a: Point2<f64>, b: Point2<f64>) -> Option<i64> {
        if (a.y - b.y).abs() <= 1e-6 {
            Some(((a.y + b.y) * 500_000.0).round() as i64)
        } else {
            None
        }
    }

    fn edge_midpoint(&self, edge: EdgeIndex, pos_v: &NodeVec<Point2<f64>>) -> Point2<f64> {
        let (_, pair) = &self.graph[&edge];
        match pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                let a = pos_v[self.node_id(*source)];
                let b = pos_v[self.node_id(*sink)];
                a.midpoint(b)
            }
            HedgePair::Unpaired { .. } => self.graph[edge].pos,
        }
    }

    fn edge_route_normal_for_edge(
        &self,
        edge: EdgeIndex,
        pos_v: &NodeVec<Point2<f64>>,
    ) -> Vector2<f64> {
        let (_, pair) = &self.graph[&edge];
        match pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                let a = pos_v[self.node_id(*source)];
                let b = pos_v[self.node_id(*sink)];
                Self::edge_route_normal(a, b)
            }
            HedgePair::Unpaired { .. } => Vector2::unit_x(),
        }
    }

    fn same_rank_label_lane_step(
        &self,
        edges: &[EdgeIndex],
        default_spacing: f64,
        label_gap: f64,
    ) -> f64 {
        let max_label_height = edges
            .iter()
            .map(|&edge| {
                Self::positive_statement_f64(&self.graph[edge].statements, "label-height")
                    .unwrap_or(0.0)
            })
            .fold(0.0, f64::max);
        default_spacing.max(max_label_height + label_gap.max(0.0))
    }

    fn centered_edge_label_offsets(
        &self,
        edges: &[EdgeIndex],
        default_spacing: f64,
        label_gap: f64,
        radial_extent: bool,
    ) -> Vec<f64> {
        if edges.is_empty() {
            return Vec::new();
        }

        let half_extents = edges
            .iter()
            .map(|&edge| self.edge_label_route_half_extent(edge, radial_extent))
            .collect::<Vec<_>>();

        let mut offsets = vec![0.0; edges.len()];
        for index in 1..edges.len() {
            let measured_spacing =
                half_extents[index - 1] + half_extents[index] + label_gap.max(0.0);
            offsets[index] = offsets[index - 1] + default_spacing.max(measured_spacing);
        }

        let min = offsets.first().copied().unwrap_or(0.0) - half_extents[0];
        let max =
            offsets.last().copied().unwrap_or(0.0) + half_extents.last().copied().unwrap_or(0.0);
        let center = 0.5 * (min + max);
        for offset in &mut offsets {
            *offset -= center;
        }
        offsets
    }

    fn edge_label_route_half_extent(&self, edge: EdgeIndex, radial_extent: bool) -> f64 {
        let edge = &self.graph[edge];
        let width = Self::positive_statement_f64(&edge.statements, "label-width").unwrap_or(0.0);
        let height = Self::positive_statement_f64(&edge.statements, "label-height").unwrap_or(0.0);
        if radial_extent {
            0.5 * width.hypot(height)
        } else {
            0.5 * width
        }
    }

    fn edge_label_route_half_extents(&self, edge: EdgeIndex, padding: f64) -> (f64, f64) {
        let edge = &self.graph[edge];
        let width = Self::positive_statement_f64(&edge.statements, "label-width").unwrap_or(0.0);
        let height = Self::positive_statement_f64(&edge.statements, "label-height").unwrap_or(0.0);
        (0.5 * width + padding, 0.5 * height + padding)
    }

    fn edge_route_normal(a: Point2<f64>, b: Point2<f64>) -> Vector2<f64> {
        let direction = b - a;
        let length = direction.magnitude();
        if length <= 1e-9 {
            Vector2::unit_x()
        } else {
            Vector2::new(-direction.y, direction.x) / length
        }
    }

    fn initial_solver_positions(
        &self,
        cfg: TreeInitCfg,
    ) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        if self.layout_initialized {
            (
                self.new_nodevec(|_, _, node| node.pos - node.shift.unwrap_or_else(Vector2::zero)),
                self.new_edgevec(|edge, _, _| edge.pos - edge.shift.unwrap_or_else(Vector2::zero)),
            )
        } else {
            self.new_positions(cfg)
        }
    }

    /// Generate new positions based on the default traversal-tree placement.
    pub fn new_positions(&self, cfg: TreeInitCfg) -> (NodeVec<Point2<f64>>, EdgeVec<Point2<f64>>) {
        let full = self.full_filter();
        let forest = self.spanning_forest_of(&full);
        let targets = self.tree_layout_targets(cfg, &forest, &full, true);
        self.positions_from_node_targets(cfg, targets)
    }

    pub fn parse(dot_str: &str) -> Result<Self, HedgeParseError<(), (), (), ()>> {
        let dot = DotGraph::from_string(dot_str)?;
        Ok(TypstGraph::from_dot_with_layout_config(
            dot,
            LayoutConfig::default(),
        ))
    }

    pub fn to_cbor(&self) -> CBORTypstGraph {
        CBORTypstGraph {
            edges: self.new_edgevec(|e, i, _p| EdgeData::new(e.clone(), self.orientation(i))),
            nodes: self.new_nodevec(|_id, _h, v| v.clone()),
            global_eval: self.global_eval.clone(),
            name: self.name.clone(),
            data: self.data.clone(),
            global_statements: self.global_statements.clone(),
            default_edge_statements: self.default_edge_statements.clone(),
            default_node_statements: self.default_node_statements.clone(),
        }
    }

    pub fn serialize_to_file<P: AsRef<Path>>(
        &self,
        path: P,
    ) -> Result<(), Box<dyn std::error::Error>> {
        self.to_cbor().serialize_to_file(path)
    }

    pub fn to_dot_graph(&self) -> DotGraph {
        let graph = self.graph.map_data_ref(
            |_graph, _neighbors, node| node.to_dot(),
            |_graph, _eid, _pair, edge_data| edge_data.map(|e| e.to_dot()),
            |_hedge, hedge_data| hedge_data.to_dot(),
        );

        let mut global_data = GlobalData::from(());
        global_data.name = self.name.clone();
        global_data.payload = self.data.clone();
        global_data.statements = self
            .global_statements
            .iter()
            .filter(|(key, _)| !LayoutConfig::is_layout_statement_key(key))
            .map(|(key, value)| (key.clone(), value.clone()))
            .collect();
        global_data.edge_statements =
            defaults_without_placement(&self.default_edge_statements, is_edge_placement_key);
        global_data.node_statements =
            defaults_without_placement(&self.default_node_statements, is_node_placement_key);
        if let Some(eval) = &self.global_eval {
            global_data
                .statements
                .insert("eval".to_string(), eval.clone());
        }
        DotGraph { graph, global_data }
    }
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub struct CBORTypstGraph {
    edges: EdgeVec<EdgeData<TypstEdge>>,
    nodes: NodeVec<TypstNode>,
    global_eval: Option<String>,
    name: String,
    data: Option<Vec<u8>>,
    global_statements: BTreeMap<String, String>,
    default_edge_statements: BTreeMap<String, String>,
    default_node_statements: BTreeMap<String, String>,
}

impl CBORTypstGraph {
    pub fn serialize_to_file<P: AsRef<Path>>(
        &self,
        path: P,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let file = File::create(path)?;
        let writer = BufWriter::new(file);
        ciborium::ser::into_writer(self, writer)?;
        Ok(())
    }

    pub fn deserialize_from_file<P: AsRef<Path>>(
        path: P,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        let file = File::open(path)?;
        let graph = ciborium::de::from_reader(file)?;
        Ok(graph)
    }
}
