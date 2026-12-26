//! The painted geometry of a scene's edges. Region, band, pole and energy-layer
//! overlays follow exactly these carriers rather than re-routing the layout.
use std::collections::BTreeSet;
use std::f64::consts::PI;

use kurbo::{BezPath, Point};
use serde_json::Value;

use crate::overlays::region_contour;
use crate::{TypstDotEdge, TypstDotEndpoint};

use super::overlays::RegionScope;
use super::{curves, Laid, Scene, Typeset};

/// Rim samples around an excluded vertex, so its whole disc stays outside.
const RIM_SAMPLES: usize = 8;

/// One edge as painted: its laid-out record and its visible parts.
pub(super) struct DrawnEdge {
    /// Index into `Laid::edges` and `Laid::carriers`.
    pub record: usize,
    /// `[source, sink]` halves of a paired edge, or the single part of a leg.
    pub parts: Vec<BezPath>,
}

/// One painted half-edge and the vertex that owns it.
pub(super) struct Half<'a> {
    pub flow: &'static str,
    /// Scene index of the owning vertex.
    pub node: usize,
    /// Owner id shown to viewers: the edge's `source`/`sink` detail, else the
    /// vertex's anchor id, as on the structural carriers.
    pub owner: String,
    /// Half-edge id, as on the structural carriers.
    pub hedge: String,
    pub path: &'a BezPath,
}

/// A region outline and the scene vertices and edges it encloses.
pub(super) struct RegionOutline {
    pub path: BezPath,
    pub nodes: Vec<usize>,
    pub edges: Vec<usize>,
}

/// A laid-out scene with its painted edges.
pub(super) struct DrawnGraph<'a> {
    pub scene: &'a Scene,
    pub typeset: &'a Typeset,
    pub laid: &'a Laid,
    pub edges: &'a [DrawnEdge],
}

fn detail_text(value: &Value) -> String {
    value
        .as_str()
        .map_or_else(|| value.to_string(), ToOwned::to_owned)
}

impl DrawnGraph<'_> {
    pub fn record(&self, drawn: &DrawnEdge) -> &TypstDotEdge {
        &self.laid.edges[drawn.record]
    }

    /// The painted edge with scene index `edge`.
    pub fn edge(&self, edge: usize) -> Option<&DrawnEdge> {
        self.edges
            .iter()
            .find(|drawn| self.record(drawn).edge == edge)
    }

    pub fn center(&self, node: usize) -> [f64; 2] {
        self.laid.node(node)
    }

    /// The `data-linnet-node` id of a scene vertex.
    pub fn node_id(&self, node: usize) -> usize {
        self.scene
            .nodes
            .get(node)
            .map_or(node, |drawing| drawing.details.anchor_id("node", node))
    }

    /// The `#linnet-edge-*` id of a scene edge.
    pub fn edge_id(&self, edge: usize) -> usize {
        self.scene
            .edges
            .get(edge)
            .map_or(edge, |drawing| drawing.details.anchor_id("edge", edge))
    }

    /// The painted half-edges of `drawn`, source first.
    pub fn halves<'d>(&self, drawn: &'d DrawnEdge) -> Vec<Half<'d>> {
        let record = self.record(drawn);
        let details = self.scene.edges.get(record.edge).map(|d| &d.details);
        let ends = [("source", &record.source), ("sink", &record.sink)];
        let owned: Vec<_> = ends
            .iter()
            .filter_map(|(flow, end)| end.as_ref().map(|end| (*flow, end)))
            .collect();
        owned
            .into_iter()
            .zip(&drawn.parts)
            .map(|((flow, end), path)| {
                let detail = |key: &str| details.and_then(|details| details.get(key));
                Half {
                    flow,
                    node: end.node,
                    owner: detail(flow)
                        .filter(|value| !value.is_null())
                        .map_or_else(|| self.node_id(end.node).to_string(), detail_text),
                    hedge: detail(&format!("{flow}-hedge"))
                        .filter(|value| !value.is_null())
                        .map_or_else(|| end.hedge.to_string(), detail_text),
                    path,
                }
            })
            .collect()
    }

    /// A half-edge extended back to its vertex center, as viewers draw it.
    pub fn extended(&self, half: &Half<'_>) -> BezPath {
        let [x, y] = self.center(half.node);
        curves::extended(half.path, Point::new(x, y), half.flow == "source")
    }

    /// Half-size of a vertex's painted disc or box, in drawing units.
    pub fn node_extent(&self, node: usize) -> f64 {
        self.scene.nodes.get(node).map_or(0.0, |drawing| {
            let (w, h) = drawing.size(self.typeset);
            w.max(h)
        })
    }

    /// Half-size of the largest of `nodes`, in drawing units; zero for none.
    pub fn largest_extent(&self, nodes: &[usize]) -> f64 {
        nodes
            .iter()
            .map(|&node| self.node_extent(node))
            .fold(0.0, f64::max)
    }

    /// Smooth outline of `nodes` and their edges at offset `radius`, clear of
    /// every other vertex; see [`region_contour`]. `None` when nothing remains.
    pub fn region(
        &self,
        nodes: &[usize],
        scope: RegionScope,
        internal_edges: Option<&[usize]>,
        radius: f64,
    ) -> Option<RegionOutline> {
        let count = self.laid.nodes.len();
        let members: BTreeSet<usize> = nodes.iter().copied().filter(|&n| n < count).collect();
        if members.is_empty() {
            return None;
        }
        let spacing = (radius / 2.0).max(0.02);
        let mut polylines = Vec::new();
        let mut excluded = Vec::new();
        let mut edges = BTreeSet::new();
        for drawn in self.edges {
            let record = self.record(drawn);
            let halves = self.halves(drawn);
            match scope {
                RegionScope::Internal => {
                    let inside = |end: &Option<TypstDotEndpoint>| {
                        end.as_ref().is_some_and(|end| members.contains(&end.node))
                    };
                    let included = internal_edges.map_or_else(
                        || inside(&record.source) && inside(&record.sink),
                        |listed| listed.contains(&record.edge),
                    );
                    if !included || halves.is_empty() {
                        continue;
                    }
                    // One polyline from center to center through both halves.
                    let mut polyline = Vec::new();
                    for half in &halves {
                        polyline.extend(curves::sample(&self.extended(half), spacing));
                    }
                    polylines.push(polyline);
                    edges.insert(record.edge);
                }
                RegionScope::HalfEdges => {
                    if !halves.iter().any(|half| members.contains(&half.node)) {
                        continue;
                    }
                    for half in &halves {
                        if members.contains(&half.node) {
                            polylines.push(curves::sample(&self.extended(half), spacing));
                        } else {
                            // The region ends where the other half begins.
                            excluded.extend(curves::sample(half.path, spacing / 2.0));
                        }
                    }
                    edges.insert(record.edge);
                }
            }
        }
        for node in (0..count).filter(|node| !members.contains(node)) {
            let [x, y] = self.center(node);
            let rim = self.node_extent(node);
            excluded.push([x, y]);
            excluded.extend((0..RIM_SAMPLES).map(|k| {
                let angle = 2.0 * PI * k as f64 / RIM_SAMPLES as f64;
                [x + rim * angle.cos(), y + rim * angle.sin()]
            }));
        }
        let member_points: Vec<_> = members.iter().map(|&node| self.center(node)).collect();
        let extents: Vec<_> = members.iter().map(|&node| self.node_extent(node)).collect();
        let loops = region_contour(&member_points, &extents, &polylines, &excluded, radius);
        (!loops.is_empty()).then(|| RegionOutline {
            path: curves::smooth_loops(&loops),
            nodes: members.into_iter().collect(),
            edges: edges.into_iter().collect(),
        })
    }

    /// Comma-separated `data-linnet-node` ids of scene vertices.
    pub fn node_ids(&self, nodes: &[usize]) -> String {
        join(nodes.iter().map(|&node| self.node_id(node)))
    }

    /// Comma-separated `#linnet-edge-*` ids of scene edges.
    pub fn edge_ids(&self, edges: &[usize]) -> String {
        join(edges.iter().map(|&edge| self.edge_id(edge)))
    }
}

/// Comma-separated values.
pub(super) fn join<T: ToString>(values: impl IntoIterator<Item = T>) -> String {
    values
        .into_iter()
        .map(|value| value.to_string())
        .collect::<Vec<_>>()
        .join(",")
}
