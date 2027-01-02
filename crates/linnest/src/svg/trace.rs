//! Recorded layout trajectory (`LayoutTrace`) for live solver playback in HTML
//! galleries and notebook widgets without requiring a browser WASM solver.

use std::iter;

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::{ImpredRun, TypstDotEdge, TypstDotEndpoint, TypstGraph};

use super::output;
use super::overlays;
use super::{Dash, Details, Laid, Pattern, Scene};

/// Options controlling how [`Scene::record_layout_trace`] samples frames.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TraceOptions {
    /// Emit one ImPrEd snapshot every `progress_every` solver iterations (plus frame 0 and final).
    pub progress_every: usize,
    /// Hard cap on ImPrEd frames retained in the serialized trace (subsampled evenly if exceeded).
    pub max_frames: usize,
    /// Whether to append a smooth strip-to-annulus conformal morph when an annulus overlay
    /// is present or requested.
    pub include_annulus_morph: bool,
    /// Number of interpolated frames in the conformal wrap morph phase.
    pub annulus_morph_frames: usize,
}

impl Default for TraceOptions {
    fn default() -> Self {
        Self {
            progress_every: 4,
            max_frames: 90,
            include_annulus_morph: true,
            annulus_morph_frames: 24,
        }
    }
}

/// Pattern decoration serialized for live client-side Feynman propagator rendering.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum TracePattern {
    Wave {
        amplitude: f64,
        wavelength: f64,
    },
    Coil {
        amplitude: f64,
        wavelength: f64,
        longitudinal_scale: f64,
    },
    Zigzag {
        amplitude: f64,
        wavelength: f64,
    },
}

impl From<Pattern> for TracePattern {
    fn from(pattern: Pattern) -> Self {
        match pattern {
            Pattern::Wave {
                amplitude,
                wavelength,
            } => Self::Wave {
                amplitude: round3(amplitude),
                wavelength: round3(wavelength),
            },
            Pattern::Coil {
                amplitude,
                wavelength,
                longitudinal_scale,
            } => Self::Coil {
                amplitude: round3(amplitude),
                wavelength: round3(wavelength),
                longitudinal_scale: round3(longitudinal_scale),
            },
            Pattern::Zigzag {
                amplitude,
                wavelength,
            } => Self::Zigzag {
                amplitude: round3(amplitude),
                wavelength: round3(wavelength),
            },
        }
    }
}

/// Visual metadata for one edge in a [`LayoutTrace`] replay.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TraceEdge {
    pub id: usize,
    /// Identity of the matching static `#linnet-edge-*` anchor (the drawing's
    /// `edge` detail) when it differs from the scene index `id`, e.g. after
    /// opening an initial-state edge into two dangling halves.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub link_id: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sink: Option<usize>,
    pub stroke: String,
    pub stroke_width: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dash: Option<String>,
    pub round_cap: bool,
    pub dashed: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pattern: Option<TracePattern>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flow: Option<bool>,
    pub split_gap: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub split_gap_ref: Option<f64>,
    pub cut: bool,
    pub external: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    /// Half-edge attached at the source vertex, with the id of the static
    /// `#linnet-halfedge-*` anchor (`data-linnet-kind="halfedge"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_half_edge: Option<usize>,
    /// Half-edge attached at the sink vertex, with the id of the static
    /// `#linnet-halfedge-*` anchor (`data-linnet-kind="halfedge"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sink_half_edge: Option<usize>,
}

/// Visual metadata for one vertex in a [`LayoutTrace`] replay.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TraceNode {
    pub id: usize,
    /// Identity of the matching static `#linnet-node-*` anchor (the drawing's
    /// `node` detail) when it differs from the scene index `id`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub link_id: Option<usize>,
    pub radius: f64,
    pub rectangular: bool,
    pub fill: String,
    pub stroke: String,
    pub stroke_width: f64,
}

/// Declarative cut overlay tracked live across frames and interactive drags.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TraceCut {
    pub edges: Vec<usize>,
    pub color: String,
    pub show_puncture: bool,
    pub flag: bool,
    #[serde(default = "default_cut_width")]
    pub width: f64,
    #[serde(default = "default_cut_flag_scale")]
    pub flag_scale: f64,
    #[serde(default = "default_cut_puncture_pt")]
    pub puncture_radius_pt: f64,
}

fn default_cut_width() -> f64 {
    1.15
}
fn default_cut_flag_scale() -> f64 {
    0.88
}
fn default_cut_puncture_pt() -> f64 {
    3.4
}

/// Optional visual overlays rendered live during playback and dragging.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TraceOverlays {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cuts: Vec<TraceCut>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seam_color: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seam_width: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seam_flag_scale: Option<f64>,
    /// Whether the live seam rays carry flags; absent when there is no seam.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seam_show_flag: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub annulus_radii: Option<[f64; 3]>,
    /// Pairs `[left_edge, right_edge]` of dangling initial-state half-edges that
    /// glue together into one continuous propagator across the annulus seam.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub seam_pairs: Vec<[usize; 2]>,
    /// Raw split gap (layout units) straddling the glued blue seam ray in annulus
    /// view, mirroring [`super::overlays::AnnulusOverlay::seam_split_gap`]. The
    /// live viewer widens it for dashed edges like [`crate::overlays::effective_cut_gap`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seam_split_gap: Option<f64>,
    /// Resolved strip-to-annulus coordinate transform for live WASM dragging in annulus view.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub annulus_transform: Option<crate::overlays::AnnulusTransform>,
}

/// One sampled snapshot of vertex positions and edge route polylines.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct TraceFrame {
    pub iteration: usize,
    pub phase: String,
    pub max_movement: f64,
    pub nodes: Vec<[f64; 2]>,
    pub routes: Vec<Vec<[f64; 2]>>,
}

/// Compact serializable trajectory for client-side live layout playback.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub struct LayoutTrace {
    pub nodes: Vec<TraceNode>,
    pub edges: Vec<TraceEdge>,
    #[serde(default, skip_serializing_if = "is_default_overlays")]
    pub overlays: TraceOverlays,
    /// Optional serialized `{ layout, config }` state for initializing a live
    /// browser-side `linnet::ImpredLayoutSession` WASM solver on drag/pin.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub impred_state: Option<Value>,
    pub frames: Vec<TraceFrame>,
}

fn is_default_overlays(ov: &TraceOverlays) -> bool {
    ov.cuts.is_empty()
        && ov.seam_color.is_none()
        && ov.annulus_radii.is_none()
        && ov.seam_pairs.is_empty()
        && ov.seam_split_gap.is_none()
        && ov.annulus_transform.is_none()
}

fn round3(v: f64) -> f64 {
    (v * 1000.0).round() / 1000.0
}

fn round_pt(p: [f64; 2]) -> [f64; 2] {
    [round3(p[0]), round3(p[1])]
}

/// The anchor id of a drawing when it differs from its scene `index`, matching
/// the ids `metadata_svg` and the static SVG give their anchors.
fn link_id(details: &Details, key: &str, index: usize) -> Option<usize> {
    Some(details.anchor_id(key, index)).filter(|&id| id != index)
}

/// Half-edges attached at an edge's source and sink vertex, named exactly as
/// `output::edge_hrefs` names the static `#linnet-halfedge-*` anchors: an
/// explicit `source-hedge` / `sink-hedge` detail wins over the layout hedge.
fn attached_half_edges(edge: &TypstDotEdge, details: &Details) -> [Option<usize>; 2] {
    let hedge = |end: Option<&TypstDotEndpoint>, key: &str| {
        end.map(|end| {
            details
                .get(key)
                .and_then(Value::as_u64)
                .and_then(|hedge| usize::try_from(hedge).ok())
                .unwrap_or(end.hedge)
        })
    };
    [
        hedge(edge.source.as_ref(), "source-hedge"),
        hedge(edge.sink.as_ref(), "sink-hedge"),
    ]
}

fn resample_polyline(pts: &[[f64; 2]], count: usize) -> Vec<[f64; 2]> {
    if pts.is_empty() || count == 0 {
        return Vec::new();
    }
    if pts.len() == 1 || count == 1 {
        return vec![pts[0]; count];
    }
    let mut cum = Vec::with_capacity(pts.len());
    cum.push(0.0);
    let mut total = 0.0;
    for w in pts.windows(2) {
        total += (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
        cum.push(total);
    }
    if total <= 1e-9 {
        return vec![pts[0]; count];
    }
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let target = total * (i as f64) / ((count - 1) as f64);
        let mut seg = 0;
        while seg + 1 < cum.len() && cum[seg + 1] < target {
            seg += 1;
        }
        let next = (seg + 1).min(pts.len() - 1);
        let span = cum[next] - cum[seg];
        let t = if span > 1e-12 {
            ((target - cum[seg]) / span).clamp(0.0, 1.0)
        } else {
            0.0
        };
        out.push([
            pts[seg][0] + (pts[next][0] - pts[seg][0]) * t,
            pts[seg][1] + (pts[next][1] - pts[seg][1]) * t,
        ]);
    }
    out
}

fn smoothstep(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

impl Scene {
    /// Build a lightweight live-draggable [`LayoutTrace`] (settled frame + ~4 KB
    /// `impred_state`, no animation history) for `live=True` HTML/notebook views.
    pub fn live_layout_trace(&self, include_annulus: bool) -> Result<LayoutTrace, String> {
        self.record_layout_trace(&TraceOptions {
            progress_every: 1_000_000,
            max_frames: 1,
            include_annulus_morph: include_annulus,
            annulus_morph_frames: 0,
        })
    }

    /// Lightweight metadata-only SVG carrying `#linnet-node-*`, `#linnet-edge-*` and
    /// `#linnet-halfedge-*` links for interactive hover/selection in bare `live=True` /
    /// `animate=True` views, without a duplicate static layout, label annealing or fonts.
    #[must_use]
    pub fn metadata_svg(&self) -> String {
        let mut out = String::from(r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1 1">"#);
        let resolved = TypstGraph::from_spec(self.graph.clone())
            .and_then(|graph| Ok((graph.node_records()?, graph.edge_records()?)));
        if let Ok((nodes, edges)) = resolved {
            for node in &nodes {
                let Some(drawing) = self.nodes.get(node.node) else {
                    continue;
                };
                let href = output::node_href(node, &edges, &drawing.details);
                out.push_str(&format!(r#"<a href="{href}"></a>"#));
            }
            for edge in &edges {
                let Some(drawing) = self.edges.get(edge.edge) else {
                    continue;
                };
                let hrefs = output::edge_hrefs(edge, &drawing.details);
                out.push_str(&format!(r#"<a href="{}"></a>"#, hrefs.label));
                if edge.source.is_some() {
                    out.push_str(&format!(r#"<a href="{}"></a>"#, hrefs.regions[0]));
                }
                if edge.sink.is_some() {
                    out.push_str(&format!(r#"<a href="{}"></a>"#, hrefs.regions[3]));
                }
            }
            out.push_str("</svg>");
            return out;
        }
        for (idx, node) in self.nodes.iter().enumerate() {
            let incident: Vec<Value> = self
                .graph
                .edges
                .iter()
                .enumerate()
                .filter(|(_, e)| {
                    e.source.as_ref().is_some_and(|ep| ep.node == idx)
                        || e.sink.as_ref().is_some_and(|ep| ep.node == idx)
                })
                .map(|(eid, _)| Value::from(eid))
                .collect();
            let mut details: Details = iter::once(("edges", Value::from(incident))).collect();
            for (k, v) in node.details.fields() {
                details.insert(k, v.clone());
            }
            let id = node
                .details
                .get("node")
                .cloned()
                .unwrap_or_else(|| Value::from(idx));
            let href = details.href("node", id);
            out.push_str(&format!(r#"<a href="{href}"></a>"#));
        }
        let half_edges = self.graph.half_edge_ids();
        for (idx, edge) in self.edges.iter().enumerate() {
            let spec = &self.graph.edges[idx];
            let mut details: Details = [
                ("edge", Value::from(idx)),
                (
                    "source",
                    spec.source
                        .as_ref()
                        .map_or(Value::Null, |ep| Value::from(ep.node)),
                ),
                (
                    "sink",
                    spec.sink
                        .as_ref()
                        .map_or(Value::Null, |ep| Value::from(ep.node)),
                ),
                ("orientation", Value::from(spec.orientation.clone())),
            ]
            .into_iter()
            .collect();
            for (k, v) in edge.details.fields() {
                details.insert(k, v.clone());
            }
            let id = edge
                .details
                .get("edge")
                .cloned()
                .unwrap_or_else(|| Value::from(idx));
            let mut hrefs = vec![details.of_edge().href("edge", id)];
            // Attached half-edges, named as the static drawing links them: explicit
            // `source-hedge` / `sink-hedge` details, then the half-edges of the graph.
            let [source, sink] = half_edges[idx];
            for (flow, hedge, other, pair) in [
                ("source", source, "sink", sink),
                ("sink", sink, "source", source),
            ] {
                let Some(hedge) = hedge else { continue };
                let hedge = details.anchor_id(&format!("{flow}-hedge"), hedge.0);
                let pair = details
                    .get(&format!("{other}-hedge"))
                    .cloned()
                    .unwrap_or_else(|| pair.map(|pair| pair.0).into());
                hrefs.push(details.half_edge_href(flow, hedge.into(), pair));
            }
            for href in hrefs {
                out.push_str(&format!(r#"<a href="{href}"></a>"#));
            }
        }
        out.push_str("</svg>");
        out
    }

    /// Record an ImPrEd (+ optional conformal annulus wrap) [`LayoutTrace`] for live
    /// client-side playback in HTML galleries and notebooks.
    pub fn record_layout_trace(&self, options: &TraceOptions) -> Result<LayoutTrace, String> {
        let mut graph = TypstGraph::from_spec(self.graph.clone())?;
        let node_count = self.nodes.len();
        let cut_edge_ids = overlays::cut_edge_gaps(self);

        let trace_nodes: Vec<TraceNode> = self
            .nodes
            .iter()
            .enumerate()
            .map(|(id, n)| TraceNode {
                id,
                link_id: link_id(&n.details, "node", id),
                radius: round3(n.radius),
                rectangular: n.rectangular,
                fill: n.fill.clone(),
                stroke: n.stroke.paint.clone(),
                stroke_width: round3(n.stroke.width),
            })
            .collect();
        let mut trace_edges: Vec<TraceEdge> = self
            .edges
            .iter()
            .enumerate()
            .map(|(id, e)| {
                let spec = &self.graph.edges[id];
                let source = spec.source.as_ref().map(|ep| ep.node);
                let sink = spec.sink.as_ref().map(|ep| ep.node);
                let external = source.is_some() != sink.is_some();
                let label = e
                    .details
                    .get("particle")
                    .and_then(Value::as_str)
                    .map(str::to_owned);
                let dash = match e.stroke.dash {
                    Dash::Solid => None,
                    Dash::Dashed(on, off) => Some(format!("{} {}", round3(on), round3(off))),
                    Dash::Dotted => Some(format!("{} 2", round3(e.stroke.width.max(0.8)))),
                };
                // Overlay gaps are already widened for their role; preserve any wider
                // cut reference so replay scales short inspected poles proportionally.
                let edge_gap = crate::overlays::effective_cut_gap(
                    e.split_gap,
                    e.stroke.dash != Dash::Solid,
                    None,
                );
                let (split_gap, split_gap_ref) = match cut_edge_ids.get(&id) {
                    Some(gap) if gap.width >= edge_gap => (
                        gap.width,
                        (gap.reference > gap.width).then(|| round3(gap.reference)),
                    ),
                    _ => (edge_gap, None),
                };
                TraceEdge {
                    id,
                    link_id: link_id(&e.details, "edge", id),
                    source,
                    sink,
                    stroke: e.stroke.paint.clone(),
                    stroke_width: round3(e.stroke.width),
                    dash,
                    round_cap: e.stroke.round_cap,
                    dashed: e.stroke.dash != Dash::Solid,
                    pattern: e.pattern.map(TracePattern::from),
                    flow: e.flow,
                    split_gap: round3(split_gap),
                    split_gap_ref,
                    cut: cut_edge_ids.contains_key(&id) || e.split_gap > 0.0,
                    external,
                    label,
                    // Assigned from the laid-out half-edge records below.
                    source_half_edge: None,
                    sink_half_edge: None,
                }
            })
            .collect();

        // Flat-strip seam rays style the live seam; without them an annulus overlay
        // (e.g. a scene built with `annulus: true`) supplies its own seam styling.
        let (seam_color, seam_width, seam_flag_scale, seam_show_flag) =
            match (&self.overlays.seam_cuts, &self.overlays.annulus) {
                (Some(seam), ann) => (
                    Some(seam.color.clone()),
                    Some(round3(seam.width)),
                    Some(round3(seam.flag_scale)),
                    // One live flag stands for both views, so either can hide it.
                    Some(seam.flags && ann.as_ref().is_none_or(|ann| ann.show_flag)),
                ),
                (None, Some(ann)) if ann.show_seam => (
                    Some(ann.seam_color.clone()),
                    Some(round3(ann.seam_width)),
                    Some(round3(ann.flag_scale)),
                    Some(ann.show_flag),
                ),
                _ => (None, None, None, None),
            };
        let mut trace_overlays = TraceOverlays {
            cuts: self
                .overlays
                .cuts
                .iter()
                .map(|c| TraceCut {
                    edges: c.edges.clone(),
                    color: c.color.clone(),
                    show_puncture: c.show_puncture,
                    flag: c.flag,
                    width: round3(c.width),
                    flag_scale: round3(c.flag_scale),
                    puncture_radius_pt: round3(c.puncture_radius_pt),
                })
                .collect(),
            seam_color,
            seam_width,
            seam_flag_scale,
            seam_show_flag,
            annulus_radii: None,
            seam_pairs: Vec::new(),
            seam_split_gap: None,
            annulus_transform: None,
        };

        let layout_opts = Value::Object(self.layout.clone());
        let algo = self
            .layout
            .get("layout-algo")
            .and_then(Value::as_str)
            .unwrap_or("impred");

        let mut raw_frames: Vec<TraceFrame> = Vec::new();
        let mut prev_nodes: Option<Vec<[f64; 2]>> = None;
        let mut impred_state: Option<Value> = None;
        let final_laid = if algo == "impred" {
            let run = ImpredRun::seeded_with_progress(
                graph,
                &layout_opts,
                options.progress_every.max(1),
                |iteration, layout| {
                    let nodes: Vec<[f64; 2]> = layout
                        .node_points
                        .iter()
                        .take(node_count)
                        .map(|&idx| round_pt(layout.positions[idx]))
                        .collect();
                    let routes: Vec<Vec<[f64; 2]>> = layout
                        .routes
                        .iter()
                        .map(|route| {
                            route
                                .iter()
                                .map(|&idx| round_pt(layout.positions[idx]))
                                .collect()
                        })
                        .collect();
                    let max_movement = prev_nodes.as_ref().map_or(0.0, |prev| {
                        prev.iter()
                            .zip(&nodes)
                            .map(|(a, b)| (b[0] - a[0]).hypot(b[1] - a[1]))
                            .fold(0.0, f64::max)
                    });
                    prev_nodes = Some(nodes.clone());
                    let phase = if iteration == 0 {
                        "EC-planar seed"
                    } else {
                        "ImPrEd"
                    }
                    .to_owned();
                    raw_frames.push(TraceFrame {
                        iteration,
                        phase,
                        max_movement: round3(max_movement),
                        nodes,
                        routes,
                    });
                    Ok(())
                },
            )?;
            // Sanitize 64-bit `usize::MAX` before serializing for 32-bit `wasm32` ImPrEd.
            let mut wasm_config = run.config;
            wasm_config.progress_every = None;
            impred_state = serde_json::to_value(serde_json::json!({
                "layout": &run.layout,
                "config": &wasm_config,
            }))
            .ok();
            Laid::new(&run)?
        } else {
            let laid = Laid::layered(&mut graph, &self.layout, self.layout_edges.as_ref())?;
            let nodes: Vec<[f64; 2]> = (0..node_count).map(|i| round_pt(laid.node(i))).collect();
            let routes: Vec<Vec<[f64; 2]>> = laid
                .carriers
                .iter()
                .map(|c| c.iter().copied().map(round_pt).collect())
                .collect();
            raw_frames.push(TraceFrame {
                iteration: 0,
                phase: algo.to_owned(),
                max_movement: 0.0,
                nodes,
                routes,
            });
            laid
        };
        for edge in &final_laid.edges {
            let (Some(trace_edge), Some(drawing)) =
                (trace_edges.get_mut(edge.edge), self.edges.get(edge.edge))
            else {
                continue;
            };
            [trace_edge.source_half_edge, trace_edge.sink_half_edge] =
                attached_half_edges(edge, &drawing.details);
        }

        // Evenly subsample ImPrEd frames if above max_frames, always keeping first & last.
        let mut frames = if raw_frames.len() > options.max_frames && options.max_frames >= 2 {
            let n = raw_frames.len();
            let k = options.max_frames;
            (0..k)
                .map(|i| {
                    let idx = (i * (n - 1)) / (k - 1);
                    raw_frames[idx].clone()
                })
                .collect()
        } else {
            raw_frames
        };

        // Optional pure-geometry Strip -> Conformal Annulus transform & morph phase.
        let has_dangling = final_laid
            .edges
            .iter()
            .any(|e| e.source.is_some() != e.sink.is_some());
        if options.include_annulus_morph && has_dangling {
            let ann = self.overlays.annulus.clone().unwrap_or_default();
            if let Ok((ann_laid, transform)) =
                overlays::transform_laid_to_annulus(&final_laid, &ann)
            {
                trace_overlays.annulus_radii = Some([
                    round3(transform.r_in),
                    round3(0.5 * (transform.r_in + transform.r_out)),
                    round3(transform.r_out),
                ]);
                // Detect dangling initial-state half-edge pairs whose tips coincide on the annulus seam.
                let mut ext_tips: Vec<(usize, [f64; 2])> = Vec::new();
                for (ei, edge) in trace_edges.iter().enumerate() {
                    if !edge.external {
                        continue;
                    }
                    if let Some(carrier) = ann_laid.carriers.get(ei) {
                        if let Some(&tip) = if edge.source.is_some() {
                            carrier.last()
                        } else {
                            carrier.first()
                        } {
                            ext_tips.push((ei, tip));
                        }
                    }
                }
                let mut paired = vec![false; trace_edges.len()];
                for a in 0..ext_tips.len() {
                    let (ea, pa) = ext_tips[a];
                    if paired[ea] {
                        continue;
                    }
                    let mut best: Option<(usize, f64)> = None;
                    for &(eb, pb) in &ext_tips[a + 1..] {
                        if paired[eb] {
                            continue;
                        }
                        let d = (pa[0] - pb[0]).hypot(pa[1] - pb[1]);
                        if d < 0.65 && best.is_none_or(|(_, bd)| d < bd) {
                            best = Some((eb, d));
                        }
                    }
                    if let Some((eb, _)) = best {
                        paired[ea] = true;
                        paired[eb] = true;
                        trace_overlays.seam_pairs.push([ea, eb]);
                    }
                }
                trace_overlays.seam_split_gap = Some(round3(ann.seam_split_gap.max(0.0)));
                trace_overlays.annulus_transform = Some(transform);
                if options.annulus_morph_frames > 0 {
                    type PolylinePair = (Vec<[f64; 2]>, Vec<[f64; 2]>);
                    let start_nodes: Vec<[f64; 2]> =
                        (0..node_count).map(|i| final_laid.node(i)).collect();
                    let end_nodes: Vec<[f64; 2]> =
                        (0..node_count).map(|i| ann_laid.node(i)).collect();
                    let resampled_pairs: Vec<PolylinePair> = final_laid
                        .carriers
                        .iter()
                        .zip(&ann_laid.carriers)
                        .map(|(a, b)| {
                            let samples = a.len().max(b.len()).clamp(8, 20);
                            (resample_polyline(a, samples), resample_polyline(b, samples))
                        })
                        .collect();
                    let base_iter = frames.last().map_or(0, |f| f.iteration);
                    let total = options.annulus_morph_frames;
                    for step in 1..=total {
                        let t = smoothstep(step as f64 / total as f64);
                        let nodes: Vec<[f64; 2]> = start_nodes
                            .iter()
                            .zip(&end_nodes)
                            .map(|(a, b)| {
                                round_pt([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t])
                            })
                            .collect();
                        let routes: Vec<Vec<[f64; 2]>> = resampled_pairs
                            .iter()
                            .map(|(a, b)| {
                                a.iter()
                                    .zip(b)
                                    .map(|(p, q)| {
                                        round_pt([
                                            p[0] + (q[0] - p[0]) * t,
                                            p[1] + (q[1] - p[1]) * t,
                                        ])
                                    })
                                    .collect()
                            })
                            .collect();
                        frames.push(TraceFrame {
                            iteration: base_iter + step,
                            phase: "Conformal wrap".to_owned(),
                            max_movement: round3(1.0 - t),
                            nodes,
                            routes,
                        });
                    }
                }
            }
        }

        Ok(LayoutTrace {
            nodes: trace_nodes,
            edges: trace_edges,
            overlays: trace_overlays,
            impred_state,
            frames,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use roxmltree::Document;
    use serde_json::{json, Map};

    use super::*;
    use crate::svg::{
        AnnulusOverlay, EdgeDrawing, NodeDrawing, SceneOverlays, SeamOverlay, Stroke, NODE_RADIUS,
    };
    use crate::{TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec, TypstNodeSpec};

    fn ink(width: f64) -> Stroke {
        Stroke {
            paint: "#3d2645".to_owned(),
            width,
            dash: Dash::Solid,
            round_cap: true,
        }
    }

    /// Two vertices joined by a propagator, each with one dangling leg.
    fn legged_bubble() -> Scene {
        let end = |node| {
            Some(TypstEndpointSpec {
                node,
                statement: None,
                id: None,
                data: None,
                port_label: None,
                compass: None,
                in_subgraph: false,
                route_points: Vec::new(),
            })
        };
        let edge = |id, source, sink| TypstEdgeSpec {
            name: None,
            source,
            sink,
            data: None,
            orientation: Some("default".to_owned()),
            flow: None,
            id: Some(id),
            pos: None,
            statements: BTreeMap::new(),
        };
        let node = |index: usize| TypstNodeSpec {
            name: Some(format!("v{index}")),
            index: Some(index),
            data: None,
            pos: None,
            statements: BTreeMap::new(),
        };
        let drawing = EdgeDrawing {
            stroke: ink(1.0),
            pattern: None,
            flow: Some(true),
            momentum: false,
            momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
            split_gap: 0.0,
            label: None,
            source_label: None,
            sink_label: None,
            details: Details::default(),
        };
        Scene {
            graph: TypstGraphSpec {
                name: Some("legged-bubble".to_owned()),
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: vec![node(0), node(1)],
                edges: vec![
                    edge(0, None, end(0)),
                    edge(1, end(0), end(1)),
                    edge(2, end(0), end(1)),
                    edge(3, end(1), None),
                ],
            },
            nodes: (0..2)
                .map(|_| NodeDrawing {
                    radius: NODE_RADIUS,
                    label_padding: None,
                    label: None,
                    rectangular: false,
                    fill: "none".into(),
                    literal_fill: false,
                    stroke: ink(1.45),
                    details: Details::default(),
                })
                .collect(),
            edges: vec![drawing; 4],
            preamble: String::new(),
            title: None,
            pages: Vec::new(),
            layout: Map::new(),
            layout_passes: Vec::new(),
            layout_edges: None,
            label_feedback: false,
            overlays: SceneOverlays::default(),
            svg_theme: None,
        }
    }

    /// Live views read the details of half-edges from the metadata, which links
    /// the present halves with IDs as the static drawing does.
    #[test]
    fn metadata_links_half_edges_with_their_own_details() {
        let mut scene = legged_bubble();
        for (edge, hedges) in scene.edges.iter_mut().zip([[9, 0], [1, 2], [3, 4], [5, 9]]) {
            let [source, sink] = hedges.map(Value::from);
            edge.details = [
                ("source-hedge", source),
                ("sink-hedge", sink),
                ("source-details", json!({"summary": "source"})),
                ("sink-details", json!({"summary": "sink"})),
            ]
            .into_iter()
            .collect();
        }
        let metadata = scene.metadata_svg();
        let document = Document::parse(&metadata).unwrap();
        let mut halves = Vec::new();
        for anchor in document.descendants().filter(|node| node.has_tag_name("a")) {
            let link = anchor.attribute("href").unwrap();
            assert!(!link.contains("-details"), "{link}");
            let (target, details) = link.split_once('?').unwrap();
            let details: Value = serde_json::from_str(details).unwrap();
            match target.strip_prefix("#linnet-halfedge-") {
                Some(id) => {
                    assert_eq!(details["summary"], details["flow"], "{link}");
                    halves.push(id.parse::<usize>().unwrap());
                }
                None => assert!(details.get("summary").is_none(), "{link}"),
            }
        }
        assert_eq!(halves, [0, 1, 2, 3, 4, 5]);
    }

    /// The details of every link in `svg` to a half-edge, by its ID.
    fn half_edge_links(svg: &str) -> BTreeMap<usize, Value> {
        let document = Document::parse(svg).unwrap();
        document
            .descendants()
            .filter_map(|node| node.attribute("href"))
            .filter_map(|link| link.strip_prefix("#linnet-halfedge-")?.split_once('?'))
            .map(|(id, details)| (id.parse().unwrap(), serde_json::from_str(details).unwrap()))
            .collect()
    }

    /// A scene that names its half-edges only in the graph, or not at all, keeps
    /// their links and details in live views, with the IDs of the static drawing.
    #[test]
    fn metadata_names_half_edges_without_explicit_details_by_their_graph_ids() {
        // Half-edges 0 and 5 are left to the endpoints without an ID.
        let named = [Some(4), None, Some(3), Some(1), Some(2), None];
        for (ids, detail, expected) in [
            ([None; 6], None, [0, 1, 2, 3, 4, 5]),
            (named, None, [4, 0, 3, 1, 2, 5]),
            // An ID in the details still wins over that of the endpoint.
            (named, Some(9), [4, 9, 3, 1, 2, 5]),
        ] {
            let mut scene = legged_bubble();
            for edge in &mut scene.edges {
                edge.details = [
                    ("source-details", json!({"summary": "source"})),
                    ("sink-details", json!({"summary": "sink"})),
                ]
                .into_iter()
                .collect();
            }
            if let Some(id) = detail {
                scene.edges[1].details.insert("source-hedge", id);
            }
            let ends = (scene.graph.edges.iter_mut())
                .flat_map(|edge| [&mut edge.source, &mut edge.sink])
                .flatten();
            for (end, id) in ends.zip(ids) {
                end.id = id;
            }
            let [leg, a, b, c, d, out] = expected;
            let links = half_edge_links(&scene.metadata_svg());
            for (hedge, edge, flow, node, pair) in [
                (leg, 0, "sink", 0, None),
                (a, 1, "source", 0, Some(b)),
                (b, 1, "sink", 1, Some(a)),
                (c, 2, "source", 0, Some(d)),
                (d, 2, "sink", 1, Some(c)),
                (out, 3, "source", 1, None),
            ] {
                let details = &links[&hedge];
                assert_eq!(details["edge"], edge, "h{hedge}: {details}");
                assert_eq!(details["half-edge"], hedge, "h{hedge}: {details}");
                assert_eq!(details["flow"], flow, "h{hedge}: {details}");
                assert_eq!(details["node"], node, "h{hedge}: {details}");
                assert_eq!(details["pair"], json!(pair), "h{hedge}: {details}");
                assert_eq!(details["summary"], flow, "h{hedge}: {details}");
            }
            assert_eq!(links.len(), 6);
            // The static drawing and the live trace name the same half-edges.
            let svg = scene.render(&scene.typeset(&[]).unwrap()).unwrap();
            assert_eq!(links, half_edge_links(&svg));
            let trace = scene.live_layout_trace(false).unwrap();
            let traced = (trace.edges.iter())
                .flat_map(|edge| [edge.source_half_edge, edge.sink_half_edge])
                .flatten();
            assert_eq!(traced.collect::<Vec<_>>(), expected);
        }
    }

    /// Edges supplied with permuted explicit IDs (`[1, 0]`) still match static
    /// rendering and live traces when completing implicit half-edge IDs.
    #[test]
    fn metadata_matches_static_half_edges_for_permuted_edge_ids() {
        let end = |node| {
            Some(TypstEndpointSpec {
                node,
                statement: None,
                id: None,
                data: None,
                port_label: None,
                compass: None,
                in_subgraph: false,
                route_points: Vec::new(),
            })
        };
        let node = |index: usize| TypstNodeSpec {
            name: Some(format!("v{index}")),
            index: Some(index),
            data: None,
            pos: None,
            statements: BTreeMap::new(),
        };
        let edge_drawing = |label: &str| EdgeDrawing {
            stroke: ink(1.0),
            pattern: None,
            flow: None,
            momentum: false,
            momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
            split_gap: 0.0,
            label: None,
            source_label: None,
            sink_label: None,
            details: [
                ("source-details", json!({"summary": format!("{label}-src")})),
                ("sink-details", json!({"summary": format!("{label}-snk")})),
            ]
            .into_iter()
            .collect(),
        };
        let scene = Scene {
            graph: TypstGraphSpec {
                name: None,
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: vec![node(0), node(1)],
                edges: vec![
                    TypstEdgeSpec {
                        name: None,
                        source: end(0),
                        sink: end(1),
                        data: None,
                        orientation: Some("default".to_owned()),
                        flow: None,
                        id: Some(1),
                        pos: None,
                        statements: BTreeMap::new(),
                    },
                    TypstEdgeSpec {
                        name: None,
                        source: end(1),
                        sink: end(0),
                        data: None,
                        orientation: Some("default".to_owned()),
                        flow: None,
                        id: Some(0),
                        pos: None,
                        statements: BTreeMap::new(),
                    },
                ],
            },
            nodes: (0..2)
                .map(|_| NodeDrawing {
                    radius: NODE_RADIUS,
                    label_padding: None,
                    label: None,
                    rectangular: false,
                    fill: "#3d2645".to_owned(),
                    literal_fill: false,
                    stroke: ink(0.4),
                    details: Details::default(),
                })
                .collect(),
            // Indexed by resolved edge ID: edge 0 ("e0"), edge 1 ("e1").
            edges: vec![edge_drawing("e0"), edge_drawing("e1")],
            preamble: String::new(),
            title: None,
            pages: Vec::new(),
            layout: Map::new(),
            layout_passes: Vec::new(),
            layout_edges: None,
            label_feedback: false,
            overlays: SceneOverlays::default(),
            svg_theme: None,
        };
        let links = half_edge_links(&scene.metadata_svg());
        let svg = scene.render(&scene.typeset(&[]).unwrap()).unwrap();
        assert_eq!(links, half_edge_links(&svg));
        assert_eq!(links[&2]["edge"], 0);
        assert_eq!(links[&2]["summary"], "e0-src");
        assert_eq!(links[&3]["edge"], 0);
        assert_eq!(links[&3]["summary"], "e0-snk");
        assert_eq!(links[&0]["edge"], 1);
        assert_eq!(links[&0]["summary"], "e1-src");
        assert_eq!(links[&1]["edge"], 1);
        assert_eq!(links[&1]["summary"], "e1-snk");
        let trace = scene.live_layout_trace(false).unwrap();
        assert_eq!(
            (
                trace.edges[0].source_half_edge,
                trace.edges[0].sink_half_edge
            ),
            (Some(2), Some(3))
        );
        assert_eq!(
            (
                trace.edges[1].source_half_edge,
                trace.edges[1].sink_half_edge
            ),
            (Some(0), Some(1))
        );
    }

    #[test]
    fn live_annulus_trace_takes_seam_styling_from_the_annulus_overlay() {
        let mut scene = legged_bubble();
        // As built by a scene with `annulus: true`: an annulus overlay without seam rays.
        scene.overlays.annulus = Some(AnnulusOverlay::default());
        assert!(scene.overlays.seam_cuts.is_none());

        let trace = scene.live_layout_trace(true).unwrap();
        let ann = AnnulusOverlay::default();
        assert_eq!(trace.overlays.seam_color, Some(ann.seam_color));
        assert_eq!(trace.overlays.seam_width, Some(round3(ann.seam_width)));
        assert_eq!(trace.overlays.seam_flag_scale, Some(round3(ann.flag_scale)));
        assert_eq!(trace.overlays.seam_split_gap, Some(0.4));

        assert_eq!(trace.overlays.seam_show_flag, Some(true));

        // Explicit zeros and a hidden flag are settings of their own, not defaults.
        let bare = AnnulusOverlay {
            show_flag: false,
            seam_width: 0.0,
            flag_scale: 0.0,
            ..AnnulusOverlay::default()
        };
        scene.overlays.annulus = Some(bare.clone());
        let trace = scene.live_layout_trace(true).unwrap();
        let overlays = serde_json::to_value(&trace.overlays).unwrap();
        assert_eq!(overlays["seam-width"], 0.0);
        assert_eq!(overlays["seam-flag-scale"], 0.0);
        assert_eq!(overlays["seam-show-flag"], false);

        // Either overlay can hide the one flag that stands for both live views.
        for (flags, annulus, shown) in [
            (true, None, true),
            (false, None, false),
            (false, Some(AnnulusOverlay::default()), false),
            (true, Some(bare), false),
        ] {
            let mut scene = legged_bubble();
            scene.overlays.seam_cuts = Some(SeamOverlay {
                flags,
                ..SeamOverlay::default()
            });
            scene.overlays.annulus = annulus;
            let trace = scene.live_layout_trace(true).unwrap();
            assert_eq!(trace.overlays.seam_show_flag, Some(shown));
        }

        // A hidden annulus seam leaves the live seam unstyled.
        scene.overlays.annulus = Some(AnnulusOverlay {
            show_seam: false,
            ..AnnulusOverlay::default()
        });
        let trace = scene.live_layout_trace(true).unwrap();
        assert!(trace.overlays.seam_color.is_none());
        assert!(trace.overlays.seam_show_flag.is_none());
    }
}
