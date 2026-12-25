//! Native SVG drawing of prepared graphs, the host-side counterpart of
//! `draw.typ`: native layout, Kurvst geometry, the shared annotation search
//! and SVG output. The host measures the MathML label pages a [`Scene`] lists.
//!
//! See [`Scene::typeset_mathml`] for the shared label/measurement contract.
mod config;
mod curves;
mod drawn;
mod energy;
pub mod html;
pub use config::Config;
pub use energy::{EnergyContour, EnergyLayerConfig, EnergyLayerMode, BAND_SLOTS};
pub use html::{HtmlCard, HtmlGallery, HtmlOptions, HtmlView, IMPRED_WASM_GZ};
mod interactive;
pub use interactive::{INTERACTIVE_SCRIPT, INTERACTIVE_STYLE};
mod labels;
mod marks;
mod output;
mod overlays;
/// The documentation playground's kernel, reached through `wasm_playground`.
#[cfg(any(test, all(target_arch = "wasm32", feature = "browser-playground")))]
pub(crate) mod playground;
pub mod trace;
pub use overlays::{
    AnnulusOverlay, BandFlow, CountertermOverlay, CutOverlay, ParallelBandOverlay, PoleCutOverlay,
    PoleRole, PunctureOverlay, RegionOverlay, RegionScope, SceneOverlays, SeamOverlay,
};
pub use trace::{
    LayoutTrace, TraceCut, TraceEdge, TraceFrame, TraceNode, TraceOptions, TraceOverlays,
    TracePattern,
};

use kurbo::{BezPath, PathEl, Point};
use linnet::half_edge::involution::{EdgeIndex, Flow};
use linnet::half_edge::layout::impred::{EdgeLabel, ImpredConfig};
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};
use roxmltree::Document;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};
use std::collections::VecDeque;
use std::slice;
use std::sync::{Arc, Mutex, OnceLock};

use crate::overlays::effective_cut_gap;
use crate::{ImpredRun, TypstDotEdge, TypstDotEndpoint, TypstDotNode, TypstGraph, TypstGraphSpec};
use curves::ACCURACY;
use drawn::{DrawnEdge, DrawnGraph};
use labels::{
    Anchor, Bounds, Placement, Stroke as CollisionStroke, HALF_EDGE_GAP, HALF_EDGE_POSITION,
};
pub use labels::{IndexSource, LabelError, LabelMetrics, LabelPage, LabelSource, Typeset};
pub use output::{Details, HALF_EDGE_INK};
use overlays::SplitCenters;

/// Drawing unit in points: Linnest's default 1.5em at 9pt text.
const UNIT: f64 = 13.5;
/// Vertex radius and edge trim, in drawing units.
const NODE_RADIUS: f64 = 0.16;
/// The side of the smallest hit box of a node, in points.
const MIN_TARGET: f64 = 16.0;
/// The half-width of the band a plain edge paints, which a pattern widens by
/// its amplitude, in drawing units: labels beside an edge clear it.
const PLAIN_BAND: f64 = 0.06;
/// The largest share of a paired edge's free length, between its trimmed
/// ends, that a split gap may open: each half keeps a stub of the rest.
const SPLIT_GAP_SHARE: f64 = 0.7;
/// The farthest arc fraction of a paired half from its vertex at which its
/// half-edge leader may anchor in an LTD scene. The explorer swaps in the cut
/// and pole split variants of each paired edge, whose gap leaves every half a
/// stub of at least `1 - SPLIT_GAP_SHARE` of its full length: the dot stays on
/// that stub, short of its end.
const SPLIT_HALF_EDGE_REACH: f64 = 1.0 - SPLIT_GAP_SHARE - 0.02;

/// A split gap opened on a paired edge, and the cut gap it is measured against.
///
/// Where an edge is too short for its `reference` (the cut gap it would open),
/// [`Self::fitted`] scales `width` by the factor that fits the reference, so a
/// cut and an inspected pole keep their proportion on short edges.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct SplitGap {
    width: f64,
    reference: f64,
}

impl SplitGap {
    /// A gap measured against itself, as a cut is.
    fn new(width: f64) -> Self {
        Self {
            width,
            reference: width,
        }
    }

    /// The width opened on an edge with `usable` visible length: at most
    /// [`SPLIT_GAP_SHARE`] of it, scaled down with an oversized reference.
    fn fitted(self, usable: f64) -> f64 {
        let largest = (SPLIT_GAP_SHARE * usable).max(0.0);
        let reference = self.reference.max(self.width);
        let scale = if reference > largest {
            largest / reference
        } else {
            1.0
        };
        (self.width * scale).clamp(0.0, largest)
    }
}

/// A prepared graph with its paint and label sources, drawn by [`Scene::render`].
/// See [`Self::typeset_mathml`] for a complete measured-label example.
#[derive(Serialize)]
pub struct Scene {
    /// Layout graph: sizes and pins as statements, in graph-spec form.
    pub graph: TypstGraphSpec,
    /// Drawing per node and edge, in spec order.
    pub nodes: Vec<NodeDrawing>,
    pub edges: Vec<EdgeDrawing>,
    /// Typst source preceding the label pages: imports, text style, definitions.
    pub preamble: String,
    /// Label source of the title row above the drawing.
    pub title: Option<LabelSource>,
    /// Label source of each page, in measurement order after the title.
    pub pages: Vec<LabelSource>,
    /// Layout options; `layout-algo` selects `dot` or `impred` (the default).
    pub layout: Map<String, Value>,
    /// Further passes, applied in order to the previous pass's geometry.
    pub layout_passes: Vec<Map<String, Value>>,
    /// Edges defining the layered hierarchy, in spec order. Other edges are
    /// routed around it without changing the ranks. `None` uses all edges.
    pub layout_edges: Option<Vec<usize>>,
    /// Refine the layout around drawn labels in short warm ImPrEd passes.
    pub label_feedback: bool,
    /// Declarative cuts, initial-state seams, punctures, counterterms, and annulus embedding.
    pub overlays: SceneOverlays,
    /// Restyles each SVG document [`Self::render`] returns, such as with a
    /// domain's light and dark palette; `None` keeps the drawing as painted.
    /// It never affects layout, so it is not part of the serialized scene.
    #[serde(skip)]
    pub svg_theme: Option<fn(String) -> String>,
}

#[derive(Clone, Serialize)]
pub struct NodeDrawing {
    /// Radius/minimum half-size in drawing units.
    pub radius: f64,
    /// Fit labels with this padding, or keep an explicit fixed radius.
    pub label_padding: Option<f64>,
    pub label: Option<usize>,
    pub rectangular: bool,
    pub fill: String,
    /// Keep `fill` as written in every theme, like an author's own color whose
    /// label ink was chosen to stand out from it. Other fills follow the viewer.
    pub literal_fill: bool,
    pub stroke: Stroke,
    /// Inspection fields after the node's incident edges.
    pub details: Details,
}

#[derive(Clone, Serialize)]
pub struct EdgeDrawing {
    pub stroke: Stroke,
    pub pattern: Option<Pattern>,
    /// Particle-flow arrowhead along (`true`) or against the edge orientation.
    pub flow: Option<bool>,
    /// Momentum arrow beside the edge, carrying the label.
    pub momentum: bool,
    /// Distance from the edge to its parallel momentum arrow, in drawing units.
    pub momentum_offset: f64,
    /// Optional Option A bare negative-space cut split gap in drawing units (`0.0` = unsplit).
    pub split_gap: f64,
    pub label: Option<usize>,
    /// Page of the source half-edge label, drawn beside the source half near
    /// its vertex, such as a half-edge ID or its tensor indices.
    pub source_label: Option<usize>,
    /// Page of the sink half-edge label, drawn beside the sink half near its vertex.
    pub sink_label: Option<usize>,
    /// Inspection fields after the edge's own identity. Its `source-details` and
    /// `sink-details` objects describe only that half-edge.
    pub details: Details,
}

impl EdgeDrawing {
    /// Default clearance used by the shared physics renderer (matching `physics-edge-style.typ`).
    pub const DEFAULT_MOMENTUM_OFFSET: f64 = crate::overlays::DEFAULT_MOMENTUM_OFFSET;

    /// Effective momentum-arrow offset including patterned-carrier amplitude clearance.
    #[must_use]
    pub fn effective_momentum_offset(&self) -> f64 {
        let extra = self.pattern.as_ref().map_or(0.0, Pattern::amplitude);
        self.momentum_offset + extra
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Stroke {
    /// SVG paint, `#rrggbb` or `#rrggbbaa`.
    pub paint: String,
    /// Width in points.
    pub width: f64,
    pub dash: Dash,
    pub round_cap: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Dash {
    Solid,
    /// Dash and gap lengths in points.
    Dashed(f64, f64),
    /// Typst's `"dotted"`: dots one stroke width long, 2pt apart.
    Dotted,
}

/// Line decorations in drawing units.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub enum Pattern {
    /// A coil fitted to the complete edge.
    Coil {
        amplitude: f64,
        wavelength: f64,
        longitudinal_scale: f64,
    },
    Wave {
        amplitude: f64,
        wavelength: f64,
    },
    Zigzag {
        amplitude: f64,
        wavelength: f64,
    },
}

impl Pattern {
    fn amplitude(&self) -> f64 {
        match *self {
            Self::Coil { amplitude, .. }
            | Self::Wave { amplitude, .. }
            | Self::Zigzag { amplitude, .. } => amplitude.abs(),
        }
    }
}

/// Warm label feedback: passes, cooling start and steps of each pass.
const FEEDBACK_PASSES: usize = 3;
const FEEDBACK_WARM: f64 = 0.8;
const FEEDBACK_STEPS: usize = 100;

impl Scene {
    /// The optional vector-export document, with measured title first.
    ///
    /// See [`Self::typeset_mathml`] for constructing a scene, and [`Self::typeset`]
    /// for importing the pages produced by an external Typst compiler.
    ///
    /// # Errors
    /// Returns [`LabelError::MissingTypstSource`] if any label has only MathML.
    pub fn label_document(&self) -> Result<String, LabelError> {
        let pages: Vec<String> = self
            .title
            .iter()
            .chain(&self.pages)
            .enumerate()
            .map(|(page, source)| {
                source
                    .typst
                    .as_deref()
                    .map(LabelPage::measured)
                    .ok_or(LabelError::MissingTypstSource { page })
            })
            .collect::<Result<_, _>>()?;
        Ok(format!(
            "#set page(width: auto, height: auto, margin: 0pt, fill: none)\n{}\n{}",
            self.preamble,
            pages.join("\n#pagebreak()\n")
        ))
    }

    /// Import host-measured MathML boxes, title first, in points.
    ///
    /// # Errors
    /// Returns [`LabelError`] when the number of measurements is wrong, a
    /// rectangle is invalid, or a label is malformed MathML or contains foreign
    /// elements. MathML does not need a Typst source.
    ///
    /// ```
    /// use linnest::svg::{LabelMetrics, LabelSource, Scene};
    /// use serde_json;
    /// use std::error::Error;
    /// let scene = Scene {
    ///     graph: serde_json::from_str(r#"{"nodes":[],"edges":[]}"#)?,
    ///     nodes: Vec::new(), edges: Vec::new(), preamble: String::new(),
    ///     title: Some(LabelSource::text("Measured title")), pages: Vec::new(),
    ///     layout: Default::default(), layout_passes: Vec::new(),
    ///     layout_edges: None, label_feedback: false, overlays: Default::default(),
    ///     svg_theme: None,
    /// };
    /// // Supply the actual browser's measurements, in title/label order.
    /// let metrics = LabelMetrics { width: 65.0, height: 9.0, baseline: 7.0 };
    /// let labels = scene.typeset_mathml(&[metrics])?;
    /// assert_eq!(labels.title.as_ref().map(|title| title.metrics), Some(metrics));
    /// assert!(scene.label_document()?.contains("Measured title"));
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    pub fn typeset_mathml(&self, metrics: &[LabelMetrics]) -> Result<Typeset, LabelError> {
        let expected = self.pages.len() + usize::from(self.title.is_some());
        if metrics.len() != expected {
            return Err(LabelError::MeasurementCount {
                expected,
                actual: metrics.len(),
            });
        }
        let mut pages = self
            .title
            .iter()
            .chain(&self.pages)
            .zip(metrics)
            .map(|(source, metrics)| source.typeset_mathml(*metrics));
        let title = if self.title.is_some() {
            Some(pages.next().ok_or(LabelError::MissingTitle)??)
        } else {
            None
        };
        Ok(Typeset {
            title,
            pages: pages.collect::<Result<_, _>>()?,
            defs: String::new(),
        })
    }

    /// Read the SVG pages compiled from [`Scene::label_document`].
    ///
    /// See [`Typeset::read`] for an example of the measured SVG page protocol.
    ///
    /// # Errors
    /// Returns [`LabelError`] for malformed or unmeasured SVG pages, a missing
    /// title, or a page count that differs from this scene's labels.
    pub fn typeset(&self, svgs: &[String]) -> Result<Typeset, LabelError> {
        let typeset = Typeset::read(svgs, self.title.is_some())?;
        if typeset.pages.len() != self.pages.len() {
            return Err(LabelError::PageCount {
                expected: self.pages.len(),
                actual: typeset.pages.len(),
            });
        }
        Ok(typeset)
    }

    /// Lay out and draw the scene with its typeset pages; one SVG document,
    /// restyled by [`Self::svg_theme`] when set.
    pub fn render(&self, typeset: &Typeset) -> Result<String, String> {
        let svg = self.render_cached(typeset)?;
        Ok(match self.svg_theme {
            Some(theme) => theme(svg),
            None => svg,
        })
    }

    /// The drawing of [`Self::render`] before its theme, cached by scene and pages.
    fn render_cached(&self, typeset: &Typeset) -> Result<String, String> {
        type RenderCache = Mutex<VecDeque<(Vec<u8>, String)>>;
        const RENDER_CACHE_CAP: usize = 64;
        static RENDER_CACHE: OnceLock<RenderCache> = OnceLock::new();
        let cache_key = serde_json::to_vec(&(self, typeset)).ok();
        if let Some(ref key) = cache_key {
            if let Ok(mut cache) = RENDER_CACHE
                .get_or_init(|| Mutex::new(VecDeque::new()))
                .lock()
            {
                if let Some(pos) = cache.iter().position(|(k, _)| k == key) {
                    if let Some(entry) = cache.remove(pos) {
                        let hit = entry.1.clone();
                        cache.push_back(entry);
                        return Ok(hit);
                    }
                }
            }
        }
        let svg = self.render_uncached(typeset)?;
        if let Some(key) = cache_key {
            if let Ok(mut cache) = RENDER_CACHE
                .get_or_init(|| Mutex::new(VecDeque::new()))
                .lock()
            {
                if cache.len() >= RENDER_CACHE_CAP {
                    cache.pop_front();
                }
                cache.push_back((key, svg.clone()));
            }
        }
        Ok(svg)
    }

    fn render_uncached(&self, typeset: &Typeset) -> Result<String, String> {
        let mut spec = self.graph.clone();
        for (node, drawing) in spec.nodes.iter_mut().zip(&self.nodes) {
            let (w, h) = drawing.size(typeset);
            node.statements
                .insert("layout-width".into(), (2.0 * w).to_string());
            node.statements
                .insert("layout-height".into(), (2.0 * h).to_string());
        }
        let mut graph = TypstGraph::from_spec(spec)?;
        let mut run: Option<ImpredRun> = None;
        let mut laid = None;
        for options in std::iter::once(&self.layout).chain(&self.layout_passes) {
            match options
                .get("layout-algo")
                .and_then(Value::as_str)
                .unwrap_or("impred")
            {
                "impred" => {
                    let options = Value::Object(options.clone());
                    if let Some(run) = &mut run {
                        run.refine(&options)?;
                    } else {
                        run = Some(ImpredRun::seeded(graph, &options)?);
                    }
                    let current = run.as_ref().unwrap();
                    graph = current
                        .session
                        .apply_impred_layout(&current.layout)
                        .map_err(|error| error.to_string())?;
                    laid = Some(Laid::new(current)?);
                }
                "dot" | "force" | "anneal" | "basin-hopping" | "stochastic-fire" | "tree"
                | "stable-layered" | "railroad" => {
                    laid = Some(Laid::layered(
                        &mut graph,
                        options,
                        self.layout_edges.as_ref(),
                    )?);
                    run = None;
                }
                algo => return Err(format!("unsupported SVG layout algorithm {algo:?}")),
            }
        }
        let Some(mut run) = run else {
            let laid = laid.ok_or("a layout pass lays the scene out")?;
            return Drawing::new(self, typeset, laid)?.svg(self, typeset);
        };
        let drawing = Drawing::new(self, typeset, Laid::new(&run)?)?;
        if !self.label_feedback {
            return drawing.svg(self, typeset);
        }
        // Keep the least-overlapping drawing; later passes may not improve it.
        // A rejected pass still supplies the next pass's pinned labels.
        let mut best = drawing;
        let mut rejected = None;
        for _ in 0..FEEDBACK_PASSES {
            let drawing = rejected.as_ref().unwrap_or(&best);
            if drawing.overlaps.0 == 0 {
                break;
            }
            // Pin each drawn movable internal label beside its carrier and let a
            // short warm pass make room around it.
            run.layout.labels = drawing.pinned_labels(&run);
            run.layout.solve(ImpredConfig {
                labels: true,
                warm_start: FEEDBACK_WARM,
                steps: FEEDBACK_STEPS,
                ..run.config
            })?;
            let drawing = Drawing::new(self, typeset, Laid::new(&run)?)?;
            if drawing.score() < best.score() {
                best = drawing;
                rejected = None;
            } else {
                rejected = Some(drawing);
            }
        }
        // Only the chosen pass builds the explorer's geometry bank.
        best.svg(self, typeset)
    }
}

/// The laid-out graph: node positions, edge records and complete carriers.
#[derive(Clone)]
struct Laid {
    nodes: Vec<TypstDotNode>,
    edges: Vec<TypstDotEdge>,
    carriers: Vec<Vec<[f64; 2]>>,
}

impl Laid {
    fn layered(
        graph: &mut TypstGraph,
        options: &Map<String, Value>,
        edges: Option<&Vec<usize>>,
    ) -> Result<Self, String> {
        graph.layout_config = serde_json::from_value(Value::Object(options.clone()))
            .map_err(|error| format!("invalid layered layout options: {error}"))?;
        let selected = edges
            .map(|edges| {
                let mut selected = graph.empty_subgraph::<SuBitGraph>();
                for &edge in edges {
                    if edge >= graph.n_edges() {
                        return Err("layout edge is outside the scene graph".to_owned());
                    }
                    selected.add(graph.graph[&EdgeIndex(edge)].1);
                }
                Ok(selected)
            })
            .transpose()?;
        graph.layout_with_subgraph(selected.as_ref())?;
        let nodes = graph.node_records()?;
        let edges = graph.edge_records()?;
        let point = |p: &crate::TypstPoint| [p.x, p.y];
        let carriers = edges
            .iter()
            .map(|edge| {
                let mut route = Vec::new();
                if let Some(source) = &edge.source {
                    route.push(point(nodes[source.node].pos.as_ref().unwrap()));
                    route.extend(source.route_points.iter().map(point));
                }
                route.push(point(edge.pos.as_ref().unwrap()));
                if let Some(sink) = &edge.sink {
                    route.extend(sink.route_points.iter().rev().map(point));
                    route.push(point(nodes[sink.node].pos.as_ref().unwrap()));
                }
                route
            })
            .collect();
        Ok(Self {
            nodes,
            edges,
            carriers,
        })
    }

    fn new(run: &ImpredRun) -> Result<Self, String> {
        let graph = run
            .session
            .apply_impred_layout(&run.layout)
            .map_err(|error| error.to_string())?;
        Ok(Self {
            nodes: graph.node_records()?,
            edges: graph.edge_records()?,
            carriers: run
                .layout
                .routes
                .iter()
                .map(|route| {
                    route
                        .iter()
                        .map(|&point| run.layout.positions[point])
                        .collect()
                })
                .collect(),
        })
    }

    fn node(&self, index: usize) -> [f64; 2] {
        self.nodes[index]
            .pos
            .as_ref()
            .map_or([0.0; 2], |pos| [pos.x, pos.y])
    }
}

/// Painted elements in drawing order.
enum Element {
    /// Invisible structural paths for overlays, independent of particle decoration.
    Carrier {
        path: BezPath,
        href: Arc<str>,
    },
    Path {
        path: BezPath,
        stroke: Stroke,
    },
    /// Momentum decorations retain their physical edge identity for overlays.
    Momentum {
        href: String,
        path: BezPath,
    },
    Triangle([Point; 3]),
    Polygon {
        points: Vec<Point>,
        fill: String,
        stroke: Option<Stroke>,
    },
    Circle {
        at: [f64; 2],
        radius: f64,
        fill: String,
        stroke: Option<Stroke>,
    },
    Label {
        page: usize,
        bounds: Bounds,
        href: Option<String>,
        /// The half whose endpoint label this is; `None` for edge and node labels.
        half_edge: Option<Flow>,
    },
    /// What ties a half-edge label to its `half_edge`: a dot at `anchor` on the
    /// half and, unless the label box nearly reaches it, a hairline toward the
    /// box ending at `end`, just outside it. Never a collision stroke.
    HalfEdgeLeader {
        anchor: [f64; 2],
        end: Option<[f64; 2]>,
        half_edge: Flow,
    },
    Node {
        id: usize,
        at: [f64; 2],
        size: (f64, f64),
        rectangular: bool,
        fill: String,
        literal_fill: bool,
        stroke: Stroke,
    },
    /// The curve, flag and puncture of one declarative cut, which viewers replace
    /// together. `edges` are the sorted anchor ids of the edges it crosses.
    Cut {
        edges: Vec<usize>,
        marks: Vec<Element>,
    },
    /// A translucent region outline, painted behind the graph.
    Region {
        path: BezPath,
        fill: String,
        fill_opacity: f64,
        stroke: Option<Stroke>,
        attributes: Vec<(&'static str, String)>,
        hidden: bool,
    },
    /// Marks that viewers address together through `attributes`.
    Group {
        attributes: Vec<(&'static str, String)>,
        marks: Vec<Element>,
    },
    /// Short text centered at a point; `size` in points.
    Badge {
        at: [f64; 2],
        text: String,
        size: f64,
        fill: String,
    },
    /// Hidden explorer geometry, unpainted. Only its bounded paths size the canvas.
    Bank {
        mode: &'static str,
        entries: Vec<BankEntry>,
    },
}

impl Element {
    /// The marks to paint for this element: those of a cut or group, else itself.
    fn parts(&self) -> &[Self] {
        match self {
            Self::Cut { marks, .. } | Self::Group { marks, .. } => marks,
            element => slice::from_ref(element),
        }
    }
}

/// One record of a hidden geometry bank, in drawing units.
enum BankEntry {
    Path {
        attributes: Vec<(&'static str, String)>,
        path: BezPath,
        /// Whether the canvas grows to contain the path. Outlines may reach
        /// past the painted graph, while half-edges and bands stay within it.
        bounded: bool,
    },
    /// A position and direction, with further named frames written as
    /// `data-{name}-x`, `-y` and `-angle`.
    Frame {
        attributes: Vec<(&'static str, String)>,
        frame: curves::Frame,
        named: Vec<(&'static str, curves::Frame)>,
    },
}

/// A transparent hover/selection target (continuous stroke path for edges/half-edges,
/// box for vertices and degenerate single-point regions).
enum Target {
    /// A box centered at `at`; `size` is its width and height in points.
    Box {
        at: [f64; 2],
        size: [f64; 2],
        href: Arc<str>,
    },
    Path {
        points: Vec<[f64; 2]>,
        width: f64,
        href: Arc<str>,
    },
}

/// The momentum arrow paint: 1pt round ink.
fn arrow_stroke() -> Stroke {
    Stroke {
        paint: output::INK.to_owned(),
        width: 1.0,
        dash: Dash::Solid,
        round_cap: true,
    }
}

struct Drawing {
    layers: Vec<Element>,
    targets: Vec<Target>,
    placements: Vec<Placement>,
    chosen: Vec<Bounds>,
    /// Overlapping labels, line hits, label pairs.
    overlaps: (usize, usize, usize),
    /// The painted layout (embedded in its annulus, if any) and edges, from
    /// which [`Self::svg`] builds the energy geometry bank.
    laid: Laid,
    edges: Vec<DrawnEdge>,
}

impl Drawing {
    /// Serialize only the selected feedback pass, preserving painting order.
    /// Its energy geometry bank is built here, once, and painted last.
    fn svg(&self, scene: &Scene, typeset: &Typeset) -> Result<String, String> {
        let bank = match &scene.overlays.energy_layers {
            Some(config) => {
                let drawn = DrawnGraph {
                    scene,
                    typeset,
                    laid: &self.laid,
                    edges: &self.edges,
                };
                Some(energy::bank(&drawn, config)?)
            }
            None => None,
        };
        Ok(output::svg(
            typeset,
            &self.layers,
            bank.as_ref(),
            &self.targets,
        ))
    }

    /// Overlapping labels first, then label pairs, then line hits.
    fn score(&self) -> (usize, usize, usize) {
        (self.overlaps.0, self.overlaps.2, self.overlaps.1)
    }

    /// Each drawn movable internal label as a box pinned beside its carrier.
    fn pinned_labels(&self, run: &ImpredRun) -> Vec<Option<EdgeLabel>> {
        let mut labels = vec![None; run.layout.routes.len()];
        for (placement, chosen) in self.placements.iter().zip(&self.chosen) {
            // Half-edge labels follow their edge without constraining layout.
            if placement.half_edge.is_none()
                && placement.candidates.len() > 1
                && run.layout.external[placement.edge].is_none()
            {
                labels[placement.edge] = Some(EdgeLabel {
                    extents: [
                        (chosen.right - chosen.left) / 2.0,
                        (chosen.top - chosen.bottom) / 2.0,
                    ],
                    center: Some([
                        (chosen.left + chosen.right) / 2.0,
                        (chosen.bottom + chosen.top) / 2.0,
                    ]),
                    pinned: true,
                    pin: None,
                });
            }
        }
        labels
    }

    fn new(scene: &Scene, typeset: &Typeset, laid: Laid) -> Result<Self, String> {
        let mut layers = Vec::new();
        let mut targets = Vec::new();
        let mut strokes = Vec::new();
        let mut placements = Vec::new();
        let mut fixed_arrows = Vec::new();
        // Fixed momentum arrows, painted with the movable ones over the leaders.
        let mut fixed_momenta = Vec::new();
        let mut region_hrefs = Vec::new();
        // LTD explorers swap in split variants of each paired edge.
        let split_variants = (scene.overlays.energy_layers.as_ref())
            .is_some_and(|config| config.mode == EnergyLayerMode::Ltd);

        // Optional strip-to-annulus embedding before painting and label placement.
        let transformed = match &scene.overlays.annulus {
            Some(ann) => {
                let (ann_laid, tr) = overlays::transform_laid_to_annulus(&laid, ann)?;
                overlays::emit_annulus_grid(&tr, ann, &mut layers);
                Some((ann_laid, tr))
            }
            None => None,
        };
        let (active_laid, annulus_tr) = match &transformed {
            Some((ann_laid, tr)) => (ann_laid, Some(tr)),
            None => (&laid, None),
        };
        let cut_gaps = overlays::cut_edge_gaps(scene);
        let seam_gap = scene
            .overlays
            .annulus
            .as_ref()
            .map_or(0.0, |ann| ann.seam_split_gap);
        // Regions are painted behind every edge, once their carriers are drawn.
        let regions_at = layers.len();
        let mut drawn_edges = Vec::with_capacity(active_laid.edges.len());
        // Outlines may cross a leg's tip or run along an arrow: its label may
        // then step further out.
        let crowded = !scene.overlays.regions.is_empty()
            || scene
                .overlays
                .energy_layers
                .as_ref()
                .is_some_and(|config| !config.contours.is_empty());
        let (endpoint_tiers, momentum_tiers): (&[(f64, f64)], _) = if crowded {
            (
                labels::CROWDED_ENDPOINT_TIERS,
                labels::CROWDED_MOMENTUM_TIERS,
            )
        } else {
            (&[(0.0, 0.0)], labels::MOMENTUM_TIERS)
        };

        let records = active_laid.edges.iter().zip(&active_laid.carriers);
        for (record, (edge, carrier)) in records.enumerate() {
            let drawing = scene
                .edges
                .get(edge.edge)
                .ok_or("scene edges do not match the layout graph")?;
            let hrefs = output::edge_hrefs(edge, &drawing.details);
            let anchor = edge.pos.as_ref().map_or([0.0; 2], |p| [p.x, p.y]);
            let paired = edge.source.is_some() && edge.sink.is_some();
            let dashed = drawing.stroke.dash != Dash::Solid;
            // Pole and cut overlay gaps are already widened for their role.
            let effective_gap = if drawing.split_gap > 0.0 {
                SplitGap::new(effective_cut_gap(drawing.split_gap, dashed, None))
            } else if let Some(&gap) = cut_gaps.get(&edge.edge) {
                gap
            } else if !paired && seam_gap > 0.0 {
                SplitGap::new(effective_cut_gap(seam_gap, dashed, None))
            } else {
                SplitGap::default()
            };
            let (visible, parts) = Self::edge_paths(
                scene,
                typeset,
                active_laid,
                edge,
                carrier,
                anchor,
                effective_gap,
            )?;
            let part_refs: Vec<&BezPath> = parts.iter().collect();
            for (region, points) in curves::region_samples(&part_refs, UNIT)? {
                if points.len() >= 2 {
                    targets.push(Target::Path {
                        points,
                        width: 12.0,
                        href: hrefs.regions[region].clone(),
                    });
                } else if let Some(&at) = points.first() {
                    targets.push(Target::Box {
                        at,
                        size: [12.0; 2],
                        href: hrefs.regions[region].clone(),
                    });
                }
            }
            Self::paint_edge(
                drawing,
                &visible,
                &parts,
                effective_gap.width,
                &mut layers,
                &mut strokes,
            )?;
            for (index, path) in parts.iter().enumerate() {
                layers.push(Element::Carrier {
                    path: path.clone(),
                    href: hrefs.regions[if index == 0 { 0 } else { 3 }].clone(),
                });
            }
            drawn_edges.push(DrawnEdge { record, parts });

            // The bend relative to the chord sets the preferred momentum side.
            let side = match (&edge.source, &edge.sink) {
                (Some(source), Some(sink)) => {
                    let (a, b) = (active_laid.node(source.node), active_laid.node(sink.node));
                    let cross =
                        (b[0] - a[0]) * (anchor[1] - a[1]) - (b[1] - a[1]) * (anchor[0] - a[0]);
                    if cross.abs() > 1e-9 && cross < 0.0 {
                        -1.0
                    } else {
                        1.0
                    }
                }
                _ => 1.0,
            };
            // Half-edge labels ride their own half near its vertex, as in
            // draw.typ, preferring the side away from a momentum arrow.
            let parts = &drawn_edges[drawn_edges.len() - 1].parts;
            let band = PLAIN_BAND + drawing.pattern.as_ref().map_or(0.0, Pattern::amplitude);
            let reach = if paired && split_variants {
                SPLIT_HALF_EDGE_REACH
            } else {
                1.0
            };
            let halves = [
                (
                    drawing.source_label,
                    edge.source.as_ref().zip(parts.first()),
                    Flow::Source,
                ),
                (
                    drawing.sink_label,
                    edge.sink.as_ref().zip(parts.last()),
                    Flow::Sink,
                ),
            ];
            for (page, half, flow) in halves {
                let (Some(page), Some((end, path))) = (page, half) else {
                    continue;
                };
                // A vertex can trim its half away entirely. The label then
                // follows the untrimmed chord between the vertex and the edge
                // anchor, in the half's own direction, instead of the origin.
                let chord;
                let path = if curves::length(path) > ACCURACY {
                    path
                } else {
                    let point = |[x, y]: [f64; 2]| Point::new(x, y);
                    let (vertex, anchor) = (point(active_laid.node(end.node)), point(anchor));
                    let (from, to) = match flow {
                        Flow::Source => (vertex, anchor),
                        Flow::Sink => (anchor, vertex),
                    };
                    chord = BezPath::from_vec(vec![PathEl::MoveTo(from), PathEl::LineTo(to)]);
                    &chord
                };
                // Both halves of a self-loop meet at its vertex: the source half
                // leaves it and the sink half returns to it, so their labels sit
                // on opposite legs and, by default, opposite sides of the loop.
                let (fraction, default_side, region) = match flow {
                    Flow::Source => (HALF_EDGE_POSITION, 1.0, 0),
                    Flow::Sink => (1.0 - HALF_EDGE_POSITION, -1.0, 3),
                };
                let preferred_side = if drawing.momentum {
                    -side
                } else {
                    default_side
                };
                placements.push(Placement {
                    edge: edge.edge,
                    page,
                    candidates: labels::half_edge_candidates(
                        path,
                        flow,
                        typeset.pages[page].metrics,
                        fraction,
                        labels::half_edge_window(flow, fraction, reach),
                        preferred_side,
                        band + HALF_EDGE_GAP,
                    )?,
                    href: hrefs.regions[region].to_string(),
                    arrow_carriers: None,
                    half_edge: Some(flow),
                });
            }
            let label = drawing
                .label
                .map(|page| (page, typeset.pages[page].metrics));
            let arrow_offset = drawing.effective_momentum_offset();
            if drawing.momentum && !(paired && label.is_some()) {
                // External arrows are fixed decorations, as are internal ones
                // without a label to carry them.
                let arrow = curves::layer(
                    &visible,
                    arrow_offset * side,
                    Some(labels::ARROW_WINDOW),
                    0.0,
                )?;
                fixed_arrows.extend(labels::arrow_footprint(&arrow));
                fixed_momenta.push(Element::Momentum {
                    href: hrefs.label.clone(),
                    path: arrow,
                });
            }
            let Some((page, metrics)) = label else {
                continue;
            };
            let placement = |candidates, arrow_carriers| Placement {
                edge: edge.edge,
                page,
                candidates,
                href: hrefs.label.clone(),
                arrow_carriers,
                half_edge: None,
            };
            match (&edge.source, &edge.sink) {
                (Some(_), Some(_)) if drawing.momentum => {
                    let (candidates, carriers) = labels::momentum_candidates(
                        &visible,
                        metrics,
                        side,
                        arrow_offset,
                        momentum_tiers,
                    )?;
                    placements.push(placement(candidates, Some(carriers)));
                    region_hrefs.push((edge.edge, hrefs.regions.clone()));
                }
                // Legs glued across an annulus seam have no free tip to label.
                (source, sink) if source.is_some() && sink.is_some() || annulus_tr.is_some() => {
                    // Clear the painted band and at least the label gap.
                    let band =
                        PLAIN_BAND + drawing.pattern.as_ref().map_or(0.0, Pattern::amplitude);
                    let candidates = labels::carrier_candidates(&visible, metrics, band.max(0.15))?;
                    placements.push(placement(candidates, None));
                }
                (source, sink) => {
                    let owner = source
                        .as_ref()
                        .or(sink.as_ref())
                        .ok_or("edge without endpoints")?;
                    let node = active_laid.node(owner.node);
                    let segments = curves::cubics(&visible);
                    let (dx, dy) = (anchor[0] - node[0], anchor[1] - node[1]);
                    let mut direction = match (source.is_some(), segments.first(), segments.last())
                    {
                        (true, _, Some(last)) => curves::cubic_tangent(last, 1.0),
                        (false, Some(first), _) => curves::cubic_tangent(first, 0.0).map(|v| -v),
                        _ => [dx, dy],
                    };
                    if direction[0].hypot(direction[1]) <= 1e-9 {
                        direction = [dx, dy];
                    }
                    if direction[0].hypot(direction[1]) <= 1e-9 {
                        direction = [1.0, 0.0];
                    }
                    let label_pos = edge
                        .label_pos
                        .as_ref()
                        .or(edge.pos.as_ref())
                        .map_or(anchor, |p| [p.x, p.y]);
                    let candidates = labels::endpoint_candidates(
                        label_pos,
                        direction,
                        Anchor::outward(dx, dy),
                        metrics,
                        endpoint_tiers,
                    )?;
                    placements.push(placement(candidates, None));
                }
            }
        }
        let split_centers: SplitCenters = (drawn_edges.iter())
            .map(|drawn| (active_laid.edges[drawn.record].edge, drawn))
            .filter(|(edge, _)| cut_gaps.contains_key(edge))
            .filter_map(|(edge, drawn)| Some((edge, overlays::split_center(&drawn.parts)?)))
            .collect();
        let drawn = DrawnGraph {
            scene,
            typeset,
            laid: active_laid,
            edges: &drawn_edges,
        };
        let regions = overlays::region_elements(&drawn);
        strokes.extend(overlays::region_strokes(&regions));
        layers.splice(regions_at..regions_at, regions);
        let overlays::CollectedOverlays {
            elements: edge_marks,
            obstacles: edge_mark_obstacles,
            strokes: edge_mark_strokes,
        } = overlays::edge_marks(&drawn)?;
        if !edge_marks.is_empty() {
            // Particle-flow arrowheads stay on top of the bands and pole marks.
            let (arrowheads, painted): (Vec<_>, Vec<_>) = layers
                .drain(..)
                .partition(|element| matches!(element, Element::Triangle(_)));
            layers = painted;
            layers.extend(edge_marks);
            layers.extend(arrowheads);
        }
        strokes.extend(edge_mark_strokes);
        // What the explorer paints from its bank: the outer perimeter of its
        // energy outlines and its pole marks.
        let energy::LabelGuards {
            strokes: energy_strokes,
            obstacles: energy_obstacles,
        } = scene.overlays.energy_layers.as_ref().map_or_else(
            || Ok(energy::LabelGuards::default()),
            |config| energy::label_guards(&drawn, config),
        )?;
        strokes.extend(energy_strokes);

        let mut obstacles: Vec<Bounds> = active_laid
            .nodes
            .iter()
            .map(|node| {
                let [x, y] = active_laid.node(node.node);
                let size = |key: &str| {
                    node.statements
                        .get(key)
                        .and_then(|value| value.parse::<f64>().ok())
                        .unwrap_or(2.0 * NODE_RADIUS)
                };
                let (w, h) = (size("layout-width") / 2.0, size("layout-height") / 2.0);
                Bounds {
                    left: x - w,
                    right: x + w,
                    bottom: y - h,
                    top: y + h,
                }
            })
            .collect();
        let overlays::CollectedOverlays {
            elements: overlay_elements,
            obstacles: overlay_obstacles,
            strokes: overlay_strokes,
        } = overlays::collect_overlays(scene, active_laid, &split_centers, annulus_tr)?;
        obstacles.extend(overlay_obstacles);
        obstacles.extend(edge_mark_obstacles);
        obstacles.extend(energy_obstacles);
        strokes.extend(overlay_strokes);
        let searched = labels::search(&placements, &obstacles, &strokes, &fixed_arrows)?;
        let mut chosen = Vec::new();
        // Half-edge leaders sit on the painted edges, below momentum arrows
        // (fixed ones included), labels and vertices.
        let leaders_at = layers.len();
        let mut leaders = Vec::new();
        for (placement, &choice) in placements.iter().zip(&searched.choices) {
            let candidate = &placement.candidates[choice];
            if let (Some(half_edge), Some(anchor)) = (placement.half_edge, candidate.anchor) {
                leaders.push(Element::HalfEdgeLeader {
                    anchor,
                    end: candidate.bounds.leader_end(anchor),
                    half_edge,
                });
            }
            if let Some(carriers) = &placement.arrow_carriers {
                let arrow = curves::layer(
                    &carriers[candidate.path_index],
                    0.0,
                    Some(labels::ARROW_WINDOW),
                    candidate.path_shift,
                )?;
                let regions = &region_hrefs
                    .iter()
                    .find(|(edge, _)| *edge == placement.edge)
                    .ok_or("momentum arrow without hrefs")?
                    .1;
                for (region, points) in curves::region_samples(&[&arrow], UNIT)? {
                    if points.len() >= 2 {
                        targets.push(Target::Path {
                            points,
                            width: 10.0,
                            href: regions[region].clone(),
                        });
                    } else if let Some(&at) = points.first() {
                        targets.push(Target::Box {
                            at,
                            size: [10.0; 2],
                            href: regions[region].clone(),
                        });
                    }
                }
                layers.push(Element::Momentum {
                    href: placement.href.clone(),
                    path: arrow,
                });
            }
            layers.push(Element::Label {
                page: placement.page,
                bounds: candidate.bounds,
                href: Some(placement.href.clone()),
                half_edge: placement.half_edge,
            });
            chosen.push(candidate.bounds);
        }
        layers.splice(
            leaders_at..leaders_at,
            leaders.into_iter().chain(fixed_momenta),
        );
        for (node, drawing) in active_laid.nodes.iter().zip(&scene.nodes) {
            let at = active_laid.node(node.node);
            let href = output::node_href(node, &active_laid.edges, &drawing.details);
            layers.push(Element::Node {
                id: drawing.details.anchor_id("node", node.node),
                at,
                size: drawing.size(typeset),
                rectangular: drawing.rectangular,
                fill: drawing.fill.clone(),
                literal_fill: drawing.literal_fill,
                stroke: drawing.stroke.clone(),
            });
            if let Some(page) = drawing.label {
                let label = &typeset.pages[page];
                layers.push(Element::Label {
                    page,
                    bounds: Bounds {
                        left: at[0] - label.metrics.width / UNIT / 2.0,
                        right: at[0] + label.metrics.width / UNIT / 2.0,
                        bottom: at[1] - label.metrics.height / UNIT / 2.0,
                        top: at[1] + label.metrics.height / UNIT / 2.0,
                    },
                    href: None,
                    half_edge: None,
                });
            }
            // One target covers both the node and its label. Separate
            // overlapping anchors steal clicks from the keyboard-focusable one.
            targets.push(Target::Box {
                at,
                size: drawing.target_size(typeset),
                href: href.into(),
            });
        }
        layers.extend(overlay_elements);
        let overlaps = if scene.label_feedback {
            labels::overlaps(&placements, &chosen, &searched.lines)
        } else {
            (0, 0, 0)
        };
        let laid = match transformed {
            Some((embedded, _)) => embedded,
            None => laid,
        };
        Ok(Self {
            layers,
            targets,
            placements,
            chosen,
            overlaps,
            laid,
            edges: drawn_edges,
        })
    }

    /// The visible (node-trimmed) edge path, and its source and sink parts.
    fn edge_paths(
        scene: &Scene,
        typeset: &Typeset,
        laid: &Laid,
        edge: &TypstDotEdge,
        carrier: &[[f64; 2]],
        anchor: [f64; 2],
        gap: SplitGap,
    ) -> Result<(BezPath, Vec<BezPath>), String> {
        let split_gap = gap.width;
        // Compass ports attach to the measured boundary. In particular, a
        // dependency can enter/leave vertically without following the chord
        // between its parent and child, as in the Typst anchored-edge drawing.
        let port = |end: &TypstDotEndpoint| {
            let direction = match end.compass.as_deref() {
                Some("n") => [0.0, 1.0],
                Some("s") => [0.0, -1.0],
                Some("e") => [1.0, 0.0],
                Some("w") => [-1.0, 0.0],
                _ => return None,
            };
            let center = laid.node(end.node);
            let (w, h) = scene.nodes[end.node].size(typeset);
            Some((
                [center[0] + direction[0] * w, center[1] + direction[1] * h],
                direction,
            ))
        };
        let outset = |end: &TypstDotEndpoint| {
            if port(end).is_some() {
                return 0.0;
            }
            let (w, h) = scene.nodes[end.node].size(typeset);
            if !scene.nodes[end.node].rectangular {
                return w;
            }
            let center = laid.node(end.node);
            let neighbor = if edge
                .source
                .as_ref()
                .is_some_and(|source| source.hedge == end.hedge)
            {
                carrier.iter().find(|point| **point != center)
            } else {
                carrier.iter().rev().find(|point| **point != center)
            };
            let Some(neighbor) = neighbor else { return 0.0 };
            let dx = (neighbor[0] - center[0]).abs();
            let dy = (neighbor[1] - center[1]).abs();
            (w / dx).min(h / dy) * dx.hypot(dy)
        };
        let anchored = edge
            .source
            .iter()
            .chain(&edge.sink)
            .any(|end| port(end).is_some());
        if anchored {
            let endpoint = |end: &Option<TypstDotEndpoint>| {
                end.as_ref().map_or((anchor, None), |end| {
                    port(end).map_or((laid.node(end.node), None), |(point, dir)| {
                        (point, Some(dir))
                    })
                })
            };
            let (start, source_dir) = endpoint(&edge.source);
            let (end, sink_dir) = endpoint(&edge.sink);
            let paired = edge.source.is_some() && edge.sink.is_some();
            let direct = edge
                .statements
                .get("route")
                .is_some_and(|route| route == "direct");
            let amount = if direct {
                (0.18 * (end[0] - start[0]).abs() + 0.3 * (end[1] - start[1]).abs())
                    .clamp(0.45, 4.0)
            } else {
                0.01
            };
            let guide = |point: [f64; 2], dir: Option<[f64; 2]>| {
                Point::new(
                    point[0] + dir.map_or((anchor[0] - point[0]) / 3.0, |d| d[0] * amount),
                    point[1] + dir.map_or((anchor[1] - point[1]) / 3.0, |d| d[1] * amount),
                )
            };
            let (a, b, middle) = (
                Point::new(start[0], start[1]),
                Point::new(end[0], end[1]),
                Point::new(anchor[0], anchor[1]),
            );
            let curve = if !paired {
                let mut points = vec![start];
                points.extend_from_slice(
                    carrier
                        .get(1..carrier.len().saturating_sub(1))
                        .unwrap_or(&[]),
                );
                points.push(end);
                curves::routed_curve(&points)?
            } else if direct {
                let chord = b - a;
                let handle = if chord.hypot() == 0.0 {
                    chord
                } else {
                    chord / chord.hypot()
                        * amount.min(a.distance(middle).min(b.distance(middle)) / 3.0)
                };
                curves::from_cubics(&[
                    kurbo::CubicBez::new(a, guide(start, source_dir), middle - handle, middle),
                    kurbo::CubicBez::new(middle, middle + handle, guide(end, sink_dir), b),
                ])
            } else {
                let mut points = vec![start];
                if source_dir.is_some() {
                    let p = guide(start, source_dir);
                    points.push([p.x, p.y]);
                }
                points.extend_from_slice(
                    carrier
                        .get(1..carrier.len().saturating_sub(1))
                        .unwrap_or(&[]),
                );
                if sink_dir.is_some() {
                    let p = guide(end, sink_dir);
                    points.push([p.x, p.y]);
                }
                points.push(end);
                curves::routed_curve(&points)?
            };
            let start_trim = edge.source.as_ref().map_or(split_gap / 2.0, outset);
            let end_trim = edge.sink.as_ref().map_or(split_gap / 2.0, outset);
            return Self::split_edge(&curve, start_trim, end_trim, paired, gap);
        }
        let interior = carrier
            .get(1..carrier.len().saturating_sub(1))
            .unwrap_or(&[]);
        let dangling = |points: Vec<[f64; 2]>, start: f64, end: f64| -> Result<_, String> {
            let path = curves::trim_routed(&curves::routed_curve(&points)?, start, end)?;
            Ok((path.clone(), vec![path]))
        };
        match (&edge.source, &edge.sink) {
            (Some(source_node), Some(sink_node)) => {
                let source_radius = outset(source_node);
                let sink_radius = outset(sink_node);
                let curve = curves::routed_curve(carrier)?;
                Self::split_edge(&curve, source_radius, sink_radius, true, gap)
            }
            (Some(TypstDotEndpoint { node, .. }), None) => {
                let mut points = vec![laid.node(*node)];
                points.extend_from_slice(interior);
                points.push(anchor);
                dangling(
                    points,
                    outset(edge.source.as_ref().unwrap()),
                    split_gap / 2.0,
                )
            }
            (None, Some(TypstDotEndpoint { node, .. })) => {
                let mut points = vec![anchor];
                points.extend_from_slice(interior);
                points.push(laid.node(*node));
                dangling(points, split_gap / 2.0, outset(edge.sink.as_ref().unwrap()))
            }
            (None, None) => Err("edge without endpoints".to_owned()),
        }
    }

    /// The visible path and its halves, split by `gap` at the middle of the
    /// visible stretch between the trimmed ends.
    ///
    /// The gap never exceeds [`SPLIT_GAP_SHARE`] of that stretch, so a short
    /// edge between large vertices keeps both halves (and their split faces)
    /// instead of vanishing; see [`SplitGap::fitted`].
    fn split_edge(
        curve: &BezPath,
        start: f64,
        end: f64,
        paired: bool,
        gap: SplitGap,
    ) -> Result<(BezPath, Vec<BezPath>), String> {
        if !paired {
            let path = curves::trim_routed(curve, start, end)?;
            return Ok((path.clone(), vec![path]));
        }
        let total = curves::length(curve);
        let usable = (total - start - end).max(0.0);
        let split_at = start + usable / 2.0;
        let half_gap = gap.fitted(usable) / 2.0;
        let source = curves::trim_routed(curve, start, total - (split_at - half_gap))?;
        let sink = curves::trim_routed(curve, split_at + half_gap, end)?;
        let visible = curves::from_cubics(&curves::cubics(
            &curves::windows(curve, &[(start, end)])?.remove(0),
        ));
        Ok((visible, vec![source, sink]))
    }

    /// The base layer: a decorated edge, or each cubic as its own stroke, then
    /// the particle-flow arrowhead at the source/sink split or the center.
    fn paint_edge(
        drawing: &EdgeDrawing,
        visible: &BezPath,
        parts: &[BezPath],
        split_gap: f64,
        layers: &mut Vec<Element>,
        strokes: &mut Vec<CollisionStroke>,
    ) -> Result<(), String> {
        let radius = drawing.stroke.width / UNIT / 2.0;
        let mut edge_stroke = drawing.stroke.clone();
        // Option A bare split uses clean butt caps on solid strokes while preserving
        // round caps on dashed/dotted strokes (whose dash length depends on round caps).
        if split_gap > 0.0 && edge_stroke.dash == Dash::Solid {
            edge_stroke.round_cap = false;
        }
        let paint_targets: Vec<&BezPath> = if split_gap > 0.0 && parts.len() > 1 {
            parts.iter().collect()
        } else {
            vec![visible]
        };
        for target in &paint_targets {
            if let Some(pattern) = &drawing.pattern {
                let path = curves::pattern(target, pattern)?;
                strokes.push(CollisionStroke {
                    radius,
                    path: path.clone(),
                });
                layers.push(Element::Path {
                    path,
                    stroke: edge_stroke.clone(),
                });
            } else {
                for segment in curves::cubics(target) {
                    let path = curves::from_cubics(&[segment]);
                    strokes.push(CollisionStroke {
                        radius,
                        path: path.clone(),
                    });
                    layers.push(Element::Path {
                        path,
                        stroke: edge_stroke.clone(),
                    });
                }
            }
        }
        if let Some(forward) = drawing.flow {
            let (arrow_path, ratio) = if split_gap > 0.0 && parts.len() == 2 {
                // Keep fermion-flow arrow cleanly on the first half, off the split gap.
                (&parts[0], 0.5)
            } else {
                let ratio = match parts {
                    [source, _] => {
                        let total = curves::length(visible);
                        if total <= ACCURACY {
                            0.5
                        } else {
                            curves::length(source) / total
                        }
                    }
                    _ => 0.5,
                };
                (visible, ratio)
            };
            if let Some(points) = marks::TRIANGLE.centered(arrow_path, ratio, forward) {
                strokes.push(CollisionStroke {
                    radius: output::MARK_STROKE / UNIT / 2.0,
                    path: BezPath::from_vec(vec![
                        kurbo::PathEl::MoveTo(points[0]),
                        kurbo::PathEl::LineTo(points[1]),
                        kurbo::PathEl::LineTo(points[2]),
                        kurbo::PathEl::ClosePath,
                    ]),
                });
                layers.push(Element::Triangle(points));
            }
        }
        Ok(())
    }
}

impl NodeDrawing {
    fn size(&self, typeset: &Typeset) -> (f64, f64) {
        let Some(padding) = self.label_padding else {
            return (self.radius, self.radius);
        };
        let Some(label) = self.label.map(|i| &typeset.pages[i]) else {
            return (self.radius, self.radius);
        };
        let (w, h) = (
            (label.metrics.width / UNIT / 2.0 + padding).max(self.radius),
            (label.metrics.height / UNIT / 2.0 + padding).max(self.radius),
        );
        if self.rectangular {
            (w, h)
        } else {
            (w.hypot(h), w.hypot(h))
        }
    }

    /// The width and height in points of the hit box of the painted node and its
    /// label. A box follows a wide node on either axis, so that it leaves the
    /// labels above and below the node reachable. A node smaller than
    /// [`MIN_TARGET`] both ways, such as a dot, has a square of that size.
    fn target_size(&self, typeset: &Typeset) -> [f64; 2] {
        let (width, height) = self.size(typeset);
        let mut size = [2.0 * width * UNIT, 2.0 * height * UNIT];
        if let Some(page) = self.label {
            let metrics = typeset.pages[page].metrics;
            size = [size[0].max(metrics.width), size[1].max(metrics.height)];
        }
        if size.iter().all(|&side| side < MIN_TARGET) {
            size = [MIN_TARGET; 2];
        }
        size
    }
}

impl Scene {
    /// Arrange independently rendered channels in one valid SVG document.
    pub fn combine_svgs(figures: &[String]) -> Result<String, String> {
        if let [figure] = figures {
            return Ok(figure.clone());
        }
        let mut body = String::new();
        let (mut width, mut height) = (0.0_f64, 0.0_f64);
        for figure in figures {
            let document = Document::parse(figure).map_err(|e| e.to_string())?;
            let size = document
                .root_element()
                .attribute("viewBox")
                .ok_or("SVG has no viewBox")?
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| e.to_string())?;
            if size.len() != 4 {
                return Err("invalid SVG viewBox".into());
            }
            // Nested viewports use the outer SVG's graph units, not CSS points.
            let end = figure.find('>').ok_or("SVG has no opening tag")?;
            let mut opening = figure[..end].to_owned();
            let mut dimensions = document
                .root_element()
                .attributes()
                .filter(|attribute| matches!(attribute.name(), "width" | "height"))
                .map(|attribute| attribute.range())
                .collect::<Vec<_>>();
            dimensions.sort_by_key(|range| range.start);
            for range in dimensions.into_iter().rev() {
                opening.replace_range(range, "");
            }
            body.push_str(&format!(
                "{opening} x=\"{width}\" y=\"0\" width=\"{}\" height=\"{}\"{}",
                size[2],
                size[3],
                &figure[end..]
            ));
            width += size[2] + 10.0;
            height = height.max(size[3]);
        }
        Ok(format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {height}\" width=\"{width}pt\" height=\"{height}pt\">{body}</svg>"
        ))
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use kurbo::{ParamCurve, Rect, Shape};
    use roxmltree::Node;
    use serde_json::json;

    use super::marks::CHEVRON;
    use super::output::{LEADER_DOT_RADIUS, LEADER_HALO};
    use super::*;
    use crate::label_placement::LEADER_BOX_PAD;
    use crate::{TypstEdgeSpec, TypstEndpointSpec, TypstNodeSpec, TypstPoint};

    fn ink(width: f64) -> Stroke {
        Stroke {
            paint: output::INK.to_owned(),
            width,
            dash: Dash::Solid,
            round_cap: true,
        }
    }

    /// A gluon and a fermion between two vertices, with a wave and a zigzag leg.
    fn bubble(momentum: bool) -> Scene {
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
        let leg = |side: &str, x: i32| -> BTreeMap<String, String> {
            [
                ("group-start-x", "true".to_owned()),
                ("pin", format!("x:@{side}")),
                ("pos", format!("{x},0")),
                ("pos-x-set", "true".to_owned()),
                ("pos-y-set", "true".to_owned()),
                ("pos-z", "0".to_owned()),
                ("pos-z-mode", "pin".to_owned()),
            ]
            .map(|(key, value)| (key.to_owned(), value))
            .into()
        };
        let edge = |id, source, sink, statements| TypstEdgeSpec {
            name: None,
            source,
            sink,
            data: None,
            orientation: Some("default".to_owned()),
            flow: None,
            id: Some(id),
            pos: None,
            statements,
        };
        let node = |index: usize| TypstNodeSpec {
            name: Some(format!("v{index}")),
            index: Some(index),
            data: None,
            pos: None,
            statements: [("layout-width", "0.16"), ("layout-height", "0.16")]
                .map(|(key, value)| (key.to_owned(), value.to_owned()))
                .into(),
        };
        let drawing = |pattern, flow| EdgeDrawing {
            stroke: ink(1.0),
            pattern,
            flow,
            momentum,
            momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
            split_gap: 0.0,
            label: Some(0),
            source_label: None,
            sink_label: None,
            details: [("particle", "x")].into_iter().collect(),
        };
        let coil = Pattern::Coil {
            amplitude: 0.15,
            wavelength: 0.45,
            longitudinal_scale: 1.4,
        };
        Scene {
            graph: TypstGraphSpec {
                name: Some("bubble".to_owned()),
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: vec![node(0), node(1)],
                edges: vec![
                    edge(0, None, end(0), leg("-left", -10)),
                    edge(1, end(0), end(1), BTreeMap::new()),
                    edge(2, end(0), end(1), BTreeMap::new()),
                    edge(3, end(1), None, leg("+right", 10)),
                ],
            },
            nodes: (0..2)
                .map(|_| NodeDrawing {
                    radius: NODE_RADIUS,
                    label_padding: Some(0.25),
                    label: None,
                    rectangular: false,
                    fill: "none".into(),
                    literal_fill: false,
                    stroke: ink(1.45),
                    details: Details::default(),
                })
                .collect(),
            edges: vec![
                drawing(
                    Some(Pattern::Wave {
                        amplitude: 0.14,
                        wavelength: 0.55,
                    }),
                    None,
                ),
                drawing(Some(coil), None),
                drawing(None, Some(true)),
                drawing(
                    Some(Pattern::Zigzag {
                        amplitude: 0.14,
                        wavelength: 0.55,
                    }),
                    None,
                ),
            ],
            preamble: String::new(),
            title: Some(LabelSource::text("bubble")),
            pages: vec![LabelSource::text("x")],
            layout: Map::new(),
            layout_passes: Vec::new(),
            layout_edges: None,
            label_feedback: false,
            overlays: SceneOverlays::default(),
            svg_theme: None,
        }
    }

    fn page(body: &str) -> String {
        format!(
            r#"<svg class="typst-doc" viewBox="0 0 10 12" width="10pt" height="12pt" xmlns="http://www.w3.org/2000/svg">{body}<defs id="glyph"><symbol id="g1" overflow="visible"><path d="M0 0"/></symbol></defs></svg>"#
        )
    }

    fn typeset(scene: &Scene) -> Typeset {
        let label = page(r#"<g/><a href="linnest-metrics:10,8,8,12"><rect/></a>"#);
        scene
            .typeset(&[
                page(r#"<g/><a href="linnest-metrics:10,8,8,12"><rect/></a>"#),
                label,
            ])
            .unwrap()
    }

    #[test]
    fn layout_passes_continue_from_the_previous_geometry() {
        let mut scene = bubble(true);
        scene.layout.insert("impred-steps".into(), Value::from(3));
        let labels = typeset(&scene);
        let first = scene.render(&labels).unwrap();

        // A zero-step second pass must retain the solved geometry, not reseed it.
        scene.layout_passes.push(
            serde_json::from_value(json!({
                "impred-steps": 0
            }))
            .unwrap(),
        );
        assert_eq!(scene.render(&labels).unwrap(), first);

        scene.layout_passes[0].insert("impred-steps".into(), Value::from(3));
        let refined = scene.render(&labels).unwrap();
        assert_ne!(refined, first);
        assert_eq!(refined, scene.render(&labels).unwrap());
    }

    #[test]
    fn a_later_layout_pass_reports_invalid_options() {
        let mut scene = bubble(false);
        scene.layout.insert("impred-steps".into(), Value::from(0));
        scene.layout_passes.push(
            serde_json::from_value(json!({
                "impred-step-scale": 0
            }))
            .unwrap(),
        );
        assert!(scene
            .render(&typeset(&scene))
            .unwrap_err()
            .contains("step scale"));
    }

    #[test]
    fn an_impred_pass_preserves_a_preceding_layered_layout() {
        let mut scene = bubble(false);
        // A single carrier is valid input for either solver. Layered parallel
        // carriers can overlap, which ImPrEd correctly refuses to refine.
        let mut edge = scene.graph.edges.remove(1);
        edge.id = Some(0);
        scene.graph.edges = vec![edge];
        scene.edges = vec![scene.edges.remove(1)];
        scene
            .layout
            .insert("layout-algo".into(), Value::from("dot"));
        let labels = typeset(&scene);
        let layered = scene.render(&labels).unwrap();
        scene.layout_passes.push(
            serde_json::from_value(json!({
                "layout-algo": "impred", "impred-steps": 0
            }))
            .unwrap(),
        );
        assert_eq!(scene.render(&labels).unwrap(), layered);
    }

    #[test]
    fn reads_title_and_measured_label_pages() {
        let scene = bubble(false);
        let typeset = typeset(&scene);
        assert_eq!(
            typeset.title.as_ref().unwrap().metrics,
            LabelMetrics {
                width: 10.0,
                height: 12.0,
                baseline: 8.0
            }
        );
        assert_eq!(
            typeset.pages[0].metrics,
            LabelMetrics {
                width: 10.0,
                height: 12.0,
                baseline: 8.0
            }
        );
        assert_eq!(typeset.pages[0].body, "<g/>");
        assert_eq!(typeset.defs.matches("<symbol").count(), 1);
        assert!(scene.typeset(&[page("<g/>")]).is_err());
        let document = scene.label_document().unwrap();
        assert!(document.starts_with("#set page(width: auto, height: auto, margin: 0pt"));
        assert!(document.contains("let body = \"bubble\";"));
        assert_eq!(document.matches("#context").count(), 2);
    }

    #[test]
    fn mathml_sources_and_measurements_roundtrip_without_vector_sources() {
        let mut scene = bubble(false);
        scene.title = Some(LabelSource::text("a<&\"b"));
        scene.pages[0] = LabelSource {
            mathml: "<mfrac><mi>α</mi><msub><mi>p</mi><mn>2</mn></msub></mfrac>".into(),
            typst: None,
        };
        let measurements = [
            LabelMetrics {
                width: 31.25,
                height: 9.5,
                baseline: 7.75,
            },
            LabelMetrics {
                width: 11.5,
                height: 18.25,
                baseline: 12.0,
            },
        ];
        let encoded = serde_json::to_string(&measurements).unwrap();
        let restored: Vec<LabelMetrics> = serde_json::from_str(&encoded).unwrap();
        assert_eq!(restored, measurements);
        let typeset = scene.typeset_mathml(&restored).unwrap();
        assert_eq!(typeset.title.as_ref().unwrap().metrics, measurements[0]);
        assert_eq!(typeset.pages[0].metrics, measurements[1]);
        assert!(typeset.defs.is_empty());
        assert!(matches!(
            scene.label_document(),
            Err(LabelError::MissingTypstSource { page: 1 })
        ));

        let svg = scene.render(&typeset).unwrap();
        let document = Document::parse(&svg).unwrap();
        let objects: Vec<_> = document
            .descendants()
            .filter(|node| node.has_tag_name(("http://www.w3.org/2000/svg", "foreignObject")))
            .collect();
        // The title and the four edge labels all embed the measured source.
        assert_eq!(objects.len(), 5);
        for (index, object) in objects.iter().enumerate() {
            let metrics = measurements[usize::from(index != 0)];
            assert_eq!(object.attribute("x"), Some("0"));
            assert_eq!(object.attribute("y"), Some("0"));
            assert_eq!(
                object.attribute("width").unwrap().parse::<f64>().unwrap(),
                metrics.width
            );
            assert_eq!(
                object.attribute("height").unwrap().parse::<f64>().unwrap(),
                metrics.height
            );
            let div = object.first_element_child().unwrap();
            assert!(div.has_tag_name(("http://www.w3.org/1999/xhtml", "div")));
            assert_eq!(
                div.attribute("style"),
                Some(
                    "display:flex;align-items:center;justify-content:center;width:100%;\
                     height:100%;white-space:nowrap;font-size:9px;line-height:1"
                )
            );
            let math = div.first_element_child().unwrap();
            assert!(math.has_tag_name(("http://www.w3.org/1998/Math/MathML", "math")));
            assert_eq!(
                math.first_element_child().unwrap().tag_name().name(),
                if index == 0 { "mtext" } else { "mfrac" }
            );
            if index == 0 {
                assert_eq!(math.first_element_child().unwrap().text(), Some("a<&\"b"));
            }
        }
        assert!(svg.contains("#linnet-node-0?"));
        assert!(svg.contains("#linnet-halfedge-1?"));
        assert!(svg.contains("&quot;particle&quot;:&quot;x&quot;"));
    }

    #[test]
    fn mathml_requires_exact_measurements_and_valid_fragments() {
        let mut scene = bubble(false);
        let metrics = LabelMetrics {
            width: 10.0,
            height: 12.0,
            baseline: 8.0,
        };
        for count in [0, 1, 3] {
            assert!(scene.typeset_mathml(&vec![metrics; count]).is_err());
        }
        for invalid in [
            LabelMetrics {
                width: f64::NAN,
                ..metrics
            },
            LabelMetrics {
                width: f64::INFINITY,
                ..metrics
            },
            LabelMetrics {
                width: -1.0,
                ..metrics
            },
            LabelMetrics {
                height: f64::NEG_INFINITY,
                ..metrics
            },
            LabelMetrics {
                height: -1.0,
                ..metrics
            },
            LabelMetrics {
                baseline: f64::NAN,
                ..metrics
            },
            LabelMetrics {
                baseline: -1.0,
                ..metrics
            },
            LabelMetrics {
                baseline: 13.0,
                ..metrics
            },
        ] {
            // Both the title and content boundary validate their measurements.
            assert!(scene.typeset_mathml(&[invalid, metrics]).is_err());
            assert!(scene.typeset_mathml(&[metrics, invalid]).is_err());
        }
        for source in [
            "<mfrac><mi>x</mi></mrow>",
            "<math><mi>x</mi></math>",
            "<div xmlns=\"http://www.w3.org/1999/xhtml\">x</div>",
        ] {
            scene.pages[0].mathml = source.into();
            assert!(scene.typeset_mathml(&[metrics, metrics]).is_err());
        }
        scene.pages[0] = LabelSource::text("");
        scene.title = None;
        let zero = LabelMetrics {
            width: 0.0,
            height: 0.0,
            baseline: 0.0,
        };
        assert_eq!(
            scene.typeset_mathml(&[zero]).unwrap().pages[0].metrics,
            zero
        );
        assert!(scene.typeset_mathml(&[zero, zero]).is_err());
        scene.pages.clear();
        let empty = scene.typeset_mathml(&[]).unwrap();
        assert!(empty.title.is_none() && empty.pages.is_empty());
        assert!(serde_json::from_str::<LabelMetrics>(r#"{"width":10,"height":12}"#).is_err());
    }

    #[test]
    fn native_mathml_and_vector_metrics_produce_the_same_geometry() {
        for momentum in [false, true] {
            let mut scene = bubble(momentum);
            scene.nodes[0].label = Some(0);
            let vector = typeset(&scene);
            let mathml = scene
                .typeset_mathml(&[
                    vector.title.as_ref().unwrap().metrics,
                    vector.pages[0].metrics,
                ])
                .unwrap();
            // Equal measured rectangles must feed the same node sizing,
            // collision search, arrow placement, targets, and page bounds.
            let mut geometry = mathml.clone();
            geometry.title.as_mut().unwrap().body = vector.title.as_ref().unwrap().body.clone();
            geometry.pages[0].body = vector.pages[0].body.clone();
            geometry.defs.clone_from(&vector.defs);
            assert_eq!(
                scene.render(&geometry).unwrap(),
                scene.render(&vector).unwrap()
            );
            assert_eq!(scene.nodes[0].size(&mathml), scene.nodes[0].size(&vector));
        }
    }

    #[test]
    fn vector_import_rejects_missing_and_invalid_measurements() {
        let scene = bubble(false);
        for metrics in [
            "NaN,8,8,12",
            "10,-8,8,12",
            "10,8,8,4",
            "10,8,8,inf",
            "10,8,8",
            "10,8,8,12,0",
        ] {
            let invalid = page(&format!(
                r#"<a href="linnest-metrics:{metrics}"><rect/></a>"#
            ));
            assert!(
                scene.typeset(&[invalid.clone(), invalid]).is_err(),
                "{metrics}"
            );
        }
        assert!(scene.typeset(&[page("<g/>"), page("<g/>")]).is_err());
    }

    #[test]
    fn draws_decorations_flow_marks_labels_and_links() {
        let scene = bubble(false);
        let svg = scene.render(&typeset(&scene)).unwrap();
        assert!(svg.starts_with("<svg viewBox=\"0 0 "));
        assert_eq!(svg.matches("<circle ").count(), 2);
        // One fermion arrowhead; every decoration is a single path.
        assert_eq!(svg.matches(r##"<path fill="#3d2645""##).count(), 1);
        // Every edge is labelled and linked, with its half-edges.
        for edge in 0..4 {
            assert!(svg.contains(&format!("#linnet-edge-{edge}?")));
        }
        assert!(svg.contains("#linnet-halfedge-1?"));
        assert!(svg.contains("#linnet-node-1?"));
        assert!(svg.contains("&quot;particle&quot;:&quot;x&quot;"));
    }

    #[test]
    fn node_labels_share_one_click_target_with_their_node() {
        let mut scene = bubble(false);
        scene.nodes[0].label = Some(0);
        let svg = scene.render(&typeset(&scene)).unwrap();
        assert_eq!(svg.matches("#linnet-node-0?").count(), 1);
        assert_eq!(svg.matches("#linnet-node-1?").count(), 1);
    }

    /// The hit box of a link: its rectangle in the page, y downwards.
    fn hit_box(anchor: Node<'_, '_>) -> Option<Rect> {
        let rect = anchor.children().find(|child| child.has_tag_name("rect"))?;
        let (x, y) = anchor
            .attribute("transform")?
            .strip_prefix("translate(")?
            .strip_suffix(')')?
            .split_once(' ')?;
        let side = |name| rect.attribute(name)?.parse::<f64>().ok();
        let origin: (f64, f64) = (x.parse().ok()?, y.parse().ok()?);
        Some(Rect::from_origin_size(
            origin,
            (side("width")?, side("height")?),
        ))
    }

    /// A wide node covers only itself: its hit box is the box it paints, and the
    /// labels of the half-edges around it stay reachable above all other targets.
    #[test]
    fn wide_nodes_leave_the_half_edge_labels_around_them_reachable() {
        let mut scene = bubble(false);
        scene.pages.push(LabelSource::text("wide"));
        scene.nodes[0].label = Some(1);
        scene.nodes[0].rectangular = true;
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        let label = |metrics: &str| page(&format!(r#"<g/><a href="{metrics}"><rect/></a>"#));
        let small = label("linnest-metrics:10,8,8,12");
        let wide = label("linnest-metrics:131.23,8,8,9.73");
        let typeset = scene.typeset(&[small.clone(), small, wide]).unwrap();
        let svg = scene.render(&typeset).unwrap();
        let document = Document::parse(&svg).unwrap();

        let painted = document
            .descendants()
            .find(|node| node.attribute("data-linnet-node") == Some("0"))
            .unwrap();
        let [x, y, width, height] = ["x", "y", "width", "height"]
            .map(|name| painted.attribute(name).unwrap().parse::<f64>().unwrap());
        assert!((width - 137.98).abs() < 1e-3 && (height - 16.48).abs() < 1e-3);
        let anchors: Vec<_> = document
            .descendants()
            .filter(|node| node.has_tag_name("a") && !node.has_attribute("data-linnet-carrier"))
            .collect();
        let node = anchors
            .iter()
            .find(|anchor| {
                anchor
                    .attribute("href")
                    .unwrap()
                    .starts_with("#linnet-node-0?")
            })
            .and_then(|anchor| hit_box(*anchor))
            .unwrap();
        for (actual, expected) in [
            (node.x0, x),
            (node.y0, y),
            (node.width(), width),
            (node.height(), height),
        ] {
            assert!((actual - expected).abs() < 1e-3, "{node:?} is not the node");
        }

        // The half-edge labels come after every other target, in paint order.
        let (above, below) = anchors.split_at(anchors.len() - 6);
        let is_label = |anchor: &Node<'_, '_>| anchor.has_attribute("data-linnet-half-edge-target");
        assert!(!above.iter().any(is_label) && below.iter().all(is_label));
        let labels: Vec<Rect> = below.iter().filter_map(|anchor| hit_box(*anchor)).collect();
        assert_eq!(labels.len(), 6);
        let overlaps = |area: Rect| {
            let hit = |label: &&Rect| {
                let common = area.intersect(**label);
                common.width() > 1e-3 && common.height() > 1e-3
            };
            labels.iter().filter(hit).count()
        };
        assert_eq!(overlaps(node), 0, "{node:?} covers one of {labels:?}");
        // A square as wide as the node would take their hover and clicks.
        let square = Rect::from_center_size(node.center(), (width, width));
        assert!(overlaps(square) > 0, "{square:?} misses {labels:?}");
    }

    /// Dots keep a square target large enough to hit, on both axes.
    #[test]
    fn small_nodes_keep_a_minimum_target() {
        let mut scene = bubble(false);
        let typeset = typeset(&scene);
        for rectangular in [false, true] {
            scene.nodes[0].rectangular = rectangular;
            assert_eq!(scene.nodes[0].target_size(&typeset), [MIN_TARGET; 2]);
        }
        // A round node is its own target once it is large enough.
        scene.nodes[0].radius = 1.0;
        scene.nodes[0].rectangular = false;
        assert_eq!(scene.nodes[0].target_size(&typeset), [2.0 * UNIT; 2]);
    }

    #[test]
    fn rides_momentum_labels_on_their_arrows() {
        let scene = bubble(true);
        let svg = scene.render(&typeset(&scene)).unwrap();
        // One chevron per edge: searched internal arrows and fixed external ones.
        let chevron = r##"fill="none" stroke="#3d2645" stroke-width="1" stroke-linecap="round" stroke-linejoin="miter""##;
        assert_eq!(svg.matches(chevron).count(), 4);
        assert_eq!(svg.matches("data-linnet-momentum").count(), 4);
        for edge in 0..4 {
            assert!(svg.contains(&format!("<a href=\"#linnet-edge-{edge}?")));
        }
        // Edges without labels keep their arrows as fixed decorations.
        let mut unlabelled = bubble(true);
        for edge in &mut unlabelled.edges {
            edge.label = None;
        }
        let svg = unlabelled.render(&typeset(&unlabelled)).unwrap();
        assert_eq!(svg.matches(chevron).count(), 4);
    }

    #[test]
    fn half_edge_labels_sit_at_their_endpoints_without_overlap() {
        let mut scene = bubble(true);
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        let typeset = typeset(&scene);
        // Dangling legs have one endpoint each; internal edges have two.
        let svg = scene.render(&typeset).unwrap();
        assert_eq!(svg.matches("class=\"linnet-half-edge-label\"").count(), 6);
        for half in ["source", "sink"] {
            let label = format!(r#"class="linnet-half-edge-label" data-half-edge="{half}""#);
            assert_eq!(svg.matches(&label).count(), 3, "{half} labels");
        }

        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let drawing = Drawing::new(&scene, &typeset, Laid::new(&run).unwrap()).unwrap();
        let labels: Vec<_> = drawing
            .layers
            .iter()
            .filter_map(|layer| match layer {
                Element::Label {
                    bounds, half_edge, ..
                } => Some((*bounds, *half_edge)),
                _ => None,
            })
            .collect();
        let half_edges = labels.iter().filter(|(_, half)| half.is_some()).count();
        assert_eq!(half_edges, 6);
        // Half-edge labels are searched with edge labels and keep clear of them.
        for (index, (a, _)) in labels.iter().enumerate() {
            for (b, _) in &labels[index + 1..] {
                let width = a.right.min(b.right) - a.left.max(b.left);
                let height = a.top.min(b.top) - a.bottom.max(b.bottom);
                assert!(
                    width <= CONTACT || height <= CONTACT,
                    "{a:?} overlaps {b:?}"
                );
            }
        }
    }

    /// Details of the source half-edge follow those of its edge on its own links
    /// alone: its carrier, its label and its hit region.
    #[test]
    fn half_edges_link_their_own_details_after_those_of_their_edge() {
        let mut scene = bubble(false);
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        scene.edges[1].details = [
            ("particle", json!("x")),
            ("source-hedge", json!(7)),
            ("sink-hedge", json!(8)),
            ("properties", json!([["Variance", "up"], ["Order", "1"]])),
            (
                "source-details",
                json!({
                    "summary": "x · source",
                    // A row of the half-edge replaces that of its edge.
                    "properties": [["Indices", "μ"], ["Variance", "down"]],
                    // Identities win over details of the same name.
                    "node": "not an identity",
                }),
            ),
        ]
        .into_iter()
        .collect();
        let svg = scene.render(&typeset(&scene)).unwrap();
        assert!(!svg.contains("source-details"));
        // Only labels name the side they target.
        for half in ["source", "sink"] {
            let target = format!(r#" data-linnet-half-edge-target="{half}""#);
            assert_eq!(svg.matches(&target).count(), 3, "{half} labels");
        }

        let document = roxmltree::Document::parse(&svg).unwrap();
        let mut labels = Vec::new();
        for anchor in document.descendants().filter(|node| node.has_tag_name("a")) {
            let link = anchor.attribute("href").unwrap();
            let (target, details) = link.split_once('?').unwrap();
            let details: Value = serde_json::from_str(details).unwrap();
            if details["edge"] != 1 {
                continue;
            }
            let (summary, properties) = match target {
                "#linnet-halfedge-7" => (
                    json!("x · source"),
                    json!([["Order", "1"], ["Indices", "μ"], ["Variance", "down"]]),
                ),
                "#linnet-halfedge-8" | "#linnet-edge-1" => {
                    (Value::Null, json!([["Variance", "up"], ["Order", "1"]]))
                }
                other => panic!("unexpected target {other}"),
            };
            assert_eq!(details["summary"], summary, "{link}");
            assert_eq!(details["properties"], properties, "{link}");
            if let Some(half) = anchor.attribute("data-linnet-half-edge-target") {
                assert_eq!(details["node"], usize::from(half == "sink"), "{link}");
                labels.push((target, half));
            }
        }
        labels.sort_unstable();
        assert_eq!(
            labels,
            [
                ("#linnet-halfedge-7", "source"),
                ("#linnet-halfedge-8", "sink")
            ]
        );
    }

    /// The distance from `point` to the box `bounds`, zero inside it.
    fn box_distance(bounds: Bounds, point: [f64; 2]) -> f64 {
        let dx = (bounds.left - point[0])
            .max(point[0] - bounds.right)
            .max(0.0);
        let dy = (bounds.bottom - point[1])
            .max(point[1] - bounds.top)
            .max(0.0);
        dx.hypot(dy)
    }

    /// A painted [`Element::HalfEdgeLeader`] and its index among the layers.
    struct Leader {
        layer: usize,
        anchor: [f64; 2],
        end: Option<[f64; 2]>,
        half_edge: Flow,
    }

    /// Each painted half-edge leader, in placement order.
    fn leaders(drawing: &Drawing) -> Vec<Leader> {
        (drawing.layers.iter().enumerate())
            .filter_map(|(layer, element)| match element {
                Element::HalfEdgeLeader {
                    anchor,
                    end,
                    half_edge,
                } => Some(Leader {
                    layer,
                    anchor: *anchor,
                    end: *end,
                    half_edge: *half_edge,
                }),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn half_edge_leaders_tie_each_label_to_its_half() {
        let mut scene = bubble(true);
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        let typeset = typeset(&scene);
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let drawing = Drawing::new(&scene, &typeset, Laid::new(&run).unwrap()).unwrap();
        let drawn = DrawnGraph {
            scene: &scene,
            typeset: &typeset,
            laid: &drawing.laid,
            edges: &drawing.edges,
        };
        let vertices: Vec<([f64; 2], f64)> = (drawing.layers.iter())
            .filter_map(|layer| match layer {
                Element::Node { at, size, .. } => Some((*at, size.0)),
                _ => None,
            })
            .collect();
        // Leaders lie over the painted edges and arrowheads, under every label
        // and vertex.
        let last_edge = (drawing.layers.iter())
            .rposition(|layer| matches!(layer, Element::Path { .. } | Element::Triangle(_)))
            .unwrap();
        let first_label = (drawing.layers.iter())
            .position(|layer| matches!(layer, Element::Label { .. } | Element::Node { .. }))
            .unwrap();
        let leaders = leaders(&drawing);
        assert_eq!(leaders.len(), 6);
        let labelled = (drawing.placements.iter().zip(&drawing.chosen))
            .filter(|(placement, _)| placement.half_edge.is_some());
        for (leader, (placement, &label)) in leaders.iter().zip(labelled) {
            let (anchor, flow) = (leader.anchor, leader.half_edge);
            let edge = placement.edge;
            assert!(
                last_edge < leader.layer && leader.layer < first_label,
                "edge {edge}"
            );
            assert_eq!(placement.half_edge, Some(flow));
            // The dot sits on its own half, within its window of the half and
            // off the vertex.
            let parts = &drawn.edge(edge).unwrap().parts;
            let half = match flow {
                Flow::Source => parts.first(),
                Flow::Sink => parts.last(),
            };
            let (fraction, off) = from_vertex(half.unwrap(), flow, anchor);
            assert!(
                off < 0.002,
                "the {flow:?} leader of edge {edge} starts off its half at {anchor:?}"
            );
            assert!(
                (0.12..=0.88).contains(&fraction),
                "the {flow:?} leader of edge {edge} starts {fraction:.2} from its vertex"
            );
            let distance = |[x, y]: [f64; 2]| (x - anchor[0]).hypot(y - anchor[1]);
            for &(center, radius) in &vertices {
                assert!(distance(center) > radius, "edge {edge}: a dot on a vertex");
            }
            // The hairline heads for the label center and stops on the padded box.
            let end = leader
                .end
                .expect("labels clear their half by more than the leader pad");
            let center = [
                (label.left + label.right) / 2.0,
                (label.bottom + label.top) / 2.0,
            ];
            let (along, toward) = (
                [end[0] - anchor[0], end[1] - anchor[1]],
                [center[0] - anchor[0], center[1] - anchor[1]],
            );
            let cross = along[0] * toward[1] - along[1] * toward[0];
            let dot = along[0] * toward[0] + along[1] * toward[1];
            assert!(
                cross.abs() < 1e-9 && dot > 0.0,
                "edge {edge}: {end:?} off the leader"
            );
            assert!(along[0].hypot(along[1]) < toward[0].hypot(toward[1]));
            assert!(box_distance(label.padded(LEADER_BOX_PAD), end) < 1e-9);
            assert!(box_distance(label, end) >= LEADER_BOX_PAD - 1e-9);
            assert!(box_distance(label.padded(LEADER_BOX_PAD), anchor) > 0.0);
            // At least a point of hairline shows past the dot and its halo.
            assert!(
                along[0].hypot(along[1]) - LEADER_DOT_REACH >= 1.0 / UNIT,
                "edge {edge}: the {flow:?} dot hides its hairline"
            );
        }

        // Each leader is one pointer-transparent group: its line starts at the
        // center of its dot, in the half-edge ink over a paper halo, before
        // every half-edge label.
        let svg = scene.render(&typeset).unwrap();
        let groups: Vec<&str> = (svg.split(r#"<g class="linnet-half-edge-leader""#).skip(1))
            .map(|rest| &rest[..rest.find("</g>").unwrap()])
            .collect();
        assert_eq!(groups.len(), 6);
        for group in groups {
            let value = |name: &str| {
                let start = group.find(&format!(r#" {name}=""#)).unwrap() + name.len() + 3;
                &group[start..start + group[start..].find('"').unwrap()]
            };
            assert!(value("data-half-edge") == "source" || value("data-half-edge") == "sink");
            assert_eq!(value("pointer-events"), "none");
            assert_eq!((value("x1"), value("y1")), (value("cx"), value("cy")));
            assert!(group.contains(
                r##"stroke="#6d597a" stroke-width="0.55" stroke-opacity="0.65" stroke-linecap="round""##
            ));
            assert!(
                group.contains(r##"r="1.15" fill="#6d597a" stroke="#ffffff" stroke-width="0.45""##)
            );
        }
        assert!(svg.rfind("linnet-half-edge-leader") < svg.find("linnet-half-edge-label"));
    }

    /// The reach of a leader's dot and its halo, in drawing units.
    const LEADER_DOT_REACH: f64 = (LEADER_DOT_RADIUS + LEADER_HALO / 2.0) / UNIT;

    #[test]
    fn straight_half_edge_leaders_reach_past_their_dots() {
        // A plain straight half, horizontal or vertical either way, is the
        // tightest case: each label's leader runs straight across the default
        // clearance, less the leader pad, and must still show past its dot.
        let metrics = LabelMetrics {
            width: 10.0,
            height: 8.0,
            baseline: 6.0,
        };
        let window = labels::half_edge_window(Flow::Source, HALF_EDGE_POSITION, 1.0);
        let clearance = PLAIN_BAND + HALF_EDGE_GAP - LEADER_BOX_PAD;
        assert!((clearance * UNIT - 2.43).abs() < 1e-9);
        for [x, y] in [[2.0, 0.0], [0.0, 2.0], [-2.0, 0.0], [0.0, -2.0]] {
            let mut path = BezPath::new();
            path.move_to((0.0, 0.0));
            path.curve_to((x / 3.0, y / 3.0), (2.0 * x / 3.0, 2.0 * y / 3.0), (x, y));
            let candidates = labels::half_edge_candidates(
                &path,
                Flow::Source,
                metrics,
                HALF_EDGE_POSITION,
                window,
                1.0,
                PLAIN_BAND + HALF_EDGE_GAP,
            )
            .unwrap();
            assert!(!candidates.is_empty());
            for candidate in candidates {
                let anchor = candidate.anchor.unwrap();
                let [ex, ey] = (candidate.bounds.leader_end(anchor))
                    .expect("a straight half's label leaves its leader a line");
                let length = (ex - anchor[0]).hypot(ey - anchor[1]);
                assert!(
                    length >= clearance - 1e-3,
                    "toward {x},{y}: a {:.3}pt leader",
                    length * UNIT
                );
                assert!(
                    (length - LEADER_DOT_REACH) * UNIT > 1.0,
                    "toward {x},{y}: a {:.3}pt leader hides under its {:.4}pt dot",
                    length * UNIT,
                    LEADER_DOT_REACH * UNIT
                );
            }
        }
    }

    #[test]
    fn fixed_momentum_arrows_paint_over_half_edge_leaders() {
        // Legs carry fixed external arrows, and an unlabelled internal edge a
        // fixed internal one; the other internal edge's arrow rides its label.
        let mut scene = bubble(true);
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        scene.edges[2].label = None;
        let typeset = typeset(&scene);
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let drawing = Drawing::new(&scene, &typeset, Laid::new(&run).unwrap()).unwrap();
        let painted = |matches: fn(&Element) -> bool| -> Vec<usize> {
            (drawing.layers.iter().enumerate())
                .filter(|(_, element)| matches(element))
                .map(|(layer, _)| layer)
                .collect()
        };
        let leaders = painted(|element| matches!(element, Element::HalfEdgeLeader { .. }));
        let momenta = painted(|element| matches!(element, Element::Momentum { .. }));
        let labels = painted(|element| matches!(element, Element::Label { .. }));
        assert_eq!((leaders.len(), momenta.len()), (6, 4));
        assert!(leaders.last() < momenta.first());
        assert!(momenta.last() < labels.last());

        let svg = scene.render(&typeset).unwrap();
        assert_eq!(svg.matches("data-linnet-momentum").count(), 4);
        assert!(
            svg.rfind(r#"class="linnet-half-edge-leader""#) < svg.find("data-linnet-momentum"),
            "a momentum arrow under a leader"
        );
    }

    /// The arc fraction of `half`, from its vertex, nearest to `point`, and
    /// the distance to it.
    fn from_vertex(half: &BezPath, flow: Flow, point: [f64; 2]) -> (f64, f64) {
        let points = curves::sample(half, 0.002);
        let mut lengths = vec![0.0];
        for pair in points.windows(2) {
            let step = (pair[1][0] - pair[0][0]).hypot(pair[1][1] - pair[0][1]);
            lengths.push(lengths[lengths.len() - 1] + step);
        }
        let distance = |[x, y]: [f64; 2]| (x - point[0]).hypot(y - point[1]);
        let nearest = (0..points.len())
            .min_by(|&a, &b| distance(points[a]).total_cmp(&distance(points[b])))
            .unwrap();
        let at = lengths[nearest] / lengths[lengths.len() - 1];
        let fraction = match flow {
            Flow::Source => at,
            Flow::Sink => 1.0 - at,
        };
        (fraction, distance(points[nearest]))
    }

    #[test]
    fn ltd_half_edge_leaders_stay_on_the_stubs_of_split_variants() {
        // Gaps wider than any internal edge open the largest split, leaving
        // each half its shortest stub.
        let mut scene = bubble(false);
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        let mut config = EnergyLayerConfig::ltd(vec![
            EnergyContour::partition("0", vec![0]),
            EnergyContour::partition("1", vec![1]),
        ]);
        config.cut_gap = 10.0;
        config.pole_gap = 10.0;
        scene.overlays.energy_layers = Some(config.clone());
        let typeset = typeset(&scene);
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let drawing = Drawing::new(&scene, &typeset, Laid::new(&run).unwrap()).unwrap();
        let drawn = DrawnGraph {
            scene: &scene,
            typeset: &typeset,
            laid: &drawing.laid,
            edges: &drawing.edges,
        };
        let stub = 1.0 - SPLIT_GAP_SHARE;
        let mut paired = 0;
        for (placement, leader) in (drawing.placements.iter())
            .filter(|placement| placement.half_edge.is_some())
            .zip(leaders(&drawing))
        {
            let flow = leader.half_edge;
            let edge = drawn.edge(placement.edge).unwrap();
            let record = drawn.record(edge);
            if record.source.is_none() || record.sink.is_none() {
                continue;
            }
            paired += 1;
            let full = match flow {
                Flow::Source => edge.parts.first(),
                Flow::Sink => edge.parts.last(),
            };
            // Every candidate, not only the chosen one, anchors on the stub.
            for candidate in &placement.candidates {
                let (fraction, off) = from_vertex(full.unwrap(), flow, candidate.anchor.unwrap());
                assert!(
                    off < 0.002 && fraction < stub,
                    "edge {}: {fraction:.3}",
                    record.edge
                );
            }
            // The chosen dot lies on its half in the cut and pole variants.
            let anchor = record.pos.as_ref().map_or([0.0; 2], |pos| [pos.x, pos.y]);
            let dashed = scene.edges[record.edge].stroke.dash != Dash::Solid;
            for (role, gap) in [
                (PoleRole::Cut, config.cut_gap),
                (PoleRole::Surface, config.pole_gap),
            ] {
                let (_, parts) = Drawing::edge_paths(
                    &scene,
                    &typeset,
                    &drawing.laid,
                    record,
                    &drawing.laid.carriers[edge.record],
                    anchor,
                    role.split_gap(gap, config.cut_gap, dashed),
                )
                .unwrap();
                let half = match flow {
                    Flow::Source => parts.first(),
                    Flow::Sink => parts.last(),
                };
                let (fraction, off) = from_vertex(half.unwrap(), flow, leader.anchor);
                assert!(
                    off < 0.002 && fraction < 1.0 - 1e-3,
                    "edge {}: the {flow:?} dot is {off:.4} off its split half, at {fraction:.3}",
                    record.edge
                );
            }
        }
        assert_eq!(paired, 4);
    }

    /// Contact the label search cannot resolve: it flattens painted curves to
    /// this accuracy, and labels meeting this closely (under 0.07pt) look apart.
    const CONTACT: f64 = 0.005;

    /// The overlap of two boxes along both axes; positive in both means they meet.
    fn overlap(a: Bounds, b: Bounds) -> (f64, f64) {
        (
            a.right.min(b.right) - a.left.max(b.left),
            a.top.min(b.top) - a.bottom.max(b.bottom),
        )
    }

    /// What half-edge labels must clear in [`assert_half_edge_labels_clear`].
    #[derive(Clone, Copy, PartialEq)]
    enum Clearance {
        /// Every painted mark and every other label.
        Everything,
        /// Arrowheads, momentum chevrons and vertices only.
        MarksAndVertices,
    }

    /// Assert that every half-edge label of `scene` clears the vertices,
    /// arrowheads and momentum chevrons and, with [`Clearance::Everything`],
    /// the painted lines and patterns, momentum arrows, overlay marks and every
    /// other label of its drawing.
    fn assert_half_edge_labels_clear(
        name: &str,
        scene: &Scene,
        typeset: &Typeset,
        expected: usize,
        clearance: Clearance,
    ) {
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let drawing = Drawing::new(scene, typeset, Laid::new(&run).unwrap()).unwrap();
        let marks: Vec<&Element> = drawing.layers.iter().flat_map(Element::parts).collect();
        let labels: Vec<(Bounds, Option<Flow>)> = marks
            .iter()
            .filter_map(|mark| match mark {
                Element::Label {
                    bounds, half_edge, ..
                } => Some((*bounds, *half_edge)),
                _ => None,
            })
            .collect();
        // Painted strokes and momentum chevrons, sampled densely, with half
        // their width.
        let mut painted: Vec<([f64; 2], f64)> = Vec::new();
        let mut chevrons: Vec<([f64; 2], f64)> = Vec::new();
        let mut boxes: Vec<Bounds> = Vec::new();
        let mut disks: Vec<([f64; 2], f64)> = Vec::new();
        for mark in &marks {
            let (path, width) = match mark {
                Element::Path { path, stroke } => (path, stroke.width),
                Element::Momentum { path, .. } => {
                    // The arrowhead chevron, stroked as `output` paints it.
                    let width = arrow_stroke().width;
                    for pair in CHEVRON.at_end(path).iter().flat_map(|c| c.windows(2)) {
                        for step in 0..=48 {
                            let point = pair[0].lerp(pair[1], f64::from(step) / 48.0);
                            chevrons.push(([point.x, point.y], width / UNIT / 2.0));
                        }
                    }
                    (path, width)
                }
                Element::Triangle(corners) => {
                    let (xs, ys) = (corners.map(|p| p.x), corners.map(|p| p.y));
                    let min = |v: [f64; 3]| v.into_iter().fold(f64::INFINITY, f64::min);
                    let max = |v: [f64; 3]| v.into_iter().fold(f64::NEG_INFINITY, f64::max);
                    boxes.push(Bounds {
                        left: min(xs),
                        right: max(xs),
                        bottom: min(ys),
                        top: max(ys),
                    });
                    continue;
                }
                // Unfilled circles, such as annulus grid rings, paint their outline.
                Element::Circle {
                    at,
                    radius,
                    fill,
                    stroke,
                } => {
                    let width = stroke.as_ref().map_or(0.0, |stroke| stroke.width);
                    for step in 0..360 {
                        let angle = f64::from(step).to_radians();
                        painted.push((
                            [at[0] + radius * angle.cos(), at[1] + radius * angle.sin()],
                            width / UNIT / 2.0,
                        ));
                    }
                    if fill != "none" {
                        disks.push((*at, *radius));
                    }
                    continue;
                }
                Element::Node {
                    at,
                    size,
                    rectangular,
                    stroke,
                    ..
                } => {
                    let reach = stroke.width / UNIT / 2.0;
                    if *rectangular {
                        boxes.push(Bounds {
                            left: at[0] - size.0 - reach,
                            right: at[0] + size.0 + reach,
                            bottom: at[1] - size.1 - reach,
                            top: at[1] + size.1 + reach,
                        });
                    } else {
                        disks.push((*at, size.0 + reach));
                    }
                    continue;
                }
                _ => continue,
            };
            for segment in path.segments() {
                for step in 0..=48 {
                    let point = segment.eval(f64::from(step) / 48.0);
                    painted.push(([point.x, point.y], width / UNIT / 2.0));
                }
            }
        }
        let mut found = 0;
        for (index, &(label, half)) in labels.iter().enumerate() {
            if half.is_none() {
                continue;
            }
            found += 1;
            let strokes = match clearance {
                Clearance::Everything => &painted[..],
                Clearance::MarksAndVertices => &[],
            };
            for &(point, reach) in chevrons.iter().chain(strokes) {
                let reach = reach - CONTACT;
                let outside = point[0] < label.left - reach
                    || point[0] > label.right + reach
                    || point[1] < label.bottom - reach
                    || point[1] > label.top + reach;
                assert!(
                    outside,
                    "{name}: half-edge label {label:?} crosses a stroke at {point:?}"
                );
            }
            for &mark in &boxes {
                let (width, height) = overlap(label, mark);
                assert!(
                    width <= 1e-9 || height <= 1e-9,
                    "{name}: {label:?} covers {mark:?}"
                );
            }
            for &(center, radius) in &disks {
                let dx = center[0] - center[0].clamp(label.left, label.right);
                let dy = center[1] - center[1].clamp(label.bottom, label.top);
                assert!(
                    dx.hypot(dy) >= radius,
                    "{name}: {label:?} covers the disk at {center:?}"
                );
            }
            if clearance == Clearance::MarksAndVertices {
                continue;
            }
            for (other, &(bounds, _)) in labels.iter().enumerate() {
                let (width, height) = overlap(label, bounds);
                assert!(
                    other == index || width <= CONTACT || height <= CONTACT,
                    "{name}: {label:?} overlaps label {bounds:?}"
                );
            }
        }
        assert_eq!(found, expected, "{name}");
    }

    #[test]
    fn combined_half_edge_labels_clear_strokes_vertices_arrows_and_overlays() {
        // `h_12 : μ_12, a_12` at the native label size.
        let wide = page(r#"<g/><a href="linnest-metrics:34,5,5,8"><rect/></a>"#);
        let label = page(r#"<g/><a href="linnest-metrics:10,8,8,12"><rect/></a>"#);
        // Half-edge labels do not lengthen edges, so give each half room for one
        // label: at the default spacing a half is about half as long as the label.
        let combined = |scene: &mut Scene| {
            scene.layout = serde_json::from_value(json!({
                "impred-spacing": 6.0, "impred-external-length": 4.0,
            }))
            .unwrap();
            scene.pages.push(LabelSource::text("h12 : mu12, a12"));
            for edge in &mut scene.edges {
                edge.source_label = Some(1);
                edge.sink_label = Some(1);
            }
            scene
                .typeset(&[label.clone(), label.clone(), wide.clone()])
                .unwrap()
        };
        for momentum in [false, true] {
            let mut scene = bubble(momentum);
            let typeset = combined(&mut scene);
            assert_half_edge_labels_clear(
                &format!("bubble, momentum {momentum}"),
                &scene,
                &typeset,
                6,
                Clearance::Everything,
            );

            // A self-loop's two halves share one vertex.
            let mut looped = bubble(momentum);
            let mut self_loop = looped.graph.edges[2].clone();
            self_loop.id = Some(4);
            self_loop.source = self_loop.sink.clone();
            looped.graph.edges.push(self_loop);
            looped.edges.push(looped.edges[1].clone());
            let typeset = combined(&mut looped);
            assert_half_edge_labels_clear(
                &format!("self-loop, momentum {momentum}"),
                &looped,
                &typeset,
                8,
                Clearance::Everything,
            );

            // The annulus glues the legs across its seam and adds its puncture.
            // Its faint polar grid is a background guide that no label avoids.
            let mut annulus = bubble(momentum);
            annulus.overlays.annulus = Some(AnnulusOverlay {
                show_grid: false,
                ..AnnulusOverlay::default()
            });
            let typeset = combined(&mut annulus);
            assert_half_edge_labels_clear(
                &format!("annulus, momentum {momentum}"),
                &annulus,
                &typeset,
                6,
                Clearance::Everything,
            );

            // At the default spacing a half is about half as long as its label.
            // Labels kept beside the vertex half of their half-edge then need
            // not all clear the neighbouring edges of a vertex, with or without
            // momentum, but none may cover an arrowhead, a chevron or a vertex.
            let mut tight = bubble(momentum);
            let typeset = combined(&mut tight);
            tight.layout = bubble(momentum).layout;
            assert_half_edge_labels_clear(
                &format!("default spacing, momentum {momentum}"),
                &tight,
                &typeset,
                6,
                Clearance::MarksAndVertices,
            );

            // Realistically sized labels at the default spacing, such as the
            // single-mode `h_k` or the tensor index `μ_k`, clear every painted
            // mark, momentum arrow and other label, with or without momentum.
            for (text, metrics) in [("h_k", "9,5,5,8"), ("mu_k", "10,4,4,7")] {
                let narrow = page(&format!(
                    r#"<g/><a href="linnest-metrics:{metrics}"><rect/></a>"#
                ));
                let mut realistic = bubble(momentum);
                realistic.pages.push(LabelSource::text(text));
                for edge in &mut realistic.edges {
                    edge.source_label = Some(1);
                    edge.sink_label = Some(1);
                }
                let typeset = realistic
                    .typeset(&[label.clone(), label.clone(), narrow])
                    .unwrap();
                assert_half_edge_labels_clear(
                    &format!("default spacing {text}, momentum {momentum}"),
                    &realistic,
                    &typeset,
                    6,
                    Clearance::Everything,
                );
            }
        }
    }

    #[test]
    fn half_edge_labels_stay_within_the_window_of_their_half_edge() {
        let narrow = page(r#"<g/><a href="linnest-metrics:9,5,5,8"><rect/></a>"#);
        let label = page(r#"<g/><a href="linnest-metrics:10,8,8,12"><rect/></a>"#);
        for momentum in [false, true] {
            // A bubble with a self-loop, whose two halves share their vertex.
            let mut scene = bubble(momentum);
            let mut self_loop = scene.graph.edges[2].clone();
            self_loop.id = Some(4);
            self_loop.source = self_loop.sink.clone();
            scene.graph.edges.push(self_loop);
            scene.edges.push(scene.edges[1].clone());
            scene.pages.push(LabelSource::text("h_k"));
            for edge in &mut scene.edges {
                edge.source_label = Some(1);
                edge.sink_label = Some(1);
            }
            let typeset = scene
                .typeset(&[label.clone(), label.clone(), narrow.clone()])
                .unwrap();
            let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
            let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
            let drawing = Drawing::new(&scene, &typeset, Laid::new(&run).unwrap()).unwrap();
            let drawn = DrawnGraph {
                scene: &scene,
                typeset: &typeset,
                laid: &drawing.laid,
                edges: &drawing.edges,
            };
            let half_edges: Vec<_> = (drawing.placements.iter().zip(&drawing.chosen))
                .filter_map(|(placement, chosen)| Some((placement, placement.half_edge?, chosen)))
                .collect();
            let leaders = leaders(&drawing);
            assert_eq!(half_edges.len(), 8, "momentum {momentum}");
            assert_eq!(leaders.len(), 8, "momentum {momentum}");
            for ((placement, flow, chosen), leader) in half_edges.into_iter().zip(leaders) {
                assert_eq!(leader.half_edge, flow);
                let parts = &drawn.edge(placement.edge).unwrap().parts;
                let half = match flow {
                    Flow::Source => parts.first(),
                    Flow::Sink => parts.last(),
                }
                .unwrap();
                // The leader's anchor on the half, at an arc fraction from its
                // vertex (a sink half ends at its vertex), stays within the
                // window, `[0.14, 0.85]` from the vertex.
                let (fraction, off) = from_vertex(half, flow, leader.anchor);
                assert!(
                    off < 0.05 && (0.12..=0.88).contains(&fraction),
                    "momentum {momentum}: the {flow:?} label of edge {} is anchored {off:.2} \
                     off its half, {fraction:.2} along it from the vertex",
                    placement.edge
                );
                // A label whose center lies nearest the half outside the window,
                // having stepped out of a crowded vertex, is tied back by a hairline.
                let center = [
                    (chosen.left + chosen.right) / 2.0,
                    (chosen.bottom + chosen.top) / 2.0,
                ];
                let (fraction, _) = from_vertex(half, flow, center);
                assert!(
                    (0.12..=0.88).contains(&fraction) || leader.end.is_some(),
                    "momentum {momentum}: the {flow:?} label of edge {} sits {fraction:.2} \
                     along its half from the vertex without a hairline",
                    placement.edge
                );
            }
        }
    }

    #[test]
    fn fully_trimmed_halves_label_their_untrimmed_chord() {
        let mut scene = bubble(false);
        for edge in &mut scene.edges {
            edge.source_label = Some(0);
            edge.sink_label = Some(0);
        }
        let typeset = typeset(&scene);
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        // Move the whole drawing well away from the origin.
        let shift = [50.0, 40.0];
        let mut laid = Laid::new(&run).unwrap();
        let translate = |point: &mut Option<TypstPoint>| {
            if let Some(point) = point {
                point.x += shift[0];
                point.y += shift[1];
            }
        };
        laid.nodes
            .iter_mut()
            .for_each(|node| translate(&mut node.pos));
        for edge in &mut laid.edges {
            translate(&mut edge.pos);
            translate(&mut edge.label_pos);
        }
        for point in laid.carriers.iter_mut().flatten() {
            point[0] += shift[0];
            point[1] += shift[1];
        }
        // Vertices wider than the internal edges trim both halves away.
        let span = laid.node(0)[0] - laid.node(1)[0];
        for node in &mut scene.nodes {
            node.radius = span.abs();
        }
        let drawing = Drawing::new(&scene, &typeset, laid.clone()).unwrap();
        let internal = &drawing.edges[1].parts;
        assert!(internal.iter().all(|part| curves::length(part) <= ACCURACY));

        let labels: Vec<_> = drawing
            .layers
            .iter()
            .filter_map(|layer| match layer {
                Element::Label {
                    bounds,
                    half_edge: Some(_),
                    ..
                } => Some(*bounds),
                _ => None,
            })
            .collect();
        assert_eq!(labels.len(), 6);
        // Each label sits beside the segment from a vertex to an edge anchor.
        let distance = |p: [f64; 2], a: [f64; 2], b: [f64; 2]| {
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy).max(1e-12))
                .clamp(0.0, 1.0);
            (p[0] - a[0] - t * dx).hypot(p[1] - a[1] - t * dy)
        };
        let chords: Vec<_> = laid
            .edges
            .iter()
            .flat_map(|edge| {
                let anchor = edge.pos.as_ref().map(|p| [p.x, p.y]).unwrap();
                [&edge.source, &edge.sink]
                    .into_iter()
                    .flatten()
                    .map(move |end| (end.node, anchor))
            })
            .map(|(node, anchor)| (laid.node(node), anchor))
            .collect();
        for label in labels {
            let center = [
                (label.left + label.right) / 2.0,
                (label.bottom + label.top) / 2.0,
            ];
            let reach = (label.right - label.left).hypot(label.top - label.bottom);
            assert!(
                chords
                    .iter()
                    .any(|&(vertex, anchor)| distance(center, vertex, anchor) <= reach),
                "half-edge label {label:?} is far from every half-edge"
            );
        }
        // The leaders of the trimmed halves start on their untrimmed chords.
        let drawn = DrawnGraph {
            scene: &scene,
            typeset: &typeset,
            laid: &drawing.laid,
            edges: &drawing.edges,
        };
        let labelled = (drawing.placements.iter()).filter_map(|placement| {
            let parts = &drawn.edge(placement.edge)?.parts;
            match placement.half_edge? {
                Flow::Source => parts.first(),
                Flow::Sink => parts.last(),
            }
        });
        let mut chorded = 0;
        for (Leader { anchor, .. }, half) in leaders(&drawing).into_iter().zip(labelled) {
            if curves::length(half) <= ACCURACY {
                chorded += 1;
                assert!(
                    (chords.iter()).any(|&(vertex, end)| distance(anchor, vertex, end) <= 1e-9),
                    "the leader at {anchor:?} is off every chord"
                );
            }
        }
        assert!(chorded >= 2);
    }

    #[test]
    fn momentum_clearance_moves_fixed_and_labelled_arrows_without_moving_edges() {
        let mut scene = bubble(true);
        let typeset = typeset(&scene);
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let laid = Laid::new(&run).unwrap();
        let before = Drawing::new(&scene, &typeset, laid.clone()).unwrap();
        for edge in &mut scene.edges {
            edge.momentum_offset = 0.7;
        }
        let after = Drawing::new(&scene, &typeset, laid).unwrap();
        let mut arrows = 0;
        for (before, after) in before.layers.iter().zip(&after.layers) {
            match (before, after) {
                (Element::Momentum { path: a, .. }, Element::Momentum { path: b, .. }) => {
                    assert_ne!(a, b);
                    arrows += 1;
                }
                (Element::Carrier { path: a, .. }, Element::Carrier { path: b, .. }) => {
                    assert_eq!(a, b);
                }
                _ => {}
            }
        }
        assert_eq!(arrows, 4);
    }

    #[test]
    fn layered_scene_keeps_dependency_ranks_and_routes_contractions_below_leaves() {
        let mut scene = bubble(false);
        scene.title = None;
        scene.pages.clear();
        let mut node = scene.graph.nodes[0].clone();
        node.statements.clear();
        scene.graph.nodes = (0..4)
            .map(|index| TypstNodeSpec {
                index: Some(index),
                name: Some(format!("n{index}")),
                ..node.clone()
            })
            .collect();
        let mut drawing = scene.nodes[0].clone();
        drawing.rectangular = true;
        drawing.radius = 0.5;
        scene.nodes = vec![drawing; 4];
        // The root deliberately is not node zero. A contraction between the
        // leaves must not put either leaf below its sibling.
        scene.layout = serde_json::from_value(json!({
            "layout-algo": "dot", "layout-roots": [3], "tree-dx": 0.35, "tree-dy": 2.2,
        }))
        .unwrap();
        scene.layout_edges = Some(vec![0, 1, 2, 3]);
        let endpoint = |node, compass: &str| {
            Some(TypstEndpointSpec {
                node,
                compass: Some(compass.into()),
                id: None,
                statement: None,
                data: None,
                port_label: None,
                in_subgraph: false,
                route_points: vec![],
            })
        };
        let template = scene.graph.edges[1].clone();
        scene.graph.edges = [
            (endpoint(0, "n"), endpoint(3, "s")),
            (endpoint(1, "n"), endpoint(0, "s")),
            (endpoint(2, "n"), endpoint(0, "s")),
            (endpoint(3, "n"), None),
            (endpoint(1, "s"), endpoint(2, "s")),
            (endpoint(2, "s"), None),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (source, sink))| TypstEdgeSpec {
            id: Some(index),
            source,
            sink,
            statements: [(
                "route".into(),
                if index < 4 { "direct" } else { "hobby-through" }.into(),
            )]
            .into(),
            ..template.clone()
        })
        .collect();
        let mut edge = scene.edges[0].clone();
        edge.pattern = None;
        edge.label = None;
        scene.edges = vec![edge; 6];
        let typeset = scene.typeset(&[]).unwrap();
        let mut spec = scene.graph.clone();
        for node in &mut spec.nodes {
            node.statements.extend([
                ("layout-width".into(), "1".into()),
                ("layout-height".into(), "1".into()),
            ]);
        }
        let laid = Laid::layered(
            &mut TypstGraph::from_spec(spec).unwrap(),
            &scene.layout,
            scene.layout_edges.as_ref(),
        )
        .unwrap();
        assert!(laid.node(3)[1] > laid.node(0)[1]);
        assert!(laid.node(0)[1] > laid.node(1)[1]);
        assert_eq!(laid.node(1)[1], laid.node(2)[1]);
        assert_ne!(laid.node(1)[0], laid.node(2)[0]);
        for (index, record) in laid.edges.iter().enumerate() {
            let pos = record.pos.as_ref().unwrap();
            let (path, _) = Drawing::edge_paths(
                &scene,
                &typeset,
                &laid,
                record,
                &laid.carriers[index],
                [pos.x, pos.y],
                SplitGap::default(),
            )
            .unwrap();
            let cubics = curves::cubics(&path);
            assert!(!cubics.is_empty());
            let source = record.source.as_ref().unwrap();
            let center = laid.node(source.node);
            assert!((cubics[0].p0.x - center[0]).abs() < 1e-9);
            let sign = if index < 4 { 1.0 } else { -1.0 };
            assert!((cubics[0].p0.y - center[1] - sign * 0.5).abs() < 1e-9);
            if index < 3 {
                assert!((cubics[0].p1.x - cubics[0].p0.x).abs() < 1e-9);
                assert!(cubics[0].p1.y > cubics[0].p0.y);
            } else if index == 4 {
                assert!(cubics.iter().any(|c| c.p3.y < center[1] - 0.5));
            } else if index == 5 {
                // A free tensor slot must leave below its box, not double back
                // through it or turn a collinear Hobby guide into a huge loop.
                assert!(cubics.last().unwrap().p3.y < cubics[0].p0.y);
                assert!(curves::length(&path) < (laid.node(3)[1] - center[1]).abs());
            }
        }
        // Enabling force-label feedback must not relax away the selected ranks.
        let expected = scene.render(&typeset).unwrap();
        scene.label_feedback = true;
        assert_eq!(scene.render(&typeset).unwrap(), expected);
        assert!(expected.contains("#linnet-node-3?"));
    }

    #[test]
    fn feedback_emits_the_same_svg_as_serializing_every_pass() {
        // Keep an eager reference to check both painting order and selection:
        // later rejected/tied passes must still drive the next warm layout.
        fn eager(scene: &Scene, typeset: &Typeset) -> (String, Vec<(usize, usize, usize)>) {
            let mut spec = scene.graph.clone();
            for (node, drawing) in spec.nodes.iter_mut().zip(&scene.nodes) {
                let (w, h) = drawing.size(typeset);
                node.statements
                    .insert("layout-width".into(), (2.0 * w).to_string());
                node.statements
                    .insert("layout-height".into(), (2.0 * h).to_string());
            }
            let graph = TypstGraph::from_spec(spec).unwrap();
            let mut run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
            let mut drawing = Drawing::new(scene, typeset, Laid::new(&run).unwrap()).unwrap();
            let mut scores = vec![drawing.score()];
            let (mut best, mut svg) = (drawing.score(), drawing.svg(scene, typeset).unwrap());
            for _ in 0..FEEDBACK_PASSES {
                if drawing.overlaps.0 == 0 {
                    break;
                }
                run.layout.labels = drawing.pinned_labels(&run);
                run.layout
                    .solve(ImpredConfig {
                        labels: true,
                        warm_start: FEEDBACK_WARM,
                        steps: FEEDBACK_STEPS,
                        ..run.config
                    })
                    .unwrap();
                drawing = Drawing::new(scene, typeset, Laid::new(&run).unwrap()).unwrap();
                let rendered = drawing.svg(scene, typeset).unwrap();
                scores.push(drawing.score());
                if drawing.score() < best {
                    best = drawing.score();
                    svg = rendered;
                }
            }
            (svg, scores)
        }

        let mut continued_after_rejection = false;
        for momentum in [false, true] {
            for (width, height) in [(10.0, 9.0), (80.0, 9.0), (80.0, 36.0), (140.0, 60.0)] {
                let mut scene = bubble(momentum);
                scene.label_feedback = true;
                let mut typeset = typeset(&scene);
                typeset.pages[0].metrics.width = width;
                typeset.pages[0].metrics.height = height;
                let (expected, scores) = eager(&scene, &typeset);
                continued_after_rejection |= (1..scores.len().saturating_sub(1))
                    .any(|i| scores[i] >= *scores[..i].iter().min().unwrap());
                assert_eq!(scene.render(&typeset).unwrap(), expected, "{scores:?}");
            }
        }
        assert!(
            continued_after_rejection,
            "exercise another feedback pass after rejecting a drawing"
        );
    }

    #[test]
    fn declarative_cut_seam_and_annulus_overlays_render_cleanly() {
        let mut strip = bubble(true);
        strip.overlays.seam_cuts = Some(SeamOverlay::default());
        strip.overlays.cuts.push(CutOverlay::new(vec![1, 2]));
        let ts = typeset(&strip);
        let strip_svg = strip.render(&ts).unwrap();
        assert!(strip_svg.contains(crate::overlays::COLOR_CUT));
        assert!(strip_svg.contains(crate::overlays::COLOR_SEAM));
        assert!(strip_svg.contains("<circle "));

        let mut ann = bubble(true);
        ann.overlays.annulus = Some(AnnulusOverlay::default());
        ann.overlays.cuts.push(CutOverlay::new(vec![1, 2]));
        let ann_svg = ann.render(&ts).unwrap();
        assert!(ann_svg.contains(crate::overlays::COLOR_CUT));
        assert!(ann_svg.contains(crate::overlays::COLOR_SEAM));
        // Polar reference grid rings + central puncture rendered.
        assert!(ann_svg.matches("<circle ").count() >= 5);
    }

    /// The marks of a cut are grouped under the anchor ids of the edges they cross,
    /// so viewers can replace them without guessing from their paint.
    #[test]
    fn cut_overlays_are_grouped_under_the_ids_of_their_edges() {
        let mut scene = bubble(false);
        scene.edges[1].details.insert("edge", 12);
        scene.edges[1].stroke.dash = Dash::Dashed(2.6, 3.8);
        let uncut = scene.render(&typeset(&scene)).unwrap();
        assert!(uncut.contains("stroke-dasharray"));
        assert!(!uncut.contains("data-linnet-cut"));

        scene.overlays.cuts.push(CutOverlay::new(vec![1, 2]));
        // The strip's cut has its own puncture; the annulus shares the seam's.
        for (annulus, marks) in [(None, 5), (Some(AnnulusOverlay::default()), 2)] {
            scene.overlays.annulus = annulus;
            let svg = scene.render(&typeset(&scene)).unwrap();
            let svg = Scene::interactive_svg_markup(&svg).unwrap();
            let document = Document::parse(&svg).unwrap();
            let groups: Vec<_> = document
                .descendants()
                .filter(|node| node.attribute("data-linnet-cut-overlay") == Some("true"))
                .collect();
            let [cut] = groups[..] else {
                panic!("one group per cut: {svg}");
            };
            assert_eq!(cut.attribute("data-linnet-cut-edges"), Some("2,12"));
            assert_eq!(cut.children().count(), marks);
            for id in ["2", "12"] {
                assert!(document.descendants().any(|node| {
                    node.attribute("data-linnet-kind") == Some("edge")
                        && node.attribute("data-linnet-id") == Some(id)
                }));
            }
            // The group holds every mark of the cut and nothing of the graph.
            assert!(document
                .descendants()
                .filter(|node| {
                    node.attribute("stroke") == Some(crate::overlays::COLOR_CUT)
                        || node.attribute("fill") == Some(crate::overlays::COLOR_CUT)
                })
                .all(|node| node.parent() == Some(cut)));
            assert!(cut.descendants().skip(1).all(|node| {
                node.attribute("stroke") == Some(crate::overlays::COLOR_CUT)
                    && !node.has_attribute("data-linnet-node")
            }));
        }
    }

    /// The bubble's layout and every edge drawn with an open `gap`.
    fn drawn_bubble(scene: &Scene, typeset: &Typeset, gap: f64) -> (Laid, Vec<DrawnEdge>) {
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let laid = Laid::new(&run).unwrap();
        let edges = laid
            .edges
            .iter()
            .enumerate()
            .map(|(record, edge)| {
                let anchor = edge.pos.as_ref().map_or([0.0; 2], |p| [p.x, p.y]);
                let carrier = &laid.carriers[record];
                let (_, parts) = Drawing::edge_paths(
                    scene,
                    typeset,
                    &laid,
                    edge,
                    carrier,
                    anchor,
                    SplitGap::new(gap),
                )
                .unwrap();
                DrawnEdge { record, parts }
            })
            .collect();
        (laid, edges)
    }

    fn contains(path: &BezPath, point: [f64; 2]) -> bool {
        path.winding(Point::new(point[0], point[1])) != 0
    }

    #[test]
    fn regions_enclose_curved_internal_edges_and_end_half_edges_at_the_split() {
        let scene = bubble(false);
        let typeset = typeset(&scene);
        let (laid, edges) = drawn_bubble(&scene, &typeset, 0.0);
        let drawn = DrawnGraph {
            scene: &scene,
            typeset: &typeset,
            laid: &laid,
            edges: &edges,
        };
        let (a, b) = (drawn.center(0), drawn.center(1));
        // Each bubble arc bends away from the chord; its middle is the apex.
        let apexes: Vec<[f64; 2]> = [1, 2]
            .iter()
            .map(|&edge| {
                let frame = curves::end_frame(&drawn.edge(edge).unwrap().parts[0], false);
                frame.unwrap().point
            })
            .collect();
        let chord = |p: [f64; 2]| {
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            ((p[0] - a[0]) * dy - (p[1] - a[1]) * dx).abs() / dx.hypot(dy)
        };
        assert!(apexes.iter().all(|&apex| chord(apex) > 0.2), "{apexes:?}");

        let internal = drawn
            .region(&[0, 1], RegionScope::Internal, None, 0.35)
            .unwrap();
        assert_eq!(
            (internal.nodes.as_slice(), internal.edges.as_slice()),
            (&[0, 1][..], &[1, 2][..])
        );
        for point in [a, b, apexes[0], apexes[1]] {
            assert!(contains(&internal.path, point), "{point:?}");
        }
        assert!(curves::cubics(&internal.path).len() >= 4);

        // Node 0's partition owns the left leg and both source halves, and
        // stops where the sink halves of node 1 begin.
        let partition = drawn
            .region(&[0], RegionScope::HalfEdges, None, 0.3)
            .unwrap();
        assert_eq!(partition.edges, vec![0, 1, 2]);
        assert!(contains(&partition.path, a));
        assert!(!contains(&partition.path, b));
        for edge in [1, 2] {
            let parts = &drawn.edge(edge).unwrap().parts;
            let source = curves::sample(&parts[0], 0.05);
            let sink = curves::sample(&parts[1], 0.05);
            assert!(contains(&partition.path, source[source.len() / 2]));
            assert!(!contains(&partition.path, sink[sink.len() * 3 / 4]));
        }
    }

    #[test]
    fn region_bands_and_pole_cuts_render_as_vector_overlays() {
        let mut scene = bubble(false);
        let labels = typeset(&scene);
        let mut region = RegionOverlay::new(vec![0, 1], 0.45);
        region.id = Some("E<1>".to_owned());
        region.level = 2;
        let mut hidden = RegionOverlay::new(vec![1], 0.3);
        hidden.hidden = true;
        hidden.stroke = None;
        scene.overlays.regions = vec![region, hidden];
        scene.overlays.parallel_bands = vec![
            ParallelBandOverlay::new(2, BandFlow::Both, 0.25, "#2563eb"),
            ParallelBandOverlay {
                surface_id: Some("7".to_owned()),
                ..ParallelBandOverlay::new(1, BandFlow::Sink, -0.25, "#16a34a")
            },
        ];
        let mut pole = PoleCutOverlay::cut(2, -1, 1);
        pole.order = 2;
        scene.overlays.pole_cuts = vec![pole, PoleCutOverlay::surface(1, 1, 0)];
        let svg = scene.render(&labels).unwrap();
        assert!(!svg.contains("feMorphology") && !svg.contains("<filter"));
        let document = Document::parse(&svg).unwrap();

        let regions: Vec<_> = document
            .descendants()
            .filter(|node| node.attribute("data-linnet-region") == Some("true"))
            .collect();
        let [shown, hidden] = regions[..] else {
            panic!("two regions: {svg}");
        };
        assert_eq!(shown.attribute("data-region-id"), Some("E<1>"));
        assert_eq!(shown.attribute("data-region-level"), Some("2"));
        assert_eq!(shown.attribute("data-region-nodes"), Some("0,1"));
        assert_eq!(shown.attribute("data-region-edges"), Some("1,2"));
        assert_eq!(shown.attribute("fill-rule"), Some("evenodd"));
        assert!(shown.attribute("d").unwrap().contains('C'));
        assert!(shown.attribute("style").is_none());
        assert_eq!(hidden.attribute("style"), Some("display:none"));
        assert_eq!(hidden.attribute("stroke"), Some("none"));
        assert_eq!(hidden.attribute("data-region-nodes"), Some("1"));
        // Regions lie behind every edge.
        let first_edge = document
            .descendants()
            .position(|node| node.attribute("data-linnet-carrier").is_some())
            .unwrap();
        let region_at = document
            .descendants()
            .position(|node| node == hidden)
            .unwrap();
        assert!(region_at < first_edge);

        let bands: Vec<_> = document
            .descendants()
            .filter(|node| node.attribute("data-linnet-band") == Some("true"))
            .collect();
        assert_eq!(bands.len(), 2);
        assert_eq!(bands[0].attribute("data-band-edge"), Some("2"));
        assert_eq!(bands[0].attribute("data-band-flow"), Some("both"));
        assert_eq!(bands[1].attribute("data-band-flow"), Some("sink"));
        assert_eq!(bands[1].attribute("data-band-surface"), Some("7"));
        for band in &bands {
            let path = band.first_element_child().unwrap();
            assert!(path.attribute("d").unwrap().contains('C'));
            assert_eq!(path.attribute("stroke-width"), Some("2.4"));
        }
        // The split edge 2 paints two parallel runs, one per half.
        assert_eq!(
            bands[0]
                .first_element_child()
                .unwrap()
                .attribute("d")
                .unwrap()
                .matches('M')
                .count(),
            2
        );

        let poles: Vec<_> = document
            .descendants()
            .filter(|node| node.attribute("data-linnet-pole") == Some("true"))
            .collect();
        let [cut, surface] = poles[..] else {
            panic!("two pole markers: {svg}");
        };
        assert_eq!(cut.attribute("data-pole-edge"), Some("2"));
        assert_eq!(cut.attribute("data-pole-sign"), Some("-1"));
        assert_eq!(cut.attribute("data-pole-role"), Some("cut"));
        assert_eq!(cut.attribute("data-boundary-incidence"), Some("1"));
        assert_eq!(cut.attribute("data-gap-width"), Some("0.58"));
        assert_eq!(cut.attribute("data-pole-order"), Some("2"));
        let chevrons: Vec<_> = cut.children().filter(|n| n.has_tag_name("path")).collect();
        assert_eq!(chevrons.len(), 2);
        for chevron in chevrons {
            assert_eq!(chevron.attribute("d").unwrap().matches('L').count(), 2);
        }
        assert!(cut
            .children()
            .any(|node| node.has_tag_name("text") && node.text() == Some("order 2")));
        assert_eq!(surface.attribute("data-pole-role"), Some("surface"));
        assert_eq!(surface.attribute("data-boundary-incidence"), Some("0"));
        for tick in surface.children().filter(|n| n.has_tag_name("path")) {
            assert_eq!(tick.attribute("d").unwrap().matches('L').count(), 1);
        }

        // Pole cuts open Kurvst split gaps on their edges, no masks.
        assert!(!svg.contains("<mask"));
        let gaps = overlays::cut_edge_gaps(&scene);
        assert_eq!(
            gaps.get(&2).map(|gap| gap.width),
            Some(PoleCutOverlay::CUT_GAP)
        );
        assert_eq!(
            gaps.get(&1).map(|gap| gap.width),
            Some(PoleCutOverlay::POLE_GAP)
        );
        let (_, edges) = drawn_bubble(&scene, &labels, PoleCutOverlay::CUT_GAP);
        let parts = &edges.iter().find(|e| e.record == 2).unwrap().parts;
        let open = curves::end_frame(&parts[0], false).unwrap().point;
        let close = curves::end_frame(&parts[1], true).unwrap().point;
        let opening = (open[0] - close[0]).hypot(open[1] - close[1]);
        assert!(opening > 0.5 && opening <= 0.58 + 1e-6, "{opening}");

        // Bands never cover the particle-flow arrowhead of edge 2.
        let arrowhead = document
            .descendants()
            .position(|node| {
                node.has_tag_name("path") && node.attribute("fill") == Some(output::INK)
            })
            .unwrap();
        let last_band = document
            .descendants()
            .position(|node| node == bands[1])
            .unwrap();
        assert!(arrowhead > last_band, "{arrowhead} <= {last_band}");
        // Their stroked outlines are label obstacles; hidden ones are not.
        let drawn = drawn_bubble(&scene, &labels, 0.0);
        let graph = DrawnGraph {
            scene: &scene,
            typeset: &labels,
            laid: &drawn.0,
            edges: &drawn.1,
        };
        let outlines = overlays::region_elements(&graph);
        assert_eq!(outlines.len(), 2);
        assert_eq!(overlays::region_strokes(&outlines).len(), 1);
    }

    #[test]
    fn dashed_cuts_and_inspected_poles_keep_distinct_gaps() {
        let mut scene = bubble(false);
        for edge in [1, 2] {
            scene.edges[edge].stroke.dash = Dash::Dashed(2.6, 3.8);
        }
        scene.overlays.pole_cuts = vec![
            PoleCutOverlay::cut(2, 1, 1),
            PoleCutOverlay::surface(1, 1, 1),
        ];
        let gaps = overlays::cut_edge_gaps(&scene);
        assert_eq!(gaps.get(&2).map(|gap| gap.width), Some(0.78));
        assert_eq!(gaps.get(&1).map(|gap| gap.width), Some(0.34));
        // The painted split faces are as far apart as the gaps.
        let labels = typeset(&scene);
        let svg = scene.render(&labels).unwrap();
        let document = Document::parse(&svg).unwrap();
        for (edge, gap) in [("2", 0.78), ("1", 0.34)] {
            let marker = document
                .descendants()
                .find(|node| node.attribute("data-pole-edge") == Some(edge))
                .unwrap();
            let tips: Vec<Point> = marker
                .children()
                .filter(|node| node.has_tag_name("path"))
                .map(|face| {
                    // The chevron tip: the middle point of `M L L`.
                    let path = BezPath::from_svg(face.attribute("d").unwrap()).unwrap();
                    match path.elements()[1] {
                        kurbo::PathEl::LineTo(tip) => tip,
                        _ => panic!("a chevron"),
                    }
                })
                .collect();
            let [open, close] = tips[..] else {
                panic!("two faces on {edge}");
            };
            // Both chevrons point along the edge: their tips are one gap apart.
            let opening = open.distance(close) / UNIT;
            assert!((opening - gap).abs() < 0.1, "{edge}: {opening} vs {gap}");
        }
    }

    #[test]
    fn short_edges_keep_both_split_halves_between_large_vertices() {
        // A straight edge of length 2 between vertices trimming 0.8 each: a
        // dashed cut gap of 0.78 would swallow both halves.
        let mut curve = BezPath::new();
        curve.move_to((0.0, 0.0));
        curve.curve_to((2.0 / 3.0, 0.0), (4.0 / 3.0, 0.0), (2.0, 0.0));
        let (_, parts) = Drawing::split_edge(&curve, 0.8, 0.8, true, SplitGap::new(0.78)).unwrap();
        let [source, sink] = &parts[..] else {
            panic!("two halves");
        };
        let open = curves::end_frame(source, false).unwrap().point;
        let close = curves::end_frame(sink, true).unwrap().point;
        assert!(curves::length(source) > 0.05 && curves::length(sink) > 0.05);
        let opening = close[0] - open[0];
        assert!(
            opening > 0.0 && opening <= SPLIT_GAP_SHARE * 0.4 + 2.0 * ACCURACY,
            "{opening}"
        );
        // Long edges keep the requested gap.
        let (_, parts) = Drawing::split_edge(&curve, 0.1, 0.1, true, SplitGap::new(0.78)).unwrap();
        let open = curves::end_frame(&parts[0], false).unwrap().point;
        let close = curves::end_frame(&parts[1], true).unwrap().point;
        assert!((close[0] - open[0] - 0.78).abs() < 2.0 * ACCURACY);

        // The same short dashed edge, cut and inspected: the pole shrinks with
        // the cut instead of both collapsing onto the cap.
        let opening = |role: PoleRole, gap| {
            let split = role.split_gap(gap, PoleCutOverlay::CUT_GAP, true);
            let (_, parts) = Drawing::split_edge(&curve, 0.8, 0.8, true, split).unwrap();
            let [source, sink] = &parts[..] else {
                panic!("two halves");
            };
            assert!(curves::length(source) > 0.05 && curves::length(sink) > 0.05);
            curves::end_frame(sink, true).unwrap().point[0]
                - curves::end_frame(source, false).unwrap().point[0]
        };
        let cut = opening(PoleRole::Cut, PoleCutOverlay::CUT_GAP);
        let pole = opening(PoleRole::Surface, PoleCutOverlay::POLE_GAP);
        assert!(
            (cut - SPLIT_GAP_SHARE * 0.4).abs() < 2.0 * ACCURACY,
            "{cut}"
        );
        assert!(cut > pole && pole < cut * 0.6, "{cut} vs {pole}");
        let nominal = PoleRole::Surface.effective_gap(PoleCutOverlay::POLE_GAP, true)
            / PoleRole::Cut.effective_gap(PoleCutOverlay::CUT_GAP, true);
        assert!((pole / cut - nominal).abs() < 0.02, "{}", pole / cut);

        // Rendered: huge vertices on a dashed bubble with a cut and an LTD bank
        // still give every variant both halves and finite split faces.
        let mut scene = bubble(false);
        for node in &mut scene.nodes {
            node.radius = 0.9;
        }
        scene.edges[2].stroke.dash = Dash::Dashed(2.6, 3.8);
        scene.overlays.pole_cuts = vec![PoleCutOverlay::cut(2, 1, 1)];
        scene.overlays.energy_layers =
            Some(EnergyLayerConfig::ltd(vec![EnergyContour::partition(
                "0",
                vec![0],
            )]));
        let labels = typeset(&scene);
        let svg = scene.render(&labels).unwrap();
        let document = Document::parse(&svg).unwrap();
        let halves: Vec<_> = document
            .descendants()
            .filter(|node| node.has_attribute("data-ltd-halfedge"))
            .collect();
        assert_eq!(halves.len(), 2 * 3 * 2 + 2);
        for half in halves {
            let path = BezPath::from_svg(half.attribute("d").unwrap()).unwrap();
            assert!(curves::length(&path) > 1e-3, "{:?}", half.attributes());
        }
        let frame = document
            .descendants()
            .find(|node| node.attribute("data-midpoint-edge") == Some("2"))
            .unwrap();
        for key in ["data-cut-src-x", "data-cut-snk-y", "data-pole-src-angle"] {
            let value: f64 = frame.attribute(key).unwrap().parse().unwrap();
            assert!(value.is_finite(), "{key}");
        }
        let marker = document
            .descendants()
            .find(|node| node.attribute("data-pole-edge") == Some("2"))
            .unwrap();
        assert_eq!(
            marker
                .children()
                .filter(|node| node.has_tag_name("path"))
                .count(),
            2
        );
    }

    #[test]
    fn asymmetric_trims_split_paired_edges_at_the_visible_middle() {
        // Length 2, trimmed 1.1 at the source and 0.2 at the sink: the source
        // trim passes the untrimmed middle, yet 0.7 stays visible.
        let mut curve = BezPath::new();
        curve.move_to((0.0, 0.0));
        curve.curve_to((2.0 / 3.0, 0.0), (4.0 / 3.0, 0.0), (2.0, 0.0));
        let (_, parts) = Drawing::split_edge(&curve, 1.1, 0.2, true, SplitGap::new(0.3)).unwrap();
        let [source, sink] = &parts[..] else {
            panic!("two halves");
        };
        let (source_length, sink_length) = (curves::length(source), curves::length(sink));
        let tolerance = 2.0 * ACCURACY;
        assert!((source_length - 0.2).abs() < tolerance, "{source_length}");
        assert!((sink_length - 0.2).abs() < tolerance, "{sink_length}");
        let open = curves::end_frame(source, false).unwrap().point;
        let close = curves::end_frame(sink, true).unwrap().point;
        assert!((open[0] - 1.3).abs() < tolerance && (close[0] - 1.6).abs() < tolerance);

        // Rendered: one vertex past the middle of a bubble edge, the other
        // small. The LTD bank still frames the middle and every split face.
        let mut scene = bubble(false);
        let labels = typeset(&scene);
        let (laid, _) = drawn_bubble(&scene, &labels, 0.0);
        let record = laid.edges.iter().position(|edge| edge.edge == 2).unwrap();
        let length = curves::length(&curves::routed_curve(&laid.carriers[record]).unwrap());
        scene.nodes[0].radius = 0.55 * length;
        scene.nodes[1].radius = 0.1 * length;
        scene.edges[2].stroke.dash = Dash::Dashed(2.6, 3.8);
        scene.overlays.energy_layers =
            Some(EnergyLayerConfig::ltd(vec![EnergyContour::partition(
                "0",
                vec![0],
            )]));
        let svg = scene.render(&labels).unwrap();
        let document = Document::parse(&svg).unwrap();
        let frame = document
            .descendants()
            .find(|node| node.attribute("data-midpoint-edge") == Some("2"))
            .expect("a midpoint frame");
        for face in ["cut-src", "cut-snk", "pole-src", "pole-snk"] {
            for axis in ["x", "y", "angle"] {
                let key = format!("data-{face}-{axis}");
                let value: f64 = frame.attribute(key.as_str()).unwrap().parse().unwrap();
                assert!(value.is_finite(), "{key}");
            }
        }
        for half in document.descendants().filter(|node| {
            node.attribute("data-edge") == Some("2") && node.has_attribute("data-ltd-halfedge")
        }) {
            let path = BezPath::from_svg(half.attribute("d").unwrap()).unwrap();
            assert!(curves::length(&path) > 1e-3, "{:?}", half.attributes());
        }
    }

    #[test]
    fn energy_label_guards_reserve_outer_outlines_and_pole_marks() {
        let scene = bubble(false);
        let labels = typeset(&scene);
        let (laid, edges) = drawn_bubble(&scene, &labels, 0.0);
        let graph = DrawnGraph {
            scene: &scene,
            typeset: &labels,
            laid: &laid,
            edges: &edges,
        };
        // An LTD explorer paints a marker across the middle of each internal
        // edge: its opened cut and both chevrons stay free of labels. Without
        // partitions, it has no outline to guard.
        let guards = energy::label_guards(&graph, &EnergyLayerConfig::ltd(Vec::new())).unwrap();
        assert!(guards.strokes.is_empty());
        assert_eq!(guards.obstacles.len(), 2);
        for (obstacle, edge) in guards.obstacles.iter().zip([1, 2]) {
            let [x, y] = curves::end_frame(&graph.edge(edge).unwrap().parts[0], false)
                .unwrap()
                .point;
            let reach = PoleCutOverlay::CUT_GAP / 2.0 + 2.4 / UNIT;
            assert!(obstacle.left < x - reach && obstacle.right > x + reach);
            assert!(obstacle.bottom < y - reach && obstacle.top > y + reach);
        }
        // A CFF explorer's outer perimeter: one stroke per level a maximal
        // vertex set is drawn at; the nested set adds none.
        let cff = EnergyLayerConfig::cff(vec![
            EnergyContour::surface("a", vec![0, 1], 0),
            EnergyContour::surface("b", vec![0], 3),
            EnergyContour::surface("a", vec![1, 0], 1),
        ]);
        let guards = energy::label_guards(&graph, &cff).unwrap();
        assert!(guards.obstacles.is_empty());
        let extents: Vec<Rect> = guards
            .strokes
            .iter()
            .map(|stroke| stroke.path.bounding_box())
            .collect();
        assert_eq!(extents.len(), 2);
        assert!(extents[0].area() < extents[1].area());
        // Separate vertices' outlines cut across the edges between them, whose
        // labels cannot clear those crossings; the shared perimeter encloses
        // every internal edge instead.
        let apart = EnergyLayerConfig::cff(vec![
            EnergyContour::surface("v0", vec![0], 0),
            EnergyContour::surface("v1", vec![1], 0),
        ]);
        let guards = energy::label_guards(&graph, &apart).unwrap();
        assert_eq!(guards.strokes.len(), 1);
        let perimeter = &guards.strokes[0].path;
        for edge in [1, 2] {
            let [x, y] = curves::end_frame(&graph.edge(edge).unwrap().parts[0], false)
                .unwrap()
                .point;
            assert_ne!(perimeter.winding(Point::new(x, y)), 0);
            let single = graph
                .region(&[0], RegionScope::Internal, None, 0.6)
                .unwrap();
            assert_eq!(single.path.winding(Point::new(x, y)), 0);
        }
        // An explorer's guarded outlines add their own strokes, cut-ins and
        // all: the outline around v0 alone leaves v1 outside.
        let mut opening = EnergyContour::surface("v0", vec![0], 0);
        opening.guard = true;
        let guarded =
            EnergyLayerConfig::cff(vec![opening, EnergyContour::surface("v1", vec![1], 0)]);
        let guards = energy::label_guards(&graph, &guarded).unwrap();
        assert_eq!(guards.strokes.len(), 2);
        let own = &guards.strokes[1].path;
        let [x0, y0] = laid.node(0);
        let [x1, y1] = laid.node(1);
        assert_ne!(own.winding(Point::new(x0, y0)), 0);
        assert_eq!(own.winding(Point::new(x1, y1)), 0);
        // LTD partitions share a perimeter too, around every half-edge their
        // vertices own; the pole marks stay reserved.
        let ltd = EnergyLayerConfig::ltd(vec![
            EnergyContour::partition("0", vec![0]),
            EnergyContour::partition("1", vec![1]),
        ]);
        let guards = energy::label_guards(&graph, &ltd).unwrap();
        assert_eq!((guards.strokes.len(), guards.obstacles.len()), (1, 2));
        let perimeter = &guards.strokes[0].path;
        for edge in [1, 2] {
            let [x, y] = curves::end_frame(&graph.edge(edge).unwrap().parts[0], false)
                .unwrap()
                .point;
            assert_ne!(perimeter.winding(Point::new(x, y)), 0);
        }
    }

    #[test]
    fn leg_labels_step_past_outlines_crossing_their_tips() {
        let legs = |scene: &Scene| {
            let labels = typeset(scene);
            let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
            let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
            let drawing = Drawing::new(scene, &labels, Laid::new(&run).unwrap()).unwrap();
            drawing
                .placements
                .iter()
                .filter(|placement| [0, 3].contains(&placement.edge))
                .map(|placement| placement.candidates.len())
                .collect::<Vec<_>>()
        };
        let mut scene = bubble(false);
        assert_eq!(legs(&scene), vec![1, 1]);
        scene.overlays.regions = vec![RegionOverlay::new(vec![0, 1], 0.45)];
        assert_eq!(legs(&scene), vec![labels::CROWDED_ENDPOINT_TIERS.len(); 2]);
    }

    #[test]
    fn momentum_labels_step_past_outlines_along_their_arrows() {
        let candidates = |scene: &Scene| {
            let labels = typeset(scene);
            let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
            let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
            let drawing = Drawing::new(scene, &labels, Laid::new(&run).unwrap()).unwrap();
            drawing
                .placements
                .iter()
                .find(|placement| placement.arrow_carriers.is_some())
                .map(|placement| placement.candidates.len())
                .unwrap()
        };
        let mut scene = bubble(true);
        let open = candidates(&scene);
        scene.overlays.regions = vec![RegionOverlay::new(vec![0, 1], 0.45)];
        let crowded = candidates(&scene);
        // Each extra tier adds the same sparse positions on both sides.
        let extra = labels::CROWDED_MOMENTUM_TIERS.len() - labels::MOMENTUM_TIERS.len();
        assert!(crowded > open);
        assert_eq!((crowded - open) % extra, 0);
    }

    #[test]
    fn energy_banks_are_built_once_for_the_chosen_drawing() {
        let mut scene = bubble(true);
        scene.overlays.energy_layers = Some(EnergyLayerConfig::cff(vec![
            EnergyContour::surface("outer", vec![0, 1], 1),
            EnergyContour::surface("inner", vec![0], 0),
            EnergyContour::surface("outer", vec![0, 1], 0),
        ]));
        let labels = typeset(&scene);
        let graph = TypstGraph::from_spec(scene.graph.clone()).unwrap();
        let run = ImpredRun::seeded(graph, &Value::Object(scene.layout.clone())).unwrap();
        let drawing = Drawing::new(&scene, &labels, Laid::new(&run).unwrap()).unwrap();
        // Layout passes only trace the outer perimeter, for label placement.
        assert!(!drawing
            .layers
            .iter()
            .any(|element| matches!(element, Element::Bank { .. })));
        let svg = drawing.svg(&scene, &labels).unwrap();
        let document = Document::parse(&svg).unwrap();
        let contours: Vec<_> = document
            .descendants()
            .filter(|node| node.has_attribute("data-contour-surface"))
            .collect();
        assert_eq!(contours.len(), 3);
        assert_eq!(svg, scene.render(&labels).unwrap());
        // The bank belongs to the chosen pass's own layout.
        let graph = DrawnGraph {
            scene: &scene,
            typeset: &labels,
            laid: &drawing.laid,
            edges: &drawing.edges,
        };
        let config = scene.overlays.energy_layers.as_ref().unwrap();
        let fresh = energy::bank(&graph, config).unwrap();
        assert_eq!(
            output::svg(&labels, &drawing.layers, Some(&fresh), &drawing.targets),
            svg
        );
    }

    /// Every bank outline carrying `key` lies inside the canvas, so the initial
    /// camera shows it unclipped. Returns their bounds and the viewBox.
    fn assert_outlines_fit(document: &Document<'_>, key: &str) -> (kurbo::Rect, kurbo::Rect) {
        let numbers: Vec<f64> = document
            .root_element()
            .attribute("viewBox")
            .unwrap()
            .split(' ')
            .map(|value| value.parse().unwrap())
            .collect();
        let [x, y, width, height] = numbers[..] else {
            panic!("a four-number viewBox");
        };
        let outlines: Vec<_> = document
            .descendants()
            .filter(|node| node.has_attribute(key))
            .map(|node| BezPath::from_svg(node.attribute("d").unwrap()).unwrap())
            .collect();
        assert!(!outlines.is_empty());
        let mut union = kurbo::Rect::new(
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        for outline in &outlines {
            union = union.union(kurbo::Shape::bounding_box(outline));
        }
        assert!(union.x0 >= x && union.y0 >= y, "{union:?} in {numbers:?}");
        assert!(
            union.x1 <= x + width && union.y1 <= y + height,
            "{union:?} in {numbers:?}"
        );
        (union, kurbo::Rect::new(x, y, x + width, y + height))
    }

    #[test]
    fn energy_outlines_widen_the_canvas_to_stay_unclipped() {
        let mut scene = bubble(false);
        let labels = typeset(&scene);
        let mut wide = EnergyContour::partition("wide", vec![0, 1]);
        wide.radius = Some(12.0);
        for config in [
            EnergyLayerConfig::cff(vec![EnergyContour {
                radius: Some(12.0),
                ..EnergyContour::surface("wide", vec![0, 1], 0)
            }]),
            EnergyLayerConfig::ltd(vec![wide]),
        ] {
            let key = match config.mode {
                EnergyLayerMode::Cff => "data-contour-surface",
                EnergyLayerMode::Ltd => "data-partition-key",
            };
            scene.overlays.energy_layers = Some(config);
            let svg = scene.render(&labels).unwrap();
            let (outline, canvas) = assert_outlines_fit(&Document::parse(&svg).unwrap(), key);
            // An offset past the pinned legs (at ±10) reaches beyond every
            // painted mark, so the outline alone sets the canvas, up to its
            // fixed padding. The title sits above the canvas.
            let margins = [
                outline.x0 - canvas.x0,
                canvas.x1 - outline.x1,
                canvas.y1 - outline.y1,
            ];
            assert!(
                margins.iter().all(|&margin| margin < 12.0),
                "{key}: {margins:?}"
            );
        }
    }

    /// Attribute values of bank entries carrying `name`.
    fn bank_values<'a>(bank: Node<'a, 'a>, name: &str) -> Vec<&'a str> {
        bank.children()
            .filter_map(|node| node.attribute(name))
            .collect()
    }

    #[test]
    fn cff_energy_bank_precomputes_bands_midpoints_and_surface_contours() {
        let mut scene = bubble(false);
        let labels = typeset(&scene);
        let view_box = |svg: &str| {
            Document::parse(svg)
                .unwrap()
                .root_element()
                .attribute("viewBox")
                .unwrap()
                .to_owned()
        };
        let plain = view_box(&scene.render(&labels).unwrap());
        // Bands and half-edges lie within the painted graph: they never resize it.
        scene.overlays.energy_layers = Some(EnergyLayerConfig::cff(Vec::new()));
        assert_eq!(view_box(&scene.render(&labels).unwrap()), plain);
        scene.overlays.energy_layers = Some(EnergyLayerConfig::cff(vec![
            EnergyContour::surface("s1", vec![0, 1], 0),
            EnergyContour::surface("s2", vec![0], 1),
        ]));
        let svg = scene.render(&labels).unwrap();
        assert!(!svg.contains("feMorphology") && !svg.contains("<filter"));
        let document = Document::parse(&svg).unwrap();
        assert_outlines_fit(&document, "data-contour-surface");
        let banks: Vec<_> = document
            .descendants()
            .filter(|node| node.has_attribute("data-linnet-energy-geometry"))
            .collect();
        let [bank] = banks[..] else {
            panic!("one bank: {svg}");
        };
        assert_eq!(bank.attribute("data-linnet-energy-geometry"), Some("cff"));
        assert_eq!(bank.attribute("style"), Some("display:none"));
        assert_eq!(bank.attribute("aria-hidden"), Some("true"));

        // Two internal edges with two halves each, and one half per leg.
        let minis: Vec<_> = bank
            .children()
            .filter(|node| node.has_attribute("data-mini-halfedge"))
            .collect();
        assert_eq!(minis.len(), 6);
        for mini in &minis {
            assert!(mini.attribute("d").unwrap().contains('C'));
            assert!(mini.has_attribute("data-edge") && mini.has_attribute("data-owner"));
        }
        let bands: Vec<_> = bank
            .children()
            .filter(|node| node.has_attribute("data-band-edge"))
            .collect();
        assert_eq!(bands.len(), 2 * 2 * BAND_SLOTS.len() * 2);
        let slots: BTreeSet<_> = bands
            .iter()
            .filter_map(|b| b.attribute("data-slot"))
            .collect();
        assert_eq!(slots.len(), 9);
        assert!(slots.contains("-1.5") && slots.contains("2"));
        for band in &bands {
            assert!(band.attribute("d").unwrap().contains('C'));
            assert!(matches!(
                band.attribute("data-band-spacing"),
                Some("standard" | "mini")
            ));
            assert!(matches!(
                band.attribute("data-flow"),
                Some("source" | "sink")
            ));
        }
        let mut owners = bank_values(bank, "data-owner");
        owners.sort_unstable();
        owners.dedup();
        assert_eq!(owners, vec!["0", "1"]);

        assert_eq!(bank_values(bank, "data-midpoint-edge"), vec!["1", "2"]);
        for frame in bank
            .children()
            .filter(|n| n.has_attribute("data-midpoint-edge"))
        {
            for key in ["data-x", "data-y", "data-angle"] {
                assert!(frame
                    .attribute(key)
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
                    .is_finite());
            }
        }

        let contours: Vec<_> = bank
            .children()
            .filter(|node| node.has_attribute("data-contour-surface"))
            .collect();
        let [outer, inner] = contours[..] else {
            panic!("two surface contours: {svg}");
        };
        assert_eq!(outer.attribute("data-contour-nodes"), Some("0,1"));
        assert_eq!(outer.attribute("data-contour-edges"), Some("1,2"));
        assert_eq!(outer.attribute("data-contour-level"), Some("0"));
        assert_eq!(inner.attribute("data-contour-surface"), Some("s2"));
        assert_eq!(inner.attribute("data-contour-level"), Some("1"));
        assert_eq!(inner.attribute("data-contour-edges"), Some(""));
        assert!(outer.attribute("d").unwrap().contains('C'));
        // Nothing in the bank is painted outside it.
        assert!(document
            .descendants()
            .filter(|node| node.has_attribute("data-band-edge"))
            .all(|node| node.parent() == Some(bank)));
    }

    #[test]
    fn vertex_clearing_regions_match_energy_contours() {
        let mut scene = bubble(false);
        let labels = typeset(&scene);
        let layers = EnergyLayerConfig::cff(vec![EnergyContour::surface("s", vec![0, 1], 1)]);
        let mut region = RegionOverlay::new(
            vec![0, 1],
            layers.contour_padding + layers.contour_level_step,
        );
        region.clear_vertices = true;
        let mut center = region.clone();
        center.clear_vertices = false;
        scene.overlays.regions = vec![region, center];
        scene.overlays.energy_layers = Some(layers);
        let svg = scene.render(&labels).unwrap();
        let document = Document::parse(&svg).unwrap();
        let paths: Vec<_> = document
            .descendants()
            .filter(|node| {
                node.has_attribute("data-linnet-region")
                    || node.has_attribute("data-contour-surface")
            })
            .filter_map(|node| node.attribute("d"))
            .collect();
        let [cleared, centered, contour] = paths[..] else {
            panic!("two regions and one contour: {svg}");
        };
        // A static region painted with `clear_vertices` is the explorer's contour.
        assert_eq!(cleared, contour);
        assert_ne!(cleared, centered);
    }

    #[test]
    fn ltd_energy_bank_precomputes_split_halves_frames_and_partitions() {
        let mut scene = bubble(false);
        scene.edges[1].stroke.dash = Dash::Dashed(2.6, 3.8);
        let labels = typeset(&scene);
        scene.overlays.energy_layers = Some(EnergyLayerConfig::ltd(vec![
            EnergyContour::partition("0", vec![0]),
            EnergyContour::partition("1", vec![1]),
        ]));
        let svg = scene.render(&labels).unwrap();
        assert!(!svg.contains("<mask") && !svg.contains("feMorphology"));
        let document = Document::parse(&svg).unwrap();
        assert_outlines_fit(&document, "data-partition-key");
        let bank = document
            .descendants()
            .find(|node| node.attribute("data-linnet-energy-geometry") == Some("ltd"))
            .unwrap();
        let halves: Vec<_> = bank
            .children()
            .filter(|node| node.has_attribute("data-ltd-halfedge"))
            .collect();
        // Internal edges: three variants of two halves; legs: one full half.
        assert_eq!(halves.len(), 2 * 3 * 2 + 2);
        let variant = |name: &str| {
            halves
                .iter()
                .filter(|node| node.attribute("data-variant") == Some(name))
                .count()
        };
        assert_eq!(
            (variant("full"), variant("cut"), variant("pole")),
            (6, 4, 4)
        );
        // Splits shorten the halves. The dashed edge widens both of its gaps
        // past its dash pitch, the cut more than the inspected pole.
        for edge in ["1", "2"] {
            let paths: BTreeSet<_> = halves
                .iter()
                .filter(|node| {
                    node.attribute("data-edge") == Some(edge)
                        && node.attribute("data-flow") == Some("source")
                })
                .map(|node| node.attribute("d").unwrap())
                .collect();
            assert_eq!(paths.len(), 3, "edge {edge}");
        }
        let frames: Vec<_> = bank
            .children()
            .filter(|node| node.has_attribute("data-midpoint-edge"))
            .collect();
        assert_eq!(frames.len(), 2);
        let number = |node: Node<'_, '_>, key: &str| -> f64 {
            node.attribute(key).unwrap().parse().unwrap()
        };
        // The end (or start) of a variant's half, in SVG coordinates.
        let end = |edge: &str, variant: &str, flow: &str| {
            let half = halves
                .iter()
                .find(|node| {
                    node.attribute("data-edge") == Some(edge)
                        && node.attribute("data-variant") == Some(variant)
                        && node.attribute("data-flow") == Some(flow)
                })
                .unwrap();
            let path = BezPath::from_svg(half.attribute("d").unwrap()).unwrap();
            let segments = curves::cubics(&path);
            if flow == "source" {
                segments.last().unwrap().p3
            } else {
                segments.first().unwrap().p0
            }
        };
        let mut gaps = BTreeMap::new();
        for frame in frames {
            let edge = frame.attribute("data-midpoint-edge").unwrap();
            for key in [
                "data-x",
                "data-angle",
                "data-cycle-x",
                "data-cycle-y",
                "data-cycle-angle",
            ] {
                assert!(number(frame, key).is_finite());
            }
            // Split faces sit exactly where the cut and pole halves stop.
            for variant in ["cut", "pole"] {
                let mut faces = Vec::new();
                for (face, flow) in [("src", "source"), ("snk", "sink")] {
                    let at = Point::new(
                        number(frame, &format!("data-{variant}-{face}-x")),
                        number(frame, &format!("data-{variant}-{face}-y")),
                    );
                    assert!(number(frame, &format!("data-{variant}-{face}-angle")).is_finite());
                    assert!(
                        at.distance(end(edge, variant, flow)) < 0.01,
                        "{edge} {variant}"
                    );
                    faces.push(at);
                }
                gaps.insert((edge, variant), faces[0].distance(faces[1]) / UNIT);
            }
        }
        // Dashed: a 0.78 cut against a 0.34 pole; solid: 0.58 against 0.24,
        // up to the curvature of the bubble's arcs.
        for (key, nominal) in [
            (("1", "cut"), 0.78),
            (("1", "pole"), 0.34),
            (("2", "cut"), 0.58),
            (("2", "pole"), 0.24),
        ] {
            let gap = gaps[&key];
            assert!(
                gap <= nominal + 1e-3 && gap > 0.9 * nominal,
                "{key:?}: {gap}"
            );
        }
        let partitions: Vec<_> = bank
            .children()
            .filter(|node| node.has_attribute("data-partition-key"))
            .collect();
        assert_eq!(partitions.len(), 2);
        assert_eq!(partitions[0].attribute("data-partition-nodes"), Some("0"));
        assert_eq!(
            partitions[0].attribute("data-partition-edges"),
            Some("0,1,2")
        );
        assert_eq!(
            partitions[1].attribute("data-partition-edges"),
            Some("1,2,3")
        );
        assert!(partitions[0].attribute("d").unwrap().contains('C'));
    }

    #[test]
    fn energy_configs_round_trip_through_json() {
        let config = EnergyLayerConfig::ltd(vec![EnergyContour::partition("p", vec![0, 2])]);
        let json = serde_json::to_string(&config).unwrap();
        let restored: EnergyLayerConfig = serde_json::from_str(&json).unwrap();
        assert_eq!(restored, config);
        let minimal: EnergyLayerConfig =
            serde_json::from_str(r#"{"mode":"ltd","contours":[{"key":"a","nodes":[1]}]}"#).unwrap();
        assert_eq!(minimal.mode, EnergyLayerMode::Ltd);
        assert_eq!(minimal.contours[0].scope, RegionScope::Internal);
        assert_eq!(
            minimal.band_spacing,
            EnergyLayerConfig::default().band_spacing
        );
        let pole: PoleCutOverlay = serde_json::from_value(json!({
            "edge": 1, "role": "surface", "pole_sign": -1, "incidence": 0,
            "gap": 0.24, "color": "#000000", "order": 1
        }))
        .unwrap();
        assert_eq!(pole.role, PoleRole::Surface);
    }

    #[test]
    fn impred_trace_captures_seed_steps_and_conformal_wrap() {
        let mut scene = bubble(true);
        scene.layout.insert("impred-steps".into(), json!(40));
        scene.overlays.cuts.push(CutOverlay::new(vec![1, 2]));
        let trace = scene
            .record_layout_trace(&TraceOptions {
                progress_every: 2,
                max_frames: 40,
                include_annulus_morph: true,
                annulus_morph_frames: 12,
            })
            .unwrap();
        assert_eq!(trace.nodes.len(), 2);
        assert_eq!(trace.edges.len(), 4);
        assert!(trace.frames.len() >= 15, "frames={}", trace.frames.len());
        assert_eq!(trace.frames[0].phase, "EC-planar seed");
        assert_eq!(trace.frames[0].iteration, 0);
        assert_eq!(trace.frames.last().unwrap().phase, "Conformal wrap");
        // The live annulus opens the same Option A gap across the blue seam as static.
        assert_eq!(
            trace.overlays.seam_split_gap,
            Some(crate::overlays::DEFAULT_CUT_GAP)
        );
        let json = serde_json::to_string(&trace).unwrap();
        assert!(json.contains("\"seam-split-gap\":0.4"), "{json}");
    }
}
