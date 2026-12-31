//! Declarative overlay and annulus rendering for `linnest::svg`, backed directly
//! by the shared `crate::overlays` geometry kernels.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

use kurbo::{BezPath, CubicBez, ParamCurve, Point};
use serde::{Deserialize, Serialize};

use crate::overlays::{
    self, effective_cut_gap, effective_pole_gap, AnnulusOptions, AnnulusTransform,
    CutCurveGeometry, StripBounds, COLOR_ACCENT, COLOR_COUNTERTERM, COLOR_CUT, COLOR_SEAM,
    DEFAULT_CUT_GAP,
};
use crate::{TypstDotEdge, TypstPoint};

use super::curves::ACCURACY;
use super::drawn::{DrawnGraph, Half};
use super::energy::EnergyLayerConfig;
use super::labels::{Bounds, Stroke as CollisionStroke};
use super::{curves, output, Dash, Element, Laid, Scene, SplitGap, Stroke, UNIT};

/// Declarative visual-alphabet overlays attached to a [`Scene`].
///
/// Edge and vertex references are scene indices (into [`Scene::edges`] and
/// [`Scene::nodes`]); emitted `data-*` attributes carry the anchor ids viewers
/// see on `#linnet-*` links instead.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct SceneOverlays {
    pub cuts: Vec<CutOverlay>,
    pub seam_cuts: Option<SeamOverlay>,
    pub punctures: Vec<PunctureOverlay>,
    pub counterterms: Vec<CountertermOverlay>,
    pub annulus: Option<AnnulusOverlay>,
    /// Vector region outlines painted behind the graph.
    pub regions: Vec<RegionOverlay>,
    /// Kurvst parallel bands along half-edges.
    pub parallel_bands: Vec<ParallelBandOverlay>,
    /// Cut and surface-pole markers splitting edges.
    pub pole_cuts: Vec<PoleCutOverlay>,
    /// Hidden geometry for interactive CFF and LTD explorers; `None` emits nothing.
    pub energy_layers: Option<EnergyLayerConfig>,
}

/// Which carriers a region encloses besides its vertices.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum RegionScope {
    /// Edges whose source and sink are both members, or an explicit edge list.
    #[default]
    Internal,
    /// Every half-edge a member owns. Edges leaving the region end where their
    /// other half begins, as for LTD spanning-tree partitions.
    HalfEdges,
}

/// A smooth vector outline around a vertex subset and its edges, painted
/// behind the graph as a translucent cubic path.
///
/// The outline is [`overlays::region_contour`] of the laid-out vertices and
/// painted carriers at offset `radius`, clear of every other vertex.
///
/// ```
/// use linnest::svg::{RegionOverlay, RegionScope};
/// let mut region = RegionOverlay::new(vec![0, 1], 0.5);
/// region.id = Some("E1".to_owned());
/// region.scope = RegionScope::HalfEdges;
/// region.clear_vertices = true;
/// assert_eq!(region.level, 0);
/// assert!(region.stroke.is_some());
/// ```
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RegionOverlay {
    /// Emitted as `data-region-id`.
    pub id: Option<String>,
    /// Scene vertex indices.
    pub nodes: Vec<usize>,
    /// Scene edge indices enclosed under [`RegionScope::Internal`]; `None`
    /// encloses every edge between two members.
    pub internal_edges: Option<Vec<usize>>,
    pub scope: RegionScope,
    /// Offset from vertex centers and carriers, in drawing units. Include the
    /// vertex radius to clear the painted vertices, or set `clear_vertices`.
    pub radius: f64,
    /// Measure `radius` from the rim of the largest member vertex, as energy
    /// contours do, so label-sized vertices keep the same clearance.
    #[serde(default)]
    pub clear_vertices: bool,
    pub fill: String,
    pub fill_opacity: f64,
    pub stroke: Option<Stroke>,
    /// Nesting level, emitted as `data-region-level`.
    pub level: usize,
    /// Emit the outline undisplayed, for viewers to toggle.
    pub hidden: bool,
}

impl RegionOverlay {
    #[must_use]
    pub fn new(nodes: Vec<usize>, radius: f64) -> Self {
        Self {
            id: None,
            nodes,
            internal_edges: None,
            scope: RegionScope::Internal,
            radius,
            clear_vertices: false,
            fill: COLOR_ACCENT.to_owned(),
            fill_opacity: 0.12,
            stroke: Some(Stroke {
                paint: COLOR_ACCENT.to_owned(),
                width: 1.0,
                dash: Dash::Solid,
                round_cap: true,
            }),
            level: 0,
            hidden: false,
        }
    }
}

/// The half-edges of an edge a band follows.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum BandFlow {
    Source,
    Sink,
    #[default]
    Both,
}

impl BandFlow {
    fn name(self) -> &'static str {
        match self {
            Self::Source => "source",
            Self::Sink => "sink",
            Self::Both => "both",
        }
    }

    fn follows(self, half: &Half<'_>) -> bool {
        self == Self::Both || self.name() == half.flow
    }
}

/// An exact Kurvst parallel offset of painted half-edges, such as a CFF energy
/// surface's boundary mark.
///
/// Positive offsets lie left of the half-edge direction (source to sink). A
/// leg's only half follows any `flow`.
///
/// ```
/// use linnest::svg::{BandFlow, ParallelBandOverlay};
/// let band = ParallelBandOverlay::new(2, BandFlow::Source, 0.22, "#2563eb");
/// assert_eq!(band.stroke.width, 2.4);
/// assert_eq!(band.surface_id, None);
/// ```
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ParallelBandOverlay {
    /// Scene edge index.
    pub edge: usize,
    pub flow: BandFlow,
    /// Signed perpendicular offset in drawing units.
    pub offset: f64,
    pub stroke: Stroke,
    /// Emitted as `data-band-surface`.
    pub surface_id: Option<String>,
}

impl ParallelBandOverlay {
    #[must_use]
    pub fn new(edge: usize, flow: BandFlow, offset: f64, paint: impl Into<String>) -> Self {
        Self {
            edge,
            flow,
            offset,
            stroke: Stroke {
                paint: paint.into(),
                width: 2.4,
                dash: Dash::Solid,
                round_cap: true,
            },
            surface_id: None,
        }
    }
}

/// Whether a pole marker shows an LTD cut or an inspected surface pole.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum PoleRole {
    #[default]
    Cut,
    Surface,
}

impl PoleRole {
    fn name(self) -> &'static str {
        match self {
            Self::Cut => "cut",
            Self::Surface => "surface",
        }
    }

    /// The split gap a `gap` request opens on an edge: dashed strokes widen a
    /// cut past their dash pitch, and an inspected pole less, so the two
    /// stay distinct.
    ///
    /// ```
    /// use linnest::svg::{PoleCutOverlay, PoleRole};
    /// let cut = PoleRole::Cut.effective_gap(PoleCutOverlay::CUT_GAP, true);
    /// let pole = PoleRole::Surface.effective_gap(PoleCutOverlay::POLE_GAP, true);
    /// assert_eq!((cut, pole), (0.78, 0.34));
    /// assert_eq!(PoleRole::Surface.effective_gap(0.24, false), 0.24);
    /// ```
    #[must_use]
    pub fn effective_gap(self, gap: f64, is_dashed: bool) -> f64 {
        match self {
            Self::Cut => effective_cut_gap(gap, is_dashed, None),
            Self::Surface => effective_pole_gap(gap, is_dashed),
        }
    }

    /// The split a `gap` request opens, measured against the cut `cut_gap`
    /// would open on the same edge: where a short edge fits neither, an
    /// inspected pole shrinks with the cut and stays as much narrower.
    pub(super) fn split_gap(self, gap: f64, cut_gap: f64, is_dashed: bool) -> SplitGap {
        let width = self.effective_gap(gap, is_dashed);
        let reference = match self {
            Self::Cut => width,
            Self::Surface => Self::Cut.effective_gap(cut_gap, is_dashed),
        };
        SplitGap { width, reference }
    }
}

/// An LTD cut or surface-pole marker splitting an internal edge.
///
/// The edge opens a Kurvst `split_gap` of width `gap`, and each face carries a
/// chevron pointing along the edge where `incidence * pole_sign` is positive
/// (against it when negative), or a flat tick when the edge is off the region
/// boundary (`incidence == 0`). Legs carry no marker.
///
/// ```
/// use linnest::svg::{PoleCutOverlay, PoleRole};
/// let cut = PoleCutOverlay::cut(3, -1, 1);
/// assert_eq!((cut.role, cut.gap), (PoleRole::Cut, PoleCutOverlay::CUT_GAP));
/// assert_eq!(PoleCutOverlay::surface(4, 1, 0).gap, PoleCutOverlay::POLE_GAP);
/// ```
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PoleCutOverlay {
    /// Scene edge index.
    pub edge: usize,
    pub role: PoleRole,
    /// Pole sign `σ`: `+1` or `-1`.
    pub pole_sign: i8,
    /// Region boundary incidence: `+1` leaving, `-1` entering, `0` off it.
    pub incidence: i8,
    /// Split gap opened on the edge, in drawing units.
    pub gap: f64,
    pub color: String,
    /// Pole order; above one draws an order badge.
    pub order: usize,
}

impl PoleCutOverlay {
    /// Gap of a cut edge.
    pub const CUT_GAP: f64 = 0.58;
    /// Narrower gap of an inspected tree-edge surface pole.
    pub const POLE_GAP: f64 = 0.24;

    #[must_use]
    pub fn cut(edge: usize, pole_sign: i8, incidence: i8) -> Self {
        Self {
            edge,
            role: PoleRole::Cut,
            pole_sign,
            incidence,
            gap: Self::CUT_GAP,
            color: COLOR_CUT.to_owned(),
            order: 1,
        }
    }

    #[must_use]
    pub fn surface(edge: usize, pole_sign: i8, incidence: i8) -> Self {
        Self {
            role: PoleRole::Surface,
            gap: Self::POLE_GAP,
            ..Self::cut(edge, pole_sign, incidence)
        }
    }
}

/// Declarative final-state cut curve threading through `edges`.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct CutOverlay {
    /// Edge indices in `Scene::edges` crossed by the cut.
    pub edges: Vec<usize>,
    pub color: String,
    pub dash: Dash,
    pub width: f64,
    pub overhang: f64,
    pub root: String,
    pub order_auto: bool,
    pub reverse: bool,
    pub side: Option<i8>,
    pub flag: bool,
    pub flag_scale: f64,
    pub show_puncture: bool,
    pub puncture_radius_pt: f64,
    /// Option A bare negative-space split gap applied to crossed edges (dashed auto-widens).
    pub split_gap: f64,
    /// Scene vertices of the final state. Without an explicit `side`, the flag
    /// of a flat-strip cut flies toward their centroid.
    pub toward: Vec<usize>,
}

impl CutOverlay {
    #[must_use]
    pub fn new(edges: Vec<usize>) -> Self {
        Self {
            edges,
            color: COLOR_CUT.to_owned(),
            dash: Dash::Dashed(4.0, 3.0),
            width: 1.15,
            overhang: 1.15,
            root: "bottom".to_owned(),
            order_auto: true,
            reverse: false,
            side: None,
            flag: true,
            flag_scale: 0.88,
            show_puncture: true,
            puncture_radius_pt: 3.4,
            split_gap: DEFAULT_CUT_GAP,
            toward: Vec::new(),
        }
    }

    /// Group this cut's `marks` under the anchor ids of the edges it crosses.
    fn element(&self, scene: &Scene, marks: Vec<Element>) -> Element {
        let edges: BTreeSet<_> = self
            .edges
            .iter()
            .filter_map(|&index| {
                let drawing = scene.edges.get(index)?;
                Some(drawing.details.anchor_id("edge", index))
            })
            .collect();
        Element::Cut {
            edges: edges.into_iter().collect(),
            marks,
        }
    }
}

/// Vertical initial-state seam rays framing a flat-strip cross-section diagram.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct SeamOverlay {
    pub color: String,
    pub width: f64,
    pub pad_y: f64,
    pub root: String,
    pub flags: bool,
    pub flag_side: Option<i8>,
    pub flag_scale: f64,
    /// Edge indices of the legs glued across the seam, one pair per state.
    /// Empty means every dangling leg ends on the seam.
    pub pairs: Vec<[usize; 2]>,
}

impl Default for SeamOverlay {
    fn default() -> Self {
        Self {
            color: COLOR_SEAM.to_owned(),
            width: 0.95,
            pad_y: 1.15,
            root: "bottom".to_owned(),
            flags: true,
            flag_side: None,
            flag_scale: 0.85,
            pairs: Vec::new(),
        }
    }
}

/// Scale-invariant oriented puncture mark (`"in"` => `⊗`, `"out"` => `⊙`).
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct PunctureOverlay {
    pub at: [f64; 2],
    pub radius_pt: f64,
    pub color: String,
    pub fill: String,
    pub width: f64,
    pub orientation: String,
}

/// Scale-invariant Bold Saltire UV counterterm mark (`"ms-bar"`, `"on-shell"`, `"unspecified"`).
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct CountertermOverlay {
    pub at: [f64; 2],
    pub scheme: String,
    pub radius_pt: f64,
    pub color: String,
    pub width: f64,
}

impl CountertermOverlay {
    #[must_use]
    pub fn new(at: [f64; 2], scheme: impl Into<String>) -> Self {
        Self {
            at,
            scheme: scheme.into(),
            radius_pt: 4.5,
            color: COLOR_COUNTERTERM.to_owned(),
            width: 0.9,
        }
    }
}

/// Periodic strip-to-annulus embedding overlay for cross-section diagrams.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct AnnulusOverlay {
    pub options: AnnulusOptions,
    pub seam_color: String,
    pub seam_width: f64,
    pub seam_pad: f64,
    /// Option A bare split gap straddling the glued blue seam ray (`0.40`).
    pub seam_split_gap: f64,
    pub show_seam: bool,
    pub show_puncture: bool,
    pub show_flag: bool,
    pub flag_scale: f64,
    pub show_grid: bool,
    pub grid_rings: usize,
    pub grid_spokes: usize,
    /// Edge indices of the legs glued across the seam, one pair per state.
    /// Empty means every dangling leg ends on the seam.
    pub seam_pairs: Vec<[usize; 2]>,
}

impl Default for AnnulusOverlay {
    fn default() -> Self {
        Self {
            options: AnnulusOptions::canonical_conformal(2.4, 8.2),
            seam_color: COLOR_SEAM.to_owned(),
            seam_width: 1.0,
            seam_pad: 0.80,
            seam_split_gap: DEFAULT_CUT_GAP,
            show_seam: true,
            show_puncture: true,
            show_flag: true,
            flag_scale: 0.85,
            show_grid: true,
            grid_rings: 3,
            grid_spokes: 6,
            seam_pairs: Vec::new(),
        }
    }
}

fn line_path(a: [f64; 2], b: [f64; 2]) -> BezPath {
    let mut path = BezPath::new();
    path.move_to(Point::new(a[0], a[1]));
    path.line_to(Point::new(b[0], b[1]));
    path
}

fn push_puncture(
    elements: &mut Vec<Element>,
    at: [f64; 2],
    radius_pt: f64,
    color: &str,
    fill: &str,
    width: f64,
    orientation: &str,
) {
    let r = radius_pt / UNIT;
    let stroke = Stroke {
        paint: color.to_owned(),
        width,
        dash: Dash::Solid,
        round_cap: true,
    };
    elements.push(Element::Circle {
        at,
        radius: r,
        fill: fill.to_owned(),
        stroke: Some(stroke.clone()),
    });
    if orientation == "out" {
        elements.push(Element::Circle {
            at,
            radius: r * 0.34,
            fill: color.to_owned(),
            stroke: None,
        });
    } else {
        let d = r * std::f64::consts::FRAC_1_SQRT_2;
        elements.push(Element::Path {
            path: line_path([at[0] - d, at[1] - d], [at[0] + d, at[1] + d]),
            stroke: stroke.clone(),
        });
        elements.push(Element::Path {
            path: line_path([at[0] - d, at[1] + d], [at[0] + d, at[1] - d]),
            stroke,
        });
    }
}

fn push_cut_flag(
    elements: &mut Vec<Element>,
    tip: [f64; 2],
    dir: [f64; 2],
    color: &str,
    side: i8,
    scale: f64,
    width: f64,
) {
    let pts = overlays::cut_flag_polygon(tip, dir, side, 5.8 / UNIT, 5.0 / UNIT, scale);
    elements.push(Element::Polygon {
        points: pts.into_iter().map(|[x, y]| Point::new(x, y)).collect(),
        fill: color.to_owned(),
        stroke: Some(Stroke {
            paint: color.to_owned(),
            width: width * 0.6,
            dash: Dash::Solid,
            round_cap: true,
        }),
    });
}

fn push_counterterm(elements: &mut Vec<Element>, ct: &CountertermOverlay) {
    let r = ct.radius_pt / UNIT;
    let pts = overlays::counterterm_saltire_polygon(ct.at, r);
    let (fill, dash) = match ct.scheme.as_str() {
        "on-shell" => (ct.color.clone(), Dash::Solid),
        "unspecified" => ("#ffffff".to_owned(), Dash::Dashed(1.8, 1.4)),
        _ => ("#ffffff".to_owned(), Dash::Solid),
    };
    elements.push(Element::Polygon {
        points: pts.into_iter().map(|[x, y]| Point::new(x, y)).collect(),
        fill,
        stroke: Some(Stroke {
            paint: ct.color.clone(),
            width: ct.width,
            dash,
            round_cap: true,
        }),
    });
}

/// The middle of each cut edge's split gap, keyed by scene edge: where its cut
/// crosses it.
pub(super) type SplitCenters = BTreeMap<usize, [f64; 2]>;

/// The middle of the gap between the `[source, sink]` halves of a split edge.
pub(super) fn split_center(parts: &[BezPath]) -> Option<[f64; 2]> {
    let [source, sink] = parts else {
        return None;
    };
    let end = source.segments().last()?.end();
    let start = sink.segments().next()?.start();
    Some([(end.x + start.x) / 2.0, (end.y + start.y) / 2.0])
}

/// Point a cut's flag at the centroid of its `toward` vertices, unless the cut
/// fixes its own side.
fn fly_toward(geom: &mut CutCurveGeometry, cut: &CutOverlay, laid: &Laid) {
    if cut.side.is_some() || cut.toward.is_empty() {
        return;
    }
    let count = cut.toward.len() as f64;
    let target = cut.toward.iter().fold([0.0; 2], |sum, &node| {
        let [x, y] = laid.node(node);
        [sum[0] + x / count, sum[1] + y / count]
    });
    geom.flag_side = overlays::flag_side_toward(geom.flag_tip, geom.flag_dir, target);
    geom.orientation = if geom.flag_side >= 0 { "in" } else { "out" }.to_owned();
}

/// Collect edge indices split by declarative cuts and pole markers, and the
/// widest split gap each opens, widened on dashed strokes for its role.
pub(super) fn cut_edge_gaps(scene: &Scene) -> BTreeMap<usize, SplitGap> {
    let dashed = |edge: usize| {
        scene
            .edges
            .get(edge)
            .is_some_and(|drawing| drawing.stroke.dash != Dash::Solid)
    };
    let overlays = &scene.overlays;
    let cuts = overlays.cuts.iter().flat_map(|cut| {
        cut.edges.iter().map(move |&edge| {
            let gap = effective_cut_gap(cut.split_gap, dashed(edge), None);
            (edge, SplitGap::new(gap))
        })
    });
    let poles = overlays.pole_cuts.iter().map(|pole| {
        let dashed = dashed(pole.edge);
        let gap = pole
            .role
            .split_gap(pole.gap, PoleCutOverlay::CUT_GAP, dashed);
        (pole.edge, gap)
    });
    let mut map = BTreeMap::new();
    for (edge, gap) in cuts.chain(poles).filter(|(_, gap)| gap.width > 0.0) {
        map.entry(edge)
            .and_modify(|g: &mut SplitGap| {
                g.width = g.width.max(gap.width);
                g.reference = g.reference.max(gap.reference);
            })
            .or_insert(gap);
    }
    map
}

/// The declared regions as outlines, painted behind the graph.
pub(super) fn region_elements(drawn: &DrawnGraph<'_>) -> Vec<Element> {
    drawn
        .scene
        .overlays
        .regions
        .iter()
        .filter_map(|region| {
            let rim = if region.clear_vertices {
                drawn.largest_extent(&region.nodes)
            } else {
                0.0
            };
            let outline = drawn.region(
                &region.nodes,
                region.scope,
                region.internal_edges.as_deref(),
                rim + region.radius,
            )?;
            let mut attributes = Vec::new();
            if let Some(id) = &region.id {
                attributes.push(("data-region-id", id.clone()));
            }
            attributes.extend([
                ("data-region-level", region.level.to_string()),
                ("data-region-nodes", drawn.node_ids(&outline.nodes)),
                ("data-region-edges", drawn.edge_ids(&outline.edges)),
            ]);
            Some(Element::Region {
                path: outline.path,
                fill: region.fill.clone(),
                fill_opacity: region.fill_opacity,
                stroke: region.stroke.clone(),
                attributes,
                hidden: region.hidden,
            })
        })
        .collect()
}

/// The painted outlines of `regions`, which labels avoid.
pub(super) fn region_strokes(regions: &[Element]) -> Vec<CollisionStroke> {
    regions
        .iter()
        .filter_map(|element| match element {
            Element::Region {
                path,
                stroke: Some(stroke),
                hidden: false,
                ..
            } => Some(CollisionStroke {
                radius: stroke.width / UNIT / 2.0,
                path: path.clone(),
            }),
            _ => None,
        })
        .collect()
}

/// Contiguous runs of half-edge paths, each one path to offset.
pub(super) fn joined_runs(paths: &[&BezPath]) -> Vec<BezPath> {
    let mut runs: Vec<Vec<CubicBez>> = Vec::new();
    for path in paths {
        let segments = curves::cubics(path);
        let Some(first) = segments.first() else {
            continue;
        };
        match runs.last_mut() {
            Some(run) if run.last().is_some_and(|last| last.p3 == first.p0) => {
                run.extend(segments);
            }
            _ => runs.push(segments),
        }
    }
    runs.iter().map(|run| curves::from_cubics(run)).collect()
}

/// Kurvst parallel offsets of `paths`, joined where they meet.
pub(super) fn parallel_runs(paths: &[&BezPath], offset: f64) -> Result<BezPath, String> {
    let mut band = BezPath::new();
    for run in joined_runs(paths) {
        let offset_run = if offset == 0.0 {
            run
        } else {
            curves::parallel(&run, offset)?
        };
        band.extend(offset_run);
    }
    Ok(band)
}

/// Pole chevron half-height and reach along the edge, in drawing units.
pub(super) const POLE_MARK_HEIGHT: f64 = 4.0 / UNIT;
pub(super) const POLE_MARK_REACH: f64 = 2.4 / UNIT;
/// Pole chevron stroke width and order badge size, in points.
const POLE_MARK_WIDTH: f64 = 1.2;
const POLE_BADGE_SIZE: f64 = 7.0;

/// The chevron (or flat tick) at one face of a pole split.
fn pole_face(frame: curves::Frame, direction: i8, incidence: i8) -> BezPath {
    let length = frame.tangent[0].hypot(frame.tangent[1]).max(1e-12);
    let u = [frame.tangent[0] / length, frame.tangent[1] / length];
    let normal = [-u[1], u[0]];
    let at = |along: f64, across: f64| {
        Point::new(
            frame.point[0] + along * u[0] + across * normal[0],
            frame.point[1] + along * u[1] + across * normal[1],
        )
    };
    let mut path = BezPath::new();
    if incidence == 0 {
        path.move_to(at(0.0, -POLE_MARK_HEIGHT));
        path.line_to(at(0.0, POLE_MARK_HEIGHT));
    } else {
        let reach = if direction < 0 {
            -POLE_MARK_REACH
        } else {
            POLE_MARK_REACH
        };
        path.move_to(at(-reach, -POLE_MARK_HEIGHT));
        path.line_to(at(reach, 0.0));
        path.line_to(at(-reach, POLE_MARK_HEIGHT));
    }
    path
}

/// Parallel bands and pole markers along painted edges, with the strokes and
/// boxes label placement avoids.
pub(super) fn edge_marks(drawn: &DrawnGraph<'_>) -> Result<CollectedOverlays, String> {
    let scene_overlays = &drawn.scene.overlays;
    let mut elements = Vec::new();
    let mut obstacles = Vec::new();
    let mut strokes = Vec::new();
    for band in &scene_overlays.parallel_bands {
        let Some(edge) = drawn.edge(band.edge) else {
            continue;
        };
        let halves = drawn.halves(edge);
        let single = halves.len() == 1;
        let followed: Vec<&BezPath> = halves
            .iter()
            .filter(|half| single || band.flow.follows(half))
            .map(|half| half.path)
            .collect();
        let path = parallel_runs(&followed, band.offset)?;
        if path.elements().is_empty() {
            continue;
        }
        strokes.push(CollisionStroke {
            radius: band.stroke.width / UNIT / 2.0,
            path: path.clone(),
        });
        let mut attributes = vec![
            ("data-linnet-band", "true".to_owned()),
            ("data-band-edge", drawn.edge_id(band.edge).to_string()),
            ("data-band-flow", band.flow.name().to_owned()),
        ];
        if let Some(surface) = &band.surface_id {
            attributes.push(("data-band-surface", surface.clone()));
        }
        elements.push(Element::Group {
            attributes,
            marks: vec![Element::Path {
                path,
                stroke: band.stroke.clone(),
            }],
        });
    }
    for pole in &scene_overlays.pole_cuts {
        let Some([source, sink]) = drawn.edge(pole.edge).map(|edge| edge.parts.as_slice()) else {
            continue;
        };
        let (Some(open), Some(close)) = (
            curves::end_frame(source, false),
            curves::end_frame(sink, true),
        ) else {
            continue;
        };
        let direction = pole.incidence.signum() * pole.pole_sign.signum();
        let stroke = Stroke {
            paint: pole.color.clone(),
            width: POLE_MARK_WIDTH,
            dash: Dash::Solid,
            round_cap: true,
        };
        let mut marks = Vec::new();
        for face in [open, close] {
            let path = pole_face(face, direction, pole.incidence);
            strokes.push(CollisionStroke {
                radius: POLE_MARK_WIDTH / UNIT / 2.0,
                path: path.clone(),
            });
            let extent = POLE_MARK_HEIGHT.max(POLE_MARK_REACH) + 0.12;
            obstacles.push(Bounds {
                left: face.point[0] - extent,
                right: face.point[0] + extent,
                bottom: face.point[1] - extent,
                top: face.point[1] + extent,
            });
            marks.push(Element::Path {
                path,
                stroke: stroke.clone(),
            });
        }
        let mut attributes = vec![
            ("data-linnet-pole", "true".to_owned()),
            ("data-pole-edge", drawn.edge_id(pole.edge).to_string()),
            ("data-pole-sign", pole.pole_sign.to_string()),
            ("data-pole-role", pole.role.name().to_owned()),
            ("data-boundary-incidence", pole.incidence.to_string()),
            ("data-gap-width", output::number(pole.gap)),
        ];
        if pole.order > 1 {
            attributes.push(("data-pole-order", pole.order.to_string()));
            let middle = [
                (open.point[0] + close.point[0]) / 2.0,
                (open.point[1] + close.point[1]) / 2.0,
            ];
            let tangent = [
                open.tangent[0] + close.tangent[0],
                open.tangent[1] + close.tangent[1],
            ];
            let length = tangent[0].hypot(tangent[1]).max(1e-12);
            let lift = POLE_MARK_HEIGHT + POLE_BADGE_SIZE / UNIT;
            let at = [
                middle[0] - tangent[1] / length * lift,
                middle[1] + tangent[0] / length * lift,
            ];
            let text = format!("order {}", pole.order);
            let half_width = 0.3 * POLE_BADGE_SIZE * text.len() as f64 / UNIT;
            let half_height = POLE_BADGE_SIZE / UNIT / 2.0;
            obstacles.push(Bounds {
                left: at[0] - half_width,
                right: at[0] + half_width,
                bottom: at[1] - half_height,
                top: at[1] + half_height,
            });
            marks.push(Element::Badge {
                at,
                text,
                size: POLE_BADGE_SIZE,
                fill: pole.color.clone(),
            });
        }
        elements.push(Element::Group { attributes, marks });
    }
    Ok(CollectedOverlays {
        elements,
        obstacles,
        strokes,
    })
}

/// Transform a flat-strip [`Laid`] graph into its conformal/area/linear annulus embedding
/// using the shared [`AnnulusTransform`] kernel.
pub(super) fn transform_laid_to_annulus(
    laid: &Laid,
    ann: &AnnulusOverlay,
) -> Result<(Laid, AnnulusTransform), String> {
    let transform = resolve_annulus(laid, ann)?;
    let embedded = embed_laid(laid, ann, transform.seam_xs(), 1.0, |point| {
        transform.map_point(point)
    })?;
    Ok((embedded, transform))
}

/// Where an edge was laid out: its middle, or the tip of a dangling one.
fn anchor(edge: &TypstDotEdge) -> Option<[f64; 2]> {
    edge.pos.as_ref().map(|pos| [pos.x, pos.y])
}

/// Whether a dangling leg comes into its vertex, or `None` for an edge
/// between two vertices or a free one.
fn dangling_incoming(edge: &TypstDotEdge) -> Option<bool> {
    match (&edge.source, &edge.sink) {
        (None, Some(_)) => Some(true),
        (Some(_), None) => Some(false),
        _ => None,
    }
}

/// The legs that end on the left and right seam of a flat strip, by edge index.
///
/// Declared `pairs` fix the seam on their own, so other dangling legs cannot
/// pull it away from the tips that must meet. A pair of an incoming and an
/// outgoing leg ends incoming on the left, as the Typst overlay does; only a
/// pair that direction does not tell apart goes by where its tips lie.
/// Without any, every leg ends on the seam at its side of its vertex, incoming
/// legs straight above it left.
pub(super) fn seam_legs(laid: &Laid, pairs: &[[usize; 2]]) -> [Vec<usize>; 2] {
    let [mut left, mut right] = [Vec::new(), Vec::new()];
    for &[a, b] in pairs {
        if let [Some(tip_a), Some(tip_b)] = [a, b].map(|edge| laid.edges.get(edge).and_then(anchor))
        {
            let (first, last) = match [a, b].map(|edge| dangling_incoming(&laid.edges[edge])) {
                [Some(true), Some(false)] => (a, b),
                [Some(false), Some(true)] => (b, a),
                _ if tip_a[0] <= tip_b[0] => (a, b),
                _ => (b, a),
            };
            left.push(first);
            right.push(last);
        }
    }
    if !left.is_empty() {
        return [left, right];
    }
    for (index, edge) in laid.edges.iter().enumerate() {
        let (vertex, incoming) = match (&edge.source, &edge.sink) {
            (None, Some(sink)) => (sink.node, true),
            (Some(source), None) => (source.node, false),
            _ => continue,
        };
        let Some(point) = anchor(edge) else {
            continue;
        };
        let x = laid.node(vertex)[0];
        if point[0] < x || (incoming && point[0] == x) {
            left.push(index);
        } else {
            right.push(index);
        }
    }
    [left, right]
}

/// Tips of the legs that end on the left and right seam of a flat strip.
fn seam_tips(laid: &Laid, pairs: &[[usize; 2]]) -> [Vec<[f64; 2]>; 2] {
    seam_legs(laid, pairs).map(|legs| {
        (legs.into_iter())
            .filter_map(|edge| anchor(&laid.edges[edge]))
            .collect()
    })
}

/// Interior samples per half of an edge in an annulus embedding.
fn samples_per_half(ann: &AnnulusOverlay) -> usize {
    ann.options.samples.div_ceil(3).max(4)
}

/// Interior samples of an edge between two vertices in an annulus embedding.
fn internal_samples(ann: &AnnulusOverlay) -> usize {
    (samples_per_half(ann) * 2).max(8)
}

/// `count` points evenly spaced along the routed curve of `carrier`, strictly
/// between its ends, or none if the route has no length.
fn route_interior(carrier: &[[f64; 2]], count: usize) -> Result<Vec<[f64; 2]>, String> {
    let route = curves::routed_curve(carrier)?;
    let total = curves::length(&route);
    if total <= ACCURACY {
        return Ok(Vec::new());
    }
    let distances = (1..=count)
        .map(|index| total * index as f64 / (count + 1) as f64)
        .collect();
    Ok((curves::frames(&route, distances)?.into_iter())
        .map(|frame| frame.point)
        .collect())
}

/// The annulus transform fitted to a strip's current vertices, the routes
/// between them and its seam tips.
///
/// The routes are sampled where [`embed_laid`] samples them, so the core
/// holds every point that the embedding maps and the seam stays clear of them.
pub(super) fn resolve_annulus(
    laid: &Laid,
    ann: &AnnulusOverlay,
) -> Result<AnnulusTransform, String> {
    let internal_nodes: Vec<_> = laid.nodes.iter().map(|node| laid.node(node.node)).collect();
    let mut all_points = internal_nodes.clone();
    all_points.extend(laid.edges.iter().filter_map(anchor));
    let mut internal_edge_points = Vec::new();
    for (edge, carrier) in laid.edges.iter().zip(&laid.carriers) {
        if edge.source.is_some() && edge.sink.is_some() {
            internal_edge_points.extend(anchor(edge));
            internal_edge_points.extend(route_interior(carrier, internal_samples(ann))?);
        }
    }
    let [left, right] = seam_tips(laid, &ann.seam_pairs);
    let xs = |tips: &[[f64; 2]]| tips.iter().map(|tip| tip[0]).collect::<Vec<_>>();
    let ys: Vec<_> = left.iter().chain(&right).map(|tip| tip[1]).collect();

    Ok(AnnulusTransform::resolve_with_internal_edges(
        &all_points,
        &internal_nodes,
        &internal_edge_points,
        &xs(&left),
        &xs(&right),
        &ys,
        &ann.options,
    ))
}

/// Resample every carrier of a flat strip and send it through `map`.
///
/// `glue` in `[0, 1]` blends dangling legs from their solved routes to the
/// tangent-continuous legs that join smoothly across the annulus seam. It
/// also carries each seam leg's tip toward the strip end `seam` on its side,
/// where it may not have ended: on its own displacement, so that every tip
/// reaches the seam ray at `glue = 1` and both copies of a glued pair meet.
/// Tips that already end there do not move.
pub(super) fn embed_laid(
    laid: &Laid,
    ann: &AnnulusOverlay,
    seam: [f64; 2],
    glue: f64,
    map: impl Fn([f64; 2]) -> [f64; 2],
) -> Result<Laid, String> {
    let horizontal = ann.options.dangling_tangent == "horizontal";
    let per_half = samples_per_half(ann);
    let mut tip_shift = vec![0.0; laid.edges.len()];
    for (legs, end) in seam_legs(laid, &ann.seam_pairs).into_iter().zip(seam) {
        for edge in legs {
            if let Some([x, _]) = anchor(&laid.edges[edge]) {
                tip_shift[edge] = glue * (end - x);
            }
        }
    }

    let nodes = laid
        .nodes
        .iter()
        .map(|n| {
            let mut copy = n.clone();
            let [mx, my] = map(laid.node(n.node));
            copy.pos = Some(TypstPoint { x: mx, y: my });
            copy
        })
        .collect();

    let mut edges = Vec::with_capacity(laid.edges.len());
    let mut carriers = Vec::with_capacity(laid.carriers.len());

    for ((edge, carrier), shift) in laid.edges.iter().zip(&laid.carriers).zip(tip_shift) {
        let mut copy = edge.clone();
        let anchor = edge.pos.as_ref().map_or([0.0; 2], |p| [p.x + shift, p.y]);
        let [mx, my] = map(anchor);
        copy.pos = Some(TypstPoint { x: mx, y: my });
        copy.label_pos = None;

        let mapped_carrier: Vec<[f64; 2]> = match (&edge.source, &edge.sink) {
            (Some(src), Some(snk)) => {
                let interior = route_interior(carrier, internal_samples(ann))?;
                let mut pts = Vec::with_capacity(interior.len() + 2);
                pts.push(map(laid.node(src.node)));
                pts.extend(interior.into_iter().map(&map));
                pts.push(map(laid.node(snk.node)));
                pts
            }
            (Some(src), None) => {
                let start = laid.node(src.node);
                let mut pts = vec![map(start)];
                let legs = overlays::sample_dangling_strip_interior(
                    start, anchor, false, horizontal, per_half,
                );
                pts.extend(blend_leg(carrier, legs, glue)?.into_iter().map(&map));
                pts.push([mx, my]);
                pts
            }
            (None, Some(snk)) => {
                let end = laid.node(snk.node);
                let mut pts = vec![[mx, my]];
                let legs = overlays::sample_dangling_strip_interior(
                    anchor, end, true, horizontal, per_half,
                );
                pts.extend(blend_leg(carrier, legs, glue)?.into_iter().map(&map));
                pts.push(map(end));
                pts
            }
            (None, None) => vec![[mx, my]],
        };

        edges.push(copy);
        carriers.push(mapped_carrier);
    }

    Ok(Laid {
        nodes,
        edges,
        carriers,
    })
}

/// Interior leg points a fraction `glue` of the way from the solved route.
fn blend_leg(carrier: &[[f64; 2]], leg: Vec<[f64; 2]>, glue: f64) -> Result<Vec<[f64; 2]>, String> {
    if glue >= 1.0 {
        return Ok(leg);
    }
    let route = route_interior(carrier, leg.len())?;
    if route.is_empty() {
        return Ok(leg);
    }
    Ok((route.into_iter().zip(leg))
        .map(|(route, leg)| [0, 1].map(|axis| route[axis] + glue * (leg[axis] - route[axis])))
        .collect())
}

/// Emit faint polar grid rings & spokes behind the annulus diagram.
pub(super) fn emit_annulus_grid(
    transform: &AnnulusTransform,
    ann: &AnnulusOverlay,
    layers: &mut Vec<Element>,
) {
    if !ann.show_grid {
        return;
    }
    let grid_stroke = Stroke {
        paint: "#e4e4e7".to_owned(),
        width: 0.35,
        dash: Dash::Solid,
        round_cap: false,
    };
    let rings = ann.grid_rings.max(1);
    for i in 0..rings {
        let v = if rings == 1 {
            0.5
        } else {
            i as f64 / (rings - 1) as f64
        };
        let r = transform.radius(v);
        layers.push(Element::Circle {
            at: [0.0, 0.0],
            radius: r,
            fill: "none".to_owned(),
            stroke: Some(grid_stroke.clone()),
        });
    }
    let spokes = ann.grid_spokes.max(1);
    for i in 0..spokes {
        let th = (transform.seam_angle_deg + i as f64 * 360.0 / spokes as f64) * PI / 180.0;
        let (dx, dy) = (th.cos(), th.sin());
        layers.push(Element::Path {
            path: line_path(
                [(transform.r_in - 0.12) * dx, (transform.r_in - 0.12) * dy],
                [(transform.r_out + 0.12) * dx, (transform.r_out + 0.12) * dy],
            ),
            stroke: grid_stroke.clone(),
        });
    }
}

/// Overlay elements, obstacle boxes, and collision strokes collected for a scene.
pub(super) struct CollectedOverlays {
    pub elements: Vec<Element>,
    pub obstacles: Vec<Bounds>,
    pub strokes: Vec<CollisionStroke>,
}

/// Build all declarative overlay elements, obstacle boxes, and collision strokes
/// so both rendering and `label_placement` share the exact same cut/seam geometry.
///
/// Cuts cross each edge at its `split_centers` entry, the middle of the gap
/// they open there, or else at the edge's layout handle.
pub(super) fn collect_overlays(
    scene: &Scene,
    laid: &Laid,
    split_centers: &SplitCenters,
    annulus_tr: Option<&AnnulusTransform>,
) -> Result<CollectedOverlays, String> {
    let crossing = |eid: usize| {
        let edge = laid.edges.get(eid)?;
        (split_centers.get(&edge.edge).copied())
            .or_else(|| edge.pos.as_ref().map(|pos| [pos.x, pos.y]))
    };
    let mut elements = Vec::new();
    let mut obstacles = Vec::new();
    let mut strokes = Vec::new();

    // 1. Annulus glued blue seam ray + central puncture + declarative radial cuts.
    if let (Some(ann), Some(tr)) = (&scene.overlays.annulus, annulus_tr) {
        let r0 = if ann.show_puncture {
            ann.options.puncture_radius_pt / UNIT
        } else {
            0.0
        };
        if ann.show_puncture {
            let pr = (r0 + 0.40).max(0.85);
            obstacles.push(Bounds {
                left: -pr,
                right: pr,
                bottom: -pr,
                top: pr,
            });
        }
        let th = tr.seam_angle_deg * PI / 180.0;
        let (dx, dy) = (th.cos(), th.sin());
        let tip = [
            (tr.r_out + ann.seam_pad) * dx,
            (tr.r_out + ann.seam_pad) * dy,
        ];
        if ann.show_seam {
            let seam_path = line_path([r0 * dx, r0 * dy], tip);
            strokes.push(CollisionStroke {
                radius: ann.seam_width / UNIT / 2.0,
                path: seam_path.clone(),
            });
            elements.push(Element::Path {
                path: seam_path,
                stroke: Stroke {
                    paint: ann.seam_color.clone(),
                    width: ann.seam_width,
                    dash: Dash::Solid,
                    round_cap: true,
                },
            });
            if ann.show_flag {
                push_cut_flag(
                    &mut elements,
                    tip,
                    [dx, dy],
                    &ann.seam_color,
                    tr.flag_side(),
                    ann.flag_scale,
                    ann.seam_width,
                );
                let fr = 0.45 * ann.flag_scale;
                obstacles.push(Bounds {
                    left: tip[0] - fr,
                    right: tip[0] + fr,
                    bottom: tip[1] - fr,
                    top: tip[1] + fr,
                });
            }
        }
        if ann.show_puncture {
            push_puncture(
                &mut elements,
                [0.0, 0.0],
                ann.options.puncture_radius_pt,
                &ann.seam_color,
                "#ffffff",
                ann.seam_width,
                tr.puncture_orientation(),
            );
        }

        // Declarative final-state cuts radiating from the shared central puncture.
        for cut in &scene.overlays.cuts {
            let mut ring_pts: Vec<_> = (cut.edges.iter())
                .filter_map(|&eid| Some((eid, crossing(eid)?)))
                .collect();
            if ring_pts.is_empty() {
                continue;
            }
            // Order radially outward from the central puncture.
            if cut.order_auto {
                ring_pts.sort_by(|a, b| {
                    let ra = a.1[0].hypot(a.1[1]);
                    let rb = b.1[0].hypot(b.1[1]);
                    ra.total_cmp(&rb)
                });
            }
            let ordered_pts: Vec<[f64; 2]> = ring_pts.into_iter().map(|(_, p)| p).collect();
            if let Some(geom) = overlays::annulus_cut_geometry(
                &ordered_pts,
                tr.r_out,
                cut.overhang,
                tr.direction,
                cut.side,
                cut.flag,
                cut.flag_scale,
            ) {
                let raw_curve = curves::routed_curve(&geom.curve_points)?;
                let drawn = if r0 > 0.0 && r0 < curves::length(&raw_curve) - 1e-3 {
                    curves::trim(&raw_curve, r0, 0.0)?
                } else {
                    raw_curve
                };
                strokes.push(CollisionStroke {
                    radius: cut.width / UNIT / 2.0,
                    path: drawn.clone(),
                });
                let mut marks = vec![Element::Path {
                    path: drawn,
                    stroke: Stroke {
                        paint: cut.color.clone(),
                        width: cut.width,
                        dash: cut.dash,
                        round_cap: true,
                    },
                }];
                if cut.flag {
                    push_cut_flag(
                        &mut marks,
                        geom.flag_tip,
                        geom.flag_dir,
                        &cut.color,
                        geom.flag_side,
                        cut.flag_scale,
                        cut.width,
                    );
                }
                elements.push(cut.element(scene, marks));
                for b in geom.obstacle_boxes {
                    obstacles.push(Bounds {
                        left: b.left,
                        right: b.right,
                        bottom: b.bottom,
                        top: b.top,
                    });
                }
            }
        }
    } else {
        // 2. Flat-strip vertical initial-state seam rays.
        let mut fs_strip_y_bounds: Option<(f64, f64, f64)> = None;
        if let Some(seam) = &scene.overlays.seam_cuts {
            let mut y_min = f64::INFINITY;
            let mut y_max = f64::NEG_INFINITY;
            let mut x_min = f64::INFINITY;
            let mut x_max = f64::NEG_INFINITY;
            for node in &laid.nodes {
                let p = laid.node(node.node);
                x_min = x_min.min(p[0]);
                x_max = x_max.max(p[0]);
                y_min = y_min.min(p[1]);
                y_max = y_max.max(p[1]);
            }
            for carrier in &laid.carriers {
                for &pt in carrier {
                    x_min = x_min.min(pt[0]);
                    x_max = x_max.max(pt[0]);
                    y_min = y_min.min(pt[1]);
                    y_max = y_max.max(pt[1]);
                }
            }
            for edge in &laid.edges {
                if let Some(pos) = &edge.pos {
                    x_min = x_min.min(pos.x);
                    x_max = x_max.max(pos.x);
                    y_min = y_min.min(pos.y);
                    y_max = y_max.max(pos.y);
                }
            }
            let [left, right] = seam_tips(laid, &seam.pairs);
            let seam_xs: Vec<_> = [
                left.iter().map(|tip| tip[0]).reduce(f64::min),
                right.iter().map(|tip| tip[0]).reduce(f64::max),
            ]
            .into_iter()
            .flatten()
            .collect();
            if y_min.is_finite() && y_max.is_finite() {
                fs_strip_y_bounds = Some((y_min, y_max, seam.pad_y.max(1.15)));
            }
            if !seam_xs.is_empty() && y_min.is_finite() && y_max.is_finite() {
                let bounds = StripBounds {
                    left: x_min,
                    right: x_max,
                    bottom: y_min,
                    top: y_max,
                };
                for ray in overlays::seam_cut_rays(
                    &seam_xs,
                    bounds,
                    seam.pad_y.max(1.15),
                    &seam.root,
                    seam.flag_side,
                ) {
                    let path = line_path(ray.start, ray.end);
                    strokes.push(CollisionStroke {
                        radius: seam.width / UNIT / 2.0,
                        path: path.clone(),
                    });
                    elements.push(Element::Path {
                        path,
                        stroke: Stroke {
                            paint: seam.color.clone(),
                            width: seam.width,
                            dash: Dash::Solid,
                            round_cap: true,
                        },
                    });
                    if seam.flags {
                        push_cut_flag(
                            &mut elements,
                            ray.flag_tip,
                            ray.flag_dir,
                            &seam.color,
                            ray.flag_side,
                            seam.flag_scale,
                            seam.width,
                        );
                        let fr = 0.45 * seam.flag_scale;
                        obstacles.push(Bounds {
                            left: ray.flag_tip[0] - fr,
                            right: ray.flag_tip[0] + fr,
                            bottom: ray.flag_tip[1] - fr,
                            top: ray.flag_tip[1] + fr,
                        });
                    }
                }
            }
        }

        // 3. Flat-strip declarative final-state cuts.
        for cut in &scene.overlays.cuts {
            // Special case: single-edge self-loop (tadpole) cut radiates cleanly from the
            // interior of the loop face through the loop apex, avoiding vertex overlap.
            let tadpole_geom = if cut.edges.len() == 1 {
                let eid = cut.edges[0];
                laid.edges.get(eid).and_then(|edge| {
                    let (Some(src), Some(snk)) = (&edge.source, &edge.sink) else {
                        return None;
                    };
                    if src.node != snk.node {
                        return None;
                    }
                    let carrier = laid.carriers.get(eid)?;
                    if carrier.len() < 3 {
                        return None;
                    }
                    let v0 = laid.node(src.node);
                    let mut apex = carrier[carrier.len() / 2];
                    let mut max_d = -1.0_f64;
                    for &pt in carrier {
                        let d = (pt[0] - v0[0]).hypot(pt[1] - v0[1]);
                        if d > max_d {
                            max_d = d;
                            apex = pt;
                        }
                    }
                    if max_d < 1e-4 {
                        return None;
                    }
                    let dir = [(apex[0] - v0[0]) / max_d, (apex[1] - v0[1]) / max_d];
                    let r_loop = 0.5 * max_d;
                    let eff_pr_pt = (r_loop * UNIT * 0.36).clamp(1.6, cut.puncture_radius_pt);
                    let eff_pr_u = eff_pr_pt / UNIT;
                    let node_r = scene.nodes.get(src.node).map_or(0.16, |n| n.radius);
                    // Start strictly inside the loop face, clear of v0's rim.
                    let min_dist = node_r + eff_pr_u + 0.14;
                    let start_dist = (max_d * 0.55).max(min_dist).min(max_d * 0.82);
                    let p_start = [v0[0] + dir[0] * start_dist, v0[1] + dir[1] * start_dist];
                    let out_ext = cut.overhang.clamp(0.55, 0.90);
                    let p_end = [apex[0] + dir[0] * out_ext, apex[1] + dir[1] * out_ext];
                    let resolved_side = cut.side.unwrap_or(1);
                    let orientation = if resolved_side >= 0 { "in" } else { "out" }.to_owned();
                    let mut obstacle_boxes = Vec::new();
                    if cut.show_puncture {
                        obstacle_boxes.push(overlays::ObstacleBox::around(
                            p_start,
                            (eff_pr_u + 0.25).max(0.45),
                        ));
                    }
                    if cut.flag {
                        obstacle_boxes
                            .push(overlays::ObstacleBox::around(p_end, 0.65 * cut.flag_scale));
                    }
                    Some((
                        overlays::CutCurveGeometry {
                            curve_points: vec![p_start, apex, p_end],
                            puncture_pos: cut.show_puncture.then_some(p_start),
                            flag_tip: p_end,
                            flag_dir: dir,
                            flag_side: resolved_side,
                            orientation,
                            obstacle_boxes,
                        },
                        eff_pr_pt,
                    ))
                })
            } else {
                None
            };

            let (geom_opt, eff_pr_pt) = if let Some((g, pr_pt)) = tadpole_geom {
                (Some(g), pr_pt)
            } else {
                let mut edge_pts = Vec::new();
                let mut single_tangent = None;
                for &eid in &cut.edges {
                    if let Some(edge) = laid.edges.get(eid) {
                        if let Some(point) = crossing(eid) {
                            edge_pts.push((eid, point));
                            if cut.edges.len() == 1 {
                                if let Some(carrier) = laid.carriers.get(eid) {
                                    if carrier.len() >= 2 {
                                        let mid = carrier.len() / 2;
                                        let a = carrier[mid.saturating_sub(1)];
                                        let b = carrier[(mid + 1).min(carrier.len() - 1)];
                                        if (b[0] - a[0]).hypot(b[1] - a[1]) > 1e-6 {
                                            single_tangent = Some([b[0] - a[0], b[1] - a[1]]);
                                        }
                                    }
                                }
                                if single_tangent.is_none() {
                                    if let (Some(src), Some(snk)) = (&edge.source, &edge.sink) {
                                        let a = laid.node(src.node);
                                        let b = laid.node(snk.node);
                                        single_tangent = Some([b[0] - a[0], b[1] - a[1]]);
                                    }
                                }
                            }
                        }
                    }
                }
                let pr_units = cut.puncture_radius_pt / UNIT;
                // Flat-strip forward-scattering cuts have no root puncture (roots only appear in annulus mode).
                let show_puncture = cut.show_puncture && fs_strip_y_bounds.is_none();
                let mut geom = overlays::cut_through_geometry(
                    &edge_pts,
                    single_tangent,
                    &cut.root,
                    cut.order_auto,
                    cut.reverse,
                    cut.overhang,
                    cut.side,
                    show_puncture,
                    pr_units,
                    cut.flag,
                    cut.flag_scale,
                );
                // On flat-strip forward-scattering diagrams, extend the cut's bottom end cleanly
                // down to the strip bottom rail (below the lowest arc of the graph) with no root puncture.
                if let Some((strip_y_min, strip_y_max, pad_y)) = fs_strip_y_bounds {
                    if let Some(ref mut g) = geom {
                        g.puncture_pos = None;
                        if g.curve_points.len() >= 2 {
                            let y_bot_rail = strip_y_min - pad_y;
                            let y_top_rail = strip_y_max + (pad_y * 0.65).max(0.65);
                            if cut.root != "top" {
                                let p0 = g.curve_points[0];
                                let p1 = g.curve_points[1];
                                if p0[1] > y_bot_rail {
                                    let dx = p0[0] - p1[0];
                                    let dy = p0[1] - p1[1];
                                    let len = dx.hypot(dy);
                                    if len > 1e-4 && dy / len < -0.25 {
                                        let ux = dx / len;
                                        let uy = dy / len;
                                        let t = (y_bot_rail - p0[1]) / uy;
                                        let shift_x = (ux * t).clamp(-1.8, 1.8);
                                        g.curve_points[0] = [p0[0] + shift_x, y_bot_rail];
                                    } else {
                                        g.curve_points[0] = [p0[0], y_bot_rail];
                                    }
                                }
                                let last_i = g.curve_points.len() - 1;
                                let pe = g.curve_points[last_i];
                                let pp = g.curve_points[last_i - 1];
                                if pe[1] < y_top_rail {
                                    let dx = pe[0] - pp[0];
                                    let dy = pe[1] - pp[1];
                                    let len = dx.hypot(dy);
                                    if len > 1e-4 && dy / len > 0.25 {
                                        let ux = dx / len;
                                        let uy = dy / len;
                                        let t = (y_top_rail - pe[1]) / uy;
                                        let shift_x = (ux * t).clamp(-1.4, 1.4);
                                        let new_end = [pe[0] + shift_x, y_top_rail];
                                        g.curve_points[last_i] = new_end;
                                        g.flag_tip = new_end;
                                    }
                                }
                            } else {
                                let p0 = g.curve_points[0];
                                let p1 = g.curve_points[1];
                                let y_top_ext = strip_y_max + pad_y;
                                if p0[1] < y_top_ext {
                                    let dx = p0[0] - p1[0];
                                    let dy = p0[1] - p1[1];
                                    let len = dx.hypot(dy);
                                    if len > 1e-4 && dy / len > 0.25 {
                                        let ux = dx / len;
                                        let uy = dy / len;
                                        let t = (y_top_ext - p0[1]) / uy;
                                        let shift_x = (ux * t).clamp(-1.8, 1.8);
                                        g.curve_points[0] = [p0[0] + shift_x, y_top_ext];
                                    } else {
                                        g.curve_points[0] = [p0[0], y_top_ext];
                                    }
                                }
                            }
                        }
                    }
                }
                // Keep generic cut punctures from colliding directly with any vertex.
                if let Some(ref mut g) = geom {
                    if let Some(mut p0) = g.puncture_pos {
                        if g.curve_points.len() >= 2 {
                            let p1 = g.curve_points[1];
                            let dx = p0[0] - p1[0];
                            let dy = p0[1] - p1[1];
                            let len = dx.hypot(dy);
                            if len > 1e-4 {
                                let ux = dx / len;
                                let uy = dy / len;
                                for (ni, n) in scene.nodes.iter().enumerate() {
                                    let v = laid.node(ni);
                                    let clear = pr_units + n.radius + 0.22;
                                    if (p0[0] - v[0]).hypot(p0[1] - v[1]) < clear {
                                        // Push puncture cleanly past the vertex along the ray.
                                        p0 = [v[0] + ux * clear, v[1] + uy * clear];
                                        g.curve_points[0] = p0;
                                        g.puncture_pos = Some(p0);
                                    }
                                }
                            }
                        }
                    }
                }
                if let Some(g) = &mut geom {
                    fly_toward(g, cut, laid);
                }
                (geom, cut.puncture_radius_pt)
            };

            let pr_units = eff_pr_pt / UNIT;
            if let Some(geom) = geom_opt {
                let raw_curve = curves::routed_curve(&geom.curve_points)?;
                let drawn = if geom.puncture_pos.is_some()
                    && pr_units > 0.0
                    && pr_units < curves::length(&raw_curve) - 1e-3
                {
                    curves::trim(&raw_curve, pr_units, 0.0)?
                } else {
                    raw_curve
                };
                strokes.push(CollisionStroke {
                    radius: cut.width / UNIT / 2.0,
                    path: drawn.clone(),
                });
                let mut marks = vec![Element::Path {
                    path: drawn,
                    stroke: Stroke {
                        paint: cut.color.clone(),
                        width: cut.width,
                        dash: cut.dash,
                        round_cap: true,
                    },
                }];
                if cut.flag {
                    push_cut_flag(
                        &mut marks,
                        geom.flag_tip,
                        geom.flag_dir,
                        &cut.color,
                        geom.flag_side,
                        cut.flag_scale,
                        cut.width,
                    );
                    let poly = overlays::cut_flag_polygon(
                        geom.flag_tip,
                        geom.flag_dir,
                        geom.flag_side,
                        cut.flag_scale,
                        5.8 / UNIT,
                        5.0 / UNIT,
                    );
                    let pad = 0.28;
                    let mut left = f64::INFINITY;
                    let mut right = f64::NEG_INFINITY;
                    let mut bottom = f64::INFINITY;
                    let mut top = f64::NEG_INFINITY;
                    for p in poly {
                        left = left.min(p[0]);
                        right = right.max(p[0]);
                        bottom = bottom.min(p[1]);
                        top = top.max(p[1]);
                    }
                    let mut flag_path = BezPath::new();
                    flag_path.move_to((poly[0][0], poly[0][1]));
                    for p in &poly[1..] {
                        flag_path.line_to((p[0], p[1]));
                    }
                    flag_path.close_path();
                    strokes.push(CollisionStroke {
                        radius: (cut.width / UNIT / 2.0).max(0.08),
                        path: flag_path,
                    });
                    obstacles.push(Bounds {
                        left: left - pad,
                        right: right + pad,
                        bottom: bottom - pad,
                        top: top + pad,
                    });
                }
                if let Some(p_pos) = geom.puncture_pos {
                    push_puncture(
                        &mut marks,
                        p_pos,
                        eff_pr_pt,
                        &cut.color,
                        "#ffffff",
                        cut.width,
                        &geom.orientation,
                    );
                    let mut p_path = BezPath::new();
                    p_path.move_to((p_pos[0] - pr_units, p_pos[1]));
                    p_path.line_to((p_pos[0] + pr_units, p_pos[1]));
                    p_path.move_to((p_pos[0], p_pos[1] - pr_units));
                    p_path.line_to((p_pos[0], p_pos[1] + pr_units));
                    strokes.push(CollisionStroke {
                        radius: (pr_units * 0.65).max(0.12),
                        path: p_path,
                    });
                    let r = (pr_units + 0.45).max(0.75);
                    obstacles.push(Bounds {
                        left: p_pos[0] - r,
                        right: p_pos[0] + r,
                        bottom: p_pos[1] - r,
                        top: p_pos[1] + r,
                    });
                }
                elements.push(cut.element(scene, marks));
                for b in geom.obstacle_boxes {
                    obstacles.push(Bounds {
                        left: b.left,
                        right: b.right,
                        bottom: b.bottom,
                        top: b.top,
                    });
                }
            }
        }
    }

    // 4. Standalone punctures and UV counterterm saltires.
    for p in &scene.overlays.punctures {
        push_puncture(
            &mut elements,
            p.at,
            p.radius_pt,
            &p.color,
            &p.fill,
            p.width,
            &p.orientation,
        );
        let r = (p.radius_pt / UNIT + 0.35).max(0.65);
        obstacles.push(Bounds {
            left: p.at[0] - r,
            right: p.at[0] + r,
            bottom: p.at[1] - r,
            top: p.at[1] + r,
        });
    }
    for ct in &scene.overlays.counterterms {
        push_counterterm(&mut elements, ct);
        let r = (ct.radius_pt / UNIT + 0.25).max(0.55);
        obstacles.push(Bounds {
            left: ct.at[0] - r,
            right: ct.at[0] + r,
            bottom: ct.at[1] - r,
            top: ct.at[1] + r,
        });
    }

    Ok(CollectedOverlays {
        elements,
        obstacles,
        strokes,
    })
}
