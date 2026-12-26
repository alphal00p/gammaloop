//! Hidden geometry banks for the interactive CFF (cross-free family) and LTD
//! (loop-tree duality) explorers.
//!
//! The bank is a `<g data-linnet-energy-geometry style="display:none">` in the
//! rendered SVG, in the same coordinates as the visible graph. Viewers clone
//! its precomputed Kurvst paths and frames instead of measuring or offsetting
//! DOM paths themselves. The canvas grows to contain every outline, so the
//! initial camera never clips one; half-edges and bands do not resize it.
use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use super::drawn::{DrawnEdge, DrawnGraph, RegionOutline};
use super::labels::{Bounds, Stroke as CollisionStroke};
use super::overlays::{
    parallel_runs, PoleCutOverlay, PoleRole, RegionScope, POLE_MARK_HEIGHT, POLE_MARK_REACH,
};
use super::{curves, output, BankEntry, Dash, Drawing, Element, SplitGap, UNIT};

/// The explorer a geometry bank serves.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum EnergyLayerMode {
    /// Cross-free family energy surfaces: offset half-edge bands and surface outlines.
    #[default]
    Cff,
    /// Loop-tree duality residues: split half-edges and spanning-tree partitions.
    Ltd,
}

impl EnergyLayerMode {
    fn name(self) -> &'static str {
        match self {
            Self::Cff => "cff",
            Self::Ltd => "ltd",
        }
    }
}

/// One requested outline: a CFF energy surface or an LTD vertex partition.
///
/// ```
/// use linnest::svg::{EnergyContour, RegionScope};
/// let surface = EnergyContour::surface("3", vec![0, 1], 1);
/// assert_eq!((surface.scope, surface.level), (RegionScope::Internal, 1));
/// let partition = EnergyContour::partition("0-2", vec![0, 2]);
/// assert_eq!(partition.scope, RegionScope::HalfEdges);
/// ```
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EnergyContour {
    /// Surface id (CFF) or partition key (LTD), emitted verbatim.
    pub key: String,
    /// Scene vertex indices.
    pub nodes: Vec<usize>,
    /// Scene edge indices for [`RegionScope::Internal`]; `None` encloses every
    /// edge between two members.
    #[serde(default)]
    pub internal_edges: Option<Vec<usize>>,
    #[serde(default)]
    pub scope: RegionScope,
    /// Nesting level: each level widens the default radius.
    #[serde(default)]
    pub level: usize,
    /// Offset in drawing units. `None` clears the largest member vertex by
    /// [`EnergyLayerConfig::contour_padding`] plus one
    /// [`EnergyLayerConfig::contour_level_step`] per level.
    #[serde(default)]
    pub radius: Option<f64>,
    /// Whether labels keep clear of this outline, as of one an explorer opens on.
    #[serde(default)]
    pub guard: bool,
}

impl EnergyContour {
    /// A CFF energy surface enclosing its vertices and internal edges.
    #[must_use]
    pub fn surface(key: impl Into<String>, nodes: Vec<usize>, level: usize) -> Self {
        Self {
            key: key.into(),
            nodes,
            internal_edges: None,
            scope: RegionScope::Internal,
            level,
            radius: None,
            guard: false,
        }
    }

    /// An LTD spanning-tree partition enclosing its vertices' half-edges.
    #[must_use]
    pub fn partition(key: impl Into<String>, nodes: Vec<usize>) -> Self {
        Self {
            scope: RegionScope::HalfEdges,
            ..Self::surface(key, nodes, 0)
        }
    }
}

/// Band slots, in units of the band spacing.
pub const BAND_SLOTS: [f64; 9] = [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0];

/// Hidden explorer geometry emitted with a scene; see the module docs.
///
/// Lengths are drawing units. Every bank path is a cubic Kurvst path in SVG
/// coordinates, and every frame gives `data-x`, `data-y` and `data-angle` (in
/// degrees, clockwise on screen) of the edge direction, source to sink.
///
/// A CFF bank holds, per painted half-edge, the half-edge extended to its
/// vertex center (`data-mini-halfedge`), and for internal edges its
/// [`BAND_SLOTS`] parallel offsets at `band_spacing` (`data-band-spacing=
/// "standard"`, of the painted half-edge) and `mini_band_spacing` (`"mini"`,
/// of the extended one); a slot's positive offsets lie left of the
/// half-edge direction. It adds each internal edge's midpoint frame
/// (`data-midpoint-edge`) and each requested surface outline
/// (`data-contour-surface`, `-level`, `-nodes`, `-edges`).
///
/// An LTD bank holds every half-edge extended to its vertex center
/// (`data-ltd-halfedge`), unsplit (`data-variant="full"`) and, for internal
/// edges, split by `cut_gap` (`"cut"`) and `pole_gap` (`"pole"`). Dashed edges
/// widen both past their dash pitch, the cut more than the pole, as
/// [`PoleRole::effective_gap`] does. Internal edge midpoint frames add the
/// sink half's own midpoint (`data-cycle-*`) for cycle arrows, and the split
/// faces where a cut or pole marker's chevrons sit: the source half's end
/// (`data-cut-src-*`, `data-pole-src-*`) and the sink half's start
/// (`data-cut-snk-*`, `data-pole-snk-*`). Each requested partition is
/// outlined (`data-partition-key`, `-nodes`, `-edges`).
///
/// ```
/// use linnest::svg::{EnergyContour, EnergyLayerConfig, EnergyLayerMode};
/// let cff = EnergyLayerConfig::cff(vec![EnergyContour::surface("0", vec![0, 1], 0)]);
/// assert_eq!(cff.mode, EnergyLayerMode::Cff);
/// let ltd = EnergyLayerConfig::ltd(Vec::new());
/// assert_eq!(ltd.cut_gap, 0.58);
/// ```
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct EnergyLayerConfig {
    pub mode: EnergyLayerMode,
    pub contours: Vec<EnergyContour>,
    pub band_spacing: f64,
    pub mini_band_spacing: f64,
    pub cut_gap: f64,
    pub pole_gap: f64,
    pub contour_padding: f64,
    pub contour_level_step: f64,
}

impl Default for EnergyLayerConfig {
    fn default() -> Self {
        Self {
            mode: EnergyLayerMode::Cff,
            contours: Vec::new(),
            band_spacing: 3.0 / UNIT,
            mini_band_spacing: 4.0 / UNIT,
            cut_gap: PoleCutOverlay::CUT_GAP,
            pole_gap: PoleCutOverlay::POLE_GAP,
            contour_padding: 4.0 / UNIT,
            contour_level_step: 4.0 / UNIT,
        }
    }
}

impl EnergyLayerConfig {
    /// A CFF bank outlining `contours`.
    #[must_use]
    pub fn cff(contours: Vec<EnergyContour>) -> Self {
        Self {
            contours,
            ..Self::default()
        }
    }

    /// An LTD bank outlining `contours`.
    #[must_use]
    pub fn ltd(contours: Vec<EnergyContour>) -> Self {
        Self {
            mode: EnergyLayerMode::Ltd,
            contours,
            ..Self::default()
        }
    }
}

type Attributes = Vec<(&'static str, String)>;

/// Outline stroke width the explorers paint, in points.
const OUTLINE_STROKE: f64 = 1.6;
/// Pole chevron stroke half-width and clearance, in drawing units.
const POLE_MARK_CLEARANCE: f64 = 1.2 / UNIT;
/// Space labels keep from a guarded outline, past its stroke, in points.
const OUTLINE_CLEARANCE: f64 = 1.5;

/// What labels avoid before the bank exists: the outer perimeter of the
/// outlines and the marks an explorer paints from it.
#[derive(Default)]
pub(super) struct LabelGuards {
    pub strokes: Vec<CollisionStroke>,
    pub obstacles: Vec<Bounds>,
}

/// The radius of `contour`: explicit, or clearing its largest member by the
/// padding and level steps.
fn radius(drawn: &DrawnGraph<'_>, config: &EnergyLayerConfig, contour: &EnergyContour) -> f64 {
    contour.radius.unwrap_or_else(|| {
        drawn.largest_extent(&contour.nodes)
            + config.contour_padding
            + contour.level as f64 * config.contour_level_step
    })
}

/// The outline of `contour`, at its [`radius`].
fn outline(
    drawn: &DrawnGraph<'_>,
    config: &EnergyLayerConfig,
    contour: &EnergyContour,
) -> Option<RegionOutline> {
    drawn.region(
        &contour.nodes,
        contour.scope,
        contour.internal_edges.as_deref(),
        radius(drawn, config, contour),
    )
}

/// The perimeter the outermost outlines share: every outlined vertex, and
/// each radius at which a maximal vertex set (one no larger set contains) is
/// drawn. Where a maximal outline cuts in to exclude a vertex, it crosses that
/// vertex's edges; their labels cannot avoid it, so the perimeter omits it.
fn perimeter(drawn: &DrawnGraph<'_>, config: &EnergyLayerConfig) -> (Vec<usize>, Vec<f64>) {
    let set = |contour: &EnergyContour| {
        let mut nodes = contour.nodes.clone();
        nodes.sort_unstable();
        nodes.dedup();
        nodes
    };
    let sets: BTreeSet<Vec<usize>> = config.contours.iter().map(set).collect();
    let maximal = |nodes: &[usize]| {
        !sets.iter().any(|other| {
            other.len() > nodes.len() && nodes.iter().all(|node| other.binary_search(node).is_ok())
        })
    };
    let mut radii: Vec<f64> = config
        .contours
        .iter()
        .filter(|contour| maximal(&set(contour)))
        .map(|contour| radius(drawn, config, contour))
        .collect();
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let nodes = sets.into_iter().flatten().collect::<BTreeSet<_>>();
    (nodes.into_iter().collect(), radii)
}

/// Label guards of `config` for a drawn scene; see [`LabelGuards`].
///
/// A CFF explorer paints surface outlines and an LTD explorer partition
/// outlines; labels clear their shared outer [`perimeter`] at every drawn
/// radius. An LTD explorer also paints a cut or pole marker across the
/// middle of each internal edge, which labels leave free.
pub(super) fn label_guards(
    drawn: &DrawnGraph<'_>,
    config: &EnergyLayerConfig,
) -> Result<LabelGuards, String> {
    let mut guards = LabelGuards::default();
    let scope = match config.mode {
        EnergyLayerMode::Cff => RegionScope::Internal,
        EnergyLayerMode::Ltd => RegionScope::HalfEdges,
    };
    let (nodes, radii) = perimeter(drawn, config);
    let perimeters = radii
        .into_iter()
        .filter_map(|radius| drawn.region(&nodes, scope, None, radius));
    let guarded = config
        .contours
        .iter()
        .filter(|contour| contour.guard)
        .filter_map(|contour| outline(drawn, config, contour));
    for traced in perimeters.chain(guarded) {
        guards.strokes.push(CollisionStroke {
            radius: (OUTLINE_STROKE / 2.0 + OUTLINE_CLEARANCE) / UNIT,
            path: traced.path,
        });
    }
    if config.mode == EnergyLayerMode::Ltd {
        for edge in drawn.edges {
            let Some(middle) = midpoint(edge) else {
                continue;
            };
            let dashed = dashed(drawn, drawn.record(edge).edge);
            let gap = PoleRole::Cut.effective_gap(config.cut_gap, dashed);
            let extent = POLE_MARK_HEIGHT.max(gap / 2.0 + POLE_MARK_REACH) + POLE_MARK_CLEARANCE;
            let [x, y] = middle.point;
            guards.obstacles.push(Bounds {
                left: x - extent,
                right: x + extent,
                bottom: y - extent,
                top: y + extent,
            });
        }
    }
    Ok(guards)
}

/// Whether scene edge `edge` is drawn dashed or dotted.
fn dashed(drawn: &DrawnGraph<'_>, edge: usize) -> bool {
    drawn
        .scene
        .edges
        .get(edge)
        .is_some_and(|drawing| drawing.stroke.dash != Dash::Solid)
}

/// The direction frame where the halves of a paired edge meet.
fn midpoint(edge: &DrawnEdge) -> Option<curves::Frame> {
    let [source, sink] = edge.parts.as_slice() else {
        return None;
    };
    let (a, b) = (
        curves::end_frame(source, false)?,
        curves::end_frame(sink, true)?,
    );
    let unit = |v: [f64; 2]| {
        let length = v[0].hypot(v[1]).max(1e-12);
        [v[0] / length, v[1] / length]
    };
    let (ua, ub) = (unit(a.tangent), unit(b.tangent));
    Some(curves::Frame {
        point: [
            (a.point[0] + b.point[0]) / 2.0,
            (a.point[1] + b.point[1]) / 2.0,
        ],
        tangent: [ua[0] + ub[0], ua[1] + ub[1]],
    })
}

fn cff_entries(
    drawn: &DrawnGraph<'_>,
    config: &EnergyLayerConfig,
    entries: &mut Vec<BankEntry>,
) -> Result<(), String> {
    for edge in drawn.edges {
        let record = drawn.record(edge);
        let edge_id = drawn.edge_id(record.edge).to_string();
        let paired = record.source.is_some() && record.sink.is_some();
        for half in drawn.halves(edge) {
            let extended = drawn.extended(&half);
            let owner = [
                ("data-owner", half.owner.clone()),
                ("data-flow", half.flow.to_owned()),
            ];
            if paired {
                for (name, spacing, path) in [
                    ("standard", config.band_spacing, half.path),
                    ("mini", config.mini_band_spacing, &extended),
                ] {
                    for slot in BAND_SLOTS {
                        let mut attributes: Attributes = vec![("data-band-edge", edge_id.clone())];
                        attributes.extend(owner.clone());
                        attributes.extend([
                            ("data-slot", output::number(slot)),
                            ("data-band-spacing", name.to_owned()),
                        ]);
                        entries.push(BankEntry::Path {
                            attributes,
                            path: parallel_runs(&[path], slot * spacing)?,
                            bounded: false,
                        });
                    }
                }
            }
            let mut attributes: Attributes = vec![
                ("data-mini-halfedge", half.hedge.clone()),
                ("data-edge", edge_id.clone()),
            ];
            attributes.extend(owner);
            entries.push(BankEntry::Path {
                attributes,
                path: extended,
                bounded: false,
            });
        }
        if let Some(frame) = midpoint(edge).filter(|_| paired) {
            entries.push(BankEntry::Frame {
                attributes: vec![("data-midpoint-edge", edge_id)],
                frame,
                named: Vec::new(),
            });
        }
    }
    Ok(())
}

fn ltd_entries(
    drawn: &DrawnGraph<'_>,
    config: &EnergyLayerConfig,
    entries: &mut Vec<BankEntry>,
) -> Result<(), String> {
    for edge in drawn.edges {
        let record = drawn.record(edge);
        let edge_id = drawn.edge_id(record.edge).to_string();
        let paired = record.source.is_some() && record.sink.is_some();
        let dashed = dashed(drawn, record.edge);
        let anchor = record.pos.as_ref().map_or([0.0; 2], |pos| [pos.x, pos.y]);
        let split = |role: PoleRole, gap| role.split_gap(gap, config.cut_gap, dashed);
        let variants: &[(&str, SplitGap)] = if paired {
            &[
                ("full", SplitGap::default()),
                ("cut", split(PoleRole::Cut, config.cut_gap)),
                ("pole", split(PoleRole::Surface, config.pole_gap)),
            ]
        } else {
            &[("full", SplitGap::default())]
        };
        let mut middle = None;
        let mut named = Vec::new();
        for &(variant, gap) in variants {
            let (_, parts) = Drawing::edge_paths(
                drawn.scene,
                drawn.typeset,
                drawn.laid,
                record,
                &drawn.laid.carriers[edge.record],
                anchor,
                gap,
            )?;
            let split = DrawnEdge {
                record: edge.record,
                parts,
            };
            for half in drawn.halves(&split) {
                let path = drawn.extended(&half);
                if variant == "full" && half.flow == "sink" {
                    let length = curves::length(&path);
                    if let Some(cycle) = curves::frames(&path, vec![length / 2.0])?.pop() {
                        named.push(("cycle", cycle));
                    }
                }
                entries.push(BankEntry::Path {
                    attributes: vec![
                        ("data-ltd-halfedge", half.hedge.clone()),
                        ("data-edge", edge_id.clone()),
                        ("data-owner", half.owner.clone()),
                        ("data-flow", half.flow.to_owned()),
                        ("data-variant", variant.to_owned()),
                    ],
                    path,
                    bounded: false,
                });
            }
            match (variant, split.parts.as_slice()) {
                ("full", _) => middle = midpoint(&split),
                // The faces of the split, where the marker's chevrons sit.
                (_, [source, sink]) => {
                    let faces = [
                        (variant == "cut", "cut-src", "cut-snk"),
                        (variant == "pole", "pole-src", "pole-snk"),
                    ];
                    let (_, open, close) = faces
                        .into_iter()
                        .find(|(matched, ..)| *matched)
                        .ok_or("a split LTD variant is a cut or a pole")?;
                    named.extend(curves::end_frame(source, false).map(|face| (open, face)));
                    named.extend(curves::end_frame(sink, true).map(|face| (close, face)));
                }
                _ => {}
            }
        }
        if let Some(frame) = middle.filter(|_| paired) {
            entries.push(BankEntry::Frame {
                attributes: vec![("data-midpoint-edge", edge_id)],
                frame,
                named,
            });
        }
    }
    Ok(())
}

/// The hidden geometry bank of `config` for a drawn scene.
pub(super) fn bank(drawn: &DrawnGraph<'_>, config: &EnergyLayerConfig) -> Result<Element, String> {
    let mut entries = Vec::new();
    match config.mode {
        EnergyLayerMode::Cff => cff_entries(drawn, config, &mut entries)?,
        EnergyLayerMode::Ltd => ltd_entries(drawn, config, &mut entries)?,
    }
    for contour in &config.contours {
        let Some(outline) = outline(drawn, config, contour) else {
            continue;
        };
        let (nodes, edges) = (
            drawn.node_ids(&outline.nodes),
            drawn.edge_ids(&outline.edges),
        );
        let attributes = match config.mode {
            EnergyLayerMode::Cff => vec![
                ("data-contour-surface", contour.key.clone()),
                ("data-contour-level", contour.level.to_string()),
                ("data-contour-nodes", nodes),
                ("data-contour-edges", edges),
            ],
            EnergyLayerMode::Ltd => vec![
                ("data-partition-key", contour.key.clone()),
                ("data-partition-nodes", nodes),
                ("data-partition-edges", edges),
            ],
        };
        entries.push(BankEntry::Path {
            attributes,
            path: outline.path,
            bounded: true,
        });
    }
    Ok(Element::Bank {
        mode: config.mode.name(),
        entries,
    })
}
