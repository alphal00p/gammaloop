//! Per-frame geometry for the live stage.
//!
//! The stage draws the same trimmed, patterned paths as the exported SVG: both
//! come from [`Drawing::edge_paths`] and [`Drawing::paint_edge`]. Only labels
//! differ. The export searches for collision-free positions, which may jump
//! between frames, so the stage keeps each label beside its edge instead.
use std::borrow::Cow;
use std::ops::{Add, Mul, Sub};

use kurbo::{
    BezPath, Line, ParamCurve, ParamCurveArclen, ParamCurveNearest, PathEl, Point, Rect,
    Shape as _, Vec2,
};
use serde::Serialize;

use super::labels::{Candidates, Obstacles};
use super::roll::{self, Roll};
use super::{Playground, Result};
use crate::overlays::{self, AnnulusTransform};
use crate::svg::overlays as svg_overlays;
use crate::svg::overlays::{AnnulusOverlay, CollectedOverlays, SplitCenters};
use crate::svg::{
    curves, Dash, Drawing, Element, Laid, Pattern, Scene, SplitGap, Stroke, Typeset, UNIT,
};
use crate::TypstDotEdge;

/// Clearance between a label box and the line it describes.
const LABEL_GAP: f64 = 0.16;
/// Clearance between a label box and the free end of its leg.
const TIP_GAP: f64 = 0.24;
/// Where along a cut propagator its label sits, clear of the cut in the middle.
const CUT_LABEL_AT: f64 = 0.27;
/// Points joining a strip overlay to its annulus counterpart before refinement.
const ROLL_SAMPLES: usize = 16;
/// How far a rolled overlay may stray from its chords between its points.
const ROLL_TOLERANCE: f64 = 2.5e-3;
/// How often refinement may halve an interval between two rolled points.
const ROLL_REFINEMENTS: usize = 8;
/// How near a cut passes the middle of a gap to cross its edge there.
const ON_CUT: f64 = 1e-3;
/// Fractions of a path closer than this are one sample.
const SAME_FRACTION: f64 = 1e-9;

/// One snapshot of the displayed drawing. Path data and positions share the
/// playground's coordinates, with `y` pointing up.
#[derive(Debug, Serialize)]
pub(crate) struct Frame {
    pub nodes: Vec<[f64; 2]>,
    /// Drag handles: internal edge anchors and the tips of dangling edges.
    pub edges: Vec<[f64; 2]>,
    pub paths: Vec<EdgePath>,
    /// Cross-section overlays behind and in front of the graph.
    pub under: Vec<Shape>,
    pub over: Vec<Shape>,
    /// `[left, bottom, right, top]` of everything drawn.
    pub bounds: [f64; 4],
    pub iteration: usize,
    pub done: bool,
    pub max_movement: f64,
    pub roll: f64,
    /// The annulus is still easing toward the solved geometry.
    pub settling: bool,
}

/// One drawn edge.
#[derive(Debug, Serialize)]
pub(crate) struct EdgePath {
    /// The visible stroke, trimmed at both vertices.
    pub d: String,
    /// An undecorated, unbroken path for pointer targets, if `d` is not one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hit: Option<String>,
    /// The filled flow arrow.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub head: Option<String>,
    /// Center of the label box.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label: Option<[f64; 2]>,
}

/// An overlay shape. Lengths are layout units.
#[derive(Debug, Serialize)]
pub(crate) struct Shape {
    pub d: String,
    pub fill: String,
    pub stroke: String,
    pub width: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dash: Option<[f64; 2]>,
    pub opacity: f64,
}

/// A stroke's dash lengths in layout units, as the SVG export writes them.
pub(super) fn dash_units(stroke: &Stroke) -> Option<[f64; 2]> {
    let (on, off) = match stroke.dash {
        Dash::Solid => return None,
        Dash::Dashed(on, off) => (on, off),
        Dash::Dotted => (stroke.width, 2.0),
    };
    Some([on / UNIT, off / UNIT])
}

fn rounded(value: f64) -> f64 {
    (value * 1e4).round() / 1e4
}

/// Append `value` with four decimals, without the general float formatter.
fn push_number(out: &mut String, value: f64) {
    let scaled = (value * 1e4).round() as i64;
    if scaled < 0 {
        out.push('-');
    }
    let scaled = scaled.unsigned_abs();
    let mut digits = [0_u8; 20];
    let mut start = digits.len();
    let mut rest = scaled / 10_000;
    loop {
        start -= 1;
        digits[start] = b'0' + (rest % 10) as u8;
        rest /= 10;
        if rest == 0 {
            break;
        }
    }
    out.extend(digits[start..].iter().map(|&digit| digit as char));
    let mut fraction = scaled % 10_000;
    if fraction > 0 {
        out.push('.');
        let mut place = 1000;
        while fraction > 0 {
            out.push((b'0' + (fraction / place) as u8) as char);
            fraction %= place;
            place /= 10;
        }
    }
}

fn push_point(out: &mut String, command: char, point: Point) {
    out.push(command);
    push_number(out, point.x);
    out.push(' ');
    push_number(out, point.y);
}

fn push_path(out: &mut String, path: &BezPath) {
    let mut current = None;
    for element in path.elements() {
        match *element {
            // Consecutive cubics are separate elements that share their knots.
            PathEl::MoveTo(point) => {
                if current != Some(point) {
                    push_point(out, 'M', point);
                }
                current = Some(point);
            }
            PathEl::LineTo(point) => {
                push_point(out, 'L', point);
                current = Some(point);
            }
            PathEl::QuadTo(control, point) => {
                push_point(out, 'Q', control);
                push_point(out, ' ', point);
                current = Some(point);
            }
            PathEl::CurveTo(first, second, point) => {
                push_point(out, 'C', first);
                push_point(out, ' ', second);
                push_point(out, ' ', point);
                current = Some(point);
            }
            PathEl::ClosePath => {
                out.push('Z');
                current = None;
            }
        }
    }
}

fn path_data(path: &BezPath) -> String {
    let mut data = String::new();
    push_path(&mut data, path);
    data
}

fn polygon(points: &[Point]) -> BezPath {
    let mut path = BezPath::new();
    for (index, point) in points.iter().enumerate() {
        if index == 0 {
            path.move_to(*point);
        } else {
            path.line_to(*point);
        }
    }
    path.close_path();
    path
}

/// The drawing as displayed: the solver's geometry, or its rolled image.
pub(super) struct View<'a> {
    playground: &'a Playground,
    /// The solver's geometry, with its ends on the displayed seam.
    strip: Cow<'a, Laid>,
    rolled: Option<Rolled<'a>>,
}

struct Rolled<'a> {
    annulus: &'a AnnulusOverlay,
    transform: &'a AnnulusTransform,
    roll: Roll<'a>,
    laid: Laid,
}

fn embed(
    strip: &Laid,
    annulus: &AnnulusOverlay,
    transform: &AnnulusTransform,
    roll: &Roll<'_>,
) -> Result<Laid> {
    Ok(svg_overlays::embed_laid(
        strip,
        annulus,
        transform.seam_xs(),
        roll.eased(),
        |point| roll.point(point),
    )?)
}

impl<'a> View<'a> {
    pub(super) fn new(playground: &'a Playground) -> Result<Self> {
        let mut strip = Cow::Borrowed(&playground.strip);
        let rolled = match (&playground.scene.overlays.annulus, &playground.transform) {
            (Some(annulus), Some(transform)) => {
                let fitted = svg_overlays::resolve_annulus(&strip, annulus)?;
                strip = Cow::Owned(roll::seat_ends(&strip, &fitted, transform));
                let roll = Roll::new(transform, playground.roll);
                let laid = embed(&strip, annulus, transform, &roll)?;
                Some(Rolled {
                    annulus,
                    transform,
                    roll,
                    laid,
                })
            }
            _ => None,
        };
        Ok(Self {
            playground,
            strip,
            rolled,
        })
    }

    fn laid(&self) -> &Laid {
        self.rolled
            .as_ref()
            .map_or(&self.strip, |rolled| &rolled.laid)
    }

    /// Where each cut edge on screen opens its gap, which its cut crosses.
    pub(super) fn crossings(&self) -> Result<SplitCenters> {
        let playground = self.playground;
        split_centers(&playground.scene, &playground.typeset, self.laid())
    }

    fn eased(&self) -> f64 {
        self.rolled
            .as_ref()
            .map_or(0.0, |rolled| rolled.roll.eased())
    }

    pub(super) fn frame(&self, settling: bool) -> Result<Frame> {
        let playground = self.playground;
        let mut bounds = Rect::new(
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        let mut include = |center: [f64; 2], half: [f64; 2]| {
            bounds = bounds.union(Rect::new(
                center[0] - half[0],
                center[1] - half[1],
                center[0] + half[0],
                center[1] + half[1],
            ));
        };

        let laid = self.laid();
        let nodes: Vec<_> = (0..laid.nodes.len()).map(|node| laid.node(node)).collect();
        let count = nodes.len().max(1) as f64;
        let centroid = nodes.iter().fold([0.0; 2], |sum, node| {
            [sum[0] + node[0] / count, sum[1] + node[1] / count]
        });
        let mut sizes = Vec::with_capacity(nodes.len());
        for (&node, drawing) in nodes.iter().zip(&playground.scene.nodes) {
            let (width, height) = drawing.size(&playground.typeset);
            include(node, [width, height]);
            sizes.push(Vec2::new(width, height));
        }

        let gaps = svg_overlays::cut_edge_gaps(&playground.scene);
        let mut paths: Vec<EdgePath> = Vec::with_capacity(laid.edges.len());
        let mut handles = Vec::with_capacity(laid.edges.len());
        let mut labels = Vec::new();
        let mut obstacles = Obstacles::default();
        for (edge, carrier) in laid.edges.iter().zip(&laid.carriers) {
            let anchor = edge.pos.as_ref().map_or([0.0; 2], |p| [p.x, p.y]);
            let cut = gaps.get(&edge.edge).copied();
            let (path, visible) = self.edge(edge, carrier, anchor, cut)?;
            let reach = playground.scene.edges[edge.edge]
                .pattern
                .as_ref()
                .map_or(0.0, Pattern::amplitude);
            for &point in carrier {
                include(point, [reach, reach]);
            }
            if let Some(page) = playground.scene.edges[edge.edge].label {
                let metrics = playground.typeset.pages[page].metrics;
                let half = Vec2::new(metrics.width, metrics.height) / UNIT / 2.0;
                let centers =
                    self.label_centers(edge, &visible, anchor, half, cut.is_some(), centroid);
                labels.extend(centers.map(|centers| Candidates {
                    path: paths.len(),
                    half,
                    centers,
                }));
            }
            obstacles.add_curve(&visible);
            handles.push(anchor.map(rounded));
            paths.push(path);
        }
        if !labels.is_empty() {
            for (&[x, y], &size) in nodes.iter().zip(&sizes) {
                let center = Point::new(x, y);
                obstacles.add_box(Rect::from_points(center - size, center + size));
            }
            for (label, center) in obstacles.place(labels) {
                include([center.x, center.y], [label.half.x, label.half.y]);
                paths[label.path].label = Some([center.x, center.y].map(rounded));
            }
        }

        let (under, over) = self.overlays(&mut |rect| bounds = bounds.union(rect))?;
        if !bounds.is_finite() {
            bounds = Rect::new(-1.0, -1.0, 1.0, 1.0);
        }
        Ok(Frame {
            nodes: nodes.into_iter().map(|node| node.map(rounded)).collect(),
            edges: handles,
            paths,
            under,
            over,
            bounds: [bounds.x0, bounds.y0, bounds.x1, bounds.y1].map(rounded),
            iteration: playground.progress.iteration,
            done: playground.done(),
            max_movement: playground.progress.max_movement,
            roll: playground.roll,
            settling,
        })
    }

    fn edge(
        &self,
        edge: &TypstDotEdge,
        carrier: &[[f64; 2]],
        anchor: [f64; 2],
        cut: Option<SplitGap>,
    ) -> Result<(EdgePath, BezPath)> {
        let playground = self.playground;
        let drawing = &playground.scene.edges[edge.edge];
        let dangling = edge.source.is_none() || edge.sink.is_none();
        // Cut and pole overlay gaps are already widened for their role.
        let gap = match &self.rolled {
            Some(rolled) if dangling => SplitGap::new(overlays::effective_cut_gap(
                rolled.annulus.seam_split_gap * rolled.roll.eased(),
                drawing.stroke.dash != Dash::Solid,
                None,
            )),
            _ => cut.unwrap_or_default(),
        };
        let (visible, parts) = Drawing::edge_paths(
            &playground.scene,
            &playground.typeset,
            self.laid(),
            edge,
            carrier,
            anchor,
            gap,
        )?;
        let mut layers = Vec::new();
        Drawing::paint_edge(
            drawing,
            &visible,
            &parts,
            gap.width,
            &mut layers,
            &mut Vec::new(),
        )?;
        let (mut d, mut head) = (String::new(), None);
        for layer in &layers {
            match layer {
                Element::Path { path, .. } => push_path(&mut d, path),
                Element::Triangle(points) => head = Some(path_data(&polygon(points))),
                _ => {}
            }
        }
        let path = EdgePath {
            hit: (drawing.pattern.is_some() || parts.len() > 1 && gap.width > 0.0)
                .then(|| path_data(&visible)),
            label: None,
            d,
            head,
        };
        Ok((path, visible))
    }

    /// Where the label of an edge may go: beside an internal edge, preferably
    /// facing away from the graph, or just past the tip of a leg. Legs joined
    /// across the seam have no free tip, so rolling moves their labels aside.
    fn label_centers(
        &self,
        edge: &TypstDotEdge,
        visible: &BezPath,
        tip: [f64; 2],
        half: Vec2,
        cut: bool,
        centroid: [f64; 2],
    ) -> Option<Vec<Point>> {
        let drawing = &self.playground.scene.edges[edge.edge];
        let length = curves::length(visible);
        let clearance = drawing
            .pattern
            .as_ref()
            .map_or(0.0, Pattern::amplitude)
            .max(if drawing.flow.is_some() { 0.17 } else { 0.0 });
        let extent = |direction: Vec2| direction.x.abs() * half.x + direction.y.abs() * half.y;
        let reference = match (&edge.source, &edge.sink) {
            (Some(source), Some(sink)) if source.node == sink.node => self.laid().node(source.node),
            _ => centroid,
        };
        // On the side facing away from the graph for `side` 1, on the other for -1.
        let beside = |ratio: f64, side: f64| {
            let (point, along) = curves::point_at(visible, length * ratio)?;
            let along = if along.is_finite() {
                along
            } else {
                Vec2::new(1.0, 0.0)
            };
            let mut normal = Vec2::new(-along.y, along.x) * side;
            if normal.dot(point - Point::new(reference[0], reference[1])) * side < 0.0 {
                normal = -normal;
            }
            Some(point + normal * (extent(normal) + LABEL_GAP + clearance))
        };

        let owner = match (&edge.source, &edge.sink) {
            (Some(_), Some(_)) => {
                // Cut propagators keep clear of the cut through their middle.
                let ratios = if cut {
                    [CUT_LABEL_AT, 1.0 - CUT_LABEL_AT]
                } else {
                    [0.5, 0.34]
                };
                return Some(
                    ratios
                        .into_iter()
                        .flat_map(|ratio| [beside(ratio, 1.0), beside(ratio, -1.0)])
                        .flatten()
                        .collect(),
                );
            }
            (source, sink) => source.as_ref().or(sink.as_ref())?.node,
        };
        let node = self.laid().node(owner);
        let tip = Point::new(tip[0], tip[1]);
        let outward = tip - Point::new(node[0], node[1]);
        let outward = if outward.hypot() > 1e-9 {
            outward.normalize()
        } else {
            Vec2::new(1.0, 0.0)
        };
        let past = tip + outward * (extent(outward) + TIP_GAP);
        let aside = beside(0.5, 1.0)?;
        let mut centers = vec![past.lerp(aside, self.eased()), aside];
        centers.extend(beside(0.5, -1.0));
        Some(centers)
    }

    /// Overlay shapes below and above the graph.
    fn overlays(&self, include: &mut impl FnMut(Rect)) -> Result<(Vec<Shape>, Vec<Shape>)> {
        let (scene, typeset) = (&self.playground.scene, &self.playground.typeset);
        let strip = &self.strip;
        // Cuts cross their edges where the drawn gaps open.
        let collect = |laid: &Laid, transform: Option<&AnnulusTransform>| -> Result<_> {
            let centers = split_centers(scene, typeset, laid)?;
            Ok((
                svg_overlays::collect_overlays(scene, laid, &centers, transform)?,
                centers,
            ))
        };
        let Some(rolled) = &self.rolled else {
            let (flat, _) = collect(strip, None)?;
            return Ok((Vec::new(), shapes(marks(flat), 1.0, include)));
        };
        let mut grid = Vec::new();
        svg_overlays::emit_annulus_grid(rolled.transform, rolled.annulus, &mut grid);
        let under = shapes(grid, rolled.roll.eased().powi(2), include);
        let ring = |laid: &Laid| collect(laid, Some(rolled.transform));
        if self.playground.roll >= 1.0 {
            let (ring, _) = ring(&rolled.laid)?;
            return Ok((under, shapes(marks(ring), 1.0, include)));
        }
        let closed = embed(
            strip,
            rolled.annulus,
            rolled.transform,
            &rolled.roll.closed(),
        )?;
        let ((flat, from), (ring, to)) = (collect(strip, None)?, ring(&closed)?);
        let shown = self.crossings()?;
        let point = |[x, y]: [f64; 2]| Point::new(x, y);
        let crossings: Vec<_> = (from.iter())
            .filter_map(|(edge, &strip)| {
                Some(Crossing {
                    strip: point(strip),
                    ring: point(*to.get(edge)?),
                    shown: point(*shown.get(edge)?),
                })
            })
            .collect();
        let over = roll_overlays(marks(flat), marks(ring), &crossings, &rolled.roll, include)?;
        Ok((under, over))
    }
}

/// Where [`Drawing::edge_paths`] splits each cut edge of `laid`: the point its
/// cut crosses.
fn split_centers(scene: &Scene, typeset: &Typeset, laid: &Laid) -> Result<SplitCenters> {
    let gaps = svg_overlays::cut_edge_gaps(scene);
    let mut centers = SplitCenters::new();
    for (edge, carrier) in laid.edges.iter().zip(&laid.carriers) {
        let Some(&gap) = gaps.get(&edge.edge) else {
            continue;
        };
        let anchor = edge.pos.as_ref().map_or([0.0; 2], |p| [p.x, p.y]);
        let (_, parts) = Drawing::edge_paths(scene, typeset, laid, edge, carrier, anchor, gap)?;
        centers.extend(svg_overlays::split_center(&parts).map(|center| (edge.edge, center)));
    }
    Ok(centers)
}

/// Every overlay mark in painting order, without grouping those of each cut.
fn marks(overlays: CollectedOverlays) -> Vec<Element> {
    overlays
        .elements
        .into_iter()
        .flat_map(|element| match element {
            Element::Cut { marks, .. } => marks,
            element => vec![element],
        })
        .collect()
}

fn shapes(elements: Vec<Element>, opacity: f64, include: &mut impl FnMut(Rect)) -> Vec<Shape> {
    elements
        .into_iter()
        .filter_map(|element| {
            let (path, fill, stroke) = match element {
                Element::Path { path, stroke } => (path, "none".to_owned(), Some(stroke)),
                Element::Polygon {
                    points,
                    fill,
                    stroke,
                } => (polygon(&points), fill, stroke),
                Element::Circle {
                    at: [x, y],
                    radius,
                    fill,
                    stroke,
                } => (
                    kurbo::Circle::new((x, y), radius).to_path(1e-3),
                    fill,
                    stroke,
                ),
                _ => return None,
            };
            include(path.bounding_box());
            Some(shape(&path, fill, stroke.as_ref(), opacity))
        })
        .collect()
}

fn shape(path: &BezPath, fill: String, stroke: Option<&Stroke>, opacity: f64) -> Shape {
    Shape {
        d: path_data(path),
        fill,
        stroke: stroke.map_or_else(|| "none".to_owned(), |stroke| stroke.paint.clone()),
        width: stroke.map_or(0.0, |stroke| stroke.width / UNIT),
        dash: stroke.and_then(dash_units),
        opacity: rounded(opacity),
    }
}

/// Where a cut crosses one of its edges: the middle of the edge's gap in the
/// strip, in the closed annulus and in the frame on screen.
#[derive(Clone, Copy)]
struct Crossing {
    strip: Point,
    ring: Point,
    shown: Point,
}

/// A crossing on one cut, at fractions of its length in the strip and the
/// annulus, and where the frame on screen opens its gap.
#[derive(Clone, Copy)]
struct Knot {
    strip: f64,
    ring: f64,
    shown: Point,
}

/// Bend the strip's seam rays and cuts into their annulus counterparts.
///
/// Every ray and flag has a counterpart: the strip draws one ray per seam side
/// and one curve per cut, each followed by its flag; the annulus draws the glued
/// ray, its flag and the puncture, then the same cuts. The puncture fades in.
/// Cuts keep crossing their edges at the `crossings` on screen on the way.
fn roll_overlays(
    strip: Vec<Element>,
    ring: Vec<Element>,
    crossings: &[Crossing],
    roll: &Roll<'_>,
    include: &mut impl FnMut(Rect),
) -> Result<Vec<Shape>> {
    let mut seam = ring;
    // Glued ray, flag, then a circle crossed by two strokes.
    let cuts = seam.split_off(seam.len().min(5));
    let puncture = seam.split_off(seam.len().min(2));
    let rays = strip.len().saturating_sub(cuts.len());
    let mut rolled = Vec::with_capacity(strip.len() + puncture.len());
    let mut pole = None;
    for (index, element) in strip.into_iter().enumerate() {
        let (target, crossings) = if index < rays {
            (seam.get(index % 2), &[][..])
        } else {
            (cuts.get(index - rays), crossings)
        };
        let (path, fill, stroke) = match (element, target) {
            (Element::Path { path, stroke }, Some(Element::Path { path: target, .. })) => {
                let (samples, points) = roll_path(&path, target, crossings, roll)?;
                let ends = |points: &[Point]| Some([*points.first()?, *points.last()?]);
                pole = ends(&samples).zip(ends(&points));
                let mut path = BezPath::new();
                for (index, point) in points.into_iter().enumerate() {
                    if index == 0 {
                        path.move_to(point);
                    } else {
                        path.line_to(point);
                    }
                }
                (path, "none".to_owned(), Some(stroke))
            }
            (
                Element::Polygon {
                    points,
                    fill,
                    stroke,
                },
                Some(Element::Polygon { points: target, .. }),
            ) => {
                let flag = pole.map_or(points.clone(), |pole| {
                    carry_flag(&points, target, pole, roll.eased())
                });
                (polygon(&flag), fill, stroke)
            }
            // Strips and annuli list their overlays in one order, so this only
            // drops shapes whose counterpart is not drawn at all.
            _ => continue,
        };
        include(path.bounding_box());
        rolled.push(shape(&path, fill, stroke.as_ref(), 1.0));
    }
    let opacity = ((roll.eased() - 0.6) / 0.4).clamp(0.0, 1.0);
    rolled.extend(shapes(puncture, opacity, include));
    Ok(rolled)
}

/// Points along `path` at these fractions of its length.
fn sample(path: &BezPath, fractions: impl IntoIterator<Item = f64>) -> Result<Vec<Point>> {
    let total = curves::length(path);
    let distances = fractions.into_iter().map(|at| total * at).collect();
    Ok(curves::frames(path, distances)?
        .into_iter()
        .map(|frame| Point::new(frame.point[0], frame.point[1]))
        .collect())
}

/// How far along `path`, as a fraction of its length, it passes closest to
/// `point`, and how close.
fn nearest(path: &BezPath, point: Point) -> Option<(f64, f64)> {
    let (mut along, mut best) = (0.0, None);
    for segment in path.segments() {
        let length = segment.arclen(curves::ACCURACY);
        let nearest = segment.nearest(point, 1e-9);
        let distance = nearest.distance_sq.sqrt();
        if best.is_none_or(|(_, closest)| distance < closest) {
            let reached = segment.subsegment(0.0..nearest.t).arclen(curves::ACCURACY);
            best = Some((along + reached, distance));
        }
        along += length;
    }
    let (at, distance) = best?;
    (along > 0.0).then(|| (at / along, distance))
}

/// The value at `x` of the piecewise-linear function through `knots`, sorted
/// by `x`, held at its first and last values beyond them.
fn piecewise<T>(knots: &[(f64, T)], x: f64) -> Option<T>
where
    T: Copy + Add<Output = T> + Sub<Output = T> + Mul<f64, Output = T>,
{
    let after = knots.partition_point(|&(at, _)| at <= x);
    let (first, last) = (knots.first()?, knots.last()?);
    if after == 0 {
        return Some(first.1);
    }
    let (Some(&(from, low)), Some(&(to, high))) = (knots.get(after - 1), knots.get(after)) else {
        return Some(last.1);
    };
    let share = if to > from {
        (x - from) / (to - from)
    } else {
        0.0
    };
    Some(low + (high - low) * share)
}

/// Roll one strip path toward its annulus counterpart: its samples in the
/// strip, and where they are drawn now.
///
/// A cut is sampled exactly at the `crossings` it passes in both drawings, with
/// the annulus samples spaced so that each crossing meets its counterpart. Then
/// the cut moves on to where the frame on screen opens each gap, by a correction
/// that vanishes in the flat strip and the closed annulus.
///
/// The annulus may order a cut's crossings differently from the strip. No
/// continuous roll can then run along the annulus in one direction, so the
/// annulus samples double back between the swapped crossings and run over that
/// stretch more than once just before the annulus closes.
fn roll_path(
    strip: &BezPath,
    ring: &BezPath,
    crossings: &[Crossing],
    roll: &Roll<'_>,
) -> Result<(Vec<Point>, Vec<Point>)> {
    let mut knots: Vec<_> = (crossings.iter())
        .filter_map(|crossing| {
            let (at, off) = nearest(strip, crossing.strip)?;
            let (to, off_ring) = nearest(ring, crossing.ring)?;
            (off.max(off_ring) < ON_CUT).then_some(Knot {
                strip: at,
                ring: to,
                shown: crossing.shown,
            })
        })
        .collect();
    knots.sort_by(|a, b| a.strip.total_cmp(&b.strip));
    knots.dedup_by(|a, b| (a.strip - b.strip).abs() < SAME_FRACTION);
    let respace: Vec<_> = [(0.0, 0.0)]
        .into_iter()
        .chain(knots.iter().map(|knot| (knot.strip, knot.ring)))
        .chain([(1.0, 1.0)])
        .collect();
    let bent = |fractions: &[f64]| -> Result<(Vec<Point>, Vec<Point>)> {
        let samples = sample(strip, fractions.iter().copied())?;
        let targets = (fractions.iter()).map(|&at| piecewise(&respace, at).unwrap_or(at));
        let points = roll_points(&samples, &sample(ring, targets)?, roll);
        Ok((samples, points))
    };
    let at_knots: Vec<_> = knots.iter().map(|knot| knot.strip).collect();
    let (_, unmoved) = bent(&at_knots)?;
    let corrections: Vec<_> = (knots.iter().zip(unmoved))
        .map(|(knot, point)| (knot.strip, knot.shown - point))
        .collect();
    let drawn = |fractions: &[f64]| -> Result<(Vec<Point>, Vec<Point>)> {
        let (samples, mut points) = bent(fractions)?;
        for (point, &at) in points.iter_mut().zip(fractions) {
            *point += piecewise(&corrections, at).unwrap_or(Vec2::ZERO);
        }
        Ok((samples, points))
    };
    let uniform = (0..ROLL_SAMPLES).map(|index| index as f64 / (ROLL_SAMPLES - 1) as f64);
    let mut fractions: Vec<_> = uniform.chain(at_knots).collect();
    fractions.sort_by(f64::total_cmp);
    fractions.dedup_by(|a, b| (*a - *b).abs() < SAME_FRACTION);
    let (samples, points) = drawn(&fractions)?;
    refine(fractions, samples, points, drawn)
}

/// Halve every interval between successive `fractions` whose middle is drawn
/// farther than [`ROLL_TOLERANCE`] from its chord, until none is or the
/// intervals have been halved [`ROLL_REFINEMENTS`] times.
fn refine(
    fractions: Vec<f64>,
    samples: Vec<Point>,
    points: Vec<Point>,
    drawn: impl Fn(&[f64]) -> Result<(Vec<Point>, Vec<Point>)>,
) -> Result<(Vec<Point>, Vec<Point>)> {
    let joined = |fractions: Vec<f64>, samples: Vec<Point>, points: Vec<Point>| {
        (fractions.into_iter().zip(samples).zip(points))
            .map(|((at, sample), point)| (at, sample, point))
    };
    let strays = |from: Point, to: Point, point: Point| {
        Line::new(from, to).nearest(point, 1e-9).distance_sq > ROLL_TOLERANCE.powi(2)
    };
    let mut path: Vec<_> = joined(fractions, samples, points).collect();
    let mut open = vec![true; path.len().saturating_sub(1)];
    for _ in 0..ROLL_REFINEMENTS {
        let middles: Vec<_> = (path.windows(2).zip(&open))
            .filter(|&(_, &open)| open)
            .map(|(pair, _)| 0.5 * (pair[0].0 + pair[1].0))
            .collect();
        if middles.is_empty() {
            break;
        }
        let (samples, points) = drawn(&middles)?;
        let mut middles = joined(middles, samples, points);
        let mut refined = Vec::with_capacity(2 * path.len());
        let mut reopened = Vec::with_capacity(2 * open.len());
        for (index, &start) in path.iter().enumerate() {
            refined.push(start);
            // The last point starts no interval.
            let Some(&is_open) = open.get(index) else {
                continue;
            };
            let end = path.get(index + 1).map(|&(_, _, end)| end);
            match is_open.then(|| middles.next()).flatten().zip(end) {
                Some((middle, end)) if strays(start.2, end, middle.2) => {
                    refined.push(middle);
                    reopened.extend([true, true]);
                }
                _ => reopened.push(false),
            }
        }
        path = refined;
        open = reopened;
    }
    Ok(path
        .into_iter()
        .map(|(_, sample, point)| (sample, point))
        .unzip())
}

/// Bend each strip point to its counterpart's radius, then spread what is left
/// of the difference over the roll, so both ends are exact.
fn roll_points(strip: &[Point], ring: &[Point], roll: &Roll<'_>) -> Vec<Point> {
    let closed = roll.closed();
    strip
        .iter()
        .zip(ring)
        .map(|(from, to)| {
            let radius = to.to_vec2().hypot();
            let [x, y] = roll.bend([from.x, from.y], radius);
            let [end_x, end_y] = closed.bend([from.x, from.y], radius);
            Point::new(x, y) + (*to - Point::new(end_x, end_y)) * roll.eased()
        })
        .collect()
}

/// Keep a flag on the end of its pole. Flags turn with their ray, so a flag that
/// ends up on the other side of it folds in and opens again instead of skewing.
fn carry_flag(
    strip: &[Point],
    ring: &[Point],
    (planted, moved): ([Point; 2], [Point; 2]),
    eased: f64,
) -> Vec<Point> {
    let (Some(&tip), Some(&target)) = (strip.first(), ring.first()) else {
        return Vec::new();
    };
    let last = tip.distance(planted[1]) < tip.distance(planted[0]);
    let hoisted = moved[usize::from(last)];
    strip
        .iter()
        .zip(ring)
        .map(|(from, to)| hoisted + (*from - tip).lerp(*to - target, eased))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_short_and_exact_to_four_decimals() {
        for (value, expected) in [
            (0.0, "0"),
            (-0.000_01, "0"),
            (1.5, "1.5"),
            (-12.0625, "-12.0625"),
            (0.0004, "0.0004"),
            (100.0, "100"),
            (-0.25, "-0.25"),
            (3.999_99, "4"),
        ] {
            let mut out = String::new();
            push_number(&mut out, value);
            assert_eq!(out, expected);
        }
    }

    #[test]
    fn contiguous_segments_share_one_subpath() {
        let mut path = BezPath::new();
        path.move_to((0.0, 0.0));
        path.line_to((1.0, 0.5));
        path.move_to((1.0, 0.5));
        path.curve_to((1.0, 1.0), (2.0, 1.0), (2.0, 0.0));
        path.move_to((3.0, 0.0));
        path.line_to((4.0, 0.0));
        assert_eq!(path_data(&path), "M0 0L1 0.5C1 1 2 1 2 0M3 0L4 0");
    }
}
