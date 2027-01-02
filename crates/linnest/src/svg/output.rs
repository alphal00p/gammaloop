//! SVG output: painted layers, typeset labels, and the `#linnet-*` inspection
//! links the interactive viewer decorates, as `draw.typ` emits them.
use std::fmt::{Display, Write as _};
use std::sync::Arc;

use kurbo::{BezPath, PathEl, Rect, Shape};
use linnet::half_edge::involution::Flow;
use serde_json::Value;

use super::{
    arrow_stroke, labels::Bounds, marks, BankEntry, Dash, Element, Stroke, Target, Typeset, UNIT,
};
use crate::{TypstDotEdge, TypstDotEndpoint, TypstDotNode};

/// Canvas padding in drawing units; margin (2mm) and title gutter (1em) in points.
const PAD: f64 = 0.4;
const MARGIN: f64 = 5.669291339;
const GUTTER: f64 = 9.0;
/// Arrowhead paint and the particle-flow triangle's outline width in points.
pub(super) const INK: &str = "#3d2645";
pub(super) const MARK_STROKE: f64 = 0.3;
/// The subordinate ink of half-edge labels and their leaders, draw.typ's
/// `palette.half-edge`. A themed drawing replaces it like any other paint, for
/// labels inside `.linnet-half-edge-label`.
pub const HALF_EDGE_INK: &str = "#6d597a";
/// Half-edge label leaders, as draw.typ paints them, in [`HALF_EDGE_INK`]: the
/// paper of a dot's halo, which themed SVGs follow, then the hairline width and
/// opacity, the dot radius and the halo width, in points.
const PAPER: &str = "#ffffff";
const LEADER_WIDTH: f64 = 0.55;
const LEADER_OPACITY: f64 = 0.65;
pub(super) const LEADER_DOT_RADIUS: f64 = 1.15;
pub(super) const LEADER_HALO: f64 = 0.45;

/// The [`Details`] fields of an edge that describe only its source or its sink
/// half-edge, as JSON objects of further fields.
const HALF_EDGE_DETAILS: [&str; 2] = ["source-details", "sink-details"];

/// The [`Details`] fields that name an edge, its vertices and its half-edges.
/// Only the drawn topology and the fields of the whole edge set them, never the
/// [`HALF_EDGE_DETAILS`] of one half, as in draw.typ's `_half-edge-topology`.
const HALF_EDGE_TOPOLOGY: [&str; 10] = [
    "edge",
    "source",
    "sink",
    "orientation",
    "source-hedge",
    "sink-hedge",
    "half-edge",
    "node",
    "flow",
    "pair",
];

/// Ordered inspection fields shown by the interactive viewer.
///
/// The `source-details` and `sink-details` objects of an edge extend the fields
/// of that half-edge alone, for example with its own `summary` and `properties`.
/// Its `properties` rows follow those of the edge and replace the ones with the
/// same label. Every other field replaces that of the edge as a whole, also the
/// `expanded-properties` rows, which viewers list once the details are pinned.
/// The links of the edge and of its other half never carry them.
/// They describe the half-edge but never rename it: its topology, such as its
/// `edge`, `node` and `flow`, is always that of the drawing.
#[derive(Clone, Debug, Default, PartialEq, serde::Serialize)]
pub struct Details(Vec<(String, Value)>);

impl Details {
    /// Ordered inspection properties, shared with graph binding snapshots.
    pub fn fields(&self) -> &[(String, Value)] {
        &self.0
    }

    /// Set a field, keeping its first position.
    pub fn insert(&mut self, key: &str, value: impl Into<Value>) {
        let value = value.into();
        match self.0.iter_mut().find(|(existing, _)| existing == key) {
            Some(slot) => slot.1 = value,
            None => self.0.push((key.to_owned(), value)),
        }
    }

    pub fn get(&self, key: &str) -> Option<&Value> {
        self.0
            .iter()
            .find(|(existing, _)| existing == key)
            .map(|(_, value)| value)
    }

    /// The id a drawing gives its `#linnet-{key}-*` anchor: the numeric `key`
    /// detail when there is one, else its scene `index`.
    pub(super) fn anchor_id(&self, key: &str, index: usize) -> usize {
        self.get(key)
            .and_then(Value::as_u64)
            .and_then(|id| usize::try_from(id).ok())
            .unwrap_or(index)
    }

    fn extended(&self, other: &Self) -> Self {
        let mut merged = self.clone();
        for (key, value) in &other.0 {
            merged.insert(key, value.clone());
        }
        merged
    }

    fn with(&self, key: &str, value: impl Into<Value>) -> Self {
        let mut copy = self.clone();
        copy.insert(key, value);
        copy
    }

    /// The fields that a whole edge shares: all but the [`HALF_EDGE_DETAILS`].
    pub(super) fn of_edge(&self) -> Self {
        self.0
            .iter()
            .filter(|(key, _)| !HALF_EDGE_DETAILS.contains(&key.as_str()))
            .cloned()
            .collect()
    }

    /// The fields of the half-edge on the `flow` side: those of its edge, then
    /// its own `{flow}-details`, which win except for [`HALF_EDGE_TOPOLOGY`]. Only
    /// the `properties` of both are listed together, the edge's first, without the
    /// edge's rows whose label the half-edge lists itself.
    fn of_half_edge(&self, flow: &str) -> Self {
        let mut details = self.of_edge();
        if let Some(Value::Object(own)) = self.get(&format!("{flow}-details")) {
            for (key, value) in own {
                if HALF_EDGE_TOPOLOGY.contains(&key.as_str()) {
                    continue;
                }
                let value = match (key.as_str(), details.get(key), value) {
                    ("properties", Some(Value::Array(shared)), Value::Array(own)) => {
                        let listed =
                            |label: &Value| own.iter().any(|row| row.get(0) == Some(label));
                        (shared.iter())
                            .filter(|row| !row.get(0).is_some_and(listed))
                            .chain(own)
                            .cloned()
                            .collect()
                    }
                    _ => value.clone(),
                };
                details.insert(key, value);
            }
        }
        details
    }

    /// The link of half-edge `hedge` on the `flow` side of the edge with these
    /// fields, whose `source` or `sink` is its vertex. `pair` is its other half.
    pub(super) fn half_edge_href(&self, flow: &str, hedge: Value, pair: Value) -> String {
        let node = self.get(flow).cloned().unwrap_or(Value::Null);
        self.of_half_edge(flow)
            .with("half-edge", hedge.clone())
            .with("node", node)
            .with("flow", flow)
            .with("pair", pair)
            .href("halfedge", hedge)
    }

    /// `#linnet-{kind}-{id}?{json}`, escaped for an attribute.
    pub(super) fn href(&self, kind: &str, id: impl Display) -> String {
        let mut json = String::from("{");
        for (index, (key, value)) in self.0.iter().enumerate() {
            if index > 0 {
                json.push(',');
            }
            json.push_str(&Value::from(key.as_str()).to_string());
            json.push(':');
            json.push_str(&value.to_string());
        }
        json.push('}');
        xml_escape(&format!("#linnet-{kind}-{id}?{json}"))
    }
}

impl<K: Into<String>, V: Into<Value>> FromIterator<(K, V)> for Details {
    fn from_iter<I: IntoIterator<Item = (K, V)>>(iter: I) -> Self {
        let mut details = Self::default();
        for (key, value) in iter {
            details.insert(&key.into(), value);
        }
        details
    }
}

pub(super) fn xml_escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('"', "&quot;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Links of an edge: its four hover regions (source half-edge, source edge,
/// sink edge, sink half-edge) and its label.
pub(super) struct EdgeHrefs {
    pub regions: [Arc<str>; 4],
    pub label: String,
}

pub(super) fn edge_hrefs(edge: &TypstDotEdge, fields: &Details) -> EdgeHrefs {
    let node =
        |end: &Option<TypstDotEndpoint>| end.as_ref().map_or(Value::Null, |end| end.node.into());
    let hedge =
        |end: &Option<TypstDotEndpoint>| end.as_ref().map_or(Value::Null, |end| end.hedge.into());
    // Every link names both half-edges, by the IDs of the drawing unless the fields rename them.
    let fields = [
        ("edge", Value::from(edge.edge)),
        ("source", node(&edge.source)),
        ("sink", node(&edge.sink)),
        ("orientation", edge.orientation.clone().into()),
        ("source-hedge", hedge(&edge.source)),
        ("sink-hedge", hedge(&edge.sink)),
    ]
    .into_iter()
    .collect::<Details>()
    .extended(fields);
    let details = fields.of_edge();
    let mut halves = Vec::new();
    let mut edges = Vec::new();
    for (side, half, pair) in [
        ("source", &edge.source, &edge.sink),
        ("sink", &edge.sink, &edge.source),
    ] {
        if half.is_none() && pair.is_none() {
            continue;
        }
        let flow = match (half, side) {
            (Some(_), side) => side,
            (None, "source") => "sink",
            (None, _) => "source",
        };
        let other = if flow == "source" { "sink" } else { "source" };
        let id = |flow: &str| {
            details
                .get(&format!("{flow}-hedge"))
                .cloned()
                .unwrap_or(Value::Null)
        };
        let hedge = id(flow);
        edges.push(
            details.with("half-edge", hedge.clone()).href(
                "edge",
                details
                    .get("edge")
                    .cloned()
                    .unwrap_or_else(|| edge.edge.into()),
            ),
        );
        halves.push(fields.half_edge_href(flow, hedge, id(other)));
    }
    let [source_half, sink_half] = <[String; 2]>::try_from(halves).unwrap_or_default();
    let [source_edge, sink_edge] = <[String; 2]>::try_from(edges).unwrap_or_default();
    EdgeHrefs {
        regions: [source_half, source_edge, sink_edge, sink_half].map(Into::into),
        label: details.href(
            "edge",
            details
                .get("edge")
                .cloned()
                .unwrap_or_else(|| edge.edge.into()),
        ),
    }
}

pub(super) fn node_href(node: &TypstDotNode, edges: &[TypstDotEdge], fields: &Details) -> String {
    let incident: Vec<Value> = edges
        .iter()
        .filter(|edge| {
            [&edge.source, &edge.sink]
                .into_iter()
                .flatten()
                .any(|end| end.node == node.node)
        })
        .map(|edge| edge.edge.into())
        .collect();
    std::iter::once(("edges", Value::from(incident)))
        .collect::<Details>()
        .extended(fields)
        .href(
            "node",
            fields
                .get("node")
                .cloned()
                .unwrap_or_else(|| node.node.into()),
        )
}

pub(super) fn number(value: f64) -> String {
    let text = format!("{value:.4}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".into()
    } else {
        text.into()
    }
}

/// The page: an optional centered title above the padded drawing canvas.
/// The `bank`, if any, is painted after every layer but the half-edge labels,
/// which follow the hit `targets`.
pub(super) fn svg(
    typeset: &Typeset,
    layers: &[Element],
    bank: Option<&Element>,
    targets: &[Target],
) -> String {
    let mut bounds = Rect::new(
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    let mut include = |rect: Rect| bounds = bounds.union(rect);
    for element in layers.iter().chain(bank).flat_map(Element::parts) {
        match element {
            Element::Carrier { .. } | Element::Cut { .. } | Element::Group { .. } => {}
            Element::Path { path, .. } | Element::Region { path, .. } => {
                include(path.bounding_box());
            }
            // Viewers show bank outlines in the initial camera, so they must
            // fit the canvas. Guide paths lie within the painted graph.
            Element::Bank { entries, .. } => {
                for entry in entries {
                    if let BankEntry::Path {
                        path,
                        bounded: true,
                        ..
                    } = entry
                    {
                        include(path.bounding_box());
                    }
                }
            }
            Element::Badge {
                at: [x, y],
                text,
                size,
                ..
            } => {
                // An estimate of the rendered text: half an em per character.
                let (w, h) = (0.3 * size * text.len() as f64 / UNIT, size / UNIT / 2.0);
                include(Rect::new(x - w, y - h, x + w, y + h));
            }
            Element::Momentum { path, .. } => {
                include(path.bounding_box());
                if let Some(points) = marks::CHEVRON.at_end(path) {
                    for point in points {
                        include(Rect::from_points(point, point));
                    }
                }
            }
            Element::Triangle(points) => {
                for point in points {
                    include(Rect::from_points(*point, *point));
                }
            }
            Element::Polygon { points, .. } => {
                for point in points {
                    include(Rect::from_points(*point, *point));
                }
            }
            Element::Circle {
                at: [x, y], radius, ..
            } => include(Rect::new(x - radius, y - radius, x + radius, y + radius)),
            Element::Label { bounds, .. } => include(Rect::from(*bounds)),
            // The hairline runs between the dot and its label; the dot and its
            // halo reach just past the anchor.
            Element::HalfEdgeLeader { anchor: [x, y], .. } => {
                let reach = (LEADER_DOT_RADIUS + LEADER_HALO / 2.0) / UNIT;
                include(Rect::new(x - reach, y - reach, x + reach, y + reach));
            }
            Element::Node {
                at: [x, y],
                size: (w, h),
                ..
            } => include(Rect::new(x - w, y - h, x + w, y + h)),
        }
    }
    if !bounds.is_finite() {
        bounds = Rect::ZERO;
    }
    let canvas_width = (bounds.width() + 2.0 * PAD) * UNIT;
    let canvas_height = (bounds.height() + 2.0 * PAD) * UNIT;
    let title = typeset.title.as_ref();
    let column = title.map_or(canvas_width, |title| canvas_width.max(title.metrics.width));
    let title_height = title.map_or(0.0, |title| title.metrics.height + GUTTER);
    let (width, height) = (
        column + 2.0 * MARGIN,
        title_height + canvas_height + 2.0 * MARGIN,
    );
    let ox = MARGIN + (column - canvas_width) / 2.0;
    let oy = MARGIN + title_height;
    let x = |u: f64| number(ox + (u - bounds.x0 + PAD) * UNIT);
    let y = |v: f64| number(oy + (bounds.y1 + PAD - v) * UNIT);
    let mut svg = String::with_capacity(256 * 1024);
    let _ = write!(
        svg,
        r#"<svg viewBox="0 0 {w} {h}" data-linnet-renderer="native" width="{w}pt" height="{h}pt" xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink">"#,
        w = number(width),
        h = number(height)
    );
    if let Some(title) = title {
        let _ = write!(
            svg,
            r#"<g transform="translate({} {})">{}</g>"#,
            number(MARGIN + (column - title.metrics.width) / 2.0),
            number(MARGIN),
            title.body
        );
    }
    let path_data = |path: &BezPath| {
        let mut data = String::new();
        for element in path.elements() {
            let _ = match *element {
                PathEl::MoveTo(p) => write!(data, "M{} {}", x(p.x), y(p.y)),
                PathEl::LineTo(p) => write!(data, "L{} {}", x(p.x), y(p.y)),
                PathEl::QuadTo(c, p) => {
                    write!(data, "Q{} {} {} {}", x(c.x), y(c.y), x(p.x), y(p.y))
                }
                PathEl::CurveTo(c1, c2, p) => write!(
                    data,
                    "C{} {} {} {} {} {}",
                    x(c1.x),
                    y(c1.y),
                    x(c2.x),
                    y(c2.y),
                    x(p.x),
                    y(p.y)
                ),
                PathEl::ClosePath => write!(data, "Z"),
            };
        }
        data
    };
    let stroke_attributes = |stroke: &Stroke| {
        let mut attributes = format!(
            r#"stroke="{}" stroke-width="{}""#,
            xml_escape(&stroke.paint),
            number(stroke.width)
        );
        if stroke.round_cap {
            attributes.push_str(r#" stroke-linecap="round""#);
        }
        match stroke.dash {
            Dash::Solid => {}
            Dash::Dashed(on, off) => {
                let _ = write!(
                    attributes,
                    r#" stroke-dasharray="{} {}""#,
                    number(on),
                    number(off)
                );
            }
            Dash::Dotted => {
                let _ = write!(
                    attributes,
                    r#" stroke-dasharray="{} 2""#,
                    number(stroke.width)
                );
            }
        }
        attributes
    };
    let polyline = |points: &[kurbo::Point; 3]| {
        format!(
            "M{} {}L{} {}L{} {}",
            x(points[0].x),
            y(points[0].y),
            x(points[1].x),
            y(points[1].y),
            x(points[2].x),
            y(points[2].y)
        )
    };
    let attributes = |attributes: &[(&str, String)]| {
        let mut text = String::new();
        for (name, value) in attributes {
            let _ = write!(text, r#" {name}="{}""#, xml_escape(value));
        }
        text
    };
    let frame = |at: [f64; 2], tangent: [f64; 2]| {
        // Screen angle: the SVG y axis points down.
        (
            x(at[0]),
            y(at[1]),
            number((-tangent[1]).atan2(tangent[0]).to_degrees()),
        )
    };
    let paint = |svg: &mut String, element: &Element| match element {
        Element::Cut { .. } | Element::Group { .. } => {
            unreachable!("cuts and groups only hold plain marks")
        }
        Element::Region {
            path,
            fill,
            fill_opacity,
            stroke,
            attributes: data,
            hidden,
        } => {
            let stroke_attr = stroke.as_ref().map_or_else(
                || r#"stroke="none""#.to_owned(),
                |s| format!(r#"{} stroke-linejoin="round""#, stroke_attributes(s)),
            );
            let hidden = if *hidden {
                r#" style="display:none" data-region-hidden="true""#
            } else {
                ""
            };
            let _ = write!(
                svg,
                r#"<path data-linnet-region="true"{}{hidden} fill="{}" fill-opacity="{}" fill-rule="evenodd" {stroke_attr} d="{}"/>"#,
                attributes(data),
                xml_escape(fill),
                number(*fill_opacity),
                path_data(path)
            );
        }
        Element::Badge {
            at: [bx, by],
            text,
            size,
            fill,
        } => {
            let _ = write!(
                svg,
                r#"<text x="{}" y="{}" font-size="{}" font-family="sans-serif" text-anchor="middle" dominant-baseline="central" fill="{}" pointer-events="none">{}</text>"#,
                x(*bx),
                y(*by),
                number(*size),
                xml_escape(fill),
                xml_escape(text)
            );
        }
        Element::Bank { mode, entries } => {
            let _ = write!(
                svg,
                r#"<g data-linnet-energy-geometry="{mode}" style="display:none" aria-hidden="true">"#
            );
            for entry in entries {
                let _ = match entry {
                    BankEntry::Path {
                        attributes: data,
                        path,
                        ..
                    } => write!(
                        svg,
                        r#"<path{} d="{}"/>"#,
                        attributes(data),
                        path_data(path)
                    ),
                    BankEntry::Frame {
                        attributes: data,
                        frame: at,
                        named,
                    } => {
                        let (fx, fy, angle) = frame(at.point, at.tangent);
                        let mut extra = String::new();
                        for (name, named) in named {
                            let (nx, ny, angle) = frame(named.point, named.tangent);
                            let _ = write!(
                                extra,
                                r#" data-{name}-x="{nx}" data-{name}-y="{ny}" data-{name}-angle="{angle}""#
                            );
                        }
                        write!(
                            svg,
                            r#"<g{} data-x="{fx}" data-y="{fy}" data-angle="{angle}"{extra}/>"#,
                            attributes(data)
                        )
                    }
                };
            }
            svg.push_str("</g>");
        }
        Element::Carrier { path, href } => {
            let _ = write!(
                svg,
                r#"<a href="{href}" data-linnet-carrier="true" style="display:none"><path d="{}"/></a>"#,
                path_data(path)
            );
        }
        Element::Path { path, stroke } => {
            let _ = write!(
                svg,
                r#"<path fill="none" {} d="{}"/>"#,
                stroke_attributes(stroke),
                path_data(path)
            );
        }
        Element::Momentum { path, href } => {
            let _ = write!(
                svg,
                r#"<a href="{href}" data-linnet-momentum="true"><path fill="none" {} d="{}"/>"#,
                stroke_attributes(&arrow_stroke()),
                path_data(path)
            );
            if let Some(points) = marks::CHEVRON.at_end(path) {
                let _ = write!(
                    svg,
                    r#"<path fill="none" stroke="{INK}" stroke-width="1" stroke-linecap="round" stroke-linejoin="miter" d="{}"/>"#,
                    polyline(&points)
                );
            }
            svg.push_str("</a>");
        }
        Element::Triangle(points) => {
            let _ = write!(
                svg,
                r#"<path fill="{INK}" stroke="{INK}" stroke-width="{MARK_STROKE}" stroke-linejoin="miter" d="{}Z"/>"#,
                polyline(points)
            );
        }
        Element::Polygon {
            points,
            fill,
            stroke,
        } => {
            if !points.is_empty() {
                let mut d = String::new();
                for (idx, p) in points.iter().enumerate() {
                    let cmd = if idx == 0 { "M" } else { "L" };
                    let _ = write!(d, "{cmd}{} {}", x(p.x), y(p.y));
                }
                d.push('Z');
                let stroke_attr = stroke.as_ref().map_or_else(
                    || r#"stroke="none""#.to_owned(),
                    |s| format!(r#"{} stroke-linejoin="round""#, stroke_attributes(s)),
                );
                let _ = write!(
                    svg,
                    r#"<path fill="{}" {} d="{d}"/>"#,
                    xml_escape(fill),
                    stroke_attr,
                );
            }
        }
        Element::Circle {
            at: [cx, cy],
            radius,
            fill,
            stroke,
        } => {
            let stroke_attr = stroke
                .as_ref()
                .map_or_else(|| r#"stroke="none""#.to_owned(), stroke_attributes);
            let _ = write!(
                svg,
                r#"<circle cx="{}" cy="{}" r="{}" fill="{}" {}/>"#,
                x(*cx),
                y(*cy),
                number(radius * UNIT),
                xml_escape(fill),
                stroke_attr,
            );
        }
        Element::Label {
            page,
            bounds: b,
            href,
            half_edge,
        } => {
            let page = &typeset.pages[*page];
            let (lx, ly) = (x(b.left), y(b.top));
            // Half-edge labels are addressable apart from edge and node labels.
            let role = match half_edge {
                None => "",
                Some(Flow::Source) => r#" class="linnet-half-edge-label" data-half-edge="source""#,
                Some(Flow::Sink) => r#" class="linnet-half-edge-label" data-half-edge="sink""#,
            };
            let _ = write!(
                svg,
                r#"<g{role} transform="translate({lx} {ly})">{body}</g>"#,
                body = page.body,
            );
            if let Some(href) = href {
                // Viewers tell a half-edge label's target from the sampled hit
                // paths that link to the same half-edge.
                let target = match half_edge {
                    None => "",
                    Some(Flow::Source) => r#" data-linnet-half-edge-target="source""#,
                    Some(Flow::Sink) => r#" data-linnet-half-edge-target="sink""#,
                };
                let _ = write!(
                    svg,
                    r#"<a href="{href}"{target} transform="translate({lx} {ly})"><rect width="{w}" height="{h}" fill="transparent" stroke="none"/></a>"#,
                    w = number(page.metrics.width),
                    h = number(page.metrics.height)
                );
            }
        }
        Element::HalfEdgeLeader {
            anchor: [ax, ay],
            end,
            half_edge,
        } => {
            let half = match half_edge {
                Flow::Source => "source",
                Flow::Sink => "sink",
            };
            let _ = write!(
                svg,
                r#"<g class="linnet-half-edge-leader" data-half-edge="{half}" pointer-events="none">"#
            );
            if let Some([ex, ey]) = end {
                let _ = write!(
                    svg,
                    r#"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="{HALF_EDGE_INK}" stroke-width="{}" stroke-opacity="{}" stroke-linecap="round"/>"#,
                    x(*ax),
                    y(*ay),
                    x(*ex),
                    y(*ey),
                    number(LEADER_WIDTH),
                    number(LEADER_OPACITY)
                );
            }
            let _ = write!(
                svg,
                r#"<circle cx="{}" cy="{}" r="{}" fill="{HALF_EDGE_INK}" stroke="{PAPER}" stroke-width="{}"/></g>"#,
                x(*ax),
                y(*ay),
                number(LEADER_DOT_RADIUS),
                number(LEADER_HALO)
            );
        }
        Element::Node {
            id,
            at: [nx, ny],
            size: (w, h),
            rectangular,
            fill,
            literal_fill,
            stroke,
        } => {
            let literal = if *literal_fill {
                r#" data-linnet-literal-fill="true""#
            } else {
                ""
            };
            if *rectangular {
                let _ = write!(
                    svg,
                    r#"<rect data-linnet-node="{id}"{literal} x="{}" y="{}" width="{}" height="{}" rx="2" fill="{}" {}/>"#,
                    x(nx - w),
                    y(ny + h),
                    number(2.0 * w * UNIT),
                    number(2.0 * h * UNIT),
                    xml_escape(fill),
                    stroke_attributes(stroke)
                );
            } else {
                let _ = write!(
                    svg,
                    r#"<circle data-linnet-node="{id}"{literal} cx="{}" cy="{}" r="{}" fill="{}" {}/>"#,
                    x(*nx),
                    y(*ny),
                    number(w * UNIT),
                    xml_escape(fill),
                    stroke_attributes(stroke)
                );
            }
        }
    };
    // Half-edge labels are small and sit beside crowded vertices: they and their
    // hit boxes lie above the hit targets of the edges and nodes around them.
    let (half_edge_labels, painted): (Vec<_>, Vec<_>) = layers.iter().partition(|element| {
        matches!(
            element,
            Element::Label {
                half_edge: Some(_),
                ..
            }
        )
    });
    for element in painted.into_iter().chain(bank) {
        match element {
            Element::Cut { edges, .. } => {
                let edges: Vec<_> = edges.iter().map(usize::to_string).collect();
                let _ = write!(
                    svg,
                    r#"<g data-linnet-cut-overlay="true" data-linnet-cut-edges="{}">"#,
                    edges.join(",")
                );
            }
            Element::Group {
                attributes: data, ..
            } => {
                let _ = write!(svg, "<g{}>", attributes(data));
            }
            _ => {}
        }
        for part in element.parts() {
            paint(&mut svg, part);
        }
        if matches!(element, Element::Cut { .. } | Element::Group { .. }) {
            svg.push_str("</g>");
        }
    }
    for target in targets {
        match target {
            Target::Box {
                at,
                size: [width, height],
                href,
            } => {
                let _ = write!(
                    svg,
                    r#"<a href="{href}" transform="translate({} {})"><rect width="{}" height="{}" fill="transparent" stroke="none"/></a>"#,
                    number(ox + (at[0] - bounds.x0 + PAD) * UNIT - width / 2.0),
                    number(oy + (bounds.y1 + PAD - at[1]) * UNIT - height / 2.0),
                    number(*width),
                    number(*height)
                );
            }
            Target::Path {
                points,
                width,
                href,
            } => {
                if points.len() >= 2 {
                    let mut d = String::with_capacity(points.len() * 14);
                    for (idx, p) in points.iter().enumerate() {
                        let cmd = if idx == 0 { "M" } else { "L" };
                        let _ = write!(d, "{cmd}{} {}", x(p[0]), y(p[1]));
                    }
                    let _ = write!(
                        svg,
                        r#"<a href="{href}" data-linnet-hit="true"><path fill="none" stroke="transparent" stroke-width="{w}" stroke-linecap="round" stroke-linejoin="round" pointer-events="stroke" vector-effect="non-scaling-stroke" d="{d}"/></a>"#,
                        w = number(*width),
                    );
                }
            }
        }
    }
    for label in half_edge_labels {
        paint(&mut svg, label);
    }
    let _ = write!(
        svg,
        r##"<defs><pattern id="linnest-process-hatch" width="5" height="5" patternUnits="userSpaceOnUse"><path d="M0 5L5 0" stroke="#3d2645" stroke-width="0.35"/></pattern>{}</defs></svg>"##,
        typeset.defs
    );
    svg
}

impl From<Bounds> for Rect {
    fn from(bounds: Bounds) -> Self {
        Rect::new(bounds.left, bounds.bottom, bounds.right, bounds.top)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use serde_json::json;

    use super::*;

    /// The kind, ID and fields of a `#linnet-*` link.
    fn read(href: &str) -> (String, Value) {
        let link = href.replace("&quot;", "\"");
        let (target, details) = link.split_once('?').unwrap();
        (target.to_owned(), serde_json::from_str(details).unwrap())
    }

    /// The details of one half describe it but never rename its edge, vertices or
    /// half-edges, whichever fields the edge itself sets.
    #[test]
    fn half_edge_details_never_replace_the_topology() {
        let forged = json!({
            "edge": 91,
            "source": 89,
            "sink": 88,
            "orientation": "forged",
            "source-hedge": 87,
            "sink-hedge": 86,
            "half-edge": 77,
            "node": 66,
            "flow": "wrong",
            "pair": 55,
            "summary": "own",
            "properties": [["Index", "μ"]],
        });
        let details: Details = [
            ("edge", json!(4)),
            ("source", json!(1)),
            ("sink", json!(2)),
            ("orientation", json!("default")),
            ("source-hedge", json!(7)),
            ("sink-hedge", json!(8)),
            ("properties", json!([["Order", "1"]])),
            ("source-details", forged.clone()),
        ]
        .into_iter()
        .collect();
        let (target, fields) = read(&details.half_edge_href("source", 7.into(), 8.into()));
        assert_eq!(target, "#linnet-halfedge-7");
        assert_eq!(
            fields,
            json!({
                "edge": 4,
                "source": 1,
                "sink": 2,
                "orientation": "default",
                "source-hedge": 7,
                "sink-hedge": 8,
                "half-edge": 7,
                "node": 1,
                "flow": "source",
                "pair": 8,
                "summary": "own",
                "properties": [["Order", "1"], ["Index", "μ"]],
            })
        );
        // The other half and the edge itself see nothing of them.
        let (target, fields) = read(&details.half_edge_href("sink", 8.into(), 7.into()));
        assert_eq!(target, "#linnet-halfedge-8");
        assert_eq!(
            (&fields["node"], &fields["flow"]),
            (&json!(2), &json!("sink"))
        );
        assert_eq!(fields.get("summary"), None);

        // Topology that the edge leaves out is not taken from its half either.
        let bare: Details = [("source-details", forged)].into_iter().collect();
        let (_, fields) = read(&bare.half_edge_href("source", 7.into(), Value::Null));
        assert_eq!(
            fields,
            json!({
                "half-edge": 7,
                "node": null,
                "flow": "source",
                "pair": null,
                "summary": "own",
                "properties": [["Index", "μ"]],
            })
        );
    }

    /// The links of an edge and of both its halves name its half-edges, by the IDs of
    /// the drawing unless the fields of the edge rename them.
    #[test]
    fn edge_links_name_both_half_edges() {
        let end = |node, hedge| {
            Some(TypstDotEndpoint {
                node,
                hedge,
                data: None,
                statement: None,
                port_label: None,
                compass: None,
                route_points: Vec::new(),
            })
        };
        let edge = |source, sink| TypstDotEdge {
            edge: 2,
            name: None,
            data: None,
            orientation: "default".to_owned(),
            source,
            sink,
            pos: None,
            pos_x_set: false,
            pos_y_set: false,
            shift: None,
            label_pos: None,
            label_pos_set: false,
            label_angle: None,
            bend: None,
            statements: BTreeMap::new(),
        };
        let renamed = |fields: &[(&str, Value)]| fields.iter().cloned().collect::<Details>();
        for (edge, fields, source, sink) in [
            (edge(end(0, 4), end(1, 5)), renamed(&[]), json!(4), json!(5)),
            (
                edge(end(0, 4), end(1, 5)),
                renamed(&[("source-hedge", json!(17))]),
                json!(17),
                json!(5),
            ),
            (
                edge(end(0, 4), end(1, 5)),
                renamed(&[("source-hedge", json!(17)), ("sink-hedge", json!(18))]),
                json!(17),
                json!(18),
            ),
            // An external edge has one half, unless its fields name the sewn other one.
            (edge(end(0, 4), None), renamed(&[]), json!(4), Value::Null),
            (edge(None, end(1, 5)), renamed(&[]), Value::Null, json!(5)),
            (
                edge(None, end(1, 5)),
                renamed(&[("source-hedge", json!(17))]),
                json!(17),
                json!(5),
            ),
        ] {
            let ids = |side: &str| match side {
                "source" => (&source, &sink),
                _ => (&sink, &source),
            };
            let hrefs = edge_hrefs(&edge, &fields);
            let (target, label) = read(&hrefs.label);
            assert_eq!(target, "#linnet-edge-2");
            assert_eq!(
                (&label["source-hedge"], &label["sink-hedge"]),
                ids("source")
            );
            for (region, href) in hrefs.regions.iter().enumerate() {
                let (_, region_fields) = read(href);
                assert_eq!(
                    (&region_fields["source-hedge"], &region_fields["sink-hedge"]),
                    ids("source"),
                    "region {region}"
                );
            }
            for half in [&hrefs.regions[0], &hrefs.regions[3]] {
                let (target, half) = read(half);
                let (own, pair) = ids(half["flow"].as_str().unwrap());
                assert_eq!(target, format!("#linnet-halfedge-{own}"));
                assert_eq!((&half["half-edge"], &half["pair"]), (own, pair));
            }
        }
    }

    /// The compact card and the pinned rows of a half-edge are its own: of its edge
    /// it only keeps the `properties` it does not list, and fields it leaves out.
    #[test]
    fn half_edges_replace_the_card_and_expanded_rows_of_their_edge() {
        let details: Details = [
            ("source-hedge", json!(7)),
            ("sink-hedge", json!(8)),
            ("chip", json!("i")),
            ("badge", json!("cof(3)")),
            ("properties", json!([["Duality", "base"], ["Order", "1"]])),
            (
                "expanded-properties",
                json!([["Slot", "cof(3, i)"], ["Edge", "whole"]]),
            ),
            (
                "sink-details",
                json!({
                    "badge": "cof*(3)",
                    "context": "ubar · slot 1",
                    "properties": [["Duality", "dual"]],
                    "expanded-properties": [["Slot", "dind(cof(3, i))"]],
                }),
            ),
        ]
        .into_iter()
        .collect();
        let (_, sink) = read(&details.half_edge_href("sink", 8.into(), 7.into()));
        let (_, source) = read(&details.half_edge_href("source", 7.into(), 8.into()));
        for (half, field, expected) in [
            (&sink, "chip", json!("i")),
            (&sink, "badge", json!("cof*(3)")),
            (&sink, "context", json!("ubar · slot 1")),
            (
                &sink,
                "properties",
                json!([["Order", "1"], ["Duality", "dual"]]),
            ),
            (
                &sink,
                "expanded-properties",
                json!([["Slot", "dind(cof(3, i))"]]),
            ),
            (&source, "badge", json!("cof(3)")),
            (&source, "context", Value::Null),
            (
                &source,
                "expanded-properties",
                json!([["Slot", "cof(3, i)"], ["Edge", "whole"]]),
            ),
        ] {
            assert_eq!(half[field], expected, "{field}");
        }
    }
}
