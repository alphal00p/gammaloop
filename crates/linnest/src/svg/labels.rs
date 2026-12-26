//! Label pages typeset by the host, their placement candidates, and the
//! annotation search `draw.typ` runs. Candidates and the search exchange the
//! same records as the Typst renderer, so both route labels identically.
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::num::ParseFloatError;

use kurbo::{BezPath, CubicBez, Point, Shape};
use roxmltree::{Document, Error as XmlError};
use serde::{Deserialize, Serialize};
use thiserror::Error;

use super::{curves, marks, output, UNIT};

/// Invalid label sources, measurements, or compiled label pages.
///
/// See [`LabelMetrics::validate`] for handling invalid measurements and
/// [`super::Scene::typeset_mathml`] for importing a complete scene.
#[derive(Debug, Error)]
pub enum LabelError {
    /// A browser rectangle contains invalid values or an outside baseline.
    #[error(
        "label metrics must be finite and nonnegative, with baseline within height: {metrics:?}"
    )]
    InvalidMetrics { metrics: LabelMetrics },
    /// CeTZ's width, content height, baseline, or bounds are invalid.
    #[error("invalid CeTZ label measurements: {metrics:?}")]
    InvalidCetzMetrics { metrics: [f64; 4] },
    /// The fragment is not well-formed XML; retains the parser diagnostic.
    #[error("invalid MathML label fragment: {0}")]
    InvalidMathml(#[source] XmlError),
    /// A fragment contains another math root or a foreign namespace.
    #[error("MathML label must be a fragment without a math root or foreign elements")]
    ForeignMathml,
    /// The zero-based page (including the title) has no vector source.
    #[error("label page {page} has no Typst source for vector export")]
    MissingTypstSource { page: usize },
    /// The compiled page lacks the expected SVG/measurement structure.
    #[error("invalid typeset label page")]
    InvalidPage,
    /// A compiled measurement is not a floating-point value.
    #[error("invalid typeset label measurement: {0}")]
    InvalidMeasurement(#[source] ParseFloatError),
    /// A compiled label lacks the CeTZ measurement link.
    #[error("typeset label page has no measurements")]
    MissingMeasurements,
    /// A requested title page is absent.
    #[error("typeset label document has no title page")]
    MissingTitle,
    /// Browser measurements must cover the title and labels in order.
    #[error("MathML measurements do not match the scene's title and label pages: expected {expected}, got {actual}")]
    MeasurementCount { expected: usize, actual: usize },
    /// Compiled pages must cover exactly the scene's content labels.
    #[error(
        "typeset pages do not match the scene's label pages: expected {expected}, got {actual}"
    )]
    PageCount { expected: usize, actual: usize },
}

/// Label content shared by browser measurement and native SVG output.
///
/// See [`Self::text`] for plain text or [`super::Scene::typeset_mathml`] for
/// a MathML-only label. Sources are validated when imported with measurements.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LabelSource {
    /// Complete MathML fragment, without a `math` root, XHTML, or host markers.
    pub mathml: String,
    /// Optional Typst content expression for vector exports.
    pub typst: Option<String>,
}

impl LabelSource {
    /// Escape plain text for browser measurement and optional vector export.
    ///
    /// ```
    /// use linnest::svg::LabelSource;
    /// let label = LabelSource::text("a < b");
    /// assert_eq!(label.mathml, "<mtext>a &lt; b</mtext>");
    /// assert_eq!(label.typst.as_deref(), Some("\"a < b\""));
    /// ```
    #[must_use]
    pub fn text(text: &str) -> Self {
        Self {
            mathml: format!("<mtext>{}</mtext>", output::xml_escape(text)),
            typst: Some(Self::typst_text(text)),
        }
    }

    /// A quoted Typst string expression, without a markup-mode `#` prefix.
    ///
    /// Used by [`Self::text`], whose example shows the resulting expression.
    #[must_use]
    pub fn typst_text(text: &str) -> String {
        let mut literal = String::with_capacity(text.len() + 2);
        literal.push('"');
        for character in text.chars() {
            match character {
                '\\' => literal.push_str("\\\\"),
                '"' => literal.push_str("\\\""),
                '\n' => literal.push_str("\\n"),
                '\r' => literal.push_str("\\r"),
                '\t' => literal.push_str("\\t"),
                character if character.is_control() => {
                    write!(literal, "\\u{{{:x}}}", character as u32)
                        .expect("formatting into a String cannot fail");
                }
                character => literal.push(character),
            }
        }
        literal.push('"');
        literal
    }

    /// Estimate a label at the fixed 9px STIX Two Math display style.
    ///
    /// Counts decoded Unicode characters at 7 units each and reserves 12 units
    /// per nested structural MathML level. Width is bounded to 16384 and height
    /// to 4096 user units; empty labels have a zero rectangle. This deliberately
    /// overestimates ordinary inline labels but cannot predict font shaping,
    /// stretchy operators, tables, or CSS. Measure for accurate geometry.
    ///
    /// ```
    /// use linnest::svg::LabelSource;
    /// assert_eq!(LabelSource::text("").estimated_metrics()?.width, 0.0);
    /// assert!(LabelSource::text("momentum").estimated_metrics()?.width > 9.0);
    /// # Ok::<(), linnest::svg::LabelError>(())
    /// ```
    ///
    /// # Errors
    /// Returns the same invalid MathML errors as measured label import.
    pub fn estimated_metrics(&self) -> Result<LabelMetrics, LabelError> {
        let math = format!("<math>{}</math>", self.mathml);
        let document = Document::parse(&math).map_err(LabelError::InvalidMathml)?;
        let mut base_chars = 0usize;
        let mut script_chars = 0usize;
        let mut space_pt = 0.0_f64;
        let mut tall_depth = 0usize;
        let mut script_depth = 0usize;
        for node in document.descendants() {
            if node.is_element() && node.tag_name().name() == "mspace" {
                let w = node.attribute("width").unwrap_or("0.5em").trim();
                let pt = if let Some(v) = w.strip_suffix("em") {
                    v.parse::<f64>().unwrap_or(0.5) * 9.0
                } else if let Some(v) = w.strip_suffix("ex") {
                    v.parse::<f64>().unwrap_or(0.5) * 4.5
                } else if let Some(v) = w.strip_suffix("px").or_else(|| w.strip_suffix("pt")) {
                    v.parse::<f64>().unwrap_or(4.5)
                } else {
                    4.5
                };
                if pt.is_finite() && pt > 0.0 {
                    space_pt += pt;
                }
                continue;
            }
            if !node.is_text() {
                continue;
            }
            let count = node.text().unwrap_or("").chars().count();
            if count == 0 {
                continue;
            }
            let mut tall = 0usize;
            let mut script = 0usize;
            let mut in_script_child = false;
            let mut prev_elem = None;
            for ancestor in node.ancestors().filter(|ancestor| ancestor.is_element()) {
                match ancestor.tag_name().name() {
                    "mfrac" | "msqrt" | "mroot" | "mtable" | "mtr" => tall += 1,
                    "msub" | "msup" | "msubsup" | "munder" | "mover" | "munderover" => {
                        script += 1;
                        if let Some(child) = prev_elem {
                            let first_elem = ancestor.children().find(|c| c.is_element());
                            if first_elem != Some(child) {
                                in_script_child = true;
                            }
                        }
                    }
                    _ => {}
                }
                prev_elem = Some(ancestor);
            }
            if in_script_child {
                script_chars = script_chars.saturating_add(count);
            } else {
                base_chars = base_chars.saturating_add(count);
            }
            tall_depth = tall_depth.max(tall);
            script_depth = script_depth.max(script);
        }
        let total_chars = base_chars.saturating_add(script_chars);
        let metrics = if total_chars == 0 && space_pt == 0.0 {
            LabelMetrics {
                width: 0.0,
                height: 0.0,
                baseline: 0.0,
            }
        } else {
            let height =
                (10.0 + 9.0 * tall_depth.min(340) as f64 + 2.0 * script_depth.min(8) as f64)
                    .min(4096.0);
            let width = (5.0 * base_chars.min(2340) as f64
                + 3.6 * script_chars.min(2340) as f64
                + space_pt
                + 1.5)
                .min(16384.0);
            LabelMetrics {
                width,
                height,
                baseline: height * 0.75,
            }
        };
        self.typeset_mathml(metrics)?;
        Ok(metrics)
    }

    pub(super) fn typeset_mathml(&self, metrics: LabelMetrics) -> Result<LabelPage, LabelError> {
        metrics.validate()?;
        let math = format!(
            r#"<math xmlns="http://www.w3.org/1998/Math/MathML">{}</math>"#,
            self.mathml
        );
        let document = Document::parse(&math).map_err(LabelError::InvalidMathml)?;
        if document.root_element().descendants().skip(1).any(|node| {
            node.is_element()
                && (node.tag_name().namespace() != Some("http://www.w3.org/1998/Math/MathML")
                    || node.tag_name().name() == "math")
        }) {
            return Err(LabelError::ForeignMathml);
        }
        // The outer SVG maps one user unit to one point. CSS px inside the
        // foreignObject are user units, so 9px here renders as 9 physical points.
        let body = format!(
            r#"<foreignObject x="0" y="0" width="{}" height="{}" overflow="visible"><div xmlns="http://www.w3.org/1999/xhtml" class="linnet-math-label" style="font-size:9px;line-height:1;width:max-content">{math}</div></foreignObject>"#,
            metrics.width, metrics.height,
        );
        Ok(LabelPage { metrics, body })
    }
}

/// Browser-measured label rectangle and distance from its top to the baseline.
/// Every dimension is in points, matching the native SVG's user units.
///
/// This is an untrusted measurement record; [`Self::validate`] checks its
/// values at the rendering boundary and provides an example.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct LabelMetrics {
    pub width: f64,
    pub height: f64,
    pub baseline: f64,
}

impl LabelMetrics {
    /// Check the rectangle before it enters sizing or collision calculations.
    ///
    /// # Errors
    /// Returns [`LabelError::InvalidMetrics`] for nonfinite or negative values,
    /// or a baseline below the rectangle. Empty boxes are valid.
    ///
    /// ```
    /// use linnest::svg::{LabelError, LabelMetrics};
    /// let metrics = LabelMetrics { width: 12.0, height: 9.0, baseline: 7.0 };
    /// metrics.validate()?;
    /// let invalid = LabelMetrics { baseline: 10.0, ..metrics };
    /// assert!(matches!(invalid.validate(), Err(LabelError::InvalidMetrics { .. })));
    /// # Ok::<(), LabelError>(())
    /// ```
    pub fn validate(&self) -> Result<(), LabelError> {
        if [self.width, self.height, self.baseline]
            .iter()
            .any(|value| !value.is_finite() || *value < 0.0)
            || self.baseline > self.height
        {
            return Err(LabelError::InvalidMetrics { metrics: *self });
        }
        Ok(())
    }

    /// CeTZ reports content width/height and one-line baseline/bounds heights.
    /// Its actual box includes the bounds below that baseline; the last line's
    /// baseline is the content height, including preceding lines.
    fn from_cetz([width, height, baseline, bounds]: [f64; 4]) -> Result<Self, LabelError> {
        if [width, height, baseline, bounds]
            .iter()
            .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(LabelError::InvalidCetzMetrics {
                metrics: [width, height, baseline, bounds],
            });
        }
        let metrics = Self {
            width,
            height: height + bounds - baseline,
            baseline: height,
        };
        metrics.validate()?;
        Ok(metrics)
    }
}

/// Clearance between an external label and its free endpoint.
const EXTERNAL_GAP: f64 = 0.25;
/// Momentum arrows: visible length and ratio cap, label gap.
pub(super) const ARROW_WINDOW: (f64, f64) = (1.4, 0.5);
const MOMENTUM_GAP: f64 = 0.2;
/// Momentum stroke radius: 1pt in drawing units.
pub(super) const SHAFT_RADIUS: f64 = 0.5 / UNIT;

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq)]
pub(super) struct Bounds {
    pub left: f64,
    pub right: f64,
    pub bottom: f64,
    pub top: f64,
}

impl Bounds {
    pub(super) const EMPTY: Self = Self {
        left: f64::INFINITY,
        right: f64::NEG_INFINITY,
        bottom: f64::INFINITY,
        top: f64::NEG_INFINITY,
    };

    pub(super) fn point(point: Point) -> Self {
        Self {
            left: point.x,
            right: point.x,
            bottom: point.y,
            top: point.y,
        }
    }

    pub(super) fn union(self, other: Self) -> Self {
        Self {
            left: self.left.min(other.left),
            right: self.right.max(other.right),
            bottom: self.bottom.min(other.bottom),
            top: self.top.max(other.top),
        }
    }

    pub(super) fn padded(self, radius: f64) -> Self {
        Self {
            left: self.left - radius,
            right: self.right + radius,
            bottom: self.bottom - radius,
            top: self.top + radius,
        }
    }

    fn overlap(&self, other: &Self) -> f64 {
        let width = self.right.min(other.right) - self.left.max(other.left);
        let height = self.top.min(other.top) - self.bottom.max(other.bottom);
        width.max(0.0) * height.max(0.0)
    }

    fn distance(&self, point: [f64; 2]) -> f64 {
        let dx = (self.left - point[0]).max(0.0).max(point[0] - self.right);
        let dy = (self.bottom - point[1]).max(0.0).max(point[1] - self.top);
        dx.hypot(dy)
    }
}

/// One typeset label's actual rectangle/baseline and SVG body, in points.
///
/// See [`super::Scene::typeset_mathml`] for constructing measured pages.
#[derive(Clone, Debug, Serialize)]
pub struct LabelPage {
    pub metrics: LabelMetrics,
    pub body: String,
}

/// A scene's typeset title and label pages, with their merged glyph definitions.
///
/// See [`super::Scene::typeset_mathml`] for browser measurements or [`Self::read`]
/// for the optional vector compiler's pages.
#[derive(Clone, Debug, Default, Serialize)]
pub struct Typeset {
    pub title: Option<LabelPage>,
    pub pages: Vec<LabelPage>,
    pub defs: String,
}

const METRICS_LINK: &str = "linnest-metrics:";

impl LabelPage {
    /// A page holding `content` in CeTZ's content box: cap height down to its
    /// glyph bounds. An invisible link reports the measurements CeTZ uses.
    pub(super) fn measured(content: &str) -> String {
        format!(
            "#context {{ let body = {content}; \
             let content = text(top-edge: \"cap-height\", bottom-edge: \"baseline\", body); \
             let size = measure(content); \
             let line(edge) = measure(text(top-edge: \"cap-height\", bottom-edge: edge, [ #show linebreak: [ ]; #body])).height; \
             let (base, bounds) = (line(\"baseline\"), line(\"bounds\")); \
             block(width: size.width, height: size.height + bounds - base, {{ place(top + left, content); \
             place(top + left, link(\"{METRICS_LINK}\" + (size.width, size.height, base, bounds).map(v => repr(v.pt())).join(\",\"), box(width: 1pt, height: 1pt))) }}) }}"
        )
    }

    /// Read one SVG page, collecting its glyph symbols into `defs`.
    fn read(svg: &str, defs: &mut BTreeMap<String, String>) -> Result<Self, LabelError> {
        let invalid = || LabelError::InvalidPage;
        let view_box = svg.split("viewBox=\"0 0 ").nth(1).ok_or_else(invalid)?;
        let mut size = view_box
            .split('"')
            .next()
            .ok_or_else(invalid)?
            .split(' ')
            .map(str::parse::<f64>);
        let width = size
            .next()
            .ok_or_else(invalid)?
            .map_err(LabelError::InvalidMeasurement)?;
        let height = size
            .next()
            .ok_or_else(invalid)?
            .map_err(LabelError::InvalidMeasurement)?;
        let open = svg.find('>').ok_or_else(invalid)? + 1;
        let close = svg
            .find("<defs")
            .or_else(|| svg.rfind("</svg>"))
            .ok_or_else(invalid)?;
        let mut body = svg.get(open..close).ok_or_else(invalid)?.to_owned();
        let metrics = match body.find(&format!("<a href=\"{METRICS_LINK}")) {
            None => return Err(LabelError::MissingMeasurements),
            Some(start) => {
                let end = start + body[start..].find("</a>").ok_or_else(invalid)? + "</a>".len();
                let link: String = body.drain(start..end).collect();
                let mut values = link
                    .split(METRICS_LINK)
                    .nth(1)
                    .and_then(|values| values.split('"').next())
                    .ok_or_else(invalid)?
                    .split(',')
                    .map(str::parse::<f64>);
                let mut metrics = [0.0; 4];
                for metric in &mut metrics {
                    *metric = values
                        .next()
                        .ok_or_else(invalid)?
                        .map_err(LabelError::InvalidMeasurement)?;
                }
                if values.next().is_some() {
                    return Err(invalid());
                }
                LabelMetrics::from_cetz(metrics)?
            }
        };
        if !width.is_finite() || !height.is_finite() || width < 0.0 || height < 0.0 {
            return Err(invalid());
        }
        if let (Some(start), Some(end)) = (svg.find("<defs"), svg.rfind("</defs>")) {
            let inner_start = start + svg[start..].find('>').ok_or_else(invalid)? + 1;
            let inner = svg.get(inner_start..end).ok_or_else(invalid)?;
            for symbol in inner.split("<symbol").filter(|symbol| !symbol.is_empty()) {
                let id = symbol
                    .split("id=\"")
                    .nth(1)
                    .and_then(|id| id.split('"').next())
                    .ok_or_else(invalid)?;
                defs.entry(id.to_owned())
                    .or_insert_with(|| format!("<symbol{symbol}"));
            }
        }
        Ok(Self { body, metrics })
    }
}

impl Typeset {
    /// Read the SVG pages of a scene's label document, title first when present.
    ///
    /// # Errors
    /// Returns [`LabelError`] for invalid SVG pages, absent measurements, or a
    /// missing title. Parser errors retain their original source.
    ///
    /// ```
    /// use linnest::svg::{LabelError, Typeset};
    /// let svg = r#"<svg viewBox="0 0 12 9"><g/><a href="linnest-metrics:12,7,7,9"><rect/></a></svg>"#.to_owned();
    /// let labels = Typeset::read(&[svg], false)?;
    /// assert_eq!(labels.pages[0].metrics.height, 9.0);
    /// assert!(labels.title.is_none());
    /// # Ok::<(), LabelError>(())
    /// ```
    pub fn read(svgs: &[String], title: bool) -> Result<Self, LabelError> {
        let mut defs = BTreeMap::new();
        let mut pages = svgs
            .iter()
            .map(|svg| LabelPage::read(svg, &mut defs))
            .collect::<Result<Vec<_>, _>>()?;
        let title = if title {
            if pages.is_empty() {
                return Err(LabelError::MissingTitle);
            }
            Some(pages.remove(0))
        } else {
            None
        };
        Ok(Self {
            title,
            pages,
            defs: defs.into_values().collect(),
        })
    }
}

type NativeCubic = ([f64; 2], [f64; 2], [f64; 2], [f64; 2]);

fn wire_native(path: &BezPath) -> Vec<NativeCubic> {
    let xy = |p: Point| [p.x, p.y];
    curves::cubics(path)
        .iter()
        .map(|cubic: &CubicBez| (xy(cubic.p0), xy(cubic.p1), xy(cubic.p2), xy(cubic.p3)))
        .collect()
}

fn from_native_candidate(c: crate::label_placement::native::NativeCandidate) -> Candidate {
    Candidate {
        bounds: Bounds {
            left: c.bounds[0],
            right: c.bounds[1],
            bottom: c.bounds[2],
            top: c.bounds[3],
        },
        cost: c.cost,
        corners: c.corners,
        path_index: c.path_index,
        path_shift: c.path_shift,
        arrow_lines: c.arrow_lines,
        arrow_bounds: Vec::new(),
    }
}

#[derive(Clone)]
pub(super) struct Candidate {
    pub bounds: Bounds,
    pub cost: f64,
    pub corners: [[f64; 3]; 4],
    pub path_index: usize,
    pub path_shift: f64,
    pub arrow_lines: Vec<[[f64; 2]; 2]>,
    pub arrow_bounds: Vec<Bounds>,
}

/// One label's candidates, with its momentum arrow carriers per side.
pub(super) struct Placement {
    pub edge: usize,
    pub page: usize,
    pub candidates: Vec<Candidate>,
    pub href: String,
    pub arrow_carriers: Option<Vec<BezPath>>,
}

/// Actual rectangle corners (NW, NE, SW, SE) relative to the placement point.
fn content_corners(metrics: LabelMetrics, anchor: Anchor) -> [[f64; 3]; 4] {
    let w = metrics.width / UNIT / 2.0;
    let h = metrics.height / UNIT / 2.0;
    let offset = match anchor {
        Anchor::East => [-w, 0.0],
        Anchor::West => [w, 0.0],
        Anchor::North => [0.0, -h],
        Anchor::South => [0.0, h],
        Anchor::Center => [0.0, 0.0],
    };
    [[-w, h], [w, h], [-w, -h], [w, -h]].map(|[x, y]| [x + offset[0], y + offset[1], 0.0])
}

#[derive(Clone, Copy)]
pub(super) enum Anchor {
    Center,
    East,
    West,
    North,
    South,
}

impl Anchor {
    /// The side of an external label facing away from its free endpoint.
    pub(super) fn outward(dx: f64, dy: f64) -> Self {
        if dx < -1e-9 {
            Self::East
        } else if dx > 1e-9 {
            Self::West
        } else if dy > 0.0 {
            Self::South
        } else if dy < 0.0 {
            Self::North
        } else {
            Self::Center
        }
    }
}

/// The preferred position and the 3/32..29/32 arc positions draw.typ tries,
/// clamped into `[low, high]`, deduplicated and away from the preferred one.
fn positions(total: f64, preferred: f64, low: f64, high: f64) -> Vec<f64> {
    let mut positions = vec![preferred];
    let mut seen = Vec::new();
    for i in 3..30 {
        let at = (total * f64::from(i) / 32.0).clamp(low, high);
        if seen.contains(&at) {
            continue;
        }
        seen.push(at);
        if (at - preferred).abs() > curves::ACCURACY {
            positions.push(at);
        }
    }
    positions
}

/// Indices inside `positions` matching `draw.typ`'s sparse extra-tier arc samples
/// (`preferred` + `5, 11, 16, 21, 27 / 32`), reusing the primary frames/arrows.
fn sparse_tier_indices(
    positions: &[f64],
    total: f64,
    preferred: f64,
    low: f64,
    high: f64,
) -> Vec<usize> {
    let mut indices = vec![0usize];
    let mut seen = Vec::new();
    for i in [5_i32, 11, 16, 21, 27] {
        let at = (total * f64::from(i) / 32.0).clamp(low, high);
        if seen.contains(&at) {
            continue;
        }
        seen.push(at);
        if (at - preferred).abs() > curves::ACCURACY {
            if let Some(pos_idx) = positions.iter().position(|&p| (p - at).abs() <= 1e-12) {
                indices.push(pos_idx);
            }
        }
    }
    indices
}

/// A particle label sliding along its carrier at `gap`, both sides,
/// interleaved by position.
pub(super) fn carrier_candidates(
    path: &BezPath,
    metrics: LabelMetrics,
    gap: f64,
) -> Result<Vec<Candidate>, String> {
    use crate::label_placement::native::{candidates_for_tiers, NativeCandidateInput};
    let total = curves::length(path);
    let preferred = (total / 2.0).clamp(0.0, total);
    let positions = positions(total, preferred, 0.0, total);
    let frames: Vec<([f64; 2], [f64; 2])> = curves::frames(path, positions.clone())?
        .into_iter()
        .map(|f| (f.point, f.tangent))
        .collect();
    let carrier = wire_native(path);
    let empty_paths: Vec<Vec<NativeCubic>> = vec![Vec::new(); positions.len()];
    let corners = content_corners(metrics, Anchor::Center);

    let [left_base, right_base] = [1.0, -1.0].map(|side: f64| {
        candidates_for_tiers(
            NativeCandidateInput {
                frames: &frames,
                positions: &positions,
                corners,
                total,
                preferred,
                accuracy: curves::ACCURACY,
                side,
                preferred_side: 1.0,
                path_index: usize::from(side < 0.0),
                path_shift: 0.0,
                gap,
                avoid_arrow_edges: false,
                clear_box: true,
                fixed: false,
                endpoint_direction: None,
                carrier: Some(&carrier),
                arrow_paths: Some(&empty_paths),
            },
            &[(0.0, 0.0)],
        )
    });
    let left_base = left_base?.pop().unwrap_or_default();
    let right_base = right_base?.pop().unwrap_or_default();
    let mut candidates: Vec<Candidate> = left_base
        .into_iter()
        .zip(right_base)
        .flat_map(|(a, b)| [from_native_candidate(a), from_native_candidate(b)])
        .collect();

    if !crate::overlays::DEFAULT_GAP_TIERS.is_empty() {
        let sparse = sparse_tier_indices(&positions, total, preferred, 0.0, total);
        let tier_positions: Vec<f64> = sparse.iter().map(|&i| positions[i]).collect();
        let tier_frames: Vec<([f64; 2], [f64; 2])> = sparse.iter().map(|&i| frames[i]).collect();
        let tier_empty_paths: Vec<Vec<NativeCubic>> = vec![Vec::new(); tier_positions.len()];
        let [left_tiers, right_tiers] = [1.0, -1.0].map(|side: f64| {
            candidates_for_tiers(
                NativeCandidateInput {
                    frames: &tier_frames,
                    positions: &tier_positions,
                    corners,
                    total,
                    preferred,
                    accuracy: curves::ACCURACY,
                    side,
                    preferred_side: 1.0,
                    path_index: usize::from(side < 0.0),
                    path_shift: 0.0,
                    gap,
                    avoid_arrow_edges: false,
                    clear_box: true,
                    fixed: false,
                    endpoint_direction: None,
                    carrier: Some(&carrier),
                    arrow_paths: Some(&tier_empty_paths),
                },
                crate::overlays::DEFAULT_GAP_TIERS,
            )
        });
        for (l_tier, r_tier) in left_tiers?.into_iter().zip(right_tiers?) {
            candidates.extend(
                l_tier
                    .into_iter()
                    .zip(r_tier)
                    .flat_map(|(a, b)| [from_native_candidate(a), from_native_candidate(b)]),
            );
        }
    }
    Ok(candidates)
}

/// Extra gap tiers `(extra_gap, bias)` of a momentum label past its arrow.
pub(super) const MOMENTUM_TIERS: &[(f64, f64)] = &[(0.14, 0.08), (0.30, 0.24)];

/// [`MOMENTUM_TIERS`] where region or energy outlines run along the arrows:
/// a label may step out past an outline, at a cost.
pub(super) const CROWDED_MOMENTUM_TIERS: &[(f64, f64)] =
    &[(0.14, 0.08), (0.30, 0.24), (0.5, 0.4), (0.75, 0.6)];

/// A momentum label riding its arrow: per side, an offset carrier, arrow
/// windows at each position, and their footprints, then each of `tiers` at
/// sparse positions. Sides are not interleaved. Returns the candidates and
/// the offset carriers.
pub(super) fn momentum_candidates(
    path: &BezPath,
    metrics: LabelMetrics,
    side: f64,
    offset: f64,
    tiers: &[(f64, f64)],
) -> Result<(Vec<Candidate>, Vec<BezPath>), String> {
    use crate::label_placement::native::{candidates_for_tiers, NativeCandidateInput};
    let carriers = [side, -side]
        .iter()
        .map(|&s| curves::layer(path, offset * s, None, 0.0))
        .collect::<Result<Vec<_>, _>>()?;
    let carrier_wire = wire_native(path);
    let corners = content_corners(metrics, Anchor::Center);
    let mut candidates = Vec::new();
    for (index, carrier) in carriers.iter().enumerate() {
        let total = curves::length(carrier);
        let centered = curves::layer(carrier, 0.0, Some(ARROW_WINDOW), 0.0)?;
        let half = curves::length(&centered) / 2.0;
        let margin = (half * 0.55).min(total * 0.35);
        let low = margin.clamp(0.0, total);
        let high = (total - margin).clamp(low, total);
        let preferred = (total / 2.0).clamp(low, high);
        let positions = positions(total, preferred, low, high);
        let frames: Vec<([f64; 2], [f64; 2])> = curves::frames(carrier, positions.clone())?
            .into_iter()
            .map(|f| (f.point, f.tangent))
            .collect();
        let shifts: Vec<f64> = positions.iter().map(|at| at - total / 2.0).collect();
        let windows = curves::layers(carrier, &shifts, 0.0, Some(ARROW_WINDOW))?;
        let arrow_bounds: Vec<Vec<Bounds>> = windows.iter().map(arrow_footprint).collect();
        let window_wires: Vec<Vec<NativeCubic>> = windows.iter().map(wire_native).collect();
        let cand_side = if index == 0 { side } else { -side };

        let mut base = candidates_for_tiers(
            NativeCandidateInput {
                frames: &frames,
                positions: &positions,
                corners,
                total,
                preferred,
                accuracy: curves::ACCURACY,
                side: cand_side,
                preferred_side: side,
                path_index: index,
                path_shift: 0.0,
                gap: MOMENTUM_GAP,
                avoid_arrow_edges: true,
                clear_box: true,
                fixed: false,
                endpoint_direction: None,
                carrier: Some(&carrier_wire),
                arrow_paths: Some(&window_wires),
            },
            &[(0.0, 0.0)],
        )?
        .pop()
        .unwrap_or_default();
        for (raw, bounds) in base.drain(..).zip(&arrow_bounds) {
            let mut c = from_native_candidate(raw);
            c.arrow_bounds = bounds.clone();
            candidates.push(c);
        }

        let sparse = sparse_tier_indices(&positions, total, preferred, low, high);
        let tier_positions: Vec<f64> = sparse.iter().map(|&i| positions[i]).collect();
        let tier_frames: Vec<([f64; 2], [f64; 2])> = sparse.iter().map(|&i| frames[i]).collect();
        let tier_wires: Vec<Vec<NativeCubic>> =
            sparse.iter().map(|&i| window_wires[i].clone()).collect();
        let tier_batches = candidates_for_tiers(
            NativeCandidateInput {
                frames: &tier_frames,
                positions: &tier_positions,
                corners,
                total,
                preferred,
                accuracy: curves::ACCURACY,
                side: cand_side,
                preferred_side: side,
                path_index: index,
                path_shift: 0.0,
                gap: MOMENTUM_GAP,
                avoid_arrow_edges: true,
                clear_box: true,
                fixed: false,
                endpoint_direction: None,
                carrier: Some(&carrier_wire),
                arrow_paths: Some(&tier_wires),
            },
            tiers,
        )?;
        for tier_batch in tier_batches {
            for (raw, &orig_idx) in tier_batch.into_iter().zip(&sparse) {
                let mut c = from_native_candidate(raw);
                c.arrow_bounds = arrow_bounds[orig_idx].clone();
                candidates.push(c);
            }
        }
    }
    Ok((candidates, carriers))
}

/// An arrow's footprint: one box per shaft cubic, then its chevron.
pub(super) fn arrow_footprint(arrow: &BezPath) -> Vec<Bounds> {
    let mut bounds: Vec<Bounds> = curves::cubics(arrow)
        .iter()
        .map(|cubic| {
            let rect = cubic.bounding_box();
            Bounds {
                left: rect.x0,
                right: rect.x1,
                bottom: rect.y0,
                top: rect.y1,
            }
            .padded(SHAFT_RADIUS)
        })
        .collect();
    if let Some(chevron) = marks::CHEVRON.at_end(arrow) {
        bounds.push(marks::footprint(&chevron, SHAFT_RADIUS));
    }
    bounds
}

/// Outward gap tiers `(extra_gap, bias)` of a leg label when region or energy
/// outlines may cross its tip: it may step out past them, at a cost.
pub(super) const CROWDED_ENDPOINT_TIERS: &[(f64, f64)] =
    &[(0.0, 0.0), (0.3, 0.1), (0.62, 0.35), (1.0, 0.6)];

/// A fixed external label, cleared outward from its free endpoint, once per
/// gap tier `(extra_gap, bias)`.
pub(super) fn endpoint_candidates(
    at: [f64; 2],
    direction: [f64; 2],
    anchor: Anchor,
    metrics: LabelMetrics,
    tiers: &[(f64, f64)],
) -> Result<Vec<Candidate>, String> {
    use crate::label_placement::native::{candidates_for_tiers, NativeCandidateInput};
    let frames = [(at, [1.0, 0.0])];
    let positions = [0.0];
    let batch = candidates_for_tiers(
        NativeCandidateInput {
            frames: &frames,
            positions: &positions,
            corners: content_corners(metrics, anchor),
            total: 0.0,
            preferred: 0.0,
            accuracy: curves::ACCURACY,
            side: 1.0,
            preferred_side: 1.0,
            path_index: 0,
            path_shift: 0.0,
            gap: EXTERNAL_GAP,
            avoid_arrow_edges: false,
            clear_box: false,
            fixed: true,
            endpoint_direction: Some(direction),
            carrier: None,
            arrow_paths: None,
        },
        tiers,
    )?;
    Ok(batch
        .into_iter()
        .flatten()
        .map(from_native_candidate)
        .collect())
}

/// A painted stroke for collisions: its radius and path.
pub(super) struct Stroke {
    pub radius: f64,
    pub path: BezPath,
}

#[derive(Clone, Copy)]
pub(super) struct Line {
    pub start: [f64; 2],
    pub end: [f64; 2],
    pub radius: f64,
}

/// The chosen candidate per placement and the painted collision lines.
pub(super) struct Searched {
    pub choices: Vec<usize>,
    pub lines: Vec<Line>,
}

/// `_relax-label-placements`: one annealing search over all labels via typed
/// in-process placement structures (zero CBOR overhead, bit-identical math).
pub(super) fn search(
    placements: &[Placement],
    obstacles: &[Bounds],
    strokes: &[Stroke],
    fixed_arrows: &[Bounds],
) -> Result<Searched, String> {
    use crate::label_placement::native::{
        flatten_bezpath_strokes, search as native_search, NativeSearchCandidate,
        NativeSearchParams, NativeSearchPlacement,
    };
    let stroke_refs: Vec<(f64, &BezPath)> = strokes.iter().map(|s| (s.radius, &s.path)).collect();
    let native_lines = flatten_bezpath_strokes(&stroke_refs, 0.005);
    let lines: Vec<Line> = native_lines
        .iter()
        .map(|l| Line {
            start: l.start,
            end: l.end,
            radius: l.radius,
        })
        .collect();
    if placements
        .iter()
        .all(|placement| placement.candidates.len() == 1)
    {
        return Ok(Searched {
            choices: vec![0; placements.len()],
            lines,
        });
    }
    let arrow_bounds_owned: Vec<Vec<Vec<[f64; 4]>>> = placements
        .iter()
        .map(|p| {
            p.candidates
                .iter()
                .map(|c| {
                    c.arrow_bounds
                        .iter()
                        .map(|b| [b.left, b.right, b.bottom, b.top])
                        .collect()
                })
                .collect()
        })
        .collect();
    let native_placements: Vec<NativeSearchPlacement<'_>> = placements
        .iter()
        .zip(&arrow_bounds_owned)
        .map(|(placement, ab_list)| NativeSearchPlacement {
            candidates: placement
                .candidates
                .iter()
                .zip(ab_list)
                .map(|(c, ab)| NativeSearchCandidate {
                    bounds: [c.bounds.left, c.bounds.right, c.bounds.bottom, c.bounds.top],
                    cost: c.cost,
                    corners: c.corners.map(|[x, y, _]| [x, y]),
                    arrow_bounds: ab.as_slice(),
                    arrow_lines: c.arrow_lines.as_slice(),
                })
                .collect(),
        })
        .collect();
    let obs_arr: Vec<[f64; 4]> = obstacles
        .iter()
        .map(|b| [b.left, b.right, b.bottom, b.top])
        .collect();
    let fixed_arr: Vec<[f64; 4]> = fixed_arrows
        .iter()
        .map(|b| [b.left, b.right, b.bottom, b.top])
        .collect();
    let temperatures: Vec<f64> = (0..84).map(|sweep| 0.15 * 0.9f64.powi(sweep)).collect();
    let choices = native_search(
        &native_placements,
        &obs_arr,
        &native_lines,
        &fixed_arr,
        &NativeSearchParams {
            label_padding: 0.6,
            obstacle_padding: 0.08,
            pair_padding: 0.35,
            temperatures: &temperatures,
        },
    )?;
    Ok(Searched { choices, lines })
}

/// Real (unpadded) overlaps of the chosen movable labels with painted lines
/// and other labels: (overlapping labels, line hits, overlapping label pairs).
pub(super) fn overlaps(
    placements: &[Placement],
    chosen: &[Bounds],
    lines: &[Line],
) -> (usize, usize, usize) {
    let mut overlapping = 0;
    let mut hits = 0;
    let mut pairs = 0;
    for (i, placement) in placements.iter().enumerate() {
        if placement.candidates.len() == 1 {
            continue;
        }
        let bounds = &chosen[i];
        let line_hits = lines
            .iter()
            .filter(|line| {
                (0..=8)
                    .map(|k| {
                        let t = f64::from(k) / 8.0;
                        bounds.distance([
                            line.start[0] + (line.end[0] - line.start[0]) * t,
                            line.start[1] + (line.end[1] - line.start[1]) * t,
                        ])
                    })
                    .fold(f64::INFINITY, f64::min)
                    < line.radius
            })
            .count();
        let label_hits = chosen
            .iter()
            .enumerate()
            .filter(|(j, other)| *j != i && bounds.overlap(other) > 1e-9)
            .count();
        hits += line_hits;
        pairs += label_hits;
        if line_hits + label_hits > 0 {
            overlapping += 1;
        }
    }
    (overlapping, hits, pairs / 2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::error::Error as _;

    #[test]
    fn label_parse_failures_retain_their_sources_and_never_slice_invalid_pages() {
        let label = LabelSource {
            mathml: "<mi>".into(),
            typst: None,
        };
        let metrics = LabelMetrics {
            width: 12.0,
            height: 9.0,
            baseline: 7.0,
        };
        let error = label.typeset_mathml(metrics).unwrap_err();
        assert!(matches!(error, LabelError::InvalidMathml(_)));
        assert!(error.source().unwrap().is::<XmlError>());
        let page =
            r#"<svg viewBox="0 0 12 9"><a href="linnest-metrics:bad,7,7,9"><rect/></a></svg>"#;
        let error = Typeset::read(&[page.into()], false).unwrap_err();
        assert!(matches!(error, LabelError::InvalidMeasurement(_)));
        assert!(error.source().unwrap().is::<ParseFloatError>());
        let malformed = r#"</svg><svg viewBox="0 0 12 9">"#;
        assert!(matches!(
            Typeset::read(&[malformed.into()], false),
            Err(LabelError::InvalidPage)
        ));
    }

    #[test]
    fn text_sources_escape_mathml_and_typst_at_the_shared_boundary() {
        let text = "a<\"&\\b\n\t#[]";
        let source = LabelSource::text(text);
        assert_eq!(source.mathml, "<mtext>a&lt;&quot;&amp;\\b\n\t#[]</mtext>");
        assert_eq!(source.typst.as_deref(), Some("\"a<\\\"&\\\\b\\n\\t#[]\""));
        assert_eq!(LabelSource::typst_text("\0\r"), "\"\\u{0}\\r\"");
        let encoded = serde_json::to_string(&source).unwrap();
        assert_eq!(
            serde_json::from_str::<LabelSource>(&encoded).unwrap(),
            source
        );
    }

    #[test]
    fn cetz_import_normalizes_multiline_rectangle_and_baseline_once() {
        let metrics = LabelMetrics::from_cetz([27.0, 19.0, 7.0, 10.0]).unwrap();
        assert_eq!(
            metrics,
            LabelMetrics {
                width: 27.0,
                height: 22.0,
                baseline: 19.0
            }
        );
        let corners = content_corners(metrics, Anchor::Center);
        assert_eq!(corners[0], [-1.0, 11.0 / UNIT, 0.0]);
        assert_eq!(corners[3], [1.0, -11.0 / UNIT, 0.0]);
        assert_eq!(content_corners(metrics, Anchor::West)[0][0], 0.0);
        assert_eq!(content_corners(metrics, Anchor::North)[0][1], 0.0);
    }
}
