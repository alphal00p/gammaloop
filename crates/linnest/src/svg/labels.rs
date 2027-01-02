//! Label pages typeset by the host, their placement candidates, and the
//! annotation search `draw.typ` runs. Candidates and the search exchange the
//! same records as the Typst renderer, so both route labels identically.
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::num::ParseFloatError;

use kurbo::{BezPath, CubicBez, Point, Shape};
use linnet::half_edge::involution::Flow;
use roxmltree::{Document, Error as XmlError, Node};
use serde::{Deserialize, Serialize};
use thiserror::Error;

use super::curves::ACCURACY;
use super::output::HALF_EDGE_INK;
use super::{curves, marks, output, UNIT};
use crate::label_placement::native::{
    self, NativeCandidate, NativeCandidateInput, NativeSearchCandidate, NativeSearchParams,
    NativeSearchPlacement,
};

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

/// One tensor index of a [`LabelSource::half_edge`] label.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IndexSource {
    /// Complete MathML fragment, as in [`LabelSource::mathml`].
    pub mathml: String,
    /// Typst math source, without `$` delimiters.
    pub typst: String,
}

/// The tight `:` between a half-edge ID and its indices, in MathML and Typst
/// math: a hair space before and a thin space after, instead of the wide
/// spacing of a relation.
const HALF_EDGE_COLON_MATHML: &str = r#"<mo lspace="0.06em" rspace="0.14em">:</mo>"#;
const HALF_EDGE_COLON_TYPST: &str = r#"#h(0.06em) class("normal", :) #h(0.14em)"#;
/// The separator between half-edge indices, with a thin space after.
const HALF_EDGE_SEPARATOR_MATHML: &str =
    r#"<mo separator="true" lspace="0" rspace="0.14em">,</mo>"#;

impl LabelSource {
    /// The label of a half-edge: its ID `h_k`, its tensor `indices`, or both as
    /// `h_k : μ, a`, at 60% of the text size and in [`HALF_EDGE_INK`]. Returns
    /// `None` without an ID and without indices.
    ///
    /// Use it for [`super::EdgeDrawing::source_label`] and
    /// [`super::EdgeDrawing::sink_label`].
    ///
    /// ```
    /// use linnest::svg::{IndexSource, LabelSource};
    /// let index = IndexSource {
    ///     mathml: "<mi>μ</mi>".to_owned(),
    ///     typst: "mu".to_owned(),
    /// };
    /// let label = LabelSource::half_edge(Some(4), &[index]).expect("a labelled half-edge");
    /// assert_eq!(
    ///     label.typst.as_deref(),
    ///     Some(concat!(
    ///         r##"text(size: 0.60em, fill: rgb("#6d597a"))"##,
    ///         r#"[$ h_(4) #h(0.06em) class("normal", :) #h(0.14em) mu $]"#,
    ///     )),
    /// );
    /// assert!(label.mathml.starts_with(r#"<mstyle mathsize="60%">"#));
    /// assert!(LabelSource::half_edge(None, &[]).is_none());
    /// ```
    #[must_use]
    pub fn half_edge(hedge: Option<usize>, indices: &[IndexSource]) -> Option<Self> {
        let mathml: Vec<_> = indices.iter().map(|index| index.mathml.as_str()).collect();
        let typst: Vec<_> = indices.iter().map(|index| index.typst.as_str()).collect();
        let mut mathml = mathml.join(HALF_EDGE_SEPARATOR_MATHML);
        let mut typst = typst.join(", ");
        match hedge {
            None if indices.is_empty() => return None,
            None => {}
            Some(hedge) => {
                let id = [
                    format!("<msub><mi>h</mi><mn>{hedge}</mn></msub>"),
                    format!("h_({hedge})"),
                ];
                [mathml, typst] = if indices.is_empty() {
                    id
                } else {
                    let [id_mathml, id_typst] = id;
                    [
                        format!("{id_mathml}{HALF_EDGE_COLON_MATHML}{mathml}"),
                        format!("{id_typst} {HALF_EDGE_COLON_TYPST} {typst}"),
                    ]
                };
            }
        }
        Some(Self {
            mathml: format!("<mstyle mathsize=\"60%\"><mrow>{mathml}</mrow></mstyle>"),
            typst: Some(format!(
                "text(size: 0.60em, fill: rgb({HALF_EDGE_INK:?}))[$ {typst} $]"
            )),
        })
    }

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
    /// Counts decoded Unicode characters at 5 points each, or 3.6 points in a
    /// script (the 72% script size of Chromium and WebKit, past the base of any
    /// `msub`, `msup`, `msubsup` or `mmultiscripts` alike), and adds `mspace`
    /// widths and MathML's default operator spacing: 4 points around `+`, `−`,
    /// `-` and `=`, and 1.5 points after `:` and `,`, unless the operator sets
    /// its own `lspace` or `rspace`. Widths follow the layout: a row adds its
    /// children's, scripts stacked in one column take the wider of the two (the
    /// subscript and superscript of an `msubsup`, and each subscript and
    /// superscript pair of an `mmultiscripts`, on either side of its base), and
    /// an `munder`, `mover` or `munderover` is as wide as its widest child.
    /// Firefox shrinks no script below its 8pt (10.67px)
    /// `math-script-min-size` or the text's own size, so scripts of a label
    /// scaled below 9pt, such as a 60% half-edge label `h₁₀`, count as base
    /// characters. Firefox also spaces each script element of such a label
    /// past its base's italic correction and rounds its small glyphs' advances
    /// up to whole pixels, so each `msub`, `msup`, `msubsup` or `mmultiscripts`
    /// of a scaled-down label adds 1 point and each of its Greek letters and
    /// mathematical alphanumeric symbols, such as Spenso's italic `𝜇`, counts
    /// as 1.3 characters. The estimate then covers Firefox's box, and the
    /// horizontal leaders of a half-edge label stay clear, in every engine.
    /// Full-size labels keep the 3.6-point script estimate, which Firefox
    /// scripts exceed. The height is 10 points, plus 9 per nested fraction,
    /// root or table level, 2 per script level and 1.5 for an accent. Scripts
    /// of a scaled-down label, which Firefox keeps at its size, add 5.6 points
    /// per level they stack (at 9pt, before scaling): a script element stacks
    /// one level past its base's levels and its deepest script's, so the
    /// `a_{h4}` subscript of a subscripted `bis₄` stacks three levels. The
    /// estimate then holds every engine's ink with the label centered in it,
    /// and a half-edge leader meeting its top or bottom stays clear: a 60%
    /// `j₁` reaches 0.9pt below a 7.2pt estimate in Chromium, and Firefox sets
    /// `bis₄` with `a_{h4}` 4pt past it on either side.
    /// Characters, spaces and height scale with the `mathsize` percentages (or
    /// `em` factors) of their ancestors, such as a smaller half-edge label's
    /// `<mstyle mathsize="60%">`. Width is bounded to 16384 and height to 4096
    /// user units; empty labels have a zero rectangle. This deliberately
    /// overestimates ordinary inline labels but cannot predict font shaping,
    /// stretchy operators, tables, or CSS. Measure for accurate geometry.
    ///
    /// ```
    /// use linnest::svg::LabelSource;
    /// let label = |mathml: &str| LabelSource { mathml: mathml.into(), typst: None };
    /// let width = |mathml: &str| label(mathml).estimated_metrics().map(|metrics| metrics.width);
    /// assert_eq!(LabelSource::text("").estimated_metrics()?.width, 0.0);
    /// assert!(LabelSource::text("momentum").estimated_metrics()?.width > 9.0);
    /// // A smaller label is a scaled rectangle.
    /// let small = label(r#"<mstyle mathsize="60%"><mi>k</mi></mstyle>"#).estimated_metrics()?;
    /// let full = label("<mi>k</mi>").estimated_metrics()?;
    /// assert!((small.width - 0.6 * full.width).abs() < 1e-9);
    /// assert!((small.height - 0.6 * full.height).abs() < 1e-9);
    /// // Its scripts, which Firefox keeps at the scaled size, are as wide as
    /// // text, past one point of script space per script element.
    /// let scaled = |mathml: &str| width(&format!(r#"<mstyle mathsize="60%">{mathml}</mstyle>"#));
    /// let script = scaled("<msub><mi>h</mi><mn>10</mn></msub>")?;
    /// assert!((script - scaled("<mi>h</mi><mn>10</mn>")? - 1.0).abs() < 1e-9);
    /// // Its Greek letters, such as Spenso's italic `𝜇`, count 1.3 characters.
    /// let greek = scaled("<mi>\u{1d707}</mi>")? - scaled("<mi>u</mi>")?;
    /// assert!((greek - 0.3 * 0.6 * 5.0).abs() < 1e-9);
    /// // Stacked scripts take the wider one: `cof₃*` is as wide as `cof₃`.
    /// let stacked = scaled("<msubsup><mi>cof</mi><mn>3</mn><mi>*</mi></msubsup>")?;
    /// assert_eq!(stacked, scaled("<msub><mi>cof</mi><mn>3</mn></msub>")?);
    /// // So does each column of an `mmultiscripts`, while columns add up.
    /// let columns = "<mmultiscripts><mi>T</mi><mi>a</mi><mi>bc</mi><mi>d</mi><none/>\
    ///     <mprescripts/><none/><mi>e</mi></mmultiscripts>";
    /// let row = width("<msub><mi>T</mi><mi>bcde</mi></msub>")?;
    /// assert!((width(columns)? - row).abs() < 1e-9);
    /// // Its scripts count as those of an `msub`, at full size as scaled down.
    /// let multiscript = "<mmultiscripts><mi>T</mi><mi>i</mi><none/></mmultiscripts>";
    /// let subscript = "<msub><mi>T</mi><mi>i</mi></msub>";
    /// assert!((width(multiscript)? - 10.1).abs() < 1e-9);
    /// assert_eq!(width(multiscript)?, width(subscript)?);
    /// assert_eq!(scaled(multiscript)?, scaled(subscript)?);
    /// // An accent is as wide as its base.
    /// assert_eq!(width("<mover><mi>p</mi><mo>~</mo></mover>")?, width("<mi>p</mi>")?);
    /// // Each script level it stacks adds 5.6 points of height, at 60%.
    /// let height = |mathml: &str| label(mathml).estimated_metrics().map(|metrics| metrics.height);
    /// let tall = |mathml: &str| height(&format!(r#"<mstyle mathsize="60%">{mathml}</mstyle>"#));
    /// assert!((tall("<msub><mi>j</mi><mn>1</mn></msub>")? - 0.6 * 15.6).abs() < 1e-9);
    /// let stacked = "<mmultiscripts><msub><mi>b</mi><mn>4</mn></msub>\
    ///     <msub><mi>a</mi><mi>h</mi></msub><none/></mmultiscripts>";
    /// assert!((tall(stacked)? - 0.6 * (10.0 + 3.0 * 5.6)).abs() < 1e-9);
    /// // A full-size label keeps its 3.6-point scripts and plain Greek letters,
    /// // and 2 points of height per script level.
    /// assert_eq!(height("<msub><mi>j</mi><mn>1</mn></msub>")?, 12.0);
    /// assert!((width("<msub><mi>h</mi><mn>0</mn></msub>")? - 10.1).abs() < 1e-9);
    /// assert_eq!(width("<mi>\u{3bc}</mi>")?, width("<mi>u</mi>")?);
    /// // A binary operator reserves its surrounding space.
    /// let sum = width("<mi>k</mi><mo>+</mo><mi>p</mi>")?;
    /// assert_eq!(sum, width("<mi>k</mi><mi>x</mi><mi>p</mi>")? + 4.0);
    /// # Ok::<(), linnest::svg::LabelError>(())
    /// ```
    ///
    /// # Errors
    /// Returns the same invalid MathML errors as measured label import.
    pub fn estimated_metrics(&self) -> Result<LabelMetrics, LabelError> {
        let math = format!("<math>{}</math>", self.mathml);
        let document = Document::parse(&math).map_err(LabelError::InvalidMathml)?;
        let mut tall_depth = 0usize;
        let mut script_depth = 0usize;
        let mut accent_pt = 0.0_f64;
        // The largest scale of any character or space sets the height.
        let mut scale_max = 0.0_f64;
        for node in document.descendants() {
            let scale = mathsize_scale(node);
            if node.is_element() {
                if element_space(node, scale) > 0.0 {
                    scale_max = scale_max.max(scale);
                }
                continue;
            }
            if !node.is_text() || text_characters(node, scale) == 0.0 {
                continue;
            }
            scale_max = scale_max.max(scale);
            let mut tall = 0usize;
            let mut script = 0usize;
            for ancestor in node.ancestors().filter(|ancestor| ancestor.is_element()) {
                match ancestor.tag_name().name() {
                    "mfrac" | "msqrt" | "mroot" | "mtable" | "mtr" => tall += 1,
                    name @ ("msub" | "msup" | "msubsup" | "munder" | "mover" | "munderover") => {
                        script += 1;
                        if name == "mover" {
                            accent_pt = accent_pt.max(1.5 * scale);
                        }
                    }
                    _ => {}
                }
            }
            tall_depth = tall_depth.max(tall);
            script_depth = script_depth.max(script);
        }
        let content = estimated_width(document.root_element(), false);
        let metrics = if content == 0.0 {
            LabelMetrics {
                width: 0.0,
                height: 0.0,
                baseline: 0.0,
            }
        } else {
            let scripts = if scale_max < 1.0 {
                SCALED_SCRIPT_LEVEL * stacked_scripts(document.root_element()).min(8) as f64
            } else {
                2.0 * script_depth.min(8) as f64
            };
            let levels = 10.0 + 9.0 * tall_depth.min(340) as f64 + scripts;
            let height = (levels * scale_max + accent_pt).min(4096.0);
            let width = (content + 1.5 * scale_max).min(16384.0);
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
        let hoisted = {
            let document = Document::parse(&math).map_err(LabelError::InvalidMathml)?;
            if document.root_element().descendants().skip(1).any(|node| {
                node.is_element()
                    && (node.tag_name().namespace() != Some("http://www.w3.org/1998/Math/MathML")
                        || node.tag_name().name() == "math")
            }) {
                return Err(LabelError::ForeignMathml);
            }
            hoist_mathsize(&math, document.root_element())
        };
        let math = hoisted.unwrap_or(math);
        // The outer SVG maps one user unit to one point. CSS px inside the
        // foreignObject are user units, so 9px here renders as 9 physical points.
        // A flex container lays `<math>` out as a block, without the 9px line
        // strut that would push smaller (`mathsize`) labels below their box,
        // and centers it so that metric estimation errors stay symmetric.
        let body = format!(
            r#"<foreignObject x="0" y="0" width="{}" height="{}" overflow="visible"><div xmlns="http://www.w3.org/1999/xhtml" class="linnet-math-label" style="display:flex;align-items:center;justify-content:center;width:100%;height:100%;white-space:nowrap;font-size:9px;line-height:1">{math}</div></foreignObject>"#,
            metrics.width, metrics.height,
        );
        Ok(LabelPage { metrics, body })
    }
}

/// The label `<math>` with the `mathsize` of a sole `<mstyle>` child moved onto
/// it, or `None` when the fragment has no such wrapper.
///
/// Firefox keeps the outer `<math>` at its 9px font, so a scaled `<mstyle>`
/// inside it still sits in a 9px box, taller than the estimated metrics. On
/// `<math>` the size applies once to the whole box in every engine. The
/// wrapper keeps its other attributes and is dropped when none remain. The
/// browser measurement probe (`view.js`) applies the same rewrite to the
/// fragment parsed as HTML, so only wrappers that both parsers see alike move:
/// an unprefixed `<mstyle>` (HTML names `<m:mstyle>` by its qualified name)
/// whose siblings are XML whitespace (HTML reads a processing instruction as a
/// comment ending at its first `>`). A wrapper with a `style` attribute stays,
/// since its inline font size overrides its own `mathsize` but would compound
/// with one on `<math>`.
fn hoist_mathsize(math: &str, root: Node<'_, '_>) -> Option<String> {
    let mut elements = root.children().filter(Node::is_element);
    let style = elements.next()?;
    let blank = |node: Node<'_, '_>| {
        node.is_text()
            && node
                .text()
                .unwrap_or("")
                .chars()
                .all(|character| matches!(character, ' ' | '\t' | '\n' | '\r'))
    };
    let sole =
        elements.next().is_none() && root.children().all(|child| child == style || blank(child));
    let element = style.range();
    let tag = &math[element.clone()];
    let unprefixed = tag.strip_prefix("<mstyle").is_some_and(|rest| {
        rest.starts_with(|character: char| {
            matches!(character, ' ' | '\t' | '\n' | '\r' | '/' | '>')
        })
    });
    if !sole || !unprefixed || style.has_attribute("style") {
        return None;
    }
    let size = style
        .attributes()
        .find(|attribute| attribute.name() == "mathsize" && attribute.namespace().is_none())?;
    // The start tag ends at the first `>` outside a quoted attribute value.
    let mut quote = None;
    let tag_end = element.start
        + 1
        + tag.bytes().position(|byte| match quote {
            Some(open) => {
                if byte == open {
                    quote = None;
                }
                false
            }
            None if byte == b'"' || byte == b'\'' => {
                quote = Some(byte);
                false
            }
            None => byte == b'>',
        })?;
    let start_tag = format!(
        "{}{}",
        math[element.start..size.range().start].trim_end(),
        &math[size.range().end..tag_end],
    );
    let inner = if tag_end == element.end {
        ""
    } else {
        &math[tag_end..element.start + tag.rfind("</")?]
    };
    let bare = start_tag
        .strip_prefix("<mstyle")
        .map(str::trim_start)
        .is_some_and(|rest| rest == ">" || rest == "/>");
    let wrapper = if bare {
        inner.to_owned()
    } else {
        format!("{start_tag}{}", &math[tag_end..element.end])
    };
    let outer = root.range();
    let content = outer.start + math[outer.clone()].find('>')? + 1;
    let close = outer.start + math[outer].rfind("</")?;
    Some(format!(
        r#"<math xmlns="http://www.w3.org/1998/Math/MathML" mathsize="{}">{}{wrapper}{}</math>"#,
        output::xml_escape(size.value()),
        &math[content..element.start],
        &math[element.end..close],
    ))
}

/// The width in points that [`LabelSource::estimated_metrics`] gives `node`
/// and its content, before the label's final allowance. `script` marks
/// content past the base of an `msub`, `msup`, `msubsup`, `mmultiscripts`,
/// `munder`, `mover` or `munderover`, whose full-size characters count 3.6
/// points rather than 5.
/// A row adds its children's widths; scripts stacked in one column and an
/// `munder`, `mover` or `munderover` take their widest member.
fn estimated_width(node: Node<'_, '_>, script: bool) -> f64 {
    let scale = mathsize_scale(node);
    if node.is_text() {
        let characters = text_characters(node, scale) * scale;
        return if script && scale >= 1.0 {
            3.6 * characters
        } else {
            5.0 * characters
        };
    }
    if !node.is_element() {
        return 0.0;
    }
    let name = node.tag_name().name();
    // Every `mmultiscripts` child past its base is a script; its empty
    // `<none/>` and `<mprescripts/>` markers add no width either way.
    let scripted = matches!(
        name,
        "msub" | "msup" | "msubsup" | "mmultiscripts" | "munder" | "mover" | "munderover"
    );
    // Text between elements, such as whitespace, sits in the row.
    let mut inline = element_space(node, scale);
    let mut children = Vec::new();
    for child in node.children() {
        if child.is_element() {
            let past_base = scripted && !children.is_empty();
            children.push((child, estimated_width(child, script || past_base)));
        } else {
            inline += estimated_width(child, script);
        }
    }
    let mut widths = children.iter().map(|&(_, width)| width);
    let laid_out = match name {
        "msubsup" => {
            let base = widths.next().unwrap_or(0.0);
            base + widths.fold(0.0, f64::max)
        }
        "mmultiscripts" => {
            // The base, then (subscript, superscript) columns, past an
            // `<mprescripts/>` before the base.
            let mut total = widths.next().unwrap_or(0.0);
            let mut subscript = None;
            for &(child, width) in children.iter().skip(1) {
                if child.tag_name().name() == "mprescripts" {
                    total += subscript.take().unwrap_or(0.0);
                } else if let Some(lower) = subscript.take() {
                    total += f64::max(lower, width);
                } else {
                    subscript = Some(width);
                }
            }
            total + subscript.unwrap_or(0.0)
        }
        "munder" | "mover" | "munderover" => widths.fold(0.0, f64::max),
        _ => widths.sum(),
    };
    inline + laid_out
}

/// The characters [`LabelSource::estimated_metrics`] counts in a text `node`
/// at `scale`, unscaled: each Greek letter or mathematical alphanumeric
/// symbol of a scaled-down label counts [`SCALED_GREEK_WIDTH`].
fn text_characters(node: Node<'_, '_>, scale: f64) -> f64 {
    node.text()
        .unwrap_or("")
        .chars()
        .map(|character| {
            let greek = matches!(character, '\u{370}'..='\u{3ff}' | '\u{1d400}'..='\u{1d7ff}');
            if greek && scale < 1.0 {
                SCALED_GREEK_WIDTH
            } else {
                1.0
            }
        })
        .sum()
}

/// The horizontal space in points an element adds at `scale` in
/// [`LabelSource::estimated_metrics`]: an `mspace` width, an operator's
/// spacing, or [`SCALED_SCRIPT_SPACE`] per script element of a scaled-down
/// label. Zero for other elements and invalid lengths.
fn element_space(element: Node<'_, '_>, scale: f64) -> f64 {
    let space = match element.tag_name().name() {
        "mspace" => element
            .attribute("width")
            .and_then(|width| mathml_length(width, scale))
            .unwrap_or(4.5 * scale),
        "mo" => operator_spacing(element, scale),
        "msub" | "msup" | "msubsup" | "mmultiscripts" if scale < 1.0 => SCALED_SCRIPT_SPACE,
        _ => 0.0,
    };
    if space.is_finite() && space > 0.0 {
        space
    } else {
        0.0
    }
}

/// The font scale of a MathML node relative to the 9pt label size: the product
/// of the `mathsize` percentages or `em` factors on it and its ancestors.
/// Named sizes and other units keep the inherited size.
fn mathsize_scale(node: Node<'_, '_>) -> f64 {
    node.ancestors()
        .filter_map(|ancestor| ancestor.attribute("mathsize"))
        .filter_map(|size| {
            let size = size.trim();
            let factor = match size.strip_suffix('%') {
                Some(percent) => percent.trim().parse::<f64>().ok()? / 100.0,
                None => size.strip_suffix("em")?.trim().parse::<f64>().ok()?,
            };
            (factor.is_finite() && factor > 0.0).then_some(factor)
        })
        .product()
}

/// A MathML length in points for text at `scale` times the 9pt label size:
/// `em`, `ex`, `px` or `pt`, or a unitless zero. `None` for anything else.
fn mathml_length(length: &str, scale: f64) -> Option<f64> {
    let length = length.trim();
    let (number, unit) = if let Some(number) = length.strip_suffix("em") {
        (number, 9.0 * scale)
    } else if let Some(number) = length.strip_suffix("ex") {
        (number, 4.5 * scale)
    } else if let Some(number) = length
        .strip_suffix("px")
        .or_else(|| length.strip_suffix("pt"))
    {
        (number, 1.0)
    } else {
        let zero = length.parse::<f64>().ok()? == 0.0;
        return zero.then_some(0.0);
    };
    Some(number.trim().parse::<f64>().ok()? * unit)
}

/// The points [`LabelSource::estimated_metrics`] adds per script element of
/// a label scaled below the 9pt text size: Firefox, which keeps its scripts at
/// the text size, adds about 0.7 to 1.3 pixels of script space and base italic
/// correction at any size.
const SCALED_SCRIPT_SPACE: f64 = 1.0;

/// The height, in points at the 9pt text size before scaling, that
/// [`LabelSource::estimated_metrics`] adds per stacked script level of a label
/// scaled below that size, in place of 2. Firefox keeps such scripts at the
/// text size, and every engine draws a script's descender or ascender past
/// the 2-point allowance.
const SCALED_SCRIPT_LEVEL: f64 = 5.6;

/// How many script levels stack vertically in `node`: a script element
/// (`msub`, `msup`, `msubsup`, `mmultiscripts`, `munder`, `mover` or
/// `munderover`) stacks one level past its base's levels and its deepest
/// script's, since engines position a script past its base's own scripts.
/// Other elements stack their deepest child's levels.
fn stacked_scripts(node: Node<'_, '_>) -> usize {
    let mut children = node
        .children()
        .filter(Node::is_element)
        .map(stacked_scripts);
    match node.tag_name().name() {
        "msub" | "msup" | "msubsup" | "mmultiscripts" | "munder" | "mover" | "munderover" => {
            let base = children.next().unwrap_or(0);
            base + 1 + children.max().unwrap_or(0)
        }
        _ => children.max().unwrap_or(0),
    }
}

/// The characters [`LabelSource::estimated_metrics`] counts per Greek letter
/// (U+0370 to U+03FF) or mathematical alphanumeric symbol (U+1D400 to U+1D7FF)
/// of a label scaled below the 9pt text size. Firefox rounds such small glyph
/// advances up to whole pixels and adds a sole italic letter's italic
/// correction: a 60% italic `𝜇` sets 4.18pt wide against a Latin letter's 3pt.
const SCALED_GREEK_WIDTH: f64 = 1.3;

/// The space MathML's operator dictionary puts around an `<mo>` at `scale`:
/// about 0.44em around binary operators and relations, a thin space after
/// punctuation, and nothing elsewhere. An explicit `lspace` or `rspace` wins.
fn operator_spacing(operator: Node<'_, '_>, scale: f64) -> f64 {
    let text: String = operator
        .descendants()
        .filter(Node::is_text)
        .filter_map(|node| node.text())
        .collect();
    let [left, right] = match text.trim() {
        "+" | "\u{2212}" | "-" | "=" => [2.0, 2.0],
        ":" | "," => [0.0, 1.5],
        _ => [0.0, 0.0],
    };
    let side = |attribute, default: f64| {
        operator
            .attribute(attribute)
            .and_then(|length| mathml_length(length, scale))
            .unwrap_or(default * scale)
    };
    side("lspace", left) + side("rspace", right)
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

    /// Where a half-edge label leader from `anchor` toward the box center
    /// meets the box padded by
    /// [`LEADER_BOX_PAD`](crate::label_placement::LEADER_BOX_PAD), as draw.typ
    /// computes it and the label search scores it. `None` when `anchor` lies
    /// inside that padded box or too close to it to leave a visible line.
    pub(super) fn leader_end(&self, anchor: [f64; 2]) -> Option<[f64; 2]> {
        native::leader_end([self.left, self.right, self.bottom, self.top], anchor)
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

fn from_native_candidate(c: NativeCandidate) -> Candidate {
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
        anchor: None,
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
    /// The point on its half where a half-edge label's leader starts.
    pub anchor: Option<[f64; 2]>,
}

/// One label's candidates, with its momentum arrow carriers per side.
pub(super) struct Placement {
    pub edge: usize,
    pub page: usize,
    pub candidates: Vec<Candidate>,
    pub href: String,
    pub arrow_carriers: Option<Vec<BezPath>>,
    /// The labelled half of a half-edge label, which never pins layout.
    pub half_edge: Option<Flow>,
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
        if (at - preferred).abs() > ACCURACY {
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
        if (at - preferred).abs() > ACCURACY {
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
        native::candidates_for_tiers(
            NativeCandidateInput {
                frames: &frames,
                positions: &positions,
                corners,
                total,
                preferred,
                accuracy: ACCURACY,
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
                along: 0.0,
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
            native::candidates_for_tiers(
                NativeCandidateInput {
                    frames: &tier_frames,
                    positions: &tier_positions,
                    corners,
                    total,
                    preferred,
                    accuracy: ACCURACY,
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
                    along: 0.0,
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

/// Preferred arc fraction of a half-edge label from its vertex, as in draw.typ:
/// a source half starts at its vertex, a sink half ends at it.
pub(super) const HALF_EDGE_POSITION: f64 = 0.25;
/// Clearance of a half-edge label box past its painted band. Less the
/// [`LEADER_BOX_PAD`](crate::label_placement::LEADER_BOX_PAD), it leaves the
/// leader of a straight horizontal or vertical half 2.43pt long, reaching well
/// past its dot and halo (1.375pt).
pub(super) const HALF_EDGE_GAP: f64 = 0.20;
/// Collision padding of a half-edge label box, in place of the search's
/// [`LABEL_PADDING`], so that small labels can stay beside their vertex.
pub(super) const HALF_EDGE_PADDING: f64 = 0.08;
/// Extra clearances `(extra_gap, bias)` a crowded half-edge label may step out
/// to, as draw.typ's `_half-edge-label-gap-tiers`: about a half, one and one
/// and a half 5.4pt label heights (3, 6 and 9.5pt at the 13.5pt unit), so a
/// step clears a colliding neighbour or curve while its leader ties it back.
/// A costlier step of nearly three heights (15.5pt) lets a label of a
/// crowded vertex, such as a full `h₁₀ : ν₁₁, b₁₁`, leave the pocket between
/// short halves for open space. Two last steps (21.6 and 28.4pt) let a label
/// whose scripts stack, such as `show_dimensions`' 16pt `bis₄` with `a_{h4}`,
/// step past a neighbour as tall, or past a momentum label, while the search
/// keeps its leader off other labels.
const HALF_EDGE_TIERS: &[(f64, f64)] = &[
    (0.22, 0.10),
    (0.45, 0.25),
    (0.70, 0.50),
    (1.15, 0.80),
    (1.60, 1.00),
    (2.10, 1.30),
];
/// Clearances `(extra_gap, bias)` at which a half-edge label may also trail
/// away from its vertex, as draw.typ's `_half-edge-label-along-tiers`: its box
/// then begins at its point on the half instead of straddling it, beside the
/// carrier and one or three label heights out. A wide label on a short half,
/// such as `show_dimensions`' `(bis₄)_{a_{h0}}`, otherwise reaches over its
/// vertex, where the leader of a neighbour must cross it.
const HALF_EDGE_ALONG_TIERS: &[(f64, f64)] = &[(0.0, 0.20), (0.45, 0.35), (1.15, 0.90)];
/// The arc fractions of a source half a half-edge label slides in: from near
/// its vertex, keeping leader anchors off the vertex, through most of the half,
/// so that the labels around a crowded vertex can stagger along their halves.
/// A sink half uses the mirrored window.
const HALF_EDGE_WINDOW: [f64; 2] = [0.14, 0.85];
/// Steps between the evenly spaced half-edge label positions of the window.
const HALF_EDGE_STEPS: u32 = 16;
/// The window steps that also step out by [`HALF_EDGE_TIERS`].
const HALF_EDGE_TIER_STEPS: [u32; 5] = [0, 4, 8, 12, 16];

/// The arc fractions a `flow` half-edge label at `fraction` slides in, as
/// draw.typ's `label-range`: [`HALF_EDGE_WINDOW`] from near the vertex, at most
/// `reach` of the half from its vertex, widened to include an explicit
/// `fraction` outside it.
pub(super) fn half_edge_window(flow: Flow, fraction: f64, reach: f64) -> [f64; 2] {
    let [near, far] = [HALF_EDGE_WINDOW[0], HALF_EDGE_WINDOW[1].min(reach)];
    let [low, high] = match flow {
        Flow::Source => [near, far],
        Flow::Sink => [1.0 - far, 1.0 - near],
    };
    [low.min(fraction), high.max(fraction)]
}

/// A half-edge label near its vertex: preferably at `fraction` of the half's arc
/// length, else at one of [`HALF_EDGE_STEPS`] even steps through the arc
/// fractions `window` (see [`half_edge_window`]), on both sides in turn at each
/// position, preferred side first. The box clears the carrier by `gap`; at the
/// [`HALF_EDGE_TIER_STEPS`] it may also step out by [`HALF_EDGE_TIERS`] at a
/// cost and, by [`HALF_EDGE_ALONG_TIERS`], trail away from the vertex that
/// `flow` places at the start or end of `path`, as draw.typ does.
/// Each candidate's [`Candidate::anchor`] is its point on the half.
pub(super) fn half_edge_candidates(
    path: &BezPath,
    flow: Flow,
    metrics: LabelMetrics,
    fraction: f64,
    window: [f64; 2],
    preferred_side: f64,
    gap: f64,
) -> Result<Vec<Candidate>, String> {
    let total = curves::length(path);
    let low = (window[0] * total).clamp(0.0, total);
    let high = (window[1] * total).clamp(low, total);
    let preferred = (total * fraction).clamp(low, high);
    let step = |index: u32| low + (high - low) * f64::from(index) / f64::from(HALF_EDGE_STEPS);
    let mut positions = vec![preferred];
    let mut steps = Vec::new();
    for index in 0..=HALF_EDGE_STEPS {
        let at = step(index);
        if !steps.contains(&at) {
            steps.push(at);
            if (at - preferred).abs() > ACCURACY {
                positions.push(at);
            }
        }
    }
    let frames: Vec<([f64; 2], [f64; 2])> = curves::frames(path, positions.clone())?
        .into_iter()
        .map(|frame| (frame.point, frame.tangent))
        .collect();
    // The preferred position, then the tier steps, reusing their frames.
    let mut sparse = vec![0];
    for index in HALF_EDGE_TIER_STEPS {
        let at = step(index);
        if let Some(found) = positions.iter().skip(1).position(|&known| known == at) {
            if !sparse.contains(&(found + 1)) {
                sparse.push(found + 1);
            }
        }
    }
    let tier_positions: Vec<f64> = sparse.iter().map(|&index| positions[index]).collect();
    let tier_frames: Vec<([f64; 2], [f64; 2])> =
        sparse.iter().map(|&index| frames[index]).collect();
    let carrier = wire_native(path);
    let empty_paths: Vec<Vec<NativeCubic>> = vec![Vec::new(); positions.len()];
    let base = NativeCandidateInput {
        frames: &frames,
        positions: &positions,
        corners: content_corners(metrics, Anchor::Center),
        total,
        preferred,
        accuracy: ACCURACY,
        side: preferred_side,
        preferred_side,
        path_index: 0,
        path_shift: 0.0,
        gap,
        avoid_arrow_edges: false,
        clear_box: true,
        fixed: false,
        endpoint_direction: None,
        carrier: Some(&carrier),
        arrow_paths: Some(&empty_paths),
        along: 0.0,
    };
    let tiers = NativeCandidateInput {
        frames: &tier_frames,
        positions: &tier_positions,
        arrow_paths: Some(&empty_paths[..sparse.len()]),
        ..base
    };
    let along = NativeCandidateInput {
        along: match flow {
            Flow::Source => 1.0,
            Flow::Sink => -1.0,
        },
        ..tiers
    };
    // At the carrier gap, then at each stepped-out tier and each trailing
    // one, both sides alternate at every position, the preferred side first,
    // in draw.typ's interleaved order; as there, the path index is that of
    // the side.
    let mut candidates = Vec::new();
    for (input, tiers) in [
        (base, &[(0.0, 0.0)][..]),
        (tiers, HALF_EDGE_TIERS),
        (along, HALF_EDGE_ALONG_TIERS),
    ] {
        // Each tier's batch holds one candidate per input frame.
        let [preferred, other] = [preferred_side, -preferred_side].map(|side| {
            native::candidates_for_tiers(
                NativeCandidateInput {
                    side,
                    path_index: usize::from(side != preferred_side),
                    ..input
                },
                tiers,
            )
        });
        for (preferred, other) in preferred?.into_iter().zip(other?) {
            candidates.extend(
                preferred
                    .into_iter()
                    .zip(other)
                    .flat_map(|(preferred, other)| [preferred, other])
                    .map(|candidate| Candidate {
                        anchor: Some(candidate.anchor),
                        ..from_native_candidate(candidate)
                    }),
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

        let mut base = native::candidates_for_tiers(
            NativeCandidateInput {
                frames: &frames,
                positions: &positions,
                corners,
                total,
                preferred,
                accuracy: ACCURACY,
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
                along: 0.0,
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
        let tier_batches = native::candidates_for_tiers(
            NativeCandidateInput {
                frames: &tier_frames,
                positions: &tier_positions,
                corners,
                total,
                preferred,
                accuracy: ACCURACY,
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
                along: 0.0,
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
    let frames = [(at, [1.0, 0.0])];
    let positions = [0.0];
    let batch = native::candidates_for_tiers(
        NativeCandidateInput {
            frames: &frames,
            positions: &positions,
            corners: content_corners(metrics, anchor),
            total: 0.0,
            preferred: 0.0,
            accuracy: ACCURACY,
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
            along: 0.0,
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

/// Extra collision padding of a searched label box, draw.typ's
/// `_label-collision-padding.extra`; half-edge labels use [`HALF_EDGE_PADDING`].
const LABEL_PADDING: f64 = 0.6;
/// [`LABEL_PADDING`] of the other labels in a drawing with half-edge labels,
/// draw.typ's `_label-collision-padding.half-edges`. The full padding would
/// keep a particle label far from every small half-edge label on its edge, off
/// its own curve.
const LABEL_PADDING_BESIDE_HALF_EDGES: f64 = 0.15;

/// `_relax-label-placements`: one annealing search over all labels via typed
/// in-process placement structures (zero CBOR overhead, bit-identical math).
pub(super) fn search(
    placements: &[Placement],
    obstacles: &[Bounds],
    strokes: &[Stroke],
    fixed_arrows: &[Bounds],
) -> Result<Searched, String> {
    let stroke_refs: Vec<(f64, &BezPath)> = strokes.iter().map(|s| (s.radius, &s.path)).collect();
    let native_lines = native::flatten_bezpath_strokes(&stroke_refs, 0.005);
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
            label_padding: placement.half_edge.map(|_| HALF_EDGE_PADDING),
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
                    anchor: c.anchor,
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
    let choices = native::search(
        &native_placements,
        &obs_arr,
        &native_lines,
        &fixed_arr,
        &NativeSearchParams {
            label_padding: if placements
                .iter()
                .any(|placement| placement.half_edge.is_some())
            {
                LABEL_PADDING_BESIDE_HALF_EDGES
            } else {
                LABEL_PADDING
            },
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

    use ciborium::Value;
    use serde_json::json;

    use crate::{graph_api, label_placement};

    /// Firefox 151 boxes, in points, of Spenso's 60% half-edge labels in the
    /// alphabet, graph, raw and `show_dimensions` index styles, measured in the
    /// native preview SVGs: Firefox keeps their scripts at the text size, so the
    /// estimate must cover each box for its horizontal leaders to stay clear.
    #[test]
    fn scaled_spenso_label_estimates_cover_firefox_boxes() {
        let colon = r#"<mo lspace="0.06em" rspace="0.14em">:</mo>"#;
        let comma = r#"<mo separator="true" lspace="0" rspace="0.14em">,</mo>"#;
        let id = |n: u32| format!("<msub><mi>h</mi><mn>{n}</mn></msub>");
        let index = |base: &str, script: &str| format!("<mrow><msub>{base}{script}</msub></mrow>");
        let normal = |text: &str| format!(r#"<mi mathvariant="normal">{text}</mi>"#);
        let raw = "<mrow><mrow><mn>0</mn></mrow><mi>.</mi><mrow><mn>1</mn></mrow></mrow>";
        let mink = |half: &str| {
            format!(
                "<mrow><mmultiscripts><msub><mi>mink</mi><mrow><mn>4</mn></mrow></msub>\
                 <none></none>{}</mmultiscripts></mrow>",
                index(&normal("𝜇"), &normal(half)),
            )
        };
        let measured = [
            (7.20, id(0)),
            (
                19.64,
                format!(
                    "{}{colon}<mrow>{}</mrow>{comma}<mrow><mi>a</mi></mrow>",
                    id(1),
                    normal("𝜇")
                ),
            ),
            (
                25.51,
                format!(
                    "{}{colon}{}{comma}{}",
                    id(2),
                    index(&normal("𝜈"), "<mi>1</mi>"),
                    index("<mi>b</mi>", "<mi>1</mi>"),
                ),
            ),
            (
                17.35,
                format!("{}{colon}{}", id(4), index(&normal("𝜎"), "<mi>3</mi>")),
            ),
            (
                34.55,
                format!(
                    "{}{colon}{}{comma}{}",
                    id(11),
                    index(&normal("𝜌"), "<mi>12</mi>"),
                    index("<mi>c</mi>", "<mi>12</mi>"),
                ),
            ),
            (
                34.65,
                format!(
                    "{}{colon}{}{comma}{}",
                    id(2),
                    index(&normal("𝜇"), &normal("h2")),
                    index("<mi>a</mi>", &normal("h2")),
                ),
            ),
            (
                37.24,
                format!(
                    "{}{colon}{}{comma}{}",
                    id(0),
                    index("<mi>h</mi>", raw),
                    index("<mi>h</mi>", raw),
                ),
            ),
            (39.30, format!("{}{colon}{}", id(6), mink("h6"))),
            (
                68.36,
                format!(
                    "{}{colon}{}{comma}<mrow><mmultiscripts><msub><mi>coad</mi><mrow><mn>8</mn>\
                     </mrow></msub><none></none>{}</mmultiscripts></mrow>",
                    id(2),
                    mink("h2"),
                    index("<mi>a</mi>", &normal("h2")),
                ),
            ),
        ];
        for (firefox, mathml) in measured {
            let label = LabelSource {
                mathml: format!(r#"<mstyle mathsize="60%"><mrow>{mathml}</mrow></mstyle>"#),
                typst: None,
            };
            let estimate = label.estimated_metrics().unwrap().width;
            assert!(
                estimate >= firefox,
                "{mathml}: estimated {estimate:.2}pt, Firefox {firefox:.2}pt"
            );
        }
    }

    /// The deepest ink of 60% Spenso half-edge labels, centered in their
    /// estimated box as in a native SVG, measured above or below a 7.2pt box
    /// in Chromium 149, Firefox 151 or WebKit 26.5, whichever reaches
    /// farthest. A leader stops 1.08pt from the estimated box, and its round
    /// 0.55pt cap 0.8pt from it, so the estimate keeps at least 0.1pt of every
    /// script's ink.
    #[test]
    fn scaled_spenso_label_estimates_hold_their_script_ink() {
        let id = |n: u32| format!("<msub><mi>h</mi><mn>{n}</mn></msub>");
        let colon = r#"<mo lspace="0.06em" rspace="0.14em">:</mo>"#;
        let comma = r#"<mo separator="true" lspace="0" rspace="0.14em">,</mo>"#;
        let index = |base: &str, script: &str| format!("<mrow><msub>{base}{script}</msub></mrow>");
        let normal = |text: &str| format!(r#"<mi mathvariant="normal">{text}</mi>"#);
        // An index of a tensor with its dimension, as `show_dimensions` prints
        // it: `bis₄` with a subscript and `cof₃` with a superscript index.
        let dimensioned = |base: &str, dimension: u32, sub: &str, sup: &str| {
            format!(
                "<mrow><mmultiscripts><msub><mi>{base}</mi><mrow><mn>{dimension}</mn></mrow>\
                 </msub>{sub}{sup}</mmultiscripts></mrow>"
            )
        };
        let measured = [
            // Firefox, at the bottom.
            (0.10, id(0)),
            // Chromium, at the bottom: the descender of `j` past its subscript.
            (
                0.88,
                format!(
                    "{}{colon}{}{comma}{}",
                    id(2),
                    index("<mi>b</mi>", "<mi>1</mi>"),
                    index("<mi>j</mi>", "<mi>1</mi>"),
                ),
            ),
            // Firefox, at the bottom.
            (
                0.48,
                format!("{}{colon}{}", id(6), index(&normal("𝜇"), &normal("h6"))),
            ),
            // Firefox, at the top.
            (
                4.13,
                format!(
                    "{}{colon}{}{comma}{}",
                    id(4),
                    dimensioned("bis", 4, &index("<mi>a</mi>", &normal("h4")), "<none/>"),
                    dimensioned("cof", 3, "<none/>", &index("<mi>i</mi>", &normal("h4"))),
                ),
            ),
            // Firefox, at the bottom.
            (
                2.16,
                format!(
                    "{}{colon}{}",
                    id(6),
                    dimensioned("mink", 4, "<none/>", &index(&normal("𝜇"), &normal("h6"))),
                ),
            ),
        ];
        for (overrun, mathml) in measured {
            let label = LabelSource {
                mathml: format!(r#"<mstyle mathsize="60%"><mrow>{mathml}</mrow></mstyle>"#),
                typst: None,
            };
            let height = label.estimated_metrics().unwrap().height;
            let reach = 3.6 + overrun;
            assert!(
                height / 2.0 >= reach + 0.1,
                "{mathml}: estimated {height:.2}pt high, ink {reach:.2}pt from its center"
            );
        }
    }

    /// An `mmultiscripts` scripts its children past the base as `msub`,
    /// `msup` and `msubsup` do: at full size they count 3.6 points per
    /// character, while a scaled-down label keeps them at base width for
    /// Firefox's 8pt script minimum.
    #[test]
    fn multiscript_widths_match_their_single_script_forms() {
        let width = |mathml: &str, scale: Option<&str>| {
            let mathml = match scale {
                Some(size) => format!(r#"<mstyle mathsize="{size}">{mathml}</mstyle>"#),
                None => mathml.to_owned(),
            };
            LabelSource {
                mathml,
                typst: None,
            }
            .estimated_metrics()
            .unwrap()
            .width
        };
        let pairs = [
            (
                "<mmultiscripts><mi>T</mi><mi>i</mi><none/></mmultiscripts>",
                "<msub><mi>T</mi><mi>i</mi></msub>",
            ),
            (
                "<mmultiscripts><mi>T</mi><none/><mi>j</mi></mmultiscripts>",
                "<msup><mi>T</mi><mi>j</mi></msup>",
            ),
            (
                "<mmultiscripts><mi>T</mi><mi>i</mi><mi>jk</mi></mmultiscripts>",
                "<msubsup><mi>T</mi><mi>i</mi><mi>jk</mi></msubsup>",
            ),
            (
                "<mmultiscripts><mi>T</mi><mprescripts/><mi>i</mi><none/></mmultiscripts>",
                "<msub><mi>T</mi><mi>i</mi></msub>",
            ),
            (
                "<mmultiscripts><msub><mi>T</mi><mn>4</mn></msub><mi>i</mi><none/></mmultiscripts>",
                "<msub><msub><mi>T</mi><mn>4</mn></msub><mi>i</mi></msub>",
            ),
        ];
        for (multiscript, single) in pairs {
            for scale in [None, Some("60%")] {
                assert_eq!(
                    width(multiscript, scale),
                    width(single, scale),
                    "{multiscript} at {scale:?}"
                );
            }
        }
        let full = width(pairs[0].0, None);
        assert!((full - 10.1).abs() < 1e-9, "{full}");
        // Scaled down, the script is as wide as its base character.
        let scaled = width(pairs[0].0, Some("60%"));
        let row = width("<mi>T</mi><mi>i</mi>", Some("60%"));
        assert!((scaled - row - 1.0).abs() < 1e-9, "{scaled} vs {row}");
    }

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
    fn a_sole_mstyle_mathsize_moves_onto_the_outer_math_once() {
        let math = |mathml: &str| {
            let metrics = LabelMetrics {
                width: 12.0,
                height: 9.0,
                baseline: 7.0,
            };
            let body = LabelSource {
                mathml: mathml.into(),
                typst: None,
            }
            .typeset_mathml(metrics)
            .unwrap()
            .body;
            let start = body.find("<math").unwrap();
            let end = body.rfind("</math>").unwrap() + "</math>".len();
            Document::parse(&body[start..end]).unwrap();
            body[start..end].to_owned()
        };
        const OPEN: &str = r#"<math xmlns="http://www.w3.org/1998/Math/MathML""#;
        // Firefox scales a `<math>` box only by its own size: the half-edge
        // wrapper moves there, and is dropped once it has no attributes left.
        assert_eq!(
            math(r#"<mstyle mathsize="60%"><msub><mi>h</mi><mn>3</mn></msub></mstyle>"#),
            format!(r#"{OPEN} mathsize="60%"><msub><mi>h</mi><mn>3</mn></msub></math>"#)
        );
        assert_eq!(
            math(" <mstyle  mathsize = '60%' >\n<mi>&lt;</mi></mstyle >\t"),
            format!("{OPEN} mathsize=\"60%\"> \n<mi>&lt;</mi>\t</math>")
        );
        assert_eq!(
            math(r#"<mstyle mathsize="60%"/>"#),
            format!(r#"{OPEN} mathsize="60%"></math>"#)
        );
        assert_eq!(
            math(r#"<mstyle mathsize="60%"></mstyle>"#),
            format!(r#"{OPEN} mathsize="60%"></math>"#)
        );
        // Other attributes stay on the wrapper, in either order.
        assert_eq!(
            math(r#"<mstyle mathsize="60%" mathvariant="normal"><mi>h</mi></mstyle>"#),
            format!(
                r#"{OPEN} mathsize="60%"><mstyle mathvariant="normal"><mi>h</mi></mstyle></math>"#
            )
        );
        assert_eq!(
            math(r#"<mstyle mathcolor="a>b" mathsize="60%"/>"#),
            format!(r#"{OPEN} mathsize="60%"><mstyle mathcolor="a>b"/></math>"#)
        );
        assert_eq!(
            math(r#"<mstyle mathsize="a&quot;&lt;&amp;b"><mi>h</mi></mstyle>"#),
            format!(r#"{OPEN} mathsize="a&quot;&lt;&amp;b"><mi>h</mi></math>"#)
        );
        // A namespace declaration keeps the wrapper, which may scope prefixes.
        let declared = r#"<mstyle xmlns:m="http://www.w3.org/1998/Math/MathML" mathsize="60%"><m:mi>h</m:mi></mstyle>"#;
        assert_eq!(
            math(declared),
            format!(
                r#"{OPEN} mathsize="60%"><mstyle xmlns:m="http://www.w3.org/1998/Math/MathML"><m:mi>h</m:mi></mstyle></math>"#
            )
        );
        // Siblings, surrounding text, and other wrappers stay as written. So do
        // wrappers that `view.js`, parsing HTML, would not rewrite alike: a
        // prefixed `<m:mstyle>`, which HTML names by its qualified name; a
        // processing instruction or comment beside it, which HTML reads as a
        // comment ending at the first `>` (leaving `b?>` as text); and a
        // `style` whose font size wins over the wrapper's `mathsize` but would
        // compound with one on `<math>`.
        for fragment in [
            r#"<mi>a</mi><mstyle mathsize="60%"><mi>b</mi></mstyle>"#,
            r#"<mstyle mathsize="60%"><mi>b</mi></mstyle><mi>a</mi>"#,
            r#"x<mstyle mathsize="60%"><mi>b</mi></mstyle>"#,
            "\u{feff}<mstyle mathsize=\"60%\"><mi>b</mi></mstyle>",
            r#"<mrow mathsize="60%"><mi>b</mi></mrow>"#,
            r#"<mstyle mathvariant="normal"><mstyle mathsize="60%"/></mstyle>"#,
            r#"<mstyle style="font-size:0.6em"><mi>b</mi></mstyle>"#,
            r#"<mstyle style="font-size:80%" mathsize="60%"><mi>x</mi></mstyle>"#,
            r#"<m:mstyle xmlns:m="http://www.w3.org/1998/Math/MathML" mathsize="60%"><m:mi>h</m:mi></m:mstyle>"#,
            r#"<?pi a>b?><mstyle mathsize="60%"><mi>b</mi></mstyle>"#,
            r#"<mstyle mathsize="60%"><mi>b</mi></mstyle><?pi?>"#,
            r#"<!-- c --><mstyle mathsize="60%"><mi>b</mi></mstyle>"#,
            "",
        ] {
            assert_eq!(math(fragment), format!("{OPEN}>{fragment}</math>"));
        }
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

    /// Native half-edge candidates take the order of draw.typ's packed
    /// batches, `[preferred, other, preferred tiers, other tiers, preferred
    /// along, other along]` with their sides interleaved: both sides alternate
    /// at each position, at the carrier gap, then at each stepped-out tier and
    /// at each tier trailing away from the vertex.
    #[test]
    fn half_edge_candidates_follow_the_typst_order() {
        let metrics = LabelMetrics {
            width: 10.0,
            height: 8.0,
            baseline: 6.0,
        };
        let mut path = BezPath::new();
        path.move_to((0.0, 0.0));
        path.curve_to((1.0, 0.5), (2.0, 0.5), (3.0, 0.0));
        let window = half_edge_window(Flow::Source, HALF_EDGE_POSITION, 1.0);
        let gap = 0.3;
        // draw.typ's label range: the preferred position, then the even steps
        // and, for the tiers, the tier steps away from it.
        let total = curves::length(&path);
        let low = (window[0] * total).clamp(0.0, total);
        let high = (window[1] * total).clamp(low, total);
        let preferred = (total * HALF_EDGE_POSITION).clamp(low, high);
        let positions = |steps: &[u32]| {
            let mut positions = vec![preferred];
            let mut seen = Vec::new();
            for &index in steps {
                let at = low + (high - low) * f64::from(index) / f64::from(HALF_EDGE_STEPS);
                if !seen.contains(&at) {
                    seen.push(at);
                    if (at - preferred).abs() > ACCURACY {
                        positions.push(at);
                    }
                }
            }
            positions
        };
        let steps: Vec<u32> = (0..=HALF_EDGE_STEPS).collect();
        let carrier: Vec<_> = wire_native(&path)
            .into_iter()
            .map(|(start, control_start, control_end, end)| {
                json!({
                    "start": start, "control-start": control_start,
                    "control-end": control_end, "end": end,
                })
            })
            .collect();
        for preferred_side in [1.0, -1.0] {
            let batch = |side: f64, steps: &[u32], tiers: &[(f64, f64)], along: f64| {
                let positions = positions(steps);
                let frames: Vec<_> = curves::frames(&path, positions.clone())
                    .unwrap()
                    .into_iter()
                    .map(|frame| json!({"point": frame.point, "tangent": frame.tangent}))
                    .collect();
                let path_index = usize::from(side != preferred_side);
                let spec = json!({
                    "frames": frames,
                    "positions": positions,
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]],
                    "origin": [0.0, 0.0, 0.0],
                    "corners": content_corners(metrics, Anchor::Center),
                    "total": total, "preferred": preferred, "accuracy": ACCURACY,
                    "side": side, "preferred-side": preferred_side,
                    "path-index": path_index, "path-shift": 0.0, "gap": gap,
                    "tiers": tiers
                        .iter()
                        .map(|&(extra, bias)| json!({"extra": extra, "bias": bias}))
                        .collect::<Vec<_>>(),
                    "avoid-arrow-edges": false, "clear-box": true, "fixed": false,
                    "along": along,
                    "attachment": {
                        "carrier": carrier,
                        "paths": vec![json!([]); positions.len()],
                    },
                });
                let candidates =
                    label_placement::candidates_bytes(&graph_api::encode_cbor(&spec).unwrap())
                        .unwrap();
                // As draw.typ: a tier batch repeats its positions once per tier.
                let repeated = (0..tiers.len().max(1))
                    .flat_map(|_| positions.iter().map(|&at| Value::Float(at)))
                    .collect();
                Value::Map(vec![
                    ("candidates".into(), Value::Bytes(candidates)),
                    ("positions".into(), Value::Array(repeated)),
                    ("side".into(), Value::Float(side)),
                    ("path-index".into(), Value::Integer(path_index.into())),
                ])
            };
            let packed = Value::Map(vec![
                (
                    "batches".into(),
                    Value::Array(vec![
                        batch(preferred_side, &steps, &[], 0.0),
                        batch(-preferred_side, &steps, &[], 0.0),
                        batch(preferred_side, &HALF_EDGE_TIER_STEPS, HALF_EDGE_TIERS, 0.0),
                        batch(-preferred_side, &HALF_EDGE_TIER_STEPS, HALF_EDGE_TIERS, 0.0),
                        batch(
                            preferred_side,
                            &HALF_EDGE_TIER_STEPS,
                            HALF_EDGE_ALONG_TIERS,
                            1.0,
                        ),
                        batch(
                            -preferred_side,
                            &HALF_EDGE_TIER_STEPS,
                            HALF_EDGE_ALONG_TIERS,
                            1.0,
                        ),
                    ]),
                ),
                ("interleave".into(), Value::Bool(true)),
            ]);
            let typst = native::searched_candidates(packed).unwrap();
            let native = half_edge_candidates(
                &path,
                Flow::Source,
                metrics,
                HALF_EDGE_POSITION,
                window,
                preferred_side,
                gap,
            )
            .unwrap();
            assert_eq!(typst.len(), native.len());
            for (index, (typst, native)) in typst.iter().zip(&native).enumerate() {
                let Bounds {
                    left,
                    right,
                    bottom,
                    top,
                } = native.bounds;
                let case = format!("side {preferred_side}, candidate {index}");
                assert_eq!(typst.bounds, [left, right, bottom, top], "{case}");
                assert_eq!(typst.cost.to_bits(), native.cost.to_bits(), "{case}");
                assert_eq!(typst.anchor, native.anchor, "{case}");
            }
            // The sides alternate from the first candidate on.
            assert_ne!(native[0].path_index, native[1].path_index);
        }
    }
}
