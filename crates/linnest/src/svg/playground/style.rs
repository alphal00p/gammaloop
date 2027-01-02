//! DOT attributes to native drawing styles, and the light/dark stylesheet.
//!
//! The supported vocabulary is deliberately small and Graphviz-shaped:
//!
//! - edges: `label`, `color`, `penwidth`, `style` (`solid`, `dashed`, `dotted`,
//!   `bold`, `wave`, `coil`, `zigzag`), `particle`, `arrowhead`, `dir`;
//! - nodes: `label`, `shape` (`circle`, `box`, `point`, `none`), `color`,
//!   `fillcolor`, `penwidth`.
use std::collections::BTreeMap;
use std::fmt::Write as _;

use crate::svg::labels::LabelSource;
use crate::svg::output::xml_escape;
use crate::svg::{Dash, Details, EdgeDrawing, NodeDrawing, Pattern, Stroke, NODE_RADIUS};
use crate::{TypstDotEdge, TypstDotNode};

/// Class of every playground SVG, live or exported; it scopes [`stylesheet`].
pub(super) const SVG_CLASS: &str = "linnet-playground-svg";

const INK: &str = "#3d2645";
const SURFACE: &str = "#ffffff";
/// Label inks on an author's literal hex fill, which no theme recolors. Black and
/// white leave every opaque fill a WCAG contrast of at least √21 ≈ 4.58.
const DARK_LABEL_INK: &str = "#000000";
const LIGHT_LABEL_INK: &str = "#ffffff";
/// Fills with less relative luminance than this carry the light ink: there both
/// inks have the same WCAG contrast, `√(1.05 · 0.05) − 0.05`.
const DARK_FILL: f64 = 0.179;

/// `(name, light, dark)`: SVG attributes carry the light paint, and the
/// stylesheet swaps in the dark one. Paints must therefore be unique.
const PALETTE: [(&str, &str, &str); 23] = [
    ("ink", INK, "#f8effa"),
    ("accent", "#6f4d85", "#d8b9e3"),
    ("surface", SURFACE, "#18181b"),
    ("grid", "#e4e4e7", "#3f3f46"),
    ("red", "#dc2626", "#f87171"),
    ("red-soft", "#fee2e2", "#4c1d1d"),
    ("orange", "#ea580c", "#fb923c"),
    ("orange-soft", "#ffedd5", "#4a2410"),
    ("gold", "#b45309", "#fbbf24"),
    ("gold-soft", "#fef3c7", "#443008"),
    ("green", "#15803d", "#4ade80"),
    ("green-soft", "#dcfce7", "#14391f"),
    ("teal", "#0f766e", "#2dd4bf"),
    ("teal-soft", "#ccfbf1", "#0f3b38"),
    ("blue", "#2563eb", "#60a5fa"),
    ("blue-soft", "#dbeafe", "#1c3258"),
    ("purple", "#7c3aed", "#a78bfa"),
    ("purple-soft", "#ede9fe", "#33245c"),
    ("pink", "#db2777", "#f472b6"),
    ("pink-soft", "#fce7f3", "#4a1a33"),
    ("gray", "#6b7280", "#9ca3af"),
    ("gray-soft", "#e5e7eb", "#2f3238"),
    ("accent-soft", "#f1e8f5", "#36263f"),
];

/// Common DOT color names and the palette hue that stands for them.
const COLOR_NAMES: [(&str, &str); 40] = [
    ("black", "ink"),
    ("ink", "ink"),
    ("white", "surface"),
    ("accent", "accent"),
    ("red", "red"),
    ("darkred", "red"),
    ("crimson", "red"),
    ("firebrick", "red"),
    ("orange", "orange"),
    ("darkorange", "orange"),
    ("coral", "orange"),
    ("gold", "gold"),
    ("yellow", "gold"),
    ("lightyellow", "gold"),
    ("goldenrod", "gold"),
    ("brown", "gold"),
    ("green", "green"),
    ("darkgreen", "green"),
    ("forestgreen", "green"),
    ("lightgreen", "green"),
    ("teal", "teal"),
    ("cyan", "teal"),
    ("turquoise", "teal"),
    ("blue", "blue"),
    ("navy", "blue"),
    ("darkblue", "blue"),
    ("royalblue", "blue"),
    ("steelblue", "blue"),
    ("lightblue", "blue"),
    ("skyblue", "blue"),
    ("purple", "purple"),
    ("violet", "purple"),
    ("lavender", "purple"),
    ("pink", "pink"),
    ("magenta", "pink"),
    ("lightpink", "pink"),
    ("gray", "gray"),
    ("grey", "gray"),
    ("lightgray", "gray"),
    ("lightgrey", "gray"),
];

const WAVE: Pattern = Pattern::Wave {
    amplitude: 0.14,
    wavelength: 0.55,
};
const COIL: Pattern = Pattern::Coil {
    amplitude: 0.15,
    wavelength: 0.45,
    longitudinal_scale: 1.4,
};
const ZIGZAG: Pattern = Pattern::Zigzag {
    amplitude: 0.14,
    wavelength: 0.55,
};
/// Round caps lengthen each dash by the stroke width.
const DASHED: Dash = Dash::Dashed(2.6, 3.8);

/// The line kinds a DOT `style` or `particle` attribute can select.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum LineKind {
    Solid,
    Bold,
    Dashed,
    Dotted,
    Wave,
    Coil,
    Zigzag,
}

impl LineKind {
    fn from_style(style: &str) -> Option<Self> {
        style
            .split(',')
            .find_map(|part| match part.trim().to_ascii_lowercase().as_str() {
                "solid" => Some(Self::Solid),
                "bold" => Some(Self::Bold),
                "dashed" => Some(Self::Dashed),
                "dotted" => Some(Self::Dotted),
                "wave" | "wavy" | "sine" => Some(Self::Wave),
                "coil" | "coiled" | "curly" | "spring" => Some(Self::Coil),
                "zigzag" => Some(Self::Zigzag),
                _ => None,
            })
    }

    /// Conventional propagator line and whether it carries a flow arrow.
    fn from_particle(particle: &str) -> Option<(Self, bool)> {
        Some(match particle.trim().to_ascii_lowercase().as_str() {
            "g" | "gluon" => (Self::Coil, false),
            "a" | "gamma" | "photon" => (Self::Wave, false),
            "w" | "z" | "w+" | "w-" => (Self::Zigzag, false),
            "h" | "higgs" | "phi" | "scalar" => (Self::Dashed, false),
            "ghost" | "gh" => (Self::Dotted, true),
            "q" | "quark" | "fermion" | "e" | "e-" | "e+" | "electron" | "lepton" | "u" | "d"
            | "s" | "c" | "b" | "t" => (Self::Solid, true),
            _ => return None,
        })
    }

    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Solid | Self::Bold => "solid",
            Self::Dashed => "dashed",
            Self::Dotted => "dotted",
            Self::Wave => "wave",
            Self::Coil => "coil",
            Self::Zigzag => "zigzag",
        }
    }

    fn pattern(self) -> Option<Pattern> {
        match self {
            Self::Wave => Some(WAVE),
            Self::Coil => Some(COIL),
            Self::Zigzag => Some(ZIGZAG),
            _ => None,
        }
    }

    fn dash(self) -> Dash {
        match self {
            Self::Dashed => DASHED,
            Self::Dotted => Dash::Dotted,
            _ => Dash::Solid,
        }
    }
}

/// One styled node: its drawing plus what the live stage shows about it.
pub(super) struct NodeStyle {
    pub drawing: NodeDrawing,
    pub shape: &'static str,
    pub label: Option<Label>,
}

/// One styled edge: its drawing plus what the live stage shows about it.
pub(super) struct EdgeStyle {
    pub drawing: EdgeDrawing,
    pub kind: LineKind,
    pub label: Option<Label>,
}

/// Displayed text, its sources, and an ink that overrides the theme's.
pub(super) struct Label {
    pub text: String,
    pub source: LabelSource,
    pub ink: Option<&'static str>,
}

impl Label {
    fn new(text: &str) -> Option<Self> {
        let text = text.trim();
        (!text.is_empty()).then(|| Self {
            text: text.to_owned(),
            source: math_label(text),
            ink: None,
        })
    }

    fn is_math(&self) -> bool {
        self.source.mathml.starts_with("<mrow>")
    }
}

fn attribute<'a>(statements: &'a BTreeMap<String, String>, key: &str) -> Option<&'a str> {
    statements
        .get(key)
        .map(|value| value.trim())
        .filter(|value| !value.is_empty())
}

fn positive(statements: &BTreeMap<String, String>, key: &str) -> Option<f64> {
    attribute(statements, key)
        .and_then(|value| value.parse::<f64>().ok())
        .filter(|value| value.is_finite() && *value > 0.0)
}

fn palette(name: &str) -> Option<&'static str> {
    PALETTE
        .iter()
        .find(|(existing, ..)| *existing == name)
        .map(|(_, light, _)| *light)
}

fn is_hex(value: &str) -> bool {
    value.strip_prefix('#').is_some_and(|digits| {
        matches!(digits.len(), 3 | 4 | 6 | 8) && digits.bytes().all(|byte| byte.is_ascii_hexdigit())
    })
}

/// The label ink that stands out from a literal hex `fill`. A mostly transparent
/// fill shows the page instead, so its label keeps the theme's ink.
fn ink_on(fill: &str) -> Option<&'static str> {
    let digits = fill.strip_prefix('#')?;
    let width = if digits.len() < 6 { 1 } else { 2 };
    // `#rgb` abbreviates `#rrggbb`.
    let largest = if width == 1 { 15.0 } else { 255.0 };
    let channel = |index: usize| {
        let value = digits.get(index * width..(index + 1) * width)?;
        Some(f64::from(u8::from_str_radix(value, 16).ok()?) / largest)
    };
    if channel(3).is_some_and(|alpha| alpha < 0.5) {
        return None;
    }
    let mut luminance = 0.0;
    for (index, weight) in [0.2126, 0.7152, 0.0722].into_iter().enumerate() {
        let encoded = channel(index)?;
        luminance += weight
            * if encoded <= 0.04045 {
                encoded / 12.92
            } else {
                ((encoded + 0.055) / 1.055).powf(2.4)
            };
    }
    Some(if luminance < DARK_FILL {
        LIGHT_LABEL_INK
    } else {
        DARK_LABEL_INK
    })
}

/// A themed paint for a DOT color; `soft` picks the hue's fill tint. Unknown
/// names give `None`, so callers keep their default instead of an invalid paint.
fn paint(value: &str, soft: bool) -> Option<String> {
    let value = value.trim().to_ascii_lowercase();
    if is_hex(&value) {
        return Some(value);
    }
    let (_, hue) = COLOR_NAMES.iter().find(|(name, _)| *name == value)?;
    let tint = soft
        .then(|| palette(&format!("{hue}-soft")))
        .flatten()
        .or_else(|| palette(hue))?;
    Some(tint.to_owned())
}

/// Style a node from its DOT attributes, adding its label to `pages`.
pub(super) fn node(record: &TypstDotNode, pages: &mut Vec<LabelSource>) -> NodeStyle {
    let statements = &record.statements;
    let shape = match attribute(statements, "shape")
        .unwrap_or("circle")
        .to_ascii_lowercase()
        .as_str()
    {
        "box" | "rect" | "rectangle" | "square" => "box",
        "point" => "point",
        "none" | "plaintext" | "plain" => "none",
        _ => "circle",
    };
    let name = record.name.as_deref().unwrap_or_default();
    let mut label = if shape == "point" {
        None
    } else {
        Label::new(attribute(statements, "label").unwrap_or(name))
    };
    let stroke_paint = attribute(statements, "color")
        .and_then(|value| paint(value, false))
        .unwrap_or_else(|| INK.to_owned());
    let fill = match shape {
        "none" => "none".to_owned(),
        "point" => stroke_paint.clone(),
        _ => attribute(statements, "fillcolor")
            .and_then(|value| paint(value, true))
            .unwrap_or_else(|| SURFACE.to_owned()),
    };
    // A color name follows the theme; a hex fill is the author's in every theme,
    // even where it equals one of the theme's light paints.
    let literal_fill = matches!(shape, "circle" | "box")
        && attribute(statements, "fillcolor").is_some_and(|value| is_hex(value.trim()));
    if let Some(label) = label.as_mut().filter(|_| literal_fill) {
        label.ink = ink_on(&fill);
    }
    let page = label.as_ref().map(|label| {
        pages.push(label.source.clone());
        pages.len() - 1
    });
    NodeStyle {
        drawing: NodeDrawing {
            radius: if shape == "point" {
                0.085
            } else {
                NODE_RADIUS + 0.16
            },
            label_padding: page.map(|_| if shape == "box" { 0.24 } else { 0.03 }),
            label: page,
            rectangular: matches!(shape, "box" | "none"),
            fill,
            literal_fill,
            stroke: Stroke {
                paint: if shape == "none" {
                    "none".to_owned()
                } else {
                    stroke_paint
                },
                width: positive(statements, "penwidth").map_or(1.1, |width| width.clamp(0.25, 6.0)),
                dash: Dash::Solid,
                round_cap: false,
            },
            details: node_details(record, label.as_ref()),
        },
        shape,
        label,
    }
}

fn node_details(record: &TypstDotNode, label: Option<&Label>) -> Details {
    let mut properties = Vec::new();
    if let Some(name) = &record.name {
        properties.push(vec!["name".to_owned(), name.clone()]);
    }
    if let Some(label) = label.filter(|label| record.name.as_ref() != Some(&label.text)) {
        properties.push(vec!["label".to_owned(), label.text.clone()]);
    }
    let mut details = Details::default();
    if let Some(name) = &record.name {
        details.insert("summary", name.as_str());
    }
    if !properties.is_empty() {
        details.insert("properties", properties);
    }
    details
}

/// Style an edge from its DOT attributes, adding its label to `pages`.
pub(super) fn edge(record: &TypstDotEdge, pages: &mut Vec<LabelSource>) -> EdgeStyle {
    let statements = &record.statements;
    let particle = attribute(statements, "particle");
    let conventional = particle.and_then(LineKind::from_particle);
    let kind = attribute(statements, "style")
        .and_then(LineKind::from_style)
        .or(conventional.map(|(kind, _)| kind))
        .unwrap_or(LineKind::Solid);
    let arrowhead = attribute(statements, "arrowhead").map(|head| head != "none");
    let arrow = arrowhead
        .unwrap_or_else(|| conventional.map_or(kind.pattern().is_none(), |(_, directed)| directed));
    let flow = match record.orientation.as_str() {
        "undirected" => None,
        "reversed" => arrow.then_some(false),
        _ => arrow.then_some(true),
    };
    let label = attribute(statements, "label").and_then(Label::new);
    let page = label.as_ref().map(|label| {
        pages.push(label.source.clone());
        pages.len() - 1
    });
    let base_width = if kind == LineKind::Bold { 1.9 } else { 1.0 };
    EdgeStyle {
        drawing: EdgeDrawing {
            stroke: Stroke {
                paint: attribute(statements, "color")
                    .and_then(|value| paint(value, false))
                    .unwrap_or_else(|| INK.to_owned()),
                width: positive(statements, "penwidth")
                    .map_or(base_width, |width| width.clamp(0.25, 6.0)),
                dash: kind.dash(),
                round_cap: true,
            },
            pattern: kind.pattern(),
            flow,
            momentum: false,
            momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
            split_gap: 0.0,
            label: page,
            source_label: None,
            sink_label: None,
            details: edge_details(record, particle, label.as_ref()),
        },
        kind,
        label,
    }
}

fn edge_details(record: &TypstDotEdge, particle: Option<&str>, label: Option<&Label>) -> Details {
    let mut details = Details::default();
    if let Some(particle) = particle {
        details.insert("particle", particle);
    }
    if let Some(label) = label {
        if label.is_math() {
            details.insert("momentum", label.text.trim_matches('$'));
        } else {
            details.insert("properties", vec![vec!["label", label.text.as_str()]]);
        }
        details.insert("summary", label.text.as_str());
    }
    match (&record.source, &record.sink) {
        (None, Some(_)) => details.insert("external-state", "incoming"),
        (Some(_), None) => details.insert("external-state", "outgoing"),
        _ => {}
    }
    details
}

/// One light/dark stylesheet for the live stage and every exported SVG.
///
/// Attribute selectors recolor the light paints, so viewers without CSS keep a
/// correct light drawing. An author's literal fills are marked to be left alone.
/// Hosts can override each `--linnet-playground-*`.
pub(super) fn stylesheet() -> String {
    let scope = format!(".{SVG_CLASS}");
    let (mut light, mut dark, mut css) = (String::new(), String::new(), String::new());
    for (name, light_paint, dark_paint) in PALETTE {
        let _ = write!(light, "--linnet-playground-{name}:{light_paint};");
        let _ = write!(dark, "--linnet-playground-{name}:{dark_paint};");
        for (property, themed) in [("fill", ":not([data-linnet-literal-fill])"), ("stroke", "")] {
            let _ = write!(
                css,
                "{scope} [{property}=\"{light_paint}\"]{themed}{{{property}:var(--linnet-playground-{name},{light_paint})}}"
            );
        }
    }
    let _ = write!(
        css,
        "{scope} .linnet-math-label{{color:var(--linnet-playground-ink,{INK});\
         font-family:\"STIX Two Math\",math,serif}}\
         {scope} .linnet-math-label math{{font-family:inherit}}\
         {scope}{{{light}}}\
         @media(prefers-color-scheme:dark){{{scope}{{{dark}}}}}\
         {scope}[data-theme=\"dark\"],:is(.dark,[data-theme=\"dark\"]) {scope}{{{dark}}}\
         {scope}[data-theme=\"light\"],:is(.light,[data-theme=\"light\"]) {scope}{{{light}}}"
    );
    css
}

/// Greek names shared by MathML (as characters) and Typst (as identifiers).
const GREEK: [(&str, &str); 34] = [
    ("alpha", "α"),
    ("beta", "β"),
    ("gamma", "γ"),
    ("delta", "δ"),
    ("epsilon", "ϵ"),
    ("zeta", "ζ"),
    ("eta", "η"),
    ("theta", "θ"),
    ("iota", "ι"),
    ("kappa", "κ"),
    ("lambda", "λ"),
    ("mu", "μ"),
    ("nu", "ν"),
    ("xi", "ξ"),
    ("pi", "π"),
    ("rho", "ρ"),
    ("sigma", "σ"),
    ("tau", "τ"),
    ("upsilon", "υ"),
    ("phi", "ϕ"),
    ("chi", "χ"),
    ("psi", "ψ"),
    ("omega", "ω"),
    ("Gamma", "Γ"),
    ("Delta", "Δ"),
    ("Theta", "Θ"),
    ("Lambda", "Λ"),
    ("Xi", "Ξ"),
    ("Pi", "Π"),
    ("Sigma", "Σ"),
    ("Upsilon", "Υ"),
    ("Phi", "Φ"),
    ("Psi", "Ψ"),
    ("Omega", "Ω"),
];

/// Typeset `k_1`, `p_{12}`, `m^2`, `k_1 + p_2` or `alpha` as math; keep any
/// other label as text. `$…$` forces math and reports unsupported input as text.
pub(super) fn math_label(text: &str) -> LabelSource {
    let forced = text
        .strip_prefix('$')
        .and_then(|rest| rest.strip_suffix('$'));
    MathParser::new(forced.unwrap_or(text))
        .expression()
        .unwrap_or_else(|| LabelSource::text(forced.unwrap_or(text)))
}

/// Recursive-descent reader for the small label grammar of [`math_label`].
struct MathParser<'a> {
    rest: &'a str,
}

/// A MathML fragment beside its Typst math-mode spelling.
struct Atom {
    mathml: String,
    typst: String,
}

impl<'a> MathParser<'a> {
    fn new(text: &'a str) -> Self {
        Self { rest: text.trim() }
    }

    fn take(&mut self, accept: impl Fn(char) -> bool) -> &'a str {
        let end = self
            .rest
            .find(|character| !accept(character))
            .unwrap_or(self.rest.len());
        let (taken, rest) = self.rest.split_at(end);
        self.rest = rest;
        taken
    }

    fn eat(&mut self, expected: char) -> bool {
        self.rest
            .strip_prefix(expected)
            .map(|rest| self.rest = rest)
            .is_some()
    }

    fn expression(mut self) -> Option<LabelSource> {
        let row = self.row()?;
        self.rest.is_empty().then(|| LabelSource {
            mathml: format!("<mrow>{}</mrow>", row.mathml),
            typst: Some(format!("${}$", row.typst)),
        })
    }

    /// Operands separated by operators, with no unexplained juxtaposed words.
    fn row(&mut self) -> Option<Atom> {
        let (mut mathml, mut typst) = (String::new(), Vec::new());
        let mut operand = false;
        loop {
            self.take(char::is_whitespace);
            let Some(next) = self.rest.chars().next() else {
                break;
            };
            match next {
                '}' => break,
                '+' | '-' | '−' | '=' | ',' | '/' | '(' | ')' | '\'' => {
                    self.rest = &self.rest[next.len_utf8()..];
                    let shown = if next == '-' { '−' } else { next };
                    let _ = write!(mathml, "<mo>{shown}</mo>");
                    typst.push(if next == '−' { '-' } else { next }.to_string());
                }
                _ => {
                    let atom = self.scripted()?;
                    mathml.push_str(&atom.mathml);
                    typst.push(atom.typst);
                    operand = true;
                }
            }
        }
        operand.then(|| Atom {
            mathml,
            typst: typst.join(" "),
        })
    }

    fn scripted(&mut self) -> Option<Atom> {
        let base = self.atom(true)?;
        let (mut sub, mut sup) = (base.1, None);
        loop {
            if sub.is_none() && self.eat('_') {
                sub = Some(self.script()?);
            } else if sup.is_none() && self.eat('^') {
                sup = Some(self.script()?);
            } else {
                break;
            }
        }
        let base = base.0;
        let typst_script = |mark: char, atom: &Option<Atom>| {
            atom.as_ref()
                .map_or_else(String::new, |atom| format!("{mark}({})", atom.typst))
        };
        let typst = format!(
            "{}{}{}",
            base.typst,
            typst_script('_', &sub),
            typst_script('^', &sup)
        );
        let row = |atom: &Atom| format!("<mrow>{}</mrow>", atom.mathml);
        let mathml = match (&sub, &sup) {
            (Some(sub), Some(sup)) => {
                format!("<msubsup>{}{}{}</msubsup>", base.mathml, row(sub), row(sup))
            }
            (Some(sub), None) => format!("<msub>{}{}</msub>", base.mathml, row(sub)),
            (None, Some(sup)) => format!("<msup>{}{}</msup>", base.mathml, row(sup)),
            (None, None) => base.mathml,
        };
        Some(Atom { mathml, typst })
    }

    fn script(&mut self) -> Option<Atom> {
        if self.eat('{') {
            let row = self.row()?;
            return self.eat('}').then_some(row);
        }
        self.atom(false).map(|(atom, _)| atom)
    }

    /// A number, single letter or Greek name; `p1` reads as `p` with subscript 1.
    fn atom(&mut self, split_digits: bool) -> Option<(Atom, Option<Atom>)> {
        let number = |digits: &str| Atom {
            mathml: format!("<mn>{digits}</mn>"),
            typst: digits.to_owned(),
        };
        let digits = self.take(|character| character.is_ascii_digit());
        if !digits.is_empty() {
            return Some((number(digits), None));
        }
        let word = self.take(char::is_alphabetic);
        let atom = if let Some((name, symbol)) = GREEK.iter().find(|(name, _)| *name == word) {
            Atom {
                mathml: format!("<mi>{symbol}</mi>"),
                typst: (*name).to_owned(),
            }
        } else if word.chars().count() == 1 {
            Atom {
                mathml: format!("<mi>{}</mi>", xml_escape(word)),
                typst: word.to_owned(),
            }
        } else {
            return None;
        };
        let index = if split_digits {
            self.take(|character| character.is_ascii_digit())
        } else {
            ""
        };
        Some((atom, (!index.is_empty()).then(|| number(index))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn labels_are_typeset_as_math_only_when_they_read_as_math() {
        let math = |text: &str| math_label(text).mathml;
        assert_eq!(
            math("k_1"),
            "<mrow><msub><mi>k</mi><mrow><mn>1</mn></mrow></msub></mrow>"
        );
        assert_eq!(math("p2"), math("p_2"));
        assert_eq!(
            math("m_{12}^2"),
            "<mrow><msubsup><mi>m</mi><mrow><mn>12</mn></mrow><mrow><mn>2</mn></mrow></msubsup></mrow>"
        );
        assert_eq!(math("alpha"), "<mrow><mi>α</mi></mrow>");
        assert!(math("k_1 - p_2").contains("<mo>−</mo>"));
        assert_eq!(math("parse"), "<mtext>parse</mtext>");
        assert_eq!(math("a <b>"), "<mtext>a &lt;b&gt;</mtext>");
        assert_eq!(math("$parse$"), "<mtext>parse</mtext>");
        for text in [
            "", "_", "k_", "k_{", "k_{1", "k^", "}", "++", "1)", "é", "k_1_2",
        ] {
            math_label(text).estimated_metrics().unwrap();
        }
        assert_eq!(
            math_label("k_{1} + p2^3").typst.as_deref(),
            Some("$k_(1) + p_(2)^(3)$")
        );
        assert_eq!(
            math_label("a b").mathml,
            "<mrow><mi>a</mi><mi>b</mi></mrow>"
        );
    }

    #[test]
    fn paints_are_themed_literal_or_rejected() {
        assert_eq!(paint("Blue", false).as_deref(), Some("#2563eb"));
        assert_eq!(paint("lightblue", true).as_deref(), Some("#dbeafe"));
        assert_eq!(paint("#ABC", false).as_deref(), Some("#abc"));
        assert_eq!(paint("url(#x)", false), None);
        assert_eq!(paint("#12", false), None);
        for (_, hue) in COLOR_NAMES {
            assert!(palette(hue).is_some(), "{hue}");
        }
        let mut light: Vec<_> = PALETTE.iter().map(|(_, light, _)| *light).collect();
        light.sort_unstable();
        light.dedup();
        assert_eq!(
            light.len(),
            PALETTE.len(),
            "attribute selectors need unique paints"
        );
    }

    #[test]
    fn labels_stand_out_from_literal_fills() {
        for (fill, ink) in [
            ("#000000", Some(LIGHT_LABEL_INK)),
            ("#000", Some(LIGHT_LABEL_INK)),
            ("#1e3a8a", Some(LIGHT_LABEL_INK)),
            (INK, Some(LIGHT_LABEL_INK)),
            ("#757575", Some(LIGHT_LABEL_INK)),
            ("#777777", Some(DARK_LABEL_INK)),
            ("#7b7b7b", Some(DARK_LABEL_INK)),
            ("#999999", Some(DARK_LABEL_INK)),
            ("#f00f", Some(DARK_LABEL_INK)),
            ("#ffffff", Some(DARK_LABEL_INK)),
            ("#fff", Some(DARK_LABEL_INK)),
            ("#ffd700", Some(DARK_LABEL_INK)),
            // Mostly transparent: the page shows through in either theme.
            ("#00000010", None),
            ("none", None),
        ] {
            assert_eq!(ink_on(fill), ink, "{fill}");
        }
    }

    #[test]
    fn stylesheet_themes_every_paint_for_both_schemes() {
        let css = stylesheet();
        for (name, light, dark) in PALETTE {
            assert!(css.contains(&format!("[stroke=\"{light}\"]")), "{name}");
            // Marked literal fills keep the color their label ink was chosen for.
            assert!(
                css.contains(&format!(
                    "[fill=\"{light}\"]:not([data-linnet-literal-fill])"
                )),
                "{name}"
            );
            assert_eq!(
                css.matches(&format!("-{name}:{dark};")).count(),
                2,
                "{name}"
            );
        }
        assert!(!css.contains('<'), "the sheet is embedded in XML verbatim");
    }
}
