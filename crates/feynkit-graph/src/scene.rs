//! Native drawing of a diagram: the physics scene `to_linnest` describes in
//! Typst, laid out and painted by `linnest::svg`, with native MathML labels.
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::fmt::Write;
use std::ops::Range;

use feynkit_model::{HalfEdgeIndexSlot, LineKind, Model, Particle, ParticleId};
use idenso::display::TensorDisplaySettings;
use linnest::svg::{
    AnnulusOverlay, Config, CutOverlay, Dash, Details, EdgeDrawing, HALF_EDGE_INK, IndexSource,
    LabelSource, NodeDrawing, Pattern, Scene, SceneOverlays, SeamOverlay, Stroke,
};
use linnest::{TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec, TypstNodeSpec};
use linnet::half_edge::EdgeAccessors;
use linnet::half_edge::involution::{EdgeIndex, Flow, Orientation};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use serde_json::{Map, Value};
use spenso::network::tags::mathml::ExportError;

use crate::half_edge_labels::HalfEdgeIndexLabels;
use crate::{
    DiagramCut, DiagramEndpoint, DiagramError, DiagramHalfEdge, FeynmanDiagram, LoopMomentumBasis,
};

/// The physics palette of `physics-edge-style.typ` and the highlight paints.
const INK: &str = "#3d2645";
const ACCENT: &str = "#6f4d85";
/// [`HALF_EDGE_INK`] at the 65% opacity of Typst's half-edge leader hairlines.
const HALF_EDGE_LEADER_INK: &str = "#6d597aa6";
const HIGHLIGHT: &str = "#ffd166";
const OUTSIDE: &str = "#77777773";
/// External legs start one layout group either side, ten units apart.
const EXTERNAL_SPACING: f64 = 10.0;

/// The class marking an SVG root that [`themed_svg`] has themed.
const THEMED_CLASS: &str = "feynkit-diagram-svg";

/// The light and dark paints `(name, light, dark)` of [`themed_svg`]: the
/// website palette of `docs/assets/typst/theme.typ`, including the 45%
/// lightened sink strokes from the shared physics style, the half-edge label
/// and leader inks, and the selection, cut and surface paints of native scenes.
const THEME_PALETTE: &[(&str, &str, &str)] = &[
    ("ink", INK, "#f8effa"),
    ("accent", ACCENT, "#d8b9e3"),
    ("ink-sink", "#948899", "#fbf6fc"),
    ("accent-sink", "#b09dbc", "#ead9f0"),
    ("half-edge", HALF_EDGE_INK, "#cbb8d9"),
    // Typst paints the 65% opaque half-edge leader hairline with an alpha
    // channel, where native SVG uses `stroke-opacity`.
    ("half-edge-leader", HALF_EDGE_LEADER_INK, "#cbb8d9a6"),
    // Selection strokes stay visible over dark notebook backgrounds.
    ("highlight", HIGHLIGHT, "#f0bb4f"),
    ("outside", OUTSIDE, "#aaaaaa73"),
    ("cut", "#dc2626", "#f87171"),
    ("seam", "#2563eb", "#60a5fa"),
    ("surface", "#ffffff", "#18181b"),
    ("grid", "#e4e4e7", "#3f3f46"),
];

/// Make an SVG drawing follow the viewer's light or dark theme.
///
/// Every fill and stroke painted with a light [`THEME_PALETTE`] color, such
/// as the physics ink, follows `--feynkit-{name}` (see [`paint_theme`]), and
/// MathML labels use the ink, or the half-edge ink inside half-edge labels.
/// Half-edge leaders are also pointer-transparent in CSS, so they keep out of
/// the way of clicks where a sanitizer drops their `pointer-events` attribute.
/// Paint attributes stay as light fallbacks for viewers without CSS. Native
/// scenes from [`FeynmanDiagram::to_scene`] and [`SceneOptions::process_scene`]
/// apply it as their [`Scene::svg_theme`]. Theming is idempotent: an SVG that
/// is already themed is returned unchanged.
///
/// # Example
///
/// ```
/// let svg = r##"<svg viewBox="0 0 1 1"><path stroke="#3d2645"/></svg>"##.to_owned();
/// let themed = feynkit_graph::themed_svg(svg);
/// assert!(themed.starts_with(r#"<svg class="feynkit-diagram-svg" viewBox="0 0 1 1"><style>"#));
/// assert!(themed.contains("@media(prefers-color-scheme:dark)"));
/// assert!(themed.contains("--feynkit-surface:#18181b;"));
/// assert_eq!(feynkit_graph::themed_svg(themed.clone()), themed);
/// ```
#[must_use]
pub fn themed_svg(mut svg: String) -> String {
    let Some(root) = svg_root(&svg) else {
        return svg;
    };
    // Join a class the root already has, such as Typst's `typst-doc`.
    match root.class {
        Some(class) => {
            let names = &svg[class.clone()];
            if names
                .split_ascii_whitespace()
                .any(|name| name == THEMED_CLASS)
            {
                return svg;
            }
            let joined = if names.trim().is_empty() {
                THEMED_CLASS.to_owned()
            } else {
                format!("{THEMED_CLASS} ")
            };
            svg.insert_str(class.start, &joined);
        }
        None => svg.insert_str(
            root.tag.start + "<svg".len(),
            &format!(" class=\"{THEMED_CLASS}\""),
        ),
    }
    let mut styles = paint_theme(THEME_PALETTE);
    if svg.contains("class=\"linnet-math-label\"") {
        styles.push_str(
            ".feynkit-diagram-svg .linnet-math-label{color:var(--feynkit-ink)}\
             .feynkit-diagram-svg .linnet-half-edge-label .linnet-math-label{color:var(--feynkit-half-edge)}",
        );
    }
    if svg.contains("class=\"linnet-half-edge-leader\"") {
        styles.push_str(".feynkit-diagram-svg .linnet-half-edge-leader{pointer-events:none}");
    }
    with_svg_style(svg, &styles)
}

/// The root start tag of an SVG document.
struct SvgRoot {
    /// The tag's byte range, from `<svg` to its closing `>`.
    tag: Range<usize>,
    /// The byte range of the root's `class` value, inside its quotes.
    class: Option<Range<usize>>,
    /// Whether the root is an empty-element tag `<svg …/>`.
    empty: bool,
}

/// The byte offset of the first element of an XML document, after the
/// comments, processing instructions and declarations such as `<!DOCTYPE …>`
/// that may precede it.
fn first_element(xml: &str) -> Option<usize> {
    let mut at = 0;
    loop {
        at += xml[at..].find('<')?;
        let rest = &xml[at..];
        at += if let Some(comment) = rest.strip_prefix("<!--") {
            "<!--".len() + comment.find("-->")? + "-->".len()
        } else if let Some(instruction) = rest.strip_prefix("<?") {
            "<?".len() + instruction.find("?>")? + "?>".len()
        } else if rest.starts_with("<!") {
            declaration_len(rest)?
        } else {
            return Some(at);
        };
    }
}

/// The byte length of the markup declaration that starts `xml`, such as
/// `<!DOCTYPE svg [ … ]>`: quoted literals, comments, processing instructions
/// and an internal subset in brackets may contain `>` or unbalanced brackets.
///
/// The scan steps byte by byte, through the multi-byte characters that XML
/// names and literals may hold, so it compares bytes and never slices `xml`.
/// The length it returns ends after an ASCII `>`, on a character boundary.
fn declaration_len(xml: &str) -> Option<usize> {
    // The offset just past the first `close` in `bytes`.
    fn past(bytes: &[u8], close: &[u8]) -> Option<usize> {
        bytes
            .windows(close.len())
            .position(|window| window == close)
            .map(|at| at + close.len())
    }
    let bytes = xml.as_bytes();
    let mut quote = None;
    let mut depth = 0_usize;
    let mut at = "<!".len();
    while at < bytes.len() {
        if let Some(open) = quote {
            if bytes[at] == open {
                quote = None;
            }
            at += 1;
            continue;
        }
        if bytes[at..].starts_with(b"<!--") {
            at += "<!--".len() + past(&bytes[at + "<!--".len()..], b"-->")?;
            continue;
        }
        if bytes[at..].starts_with(b"<?") {
            at += "<?".len() + past(&bytes[at + "<?".len()..], b"?>")?;
            continue;
        }
        match bytes[at] {
            b'"' | b'\'' => quote = Some(bytes[at]),
            b'[' => depth += 1,
            b']' => depth = depth.checked_sub(1)?,
            b'>' if depth == 0 => return Some(at + 1),
            _ => {}
        }
        at += 1;
    }
    None
}

/// Scan the root `<svg …>` start tag of an SVG document attribute by attribute,
/// with single- or double-quoted values, which may contain `>`. Comments,
/// processing instructions and declarations before the root are skipped.
///
/// Returns `None` unless the root element is `svg`, or for a malformed start tag.
fn svg_root(svg: &str) -> Option<SvgRoot> {
    let bytes = svg.as_bytes();
    let start = first_element(svg)?;
    let mut at = start + "<svg".len();
    let named_svg = svg[start..].starts_with("<svg")
        && bytes
            .get(at)
            .is_some_and(|&next| next.is_ascii_whitespace() || matches!(next, b'>' | b'/'));
    if !named_svg {
        return None;
    }
    let mut class = None;
    let skip_space = |at: &mut usize| {
        while bytes.get(*at).is_some_and(u8::is_ascii_whitespace) {
            *at += 1;
        }
    };
    loop {
        skip_space(&mut at);
        match *bytes.get(at)? {
            b'>' => {
                return Some(SvgRoot {
                    tag: start..at,
                    class,
                    empty: false,
                });
            }
            b'/' => {
                // `/` only ends an empty-element tag, directly before its `>`.
                return (bytes.get(at + 1) == Some(&b'>')).then_some(SvgRoot {
                    tag: start..at + 1,
                    class,
                    empty: true,
                });
            }
            _ => {}
        }
        let name_start = at;
        while bytes
            .get(at)
            .is_some_and(|&byte| !byte.is_ascii_whitespace() && !matches!(byte, b'=' | b'>' | b'/'))
        {
            at += 1;
        }
        let name = &svg[name_start..at];
        skip_space(&mut at);
        if bytes.get(at) != Some(&b'=') {
            // XML attributes always carry values.
            return None;
        }
        at += 1;
        skip_space(&mut at);
        let quote = *bytes.get(at)?;
        if !matches!(quote, b'"' | b'\'') {
            return None;
        }
        let value_start = at + 1;
        let value_end = value_start + svg[value_start..].find(char::from(quote))?;
        if name == "class" {
            class = Some(value_start..value_end);
        }
        at = value_end + 1;
    }
}

/// Insert `css` as the first child of an SVG's root element. An empty root
/// `<svg …/>` opens into `<svg …><style>…</style></svg>`.
///
/// # Example
///
/// ```
/// let svg = feynkit_graph::with_svg_style("<svg><g/></svg>".to_owned(), "g{opacity:.5}");
/// assert_eq!(svg, "<svg><style>g{opacity:.5}</style><g/></svg>");
/// let empty = feynkit_graph::with_svg_style(r#"<svg class="a"/>"#.to_owned(), "g{}");
/// assert_eq!(empty, r#"<svg class="a"><style>g{}</style></svg>"#);
/// ```
#[must_use]
pub fn with_svg_style(mut svg: String, css: &str) -> String {
    if let Some(root) = svg_root(&svg) {
        let style = format!("<style>{css}</style>");
        if root.empty {
            // Replace the closing `/>`.
            svg.replace_range(root.tag.end - 1..=root.tag.end, &format!(">{style}</svg>"));
        } else {
            svg.insert_str(root.tag.end + 1, &style);
        }
    }
    svg
}

/// CSS giving each light `fill` or `stroke` paint `(name, light, dark)` of a
/// themed SVG its dark counterpart, through `--feynkit-{name}`.
///
/// Explicit notebook themes override the browser preference for saved SVGs,
/// and an SVG's own `data-theme` overrides any ancestor's: its rules come last
/// at equal specificity. The interactive renderer mirrors an accessible iframe
/// parent's theme onto the SVG itself, so the same palette also applies inside
/// notebook frames. Fills marked `data-linnet-literal-fill`, as Linnest paints
/// a [`NodeDrawing::literal_fill`], keep their light color. Combine it with
/// [`with_svg_style`] to theme further paints of an SVG that [`themed_svg`]
/// already themed.
///
/// # Example
///
/// ```
/// let css = feynkit_graph::paint_theme(&[("cut", "#dc2626", "#f87171")]);
/// assert!(css.contains(r##".feynkit-diagram-svg [stroke="#dc2626"]{stroke:var(--feynkit-cut,#dc2626);}"##));
/// assert!(css.contains(r#".feynkit-diagram-svg[data-theme="dark"]{--feynkit-cut:#f87171;}"#));
/// ```
#[must_use]
pub fn paint_theme(palette: &[(&str, &str, &str)]) -> String {
    let mut styles = String::new();
    let mut light = String::new();
    let mut dark = String::new();
    for (name, light_color, dark_color) in palette {
        write!(light, "--feynkit-{name}:{light_color};")
            .expect("formatting into a String cannot fail");
        write!(dark, "--feynkit-{name}:{dark_color};")
            .expect("formatting into a String cannot fail");
        // A `NodeDrawing::literal_fill` keeps its painted fill in every theme,
        // as in Linnest's `interactive.css`; `:where` keeps the specificity.
        for (paint, themed) in [
            ("fill", ":where(:not([data-linnet-literal-fill]))"),
            ("stroke", ""),
        ] {
            write!(
                styles,
                ".feynkit-diagram-svg [{paint}=\"{light_color}\"]{themed}{{{paint}:var(--feynkit-{name},{light_color});}}"
            )
            .expect("formatting into a String cannot fail");
        }
    }
    write!(
        styles,
        r#".feynkit-diagram-svg{{{light}}}
@media(prefers-color-scheme:dark){{.feynkit-diagram-svg{{{dark}}}}}
:is(.dark,[data-theme="dark"],[data-jp-theme-light="false"]) .feynkit-diagram-svg{{{dark}}}
:is(.light,[data-theme="light"],[data-jp-theme-light="true"]) .feynkit-diagram-svg{{{light}}}
.feynkit-diagram-svg[data-theme="dark"]{{{dark}}}
.feynkit-diagram-svg[data-theme="light"]{{{light}}}
"#
    )
    .expect("formatting into a String cannot fail");
    styles
}

/// The index of `page` in `pages`, appending it unless an equal page exists.
fn intern_page(pages: &mut Vec<LabelSource>, page: LabelSource) -> usize {
    pages
        .iter()
        .position(|known| *known == page)
        .unwrap_or_else(|| {
            pages.push(page);
            pages.len() - 1
        })
}

/// The Typst `orientation` statement value of a native edge orientation.
fn orientation_name(orientation: Orientation) -> &'static str {
    match orientation {
        Orientation::Default => "default",
        Orientation::Reversed => "reversed",
        Orientation::Undirected => "undirected",
    }
}

/// Physics drawing options the native renderer honours.
/// See [`Self::process_scene`] for a process schematic and
/// [`FeynmanDiagram::to_scene`] for retained diagram rendering.
#[derive(Clone, Debug, PartialEq)]
pub struct SceneOptions {
    /// Momentum arrows beside every edge.
    pub momentum_arrows: bool,
    /// Distance between the edge and its momentum arrow, in drawing units.
    pub momentum_arrow_offset: f64,
    /// Momenta in labels; `None` follows the arrows.
    pub show_momentum: Option<bool>,
    pub show_particle: bool,
    pub show_edge_index: bool,
    pub show_node_index: bool,
    /// Diagram half-edge IDs `h_k` beside every half-edge, near its vertex.
    pub show_half_edge_index: bool,
    /// Canonical Lorentz, spinor and color indices beside every half-edge, as
    /// [`Particle::half_edge_tensor_indices`] derives them; with
    /// [`Self::show_half_edge_index`] they read `h_k : μ, a`.
    pub show_tensor_indices: bool,
    /// The tensor display that prints half-edge indices, exactly as it prints
    /// the same indices in a tensor: its index style and dimensions apply.
    pub tensor_display: TensorDisplaySettings,
    pub split_initial_state: bool,
    /// Draw vertical cobalt-blue initial-state seam rays on opened cross-sections.
    pub show_seam_cuts: bool,
    /// Render periodic cross-section diagrams on the canonical conformal annulus.
    pub annulus: bool,
    /// Optional uniform external half-edge length scale (`impred-external-length`).
    pub external_length: Option<f64>,
    /// Optional index into `FeynmanDiagram::cuts()` to draw with L/R shading and cut ray.
    pub cut_index: Option<usize>,
    /// Optional explicit physical edge IDs to cut (for arbitrary cuts on any diagram).
    pub cut_edges: Option<Vec<usize>>,
    /// Refine the layout around drawn labels in short warm passes.
    pub label_feedback: bool,
    /// Explicit `impred-*` layout options.
    pub layout: Map<String, Value>,
}

impl Default for SceneOptions {
    fn default() -> Self {
        Self {
            momentum_arrows: false,
            momentum_arrow_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
            show_momentum: None,
            show_particle: true,
            show_edge_index: false,
            show_node_index: false,
            show_half_edge_index: false,
            show_tensor_indices: false,
            tensor_display: TensorDisplaySettings::default(),
            split_initial_state: true,
            show_seam_cuts: true,
            annulus: false,
            external_length: None,
            cut_index: None,
            cut_edges: None,
            label_feedback: false,
            layout: Map::new(),
        }
    }
}

impl FeynmanDiagram {
    /// The native drawing of this diagram, as `to_linnest` renders it with
    /// Typst: particle lines and flow arrows, momentum arrows, highlighting and
    /// inspection details. Cross sections open their initial states before
    /// layout while retaining the original inspection identities.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::{DiagramError, FeynmanDiagram, SceneOptions};
    /// use std::collections::BTreeSet;
    /// # fn scene(diagram: &FeynmanDiagram) -> Result<(), DiagramError> {
    /// let scene = diagram.to_scene(None, &BTreeSet::new(), None, &SceneOptions::default())?;
    /// assert_eq!(scene.graph.edges.len(), diagram.edges().count());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns a diagram error when a supplied momentum basis is inconsistent,
    /// or, when tensor indices show, for an invalid [`SceneOptions::tensor_display`]
    /// or, if any half-edge has one, a derived numerator whose fragments do not
    /// compose.
    ///
    /// # Panics
    /// Panics if `highlight` contains half-edges outside this diagram's arena.
    pub fn to_scene(
        &self,
        highlight: Option<&SuBitGraph>,
        isolated: &BTreeSet<usize>,
        lmb: Option<&LoopMomentumBasis>,
        options: &SceneOptions,
    ) -> Result<Scene, DiagramError> {
        let basis = lmb.unwrap_or_else(|| self.loop_momentum_basis());
        if lmb.is_some() {
            basis.validate(self)?;
        }
        let show_momentum = options.show_momentum.unwrap_or(options.momentum_arrows);
        let dense: BTreeMap<_, _> = self
            .vertices()
            .enumerate()
            .map(|(index, (id, _))| (id, index))
            .collect();

        // Highlighted edges carry any selected half; their vertices stay selected.
        let mut selected_edges = BTreeSet::new();
        let mut selected_nodes = isolated.clone();
        if let Some(highlight) = highlight {
            for hedge in highlight.included_iter() {
                selected_nodes.insert(self.graph.node_id(hedge).0);
                selected_edges.insert(self.graph[&hedge].0);
            }
        }

        let nodes = self
            .vertices()
            .map(|(id, vertex)| {
                let incident: Vec<Value> = self
                    .edges()
                    .filter(|(_, ends, _)| ends.source == Some(id) || ends.target == Some(id))
                    .map(|(edge, _, _)| edge.0.into())
                    .collect();
                let stroke = match highlight {
                    None => Stroke {
                        paint: INK.to_owned(),
                        width: 1.45,
                        dash: Dash::Solid,
                        round_cap: false,
                    },
                    Some(_) if selected_nodes.contains(&id.0) => Stroke {
                        paint: HIGHLIGHT.to_owned(),
                        width: 1.2,
                        dash: Dash::Solid,
                        round_cap: false,
                    },
                    Some(_) => Self::outside_stroke(),
                };
                let details = [
                    ("node", Value::from(id.0)),
                    ("edges", incident.into()),
                    ("name", vertex.name.clone().into()),
                ]
                .into_iter()
                .collect();
                (
                    TypstNodeSpec {
                        name: Some(format!("v{}", dense[&id])),
                        index: Some(dense[&id]),
                        data: None,
                        pos: None,
                        statements: [("layout-width", "0.16"), ("layout-height", "0.16")]
                            .map(|(key, value)| (key.to_owned(), value.to_owned()))
                            .into(),
                    },
                    NodeDrawing {
                        radius: 0.16,
                        label_padding: Some(0.25),
                        label: None,
                        rectangular: false,
                        fill: "none".into(),
                        literal_fill: false,
                        stroke,
                        details,
                    },
                )
            })
            .collect::<Vec<_>>();

        // GammaLoop's amplitude convention: incoming legs on the left and outgoing
        // legs on the right, each side in half-edge order with one free x group.
        let (incoming, outgoing): (Vec<_>, Vec<_>) = self
            .edges()
            .filter(|(_, ends, _)| ends.source.is_none() != ends.target.is_none())
            .partition(|(_, ends, _)| ends.source.is_none());
        let place = !incoming.is_empty() && !outgoing.is_empty();

        // Half-edge indices share the index labels of the numerator they come from,
        // which a diagram without any need not compose. Inspection alone does
        // without a numerator whose fragments do not compose.
        let numerator = self.has_half_edge_indices().then(|| self.numerator());
        let numerator = match numerator.transpose() {
            Err(error) if options.show_tensor_indices => return Err(error),
            numerator => numerator.ok().flatten(),
        };
        let index_labels = self.half_edge_index_labels(numerator, &options.index_display()?);
        let mut pages: Vec<LabelSource> = Vec::new();
        let mut edges = Vec::new();
        for (id, ends, edge) in self.edges() {
            let particle = self
                .model()
                .particle_by_id(edge.particle)
                .expect("validated diagram particle IDs resolve in the owned model");
            let direction = self.underlying().orientation(EdgeIndex(id.0));
            let orientation = orientation_name(direction);
            let endpoint = |vertex: Option<_>| {
                vertex.map(|vertex| TypstEndpointSpec {
                    node: dense[&vertex],
                    statement: None,
                    id: None,
                    data: None,
                    port_label: None,
                    compass: None,
                    in_subgraph: false,
                    route_points: Vec::new(),
                })
            };
            let (source, sink) = (endpoint(ends.source), endpoint(ends.target));
            // Inspection, selection and the displayed `h_k` all name the
            // diagram's native half-edges, which opened initial-state legs keep.
            let native_hedge = |endpoint| self.half_edge_id(DiagramHalfEdge { edge: id, endpoint });

            let mut statements = BTreeMap::new();
            if source.is_none() || sink.is_none() {
                statements.insert("pos-z".to_owned(), "0".to_owned());
                statements.insert("pos-z-mode".to_owned(), "pin".to_owned());
            }
            if place {
                let (side, legs, dx) = match (&source, &sink) {
                    (None, Some(_)) => ("-left", &incoming, -EXTERNAL_SPACING),
                    (Some(_), None) => ("+right", &outgoing, EXTERNAL_SPACING),
                    _ => ("", &incoming, 0.0),
                };
                if let Some(rank) = legs
                    .iter()
                    .position(|(leg, _, _)| *leg == id)
                    .filter(|_| dx != 0.0)
                {
                    let y = ((legs.len() as f64 - 1.0) / 2.0 - rank as f64) * EXTERNAL_SPACING;
                    for (key, value) in [
                        ("group-start-x", "true".to_owned()),
                        ("pin", format!("x:@{side}")),
                        ("pos", format!("{dx},{y}")),
                        ("pos-mode", "pin".to_owned()),
                        ("pos-x-set", "true".to_owned()),
                        ("pos-y-set", "true".to_owned()),
                    ] {
                        statements.insert(key.to_owned(), value);
                    }
                }
            }

            let drawing = options.particle_drawing(particle, self.model(), direction);
            let stroke = match highlight {
                None => drawing.stroke,
                Some(_) if selected_edges.contains(&id.0) => Stroke {
                    paint: HIGHLIGHT.into(),
                    ..drawing.stroke
                },
                Some(_) => Self::outside_stroke(),
            };
            let momentum = &basis.edge_signatures[&id];
            let label =
                (options.show_particle || show_momentum || options.show_edge_index).then(|| {
                    let mut components = Vec::new();
                    if options.show_particle {
                        components.push(SceneOptions::particle_label(particle));
                    }
                    if show_momentum {
                        let (loops, external) = momentum.integer_coefficients();
                        let mut terms = Vec::new();
                        let mut mathml = String::new();
                        for (head, coefficients) in [("k", loops), ("p", external)] {
                            for (index, coefficient) in coefficients.into_iter().enumerate() {
                                if coefficient == 0 {
                                    continue;
                                }
                                let sign = if coefficient < 0 {
                                    "-"
                                } else if terms.is_empty() {
                                    ""
                                } else {
                                    "+"
                                };
                                let factor = if coefficient.abs() == 1 {
                                    String::new()
                                } else {
                                    coefficient.abs().to_string()
                                };
                                if !sign.is_empty() {
                                    mathml.push_str(if coefficient < 0 {
                                        "<mo>−</mo>"
                                    } else {
                                        "<mo>+</mo>"
                                    });
                                }
                                if !factor.is_empty() {
                                    mathml.push_str(&format!("<mn>{factor}</mn>"));
                                }
                                mathml.push_str(&format!(
                                    "<msub><mi>{head}</mi><mn>{index}</mn></msub>"
                                ));
                                terms.push(format!("{sign}{factor} {head}_{index}"));
                            }
                        }
                        let typst = if terms.is_empty() {
                            mathml.push_str("<mn>0</mn>");
                            "0".to_owned()
                        } else {
                            terms.join(" ")
                        };
                        components.push(LabelSource {
                            mathml: format!("<mrow>{mathml}</mrow>"),
                            typst: Some(typst),
                        });
                    }
                    if options.show_edge_index {
                        components.push(LabelSource {
                            mathml: format!(
                                "<msub><mi mathvariant=\"normal\">e</mi><mn>{}</mn></msub>",
                                id.0
                            ),
                            typst: Some(format!("upright(e)_{}", id.0)),
                        });
                    }
                    let content = LabelSource {
                        mathml: format!(
                            "<mrow>{}</mrow>",
                            components
                                .iter()
                                .map(|label| label.mathml.as_str())
                                .collect::<Vec<_>>()
                                .join("<mspace width=\"1em\"/>")
                        ),
                        typst: Some(format!(
                            "[$ {} $]",
                            components
                                .iter()
                                .map(|label| label.typst.as_deref().expect("paired graph label"))
                                .collect::<Vec<_>>()
                                .join(" quad ")
                        )),
                    };
                    intern_page(&mut pages, content)
                });

            let vertex =
                |vertex: Option<crate::VertexId>| vertex.map_or(Value::Null, |v| v.0.into());
            let mut details: Details = [
                ("edge", Value::from(id.0)),
                ("name", Value::from(format!("e{}", id.0))),
                ("source", vertex(ends.source)),
                ("sink", vertex(ends.target)),
                (
                    "source-hedge",
                    native_hedge(DiagramEndpoint::Source).map_or(Value::Null, |h| h.0.into()),
                ),
                (
                    "sink-hedge",
                    native_hedge(DiagramEndpoint::Target).map_or(Value::Null, |h| h.0.into()),
                ),
                ("particle", particle.name.clone().into()),
                ("pdg", particle.pdg_code.into()),
            ]
            .into_iter()
            .collect();
            if let Some(external) = &edge.external {
                details.insert("external-state", external.state.as_str());
                details.insert("external-index", external.index);
                details.insert("external-name", external.name.clone());
                if ends.source.is_some() && ends.target.is_some() {
                    details.insert("is_cut", external.connection);
                }
            }
            details.insert("momentum", momentum.format_momentum());

            let mut half_edge_label = |endpoint, flow| -> Result<_, DiagramError> {
                let Some(hedge) = native_hedge(endpoint) else {
                    return Ok(None);
                };
                index_labels.inspect(&mut details, particle, hedge.0, flow);
                let indices = options.half_edge_indices(Some(particle), flow);
                let content = options.half_edge_label_in(&index_labels, &indices, hedge.0)?;
                Ok(content.map(|content| intern_page(&mut pages, content)))
            };
            let source_label = half_edge_label(DiagramEndpoint::Source, Flow::Source)?;
            let sink_label = half_edge_label(DiagramEndpoint::Target, Flow::Sink)?;
            edges.push((
                TypstEdgeSpec {
                    name: None,
                    source,
                    sink,
                    data: None,
                    orientation: Some(orientation.to_owned()),
                    flow: None,
                    id: Some(id.0),
                    pos: None,
                    statements,
                },
                EdgeDrawing {
                    stroke,
                    pattern: drawing.pattern,
                    flow: drawing.flow,
                    momentum: options.momentum_arrows,
                    momentum_offset: options.momentum_arrow_offset,
                    split_gap: 0.0,
                    label,
                    source_label,
                    sink_label,
                    details,
                },
            ));
        }

        // Open sewn initial-state connections into their two original halves.
        // The inspection IDs remain those of the unsplit physics graph.
        let mut opened_initial_states = false;
        if options.split_initial_state {
            // Identify which vertices belong to the left (amplitude) side from
            // the diagram's first physical cut, so antifermion legs (whose
            // fermion-flow `source` sits on the right side) still place their
            // left/right opened halves on the matching seam without crossing.
            let mut left_dense_nodes = BTreeSet::new();
            if let Some(first_cut) = self.cuts().first() {
                let mut ends_by_edge = BTreeMap::new();
                for (id, ends, _) in self.edges() {
                    ends_by_edge.insert(id, ends);
                }
                for half in &first_cut.left.half_edges {
                    if let Some(ends) = ends_by_edge.get(&half.edge) {
                        let v = match half.endpoint {
                            DiagramEndpoint::Source => ends.source,
                            DiagramEndpoint::Target => ends.target,
                        };
                        if let Some(v) = v
                            && let Some(&dense_idx) = dense.get(&v)
                        {
                            left_dense_nodes.insert(dense_idx);
                        }
                    }
                }
            }
            let initial_count = edges
                .iter()
                .filter(|(spec, drawing)| {
                    spec.source.is_some()
                        && spec.sink.is_some()
                        && drawing.details.get("external-state").is_some()
                })
                .count();
            opened_initial_states = initial_count > 0;
            let mut initial_index = 0;
            let mut opened = Vec::new();
            for (spec, drawing) in edges {
                let initial = drawing
                    .details
                    .get("external-state")
                    .and_then(Value::as_str)
                    .is_some();
                if initial && spec.source.is_some() && spec.sink.is_some() {
                    let source_is_left = spec
                        .source
                        .as_ref()
                        .is_some_and(|s| left_dense_nodes.contains(&s.node));
                    let sink_is_left = spec
                        .sink
                        .as_ref()
                        .is_some_and(|s| left_dense_nodes.contains(&s.node));
                    let swap_sides = sink_is_left && !source_is_left;
                    let mut source_half = spec.clone();
                    source_half.sink = None;
                    let mut sink_half = spec;
                    sink_half.source = None;
                    let (mut left, mut right) = if swap_sides {
                        (sink_half, source_half)
                    } else {
                        (source_half, sink_half)
                    };
                    let y = ((initial_count as f64 - 1.0) / 2.0 - initial_index as f64) * 4.0;
                    let seam_y = format!("y:@seam{initial_index}");
                    initial_index += 1;
                    for (edge, side, x_group) in
                        [(&mut left, -1.0, "-left"), (&mut right, 1.0, "+right")]
                    {
                        for (key, value) in [
                            ("group-start-x", "true".to_owned()),
                            ("group-start-y", "true".to_owned()),
                            ("pin", format!("x:@{x_group},{seam_y}")),
                            ("pos", format!("{},{y}", side * EXTERNAL_SPACING)),
                            ("pos-mode", "pin".to_owned()),
                            ("pos-x-set", "true".to_owned()),
                            ("pos-y-set", "true".to_owned()),
                            ("pos-z", "0".to_owned()),
                            ("pos-z-mode", "pin".to_owned()),
                        ] {
                            edge.statements.insert(key.to_owned(), value);
                        }
                    }
                    let mut left_drawing = drawing.clone();
                    let mut right_drawing = drawing;
                    let name = left_drawing
                        .details
                        .get("name")
                        .and_then(Value::as_str)
                        .unwrap_or("edge")
                        .to_owned();
                    left_drawing.details.insert("name", format!("{name}-left"));
                    right_drawing
                        .details
                        .insert("name", format!("{name}-right"));
                    opened.push((left, left_drawing));
                    opened.push((right, right_drawing));
                } else {
                    opened.push((spec, drawing));
                }
            }
            edges = opened;
        }
        for (index, (edge, _)) in edges.iter_mut().enumerate() {
            edge.id = Some(index);
        }
        let (node_specs, mut node_drawings): (Vec<_>, Vec<_>) = nodes.into_iter().unzip();
        if options.show_node_index {
            for (index, node) in node_drawings.iter_mut().enumerate() {
                node.label = Some(pages.len());
                pages.push(LabelSource {
                    mathml: format!(
                        "<msub><mi mathvariant=\"normal\">v</mi><mn>{index}</mn></msub>"
                    ),
                    typst: Some(format!("[$ upright(v)_{index} $]")),
                });
            }
        }
        let (edge_specs, edge_drawings) = edges.into_iter().unzip();
        let mut layout = options.layout.clone();
        if !layout.contains_key("impred-external-length") {
            if let Some(len) = options.external_length {
                layout.insert("impred-external-length".into(), Value::from(len));
            } else if opened_initial_states {
                layout.insert("impred-external-length".into(), Value::from(2.0));
            }
        }
        let mut overlays = SceneOverlays::default();
        if options.annulus {
            overlays.annulus = Some(AnnulusOverlay::default());
        } else if opened_initial_states && options.show_seam_cuts {
            overlays.seam_cuts = Some(SeamOverlay::default());
        }
        let mut scene = Scene {
            graph: TypstGraphSpec {
                name: self.name().map(str::to_owned),
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: node_specs,
                edges: edge_specs,
            },
            nodes: node_drawings,
            edges: edge_drawings,
            preamble: format!("#set text(size: 9pt, fill: rgb({INK:?}))"),
            // Notebook captions carry the name; callers can request an SVG title.
            title: None,
            pages,
            layout,
            layout_passes: Vec::new(),
            layout_edges: None,
            label_feedback: options.label_feedback,
            overlays,
            svg_theme: Some(themed_svg),
        };
        if let Some(cut_idx) = options.cut_index {
            let cut = self
                .cuts()
                .get(cut_idx)
                .ok_or_else(|| DiagramError::UnknownCut {
                    cut: cut_idx,
                    cuts: self.cuts().len(),
                })?;
            self.apply_cut_overlay(&mut scene, cut);
        }
        if let Some(cut_edges) = &options.cut_edges {
            self.apply_explicit_cut_edges(&mut scene, cut_edges)?;
        }
        Ok(scene)
    }

    /// Build a visual-alphabet scene highlighting one physical cross-section [`DiagramCut`]:
    /// hollow left ($L$) vs solid right ($R$) amplitude vertices, Option A bare-split
    /// cut propagators (`0.40`, dashed `0.78`), red dashed final-state cut curve with
    /// oriented puncture & flag, and blue initial-state seam rays (or canonical annulus).
    pub fn to_cut_scene(
        &self,
        cut: &DiagramCut,
        lmb: Option<&LoopMomentumBasis>,
        options: &SceneOptions,
    ) -> Result<Scene, DiagramError> {
        let base_options = SceneOptions {
            cut_index: None,
            cut_edges: None,
            ..options.clone()
        };
        let mut scene = self.to_scene(None, &BTreeSet::new(), lmb, &base_options)?;
        self.apply_cut_overlay(&mut scene, cut);
        Ok(scene)
    }

    fn apply_explicit_cut_edges(
        &self,
        scene: &mut Scene,
        physical_edges: &[usize],
    ) -> Result<(), DiagramError> {
        let total_edges = self.edges().count();
        for &eid in physical_edges {
            if eid >= total_edges {
                return Err(DiagramError::UnknownEdge {
                    edge: eid,
                    edges: total_edges,
                });
            }
        }
        let wanted: BTreeSet<usize> = physical_edges.iter().copied().collect();
        let cut_scene_edges: Vec<usize> = scene
            .edges
            .iter()
            .enumerate()
            .filter_map(|(scene_idx, drawing)| {
                let phys = drawing.details.get("edge").and_then(Value::as_u64)? as usize;
                wanted.contains(&phys).then_some(scene_idx)
            })
            .collect();
        if !cut_scene_edges.is_empty() {
            // A plain edge list carries no left/right half-edges, so the cut is
            // unoriented and draws no flag.
            let mut overlay = CutOverlay::new(cut_scene_edges);
            overlay.flag = false;
            scene.overlays.cuts.push(overlay);
        }
        Ok(())
    }

    fn apply_cut_overlay(&self, scene: &mut Scene, cut: &DiagramCut) {
        let mut endpoints_by_edge = BTreeMap::new();
        for (id, ends, _) in self.edges() {
            endpoints_by_edge.insert(id, ends);
        }
        let side_vertices = |half_edges: &[crate::DiagramHalfEdge]| -> BTreeSet<usize> {
            let mut verts = BTreeSet::new();
            for half in half_edges {
                if let Some(ends) = endpoints_by_edge.get(&half.edge) {
                    let v = match half.endpoint {
                        DiagramEndpoint::Source => ends.source,
                        DiagramEndpoint::Target => ends.target,
                    };
                    if let Some(v) = v {
                        verts.insert(v.0);
                    }
                }
            }
            verts
        };
        let left_vertices = side_vertices(&cut.left.half_edges);
        let right_vertices = side_vertices(&cut.right.half_edges);
        for node in &mut scene.nodes {
            if let Some(vid) = node.details.get("node").and_then(Value::as_u64) {
                let vid = vid as usize;
                if left_vertices.contains(&vid) {
                    node.fill = "#ffffff".to_owned();
                } else if right_vertices.contains(&vid) {
                    node.fill = INK.to_owned();
                }
            }
        }
        let cut_physical_edges: BTreeSet<usize> = cut.cut.iter().map(|h| h.edge.0).collect();
        let cut_scene_edges: Vec<usize> = scene
            .edges
            .iter()
            .enumerate()
            .filter_map(|(scene_idx, drawing)| {
                let phys = drawing.details.get("edge").and_then(Value::as_u64)? as usize;
                cut_physical_edges.contains(&phys).then_some(scene_idx)
            })
            .collect();
        if !cut_scene_edges.is_empty() {
            scene.overlays.cuts.push(CutOverlay::new(cut_scene_edges));
        }
    }

    /// The faded, dotted stroke of everything outside a highlighted region.
    fn outside_stroke() -> Stroke {
        Stroke {
            paint: OUTSIDE.to_owned(),
            width: 0.6,
            dash: Dash::Dotted,
            round_cap: false,
        }
    }
}

impl SceneOptions {
    /// The particle's notation, with its escaped name for models without a label.
    ///
    /// Typst metadata is executable source, so the MathML label comes from the
    /// particle's LaTeX name instead.
    fn particle_label(particle: &Particle) -> LabelSource {
        let mut label = LabelSource::text(&particle.name);
        if let Some(mathml) = particle.mathml_label() {
            label.mathml = mathml;
        }
        label.typst = Some(particle.typst_label());
        label
    }

    /// The endpoint label of half-edge `hedge` with `flow` on a `particle`
    /// line: its ID `h_k`, its tensor indices, or `h_k : μ, a` with both.
    /// It is set at 60% of the edge label size, 5.4pt at 9pt as Typst's
    /// `half-edge-label-size`, with tight punctuation, and themed scenes paint
    /// it with the subordinate half-edge ink. A line without an assigned
    /// particle, as in a skeleton, carries no indices. `None` when nothing is
    /// requested, or when only indices are and the line carries none.
    ///
    /// The index of the `k`-th family member on half-edge `h` is Spenso's
    /// `hedge(h, k)` in the slot of its representation, and
    /// [`Self::tensor_display`] prints it exactly as in a tensor: with the
    /// alphabet, graph or raw index style, and with its representation when
    /// dimensions show.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::SceneOptions;
    /// use feynkit_model::Model;
    /// use linnet::half_edge::involution::Flow;
    /// let model = Model::standard_model();
    /// let gluon = model.particle("g").expect("the model has gluons");
    /// let mut options = SceneOptions {
    ///     show_half_edge_index: true,
    ///     show_tensor_indices: true,
    ///     ..SceneOptions::default()
    /// };
    /// let label = options.half_edge_label(Some(gluon), 4, Flow::Source)?.expect("a gluon label");
    /// assert_eq!(
    ///     label.typst.as_deref(),
    ///     Some(concat!(
    ///         r##"text(size: 0.60em, fill: rgb("#6d597a"))"##,
    ///         r#"[$ h_(4) #h(0.06em) class("normal", :) #h(0.14em) italic(λ), e $]"#,
    ///     )),
    /// );
    /// assert!(label.mathml.starts_with(r#"<mstyle mathsize="60%">"#));
    /// options.tensor_display.index_style = "graph".to_owned();
    /// let graph = options.half_edge_label(Some(gluon), 4, Flow::Source)?.expect("a gluon label");
    /// assert!(graph.typst.expect("a Typst label").contains("italic(μ)_(4), a_(4)"));
    /// assert!(SceneOptions::default().half_edge_label(Some(gluon), 4, Flow::Source)?.is_none());
    /// // Without a particle, only the ID shows.
    /// let id = options.half_edge_label(None, 4, Flow::Sink)?.expect("an ID label");
    /// assert_eq!(id.typst.as_deref(), Some(r##"text(size: 0.60em, fill: rgb("#6d597a"))[$ h_(4) $]"##));
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`DiagramError::TensorDisplay`] for an invalid
    /// [`Self::tensor_display`], or [`DiagramError::IndexLabel`] for an index
    /// that MathML cannot show completely.
    pub fn half_edge_label(
        &self,
        particle: Option<&Particle>,
        hedge: usize,
        flow: Flow,
    ) -> Result<Option<LabelSource>, DiagramError> {
        let indices = self.half_edge_indices(particle, flow);
        let labels = self.index_labels(indices.iter().map(|slot| (hedge, *slot)))?;
        self.half_edge_label_in(&labels, &indices, hedge)
    }

    /// Add what inspecting half-edge `hedge` of `particle` with `flow` shows to
    /// the `details` of its edge, as `source-details` or `sink-details`: a
    /// summary with the particle, side and tensor indices, and for every index
    /// its representation and dimension in the `properties` and its Spenso slot in
    /// the `expanded-properties`, which an inspector shows once they are pinned.
    /// They do not depend on [`Self::show_tensor_indices`].
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::SceneOptions;
    /// use feynkit_model::Model;
    /// use linnest::svg::Details;
    /// use linnet::half_edge::involution::Flow;
    /// use serde_json::json;
    /// let model = Model::standard_model();
    /// let gluon = model.particle("g").expect("the model has gluons");
    /// let mut details = Details::default();
    /// SceneOptions::default().inspect_half_edge(&mut details, gluon, 4, Flow::Source)?;
    /// let details = details.get("source-details").expect("details of the source half-edge");
    /// assert_eq!(details["summary"], "g · source · λ, e");
    /// assert_eq!(
    ///     details["properties"],
    ///     json!([["λ", "Lorentz (4)"], ["e", "Color adjoint (8)"]]),
    /// );
    /// assert_eq!(
    ///     details["expanded-properties"],
    ///     json!([["λ", "mink(4, hedge(4, 1))"], ["e", "coad(8, hedge(4, 1))"]]),
    /// );
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`DiagramError::TensorDisplay`] for an invalid
    /// [`Self::tensor_display`] when tensor indices show. Otherwise the default
    /// display replaces it.
    pub fn inspect_half_edge(
        &self,
        details: &mut Details,
        particle: &Particle,
        hedge: usize,
        flow: Flow,
    ) -> Result<(), DiagramError> {
        let indices = particle.half_edge_tensor_indices(flow);
        self.index_labels(indices.into_iter().map(|slot| (hedge, slot)))?
            .inspect(details, particle, hedge, flow);
        Ok(())
    }

    /// The tensor indices that label a half-edge of `particle` with `flow`.
    fn half_edge_indices(&self, particle: Option<&Particle>, flow: Flow) -> Vec<HalfEdgeIndexSlot> {
        match particle {
            Some(particle) if self.show_tensor_indices => particle.half_edge_tensor_indices(flow),
            _ => Vec::new(),
        }
    }

    /// Labels of half-edge indices without a numerator, in [`Self::index_display`].
    fn index_labels(
        &self,
        slots: impl IntoIterator<Item = (usize, HalfEdgeIndexSlot)>,
    ) -> Result<HalfEdgeIndexLabels, DiagramError> {
        let display = self.index_display()?;
        Ok(HalfEdgeIndexLabels::new(slots, None, &display))
    }

    /// The tensor display of half-edge indices, which must be valid when they
    /// show. Inspection alone replaces invalid settings by the defaults.
    fn index_display(&self) -> Result<TensorDisplaySettings, DiagramError> {
        match self.tensor_display.validate() {
            Ok(()) => Ok(self.tensor_display.clone()),
            Err(error) if self.show_tensor_indices => Err(error.into()),
            Err(_) => Ok(TensorDisplaySettings::default()),
        }
    }

    /// [`Self::half_edge_label`] with the `indices` of half-edge `hedge` printed
    /// from the shared `labels` of their diagram or process.
    fn half_edge_label_in(
        &self,
        labels: &HalfEdgeIndexLabels,
        indices: &[HalfEdgeIndexSlot],
        hedge: usize,
    ) -> Result<Option<LabelSource>, DiagramError> {
        let indices = indices
            .iter()
            .map(|slot| {
                Ok(IndexSource {
                    mathml: labels.mathml(hedge, *slot)?,
                    typst: labels.typst(hedge, *slot),
                })
            })
            .collect::<Result<Vec<_>, ExportError>>()?;
        Ok(LabelSource::half_edge(
            self.show_half_edge_index.then_some(hedge),
            &indices,
        ))
    }

    /// Resolve the physics stroke, pattern, and fermion-flow arrow for `particle`.
    ///
    /// `orientation` is the edge's fermion-flow orientation relative to its stored
    /// source-to-target direction, as `FeynmanDiagram` finalization assigns it. Only
    /// fermion-flow lines draw an arrow: forward for [`Orientation::Default`], backward
    /// for [`Orientation::Reversed`], none when undirected.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::SceneOptions;
    /// use feynkit_model::Model;
    /// use linnet::half_edge::involution::Orientation;
    /// let model = Model::phi4();
    /// let phi = model.particle_by_id(model.particle_id("phi")?)?;
    /// let options = SceneOptions::default();
    /// let drawing = options.particle_drawing(phi, &model, Orientation::Undirected);
    /// assert_eq!(drawing.flow, None);
    /// assert_eq!(drawing.momentum, options.momentum_arrows);
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    #[must_use]
    pub fn particle_drawing(
        &self,
        particle: &Particle,
        model: &Model,
        orientation: Orientation,
    ) -> EdgeDrawing {
        let style = particle.line_style(model);
        let base = Stroke {
            paint: if style.charged { ACCENT } else { INK }.to_owned(),
            width: if style.massive { 1.55 } else { 1.0 },
            dash: match style.kind {
                // `dashed` is (0.1em, 0.45em) at the 9pt drawing text size.
                LineKind::Dashed => Dash::Dashed(0.9, 4.05),
                LineKind::Dotted => Dash::Dotted,
                _ => Dash::Solid,
            },
            round_cap: true,
        };
        let pattern = match style.kind {
            LineKind::Wave => Some(Pattern::Wave {
                amplitude: 0.14,
                wavelength: 0.55,
            }),
            LineKind::Coil => Some(Pattern::Coil {
                amplitude: 0.15,
                wavelength: 0.45,
                longitudinal_scale: 1.4,
            }),
            LineKind::Zigzag => Some(Pattern::Zigzag {
                amplitude: 0.14,
                wavelength: 0.55,
            }),
            _ => None,
        };

        EdgeDrawing {
            stroke: base,
            pattern,
            flow: if style.fermion_flow {
                match orientation {
                    Orientation::Default => Some(true),
                    Orientation::Reversed => Some(false),
                    Orientation::Undirected => None,
                }
            } else {
                None
            },
            momentum: self.momentum_arrows,
            momentum_offset: self.momentum_arrow_offset,
            split_gap: 0.0,
            label: None,
            source_label: None,
            sink_label: None,
            details: Details::default(),
        }
    }

    /// A process is a star graph with a finite interaction region.
    /// Incoming and outgoing slices preserve their external-state order.
    /// Leg `k`, counting incoming legs first, has the one half-edge `k` at the
    /// process; [`Self::show_half_edge_index`] and
    /// [`Self::show_tensor_indices`] label it as [`Self::half_edge_label`] does.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::SceneOptions;
    /// use feynkit_model::Model;
    /// let model = Model::phi4();
    /// let phi = model.particle_id("phi")?;
    /// let scene = SceneOptions::default().process_scene(
    ///     &model, &[phi, phi], &[phi, phi], &Default::default(),
    /// )?;
    /// assert_eq!(scene.edges.len(), 4);
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns a model error for unknown particle IDs,
    /// [`DiagramError::SceneConfiguration`] for invalid drawing settings, or the
    /// errors of [`Self::half_edge_label`] for tensor index labels.
    pub fn process_scene(
        &self,
        model: &Model,
        incoming: &[ParticleId],
        outgoing: &[ParticleId],
        config: &Config,
    ) -> Result<Scene, DiagramError> {
        let node = TypstNodeSpec {
            name: Some("process".into()),
            index: Some(0),
            data: None,
            pos: None,
            statements: BTreeMap::from([
                ("pos".into(), "0,0".into()),
                ("pin".into(), "x:0,y:0".into()),
            ]),
        };
        let mut scene = Scene {
            graph: TypstGraphSpec {
                name: None,
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: vec![node],
                edges: vec![],
            },
            nodes: vec![NodeDrawing {
                // A compact interaction region: about 1.15 drawing units
                // (≈ 15.5pt at 13.5pt per unit), so the schematic reads as
                // legs meeting a blob rather than a blob with stubs.
                radius: PROCESS_BLOB_RADIUS,
                label_padding: Some(0.25),
                label: None,
                rectangular: false,
                fill: "url(#linnest-process-hatch)".into(),
                literal_fill: false,
                stroke: Stroke {
                    paint: INK.into(),
                    width: 0.7,
                    dash: Dash::Dashed(3.0, 3.0),
                    round_cap: false,
                },
                details: [("title", "Process")].into_iter().collect(),
            }],
            edges: vec![],
            preamble: format!("#set text(size: 10pt, fill: rgb({INK:?}))"),
            title: None,
            pages: vec![],
            layout: self.layout.clone(),
            label_feedback: self.label_feedback,
            layout_passes: Vec::new(),
            layout_edges: None,
            overlays: SceneOverlays::default(),
            svg_theme: Some(themed_svg),
        };
        // The legs share one pool of index labels, as the half-edges of a diagram.
        let mut legs = Vec::new();
        for (flow, particles) in [(Flow::Sink, incoming), (Flow::Source, outgoing)] {
            for id in particles {
                legs.push((model.particle_by_id(*id)?, flow));
            }
        }
        let labels = self.index_labels(legs.iter().enumerate().flat_map(
            |(hedge, (particle, flow))| {
                let indices = particle.half_edge_tensor_indices(*flow);
                indices.into_iter().map(move |slot| (hedge, slot))
            },
        ))?;
        for (is_incoming, particles) in [(true, incoming), (false, outgoing)] {
            for (rank, id) in particles.iter().enumerate() {
                let index = scene.edges.len();
                let particle = model.particle_by_id(*id)?;
                let direction = if particle.antiparticle == *id {
                    Orientation::Undirected
                } else if particle.is_antiparticle() {
                    Orientation::Reversed
                } else {
                    Orientation::Default
                };
                let orientation = orientation_name(direction);
                let end = TypstEndpointSpec {
                    node: 0,
                    statement: None,
                    id: Some(index),
                    data: None,
                    port_label: None,
                    compass: None,
                    in_subgraph: false,
                    route_points: vec![],
                };
                let (source, sink) = if is_incoming {
                    (None, Some(end))
                } else {
                    (Some(end), None)
                };
                scene.graph.edges.push(TypstEdgeSpec {
                    name: None,
                    source,
                    sink,
                    data: None,
                    orientation: Some(orientation.into()),
                    flow: None,
                    id: Some(index),
                    pos: None,
                    statements: BTreeMap::new(),
                });
                let mut drawing = self.particle_drawing(particle, model, direction);
                if self.show_particle {
                    drawing.label = Some(scene.pages.len());
                    let mut label = Self::particle_label(particle);
                    label.typst = label.typst.map(|typst| format!("[$ {typst} $]"));
                    scene.pages.push(label);
                }
                // Each leg's one half-edge, at the process, carries the
                // endpoint ID: incoming legs end there, outgoing legs start.
                let hedge_key = if is_incoming {
                    "sink-hedge"
                } else {
                    "source-hedge"
                };
                let (_, flow) = legs[index];
                let indices = self.half_edge_indices(Some(particle), flow);
                if let Some(label) = self.half_edge_label_in(&labels, &indices, index)? {
                    let page = Some(scene.pages.len());
                    scene.pages.push(label);
                    if is_incoming {
                        drawing.sink_label = page;
                    } else {
                        drawing.source_label = page;
                    }
                }
                drawing.details = [
                    ("particle", Value::from(particle.name.clone())),
                    ("pdg", particle.pdg_code.into()),
                    (
                        "external-state",
                        if is_incoming { "incoming" } else { "outgoing" }.into(),
                    ),
                    ("external-index", rank.into()),
                    (hedge_key, index.into()),
                ]
                .into_iter()
                .collect();
                labels.inspect(&mut drawing.details, particle, index, flow);
                scene.edges.push(drawing);
            }
        }
        config
            .apply(&mut scene)
            .map_err(DiagramError::SceneConfiguration)?;
        // A process has a finite interaction region, not a point vertex. Place
        // straight legs around its final styled radius, leaving visible line
        // outside even when the caller enlarges the blob. Mixed states occupy
        // opposite semicircles in input order; one-sided states use the full ring.
        let reach = process_leg_reach(scene.nodes[0].radius);
        let mixed = !incoming.is_empty() && !outgoing.is_empty();
        for (index, edge) in scene.graph.edges.iter_mut().enumerate() {
            let is_incoming = index < incoming.len();
            let (rank, count) = if is_incoming {
                (index, incoming.len())
            } else {
                (index - incoming.len(), outgoing.len())
            };
            let angle = process_leg_angle(mixed, rank, count);
            let x = reach * angle.sin() * if is_incoming { -1.0 } else { 1.0 };
            let y = reach * angle.cos();
            edge.statements = [
                ("pos", format!("{x},{y}")),
                ("pin", format!("x:{x},y:{y}")),
                ("pos-z", "0".into()),
                ("pos-z-mode", "pin".into()),
            ]
            .into_iter()
            .map(|(k, v)| (k.into(), v))
            .collect();
        }
        Ok(scene)
    }
}

/// Default process-blob radius in native drawing units (13.5pt each).
pub(crate) const PROCESS_BLOB_RADIUS: f64 = 1.15;

/// Distance from the blob centre to a pinned external endpoint.
///
/// Small blobs keep a fixed ≈2.15-unit exposed leg; enlarged blobs keep at
/// least 65% of their radius outside the blob so the legs stay visible.
fn process_leg_reach(radius: f64) -> f64 {
    let radius = radius.max(1.0);
    (radius + 2.15).max(radius * 1.65)
}

/// Polar angle, measured from the upward vertical, of one external leg.
///
/// Mixed processes split each state over a half-ring centred on the
/// horizontal: one leg is straight, two form a symmetric 45° "X", three fan at
/// 30°/90°/150°. One-sided states spread evenly over the full ring.
fn process_leg_angle(mixed: bool, rank: usize, count: usize) -> f64 {
    if mixed {
        PI * (rank as f64 + 0.5) / count as f64
    } else {
        TAU * rank as f64 / count as f64
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};
    use std::f64::consts::PI;
    use std::sync::Arc;

    use feynkit_model::{Model, ParticleId};
    use idenso::display::{DisplaySettingsError, TensorDisplayMode, TensorDisplaySettings};
    use idenso::tensor::SymbolicTensor;
    use linnest::svg::{Config, Dash, Details, HALF_EDGE_INK, Scene};
    use linnet::half_edge::involution::{Flow, Hedge};
    use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};
    use serde_json::{Value, json};
    use spenso::structure::representation::{Minkowski, RepName};
    use spenso::tensor_symbol;
    use symbolica::atom::Atom;
    use symbolica::function;

    use crate::{DiagramEndpoint, DiagramError, DiagramHalfEdge, DiagramNumerator};
    use crate::{EdgeId, FeynmanDiagram};

    use super as scene;
    use super::{HIGHLIGHT, INK, OUTSIDE, PROCESS_BLOB_RADIUS};
    use crate::SceneOptions;
    use crate::display::tests as display_tests;
    use crate::half_edge_labels::INDEX_STYLES;

    /// The Typst `:` between a half-edge ID and its indices, as the physics
    /// style of the templates sets it.
    const HALF_EDGE_COLON_TYPST: &str = r#"#h(0.06em) class("normal", :) #h(0.14em)"#;

    #[test]
    fn describes_amplitudes_as_the_typst_layout_prepares_them() {
        let diagram = display_tests::one_loop();
        let scene = diagram
            .to_scene(None, &BTreeSet::new(), None, &SceneOptions::default())
            .unwrap();
        // Incoming legs start in the left group and outgoing legs in the right
        // one, every external endpoint at raw depth zero.
        assert_eq!(scene.graph.nodes.len(), 2);
        let statements = |edge: usize| &scene.graph.edges[edge].statements;
        assert_eq!(statements(0)["pin"], "x:@-left");
        assert_eq!(statements(0)["pos"], "-10,0");
        assert_eq!(statements(3)["pin"], "x:@+right");
        assert_eq!(statements(3)["pos-z-mode"], "pin");
        assert!(statements(1).is_empty());
        // Massive scalars are dashed 1.55pt ink lines without arrowheads.
        let scalar = &scene.edges[1];
        assert_eq!(scalar.stroke.paint, INK);
        assert_eq!(scalar.stroke.width, 1.55);
        assert_eq!(scalar.stroke.dash, Dash::Dashed(0.9, 4.05));
        assert_eq!(
            (scalar.pattern, scalar.flow, scalar.momentum),
            (None, None, false)
        );
        // Every edge shares one particle label; the name stays outside the SVG.
        assert_eq!(scene.pages.len(), 1);
        assert_eq!(
            scene.pages[0].mathml,
            "<mrow><mrow><mi>φ</mi></mrow></mrow>"
        );
        assert_eq!(scene.pages[0].typst.as_deref(), Some("[$ \"phi\" $]"));
        assert!(scene.edges.iter().all(|edge| edge.label == Some(0)));
        assert!(scene.title.is_none());
        // Inspection names the diagram's native half-edges.
        let native = |endpoint| {
            diagram
                .half_edge_id(DiagramHalfEdge {
                    edge: EdgeId(1),
                    endpoint,
                })
                .unwrap()
                .0
        };
        assert_eq!(
            scalar.details.get("source-hedge"),
            Some(&native(DiagramEndpoint::Source).into())
        );
        assert_eq!(
            scalar.details.get("sink-hedge"),
            Some(&native(DiagramEndpoint::Target).into())
        );
        let document = scene.label_document().unwrap();
        assert!(!document.contains("#import"));
        assert!(document.contains("[$ \"phi\" $]"));
    }

    #[test]
    fn labels_momenta_and_highlights_regions() {
        let diagram = display_tests::one_loop();
        let options = SceneOptions {
            momentum_arrows: true,
            momentum_arrow_offset: 0.7,
            ..SceneOptions::default()
        };
        let mut selected = diagram.graph.empty_subgraph::<SuBitGraph>();
        selected.add(Hedge(1));
        let scene = diagram
            .to_scene(Some(&selected), &BTreeSet::new(), None, &options)
            .unwrap();
        // Momenta follow the arrows into the labels; both legs carry the same one.
        assert!(scene.edges.iter().all(|edge| edge.momentum));
        assert!(scene.edges.iter().all(|edge| edge.momentum_offset == 0.7));
        assert_eq!(scene.pages.len(), 3);
        assert_eq!(scene.edges[0].label, scene.edges[3].label);
        let internal = &scene.pages[scene.edges[1].label.unwrap()];
        assert!(internal.typst.as_deref().unwrap().contains("k_0"));
        assert!(
            internal
                .mathml
                .contains("<msub><mi>k</mi><mn>0</mn></msub>")
        );
        // A selected half highlights its edge and vertex; the rest fades.
        assert_eq!(scene.edges[1].stroke.paint, HIGHLIGHT);
        assert_eq!(scene.edges[1].stroke.dash, Dash::Dashed(0.9, 4.05));
        assert_eq!(scene.edges[2].stroke.paint, OUTSIDE);
        assert_eq!(scene.edges[2].stroke.dash, Dash::Dotted);
        assert_eq!(scene.nodes[0].stroke.paint, HIGHLIGHT);
        assert_eq!(scene.nodes[1].stroke.paint, OUTSIDE);
    }

    #[test]
    fn mathml_keeps_routing_signs_and_native_inspection_indices() {
        let diagram = display_tests::one_loop();
        let scene = diagram
            .to_scene(
                None,
                &BTreeSet::new(),
                None,
                &SceneOptions {
                    show_particle: false,
                    show_momentum: Some(true),
                    show_edge_index: true,
                    show_node_index: true,
                    ..Default::default()
                },
            )
            .unwrap();
        for ((id, _, _), edge) in diagram.edges().zip(&scene.edges) {
            let label = &scene.pages[edge.label.unwrap()];
            let momentum = diagram.loop_momentum_basis().edge_signatures[&id].format_momentum();
            assert_eq!(
                label.mathml.matches("<mo>−</mo>").count(),
                momentum.matches('-').count()
            );
            assert_eq!(
                label.mathml.matches("<mo>+</mo>").count(),
                momentum.matches('+').count()
            );
            assert!(label.mathml.contains(&format!(
                "<msub><mi mathvariant=\"normal\">e</mi><mn>{}</mn></msub>",
                id.0
            )));
            assert!(!label.mathml.contains("<math"));
        }
        let external = &scene.pages[scene.edges[0].label.unwrap()];
        assert!(
            external
                .mathml
                .contains("<msub><mi>p</mi><mn>0</mn></msub>")
        );
        for (index, node) in scene.nodes.iter().enumerate() {
            assert_eq!(
                scene.pages[node.label.unwrap()].mathml,
                format!("<msub><mi mathvariant=\"normal\">v</mi><mn>{index}</mn></msub>")
            );
        }
    }

    #[test]
    fn particle_labels_use_the_notation_of_the_model() {
        let bar = |body: &str, stretchy: bool| {
            format!(
                "<mover accent=\"true\">{body}<mo stretchy=\"{stretchy}\">\u{203e}</mo></mover>"
            )
        };
        let power = |body: &str, sign: char| format!("<msup>{body}<mo>{sign}</mo></msup>");
        let ghost = "<mover accent=\"true\"><mi>g</mi><mo stretchy=\"false\">˜</mo></mover>";
        let standard = Model::standard_model();
        let neutrino = format!("<msub>{}<mi>μ</mi></msub>", bar("<mi>ν</mi>", true));
        for (model, name, expected) in [
            (&Model::phi4(), "phi", "<mi>φ</mi>".to_owned()),
            (&Model::scalar_qed(), "phi+", power("<mi>φ</mi>", '+')),
            (&standard, "a", "<mi>γ</mi>".to_owned()),
            (&standard, "Z", "<mi>Z</mi>".to_owned()),
            (&standard, "e-", power("<mi>e</mi>", '−')),
            (&standard, "e+", power("<mi>e</mi>", '+')),
            (&standard, "mu-", power("<mi>μ</mi>", '−')),
            (&standard, "ta+", power("<mi>τ</mi>", '+')),
            (&standard, "W-", power("<mi>W</mi>", '−')),
            (&standard, "d~", bar("<mi>d</mi>", true)),
            (&standard, "vm~", neutrino),
            (&standard, "ghG", ghost.to_owned()),
            (&standard, "ghG~", bar(ghost, false)),
        ] {
            let particle = model.particle_id(name).unwrap();
            let scene = SceneOptions::default()
                .process_scene(model, &[particle], &[], &Default::default())
                .unwrap();
            assert_eq!(scene.pages[0].mathml, format!("<mrow>{expected}</mrow>"));
            // The renderer accepts and measures the label without a fallback.
            assert!(scene.pages[0].estimated_metrics().unwrap().width > 0.0);
        }
        // No particle of the model falls back to its identifier.
        for particle in standard.particles() {
            assert!(particle.mathml_label().is_some(), "{}", particle.name);
        }
    }

    #[test]
    fn process_mathml_escapes_names_and_keeps_custom_typst_vector_only() {
        let diagram = display_tests::one_loop();
        let mut definition: Value = serde_json::from_str(
            &diagram
                .model()
                .to_json()
                .unwrap()
                .replace("\"phi\"", "\"p<&\""),
        )
        .unwrap();
        // A name beyond the notation of ordinary labels must not reach the output.
        definition["particles"][0]["texname"] = r"\href{x}{p<&}".into();
        definition["particles"][0]["typstname"] = "overline(phi)_\"custom\"".into();
        let model = Model::from_json(&definition.to_string()).unwrap();
        let particle = model.particle_id("p<&").unwrap();
        let scene = SceneOptions::default()
            .process_scene(&model, &[particle], &[particle], &Default::default())
            .unwrap();
        assert!(matches!(
            SceneOptions::default().process_scene(
                &model,
                &[ParticleId::from_index(usize::MAX)],
                &[],
                &Default::default(),
            ),
            Err(DiagramError::Model(_))
        ));
        assert_eq!(scene.pages.len(), 2);
        for label in &scene.pages {
            assert_eq!(label.mathml, "<mtext>p&lt;&amp;</mtext>");
            assert_eq!(
                label.typst.as_deref(),
                Some("[$ overline(phi)_\"custom\" $]")
            );
        }
    }

    #[test]
    fn process_legs_label_their_half_edge_at_the_process() {
        let model = Model::standard_model();
        let quark = model.particle_id("u").unwrap();
        let gluon = model.particle_id("g").unwrap();
        let scene = |show_half_edge_index, show_tensor_indices| {
            SceneOptions {
                show_half_edge_index,
                show_tensor_indices,
                show_particle: false,
                ..SceneOptions::default()
            }
            .process_scene(&model, &[quark], &[gluon], &Default::default())
            .unwrap()
        };
        let typst = |scene: &Scene, page: Option<usize>| {
            page.and_then(|page| scene.pages[page].typst.clone())
        };
        let label = |body: &str| {
            Some(format!(
                "text(size: 0.60em, fill: rgb({HALF_EDGE_INK:?}))[$ {body} $]"
            ))
        };

        let plain = scene(false, false);
        assert!(plain.pages.is_empty());
        // The incoming quark ends at the process; the outgoing gluon starts there.
        let ids = scene(true, false);
        let (incoming, outgoing) = (&ids.edges[0], &ids.edges[1]);
        assert_eq!((incoming.source_label, outgoing.sink_label), (None, None));
        assert_eq!(typst(&ids, incoming.sink_label), label("h_(0)"));
        assert_eq!(typst(&ids, outgoing.source_label), label("h_(1)"));
        // Inspection identities name the labelled half-edges.
        assert_eq!(incoming.details.get("sink-hedge"), Some(&Value::from(0)));
        assert_eq!(outgoing.details.get("source-hedge"), Some(&Value::from(1)));

        // Indices print as Spenso prints `hedge(k, 1)`: half-edges 0 and 1 take the
        // first and second letters of each palette.
        let both = scene(true, true);
        assert_eq!(
            typst(&both, both.edges[0].sink_label),
            label(&format!("h_(0) {HALF_EDGE_COLON_TYPST} a, i"))
        );
        assert_eq!(
            typst(&both, both.edges[1].source_label),
            label(&format!("h_(1) {HALF_EDGE_COLON_TYPST} italic(ν), b"))
        );
    }

    fn leg_positions(scene: &Scene) -> Vec<(f64, f64)> {
        scene
            .graph
            .edges
            .iter()
            .map(|edge| {
                let (x, y) = edge.statements["pos"].split_once(',').unwrap();
                (x.parse().unwrap(), y.parse().unwrap())
            })
            .collect()
    }

    #[test]
    fn process_blob_defaults_to_compact_radius_with_balanced_legs() {
        let model = Model::phi4();
        let phi = model.particle_id("phi").unwrap();
        let options = SceneOptions::default();
        let scene = options
            .process_scene(&model, &[phi, phi], &[phi, phi], &Default::default())
            .unwrap();
        assert_eq!(scene.nodes[0].radius, PROCESS_BLOB_RADIUS);
        assert_eq!(PROCESS_BLOB_RADIUS, 1.15);
        let reach = scene::process_leg_reach(PROCESS_BLOB_RADIUS);
        assert!((reach - 3.3).abs() < 1e-12);
        // About two drawing units of exposed line beyond the blob.
        assert!((2.0..=2.2).contains(&(reach - PROCESS_BLOB_RADIUS)));
        let legs = leg_positions(&scene);
        assert_eq!(legs.len(), 4);
        for &(x, y) in &legs {
            assert!((x.hypot(y) - reach).abs() < 1e-9);
            // 2 -> 2 is a symmetric 45° X: equal horizontal and vertical spans.
            assert!((x.abs() - y.abs()).abs() < 1e-9);
        }
        assert!(legs[..2].iter().all(|&(x, _)| x < 0.0));
        assert!(legs[2..].iter().all(|&(x, _)| x > 0.0));
        // Input order runs top to bottom on both sides.
        assert!(legs[0].1 > legs[1].1 && legs[2].1 > legs[3].1);
    }

    #[test]
    fn process_legs_fan_over_half_rings_or_full_ring() {
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
        // Single leg per side is horizontal; three fan at 30°/90°/150°.
        assert!(close(scene::process_leg_angle(true, 0, 1), PI / 2.0));
        assert!(close(scene::process_leg_angle(true, 0, 2), PI / 4.0));
        assert!(close(scene::process_leg_angle(true, 1, 2), 3.0 * PI / 4.0));
        for (rank, degrees) in [30.0, 90.0, 150.0].into_iter().enumerate() {
            assert!(close(
                scene::process_leg_angle(true, rank, 3),
                degrees * PI / 180.0
            ));
        }
        // One-sided states spread evenly over the full ring.
        for rank in 0..4 {
            assert!(close(
                scene::process_leg_angle(false, rank, 4),
                rank as f64 * PI / 2.0
            ));
        }
        // Enlarged blobs keep at least 65% of their radius exposed; tiny radii
        // are clamped to the unit blob.
        assert!(close(scene::process_leg_reach(0.1), 3.15));
        assert!(close(scene::process_leg_reach(5.0), 8.25));
        assert!(close(scene::process_leg_reach(6.0), 9.9));
        for radius in [0.5, 1.15, 2.0, 3.5, 5.0, 10.0] {
            let reach = scene::process_leg_reach(radius);
            assert!(reach - radius.max(1.0) >= 2.15 - 1e-12);
            assert!(reach >= 1.65 * radius - 1e-12);
        }

        let model = Model::phi4();
        let phi = model.particle_id("phi").unwrap();
        let decay = SceneOptions::default()
            .process_scene(&model, &[phi], &[phi, phi], &Default::default())
            .unwrap();
        let legs = leg_positions(&decay);
        assert!(legs[0].1.abs() < 1e-9 && legs[0].0 < 0.0);
        let radial = SceneOptions::default()
            .process_scene(&model, &[], &[phi; 4], &Default::default())
            .unwrap();
        let legs = leg_positions(&radial);
        assert_eq!(legs.len(), 4);
        assert!(legs.iter().all(|&(x, y)| x.is_finite() && y.is_finite()));

        // Real Config overrides: invalid radii are rejected, while tiny/zero/enlarged
        // radii keep finite endpoints with visible leg length.
        for bad in [
            r#"{"drawing":{"node_radius":-1.0}}"#,
            r#"{"drawing":{"node_radius":"NaN"}}"#,
            r#"{"style":{"node-style":{"radius":-0.5}}}"#,
        ] {
            let config = Config::from_json(bad).unwrap();
            assert!(
                matches!(
                    SceneOptions::default().process_scene(
                        &model,
                        &[phi, phi],
                        &[phi, phi],
                        &config
                    ),
                    Err(DiagramError::SceneConfiguration(_))
                ),
                "expected invalid config {bad} to fail"
            );
        }
        for (radius, expected_reach) in [(0.0, 3.15), (0.1, 3.15), (5.0, 8.25)] {
            let config =
                Config::from_json(&format!(r#"{{"drawing":{{"node_radius":{radius}}}}}"#)).unwrap();
            let overridden = SceneOptions::default()
                .process_scene(&model, &[phi, phi], &[phi, phi], &config)
                .unwrap();
            assert!((overridden.nodes[0].radius - radius).abs() < 1e-12);
            let legs = leg_positions(&overridden);
            assert_eq!(legs.len(), 4);
            for &(x, y) in &legs {
                assert!(x.is_finite() && y.is_finite());
                assert!((x.hypot(y) - expected_reach).abs() < 1e-9);
            }
        }
        let span = |axis: fn(&(f64, f64)) -> f64| {
            let values = legs.iter().map(axis).collect::<Vec<_>>();
            values.iter().cloned().fold(f64::MIN, f64::max)
                - values.iter().cloned().fold(f64::MAX, f64::min)
        };
        assert!((span(|p| p.0) - span(|p| p.1)).abs() < 1e-9);
        let vacuum = SceneOptions::default()
            .process_scene(&model, &[], &[], &Default::default())
            .unwrap();
        assert!(vacuum.edges.is_empty());
        assert_eq!(vacuum.nodes[0].radius, PROCESS_BLOB_RADIUS);
    }

    #[test]
    fn half_edge_labels_name_native_half_edges_and_their_indices() {
        let xs = FeynmanDiagram::from_dot(
            Model::qed(),
            r#"digraph qed_xs {
                final_state="e-,e+|e-,e+,a";
                v0 -> v1 [id=0, particle="e-", is_cut=0];
                v0 -> v1 [id=1, particle="e+", is_cut=1];
                v1 -> v2 [id=2, particle="a"];
                v2 -> v3 [id=3, particle="e-"];
                v3 -> v4 [id=4, particle="e-"];
                v4 -> v5 [id=5, particle="e-"];
                v5 -> v2 [id=6, particle="e-"];
                v3 -> v5 [id=7, particle="a"];
                v4 -> v0 [id=8, particle="a"];
            }"#,
        )
        .unwrap();
        let hedge = |edge, endpoint| {
            xs.half_edge_id(DiagramHalfEdge {
                edge: EdgeId(edge),
                endpoint,
            })
            .unwrap()
            .0
        };
        let scene = |show_half_edge_index, show_tensor_indices| {
            xs.to_scene(
                None,
                &BTreeSet::new(),
                None,
                &SceneOptions {
                    show_half_edge_index,
                    show_tensor_indices,
                    momentum_arrows: true,
                    // The graph style names the native half-edge of each index.
                    tensor_display: TensorDisplaySettings {
                        index_style: "graph".to_owned(),
                        ..TensorDisplaySettings::default()
                    },
                    ..SceneOptions::default()
                },
            )
            .unwrap()
        };
        let drawn = |scene: &Scene, edge: usize| -> Vec<(Option<String>, Option<String>)> {
            let typst = |page: Option<usize>| page.map(|p| scene.pages[p].typst.clone().unwrap());
            scene
                .edges
                .iter()
                .filter(|drawing| drawing.details.get("edge") == Some(&edge.into()))
                .map(|drawing| (typst(drawing.source_label), typst(drawing.sink_label)))
                .collect()
        };
        let render_svg = |scene: &Scene| -> String {
            let metrics: Vec<_> = scene
                .title
                .iter()
                .chain(&scene.pages)
                .map(|p| p.estimated_metrics().unwrap())
                .collect();
            let typeset = scene.typeset_mathml(&metrics).unwrap();
            scene.render(&typeset).unwrap()
        };
        let label = |body: String| {
            Some(format!(
                "text(size: 0.60em, fill: rgb({HALF_EDGE_INK:?}))[$ {body} $]"
            ))
        };
        // The graph style subscripts a half-edge's number as Symbolica prints one:
        // a digit as is, longer numbers as text.
        let number = |hedge: usize| {
            if hedge < 10 {
                format!("_({hedge})")
            } else {
                format!(r#"_("{hedge}")"#)
            }
        };
        let (photon_source, photon_sink) = (
            hedge(2, DiagramEndpoint::Source),
            hedge(2, DiagramEndpoint::Target),
        );

        // Off by default: no label pages and no SVG half-edge labels.
        let plain = scene(false, false);
        assert!(
            plain
                .edges
                .iter()
                .all(|edge| edge.source_label.is_none() && edge.sink_label.is_none())
        );
        assert!(!render_svg(&plain).contains(r#"class="linnet-half-edge-label""#));

        // Half-edge IDs alone, and tensor indices alone, use native half-edges.
        assert_eq!(
            drawn(&scene(true, false), 2),
            [(
                label(format!("h_({photon_source})")),
                label(format!("h_({photon_sink})"))
            )]
        );
        assert_eq!(
            drawn(&scene(false, true), 2),
            [(
                label(format!("italic(μ){}", number(photon_source))),
                label(format!("italic(μ){}", number(photon_sink)))
            )]
        );

        // Both modes join the ID and the indices; electrons carry bispinors.
        let both = scene(true, true);
        let electron = hedge(3, DiagramEndpoint::Source);
        assert_eq!(
            drawn(&both, 3)[0].0,
            label(format!(
                "h_({electron}) {HALF_EDGE_COLON_TYPST} a{}",
                number(electron)
            ))
        );
        // Opened initial-state legs keep the half-edges of the sewn connection.
        let (left, right) = (
            hedge(0, DiagramEndpoint::Source),
            hedge(0, DiagramEndpoint::Target),
        );
        let legs = drawn(&both, 0);
        assert_eq!(legs.len(), 2);
        assert!(legs.iter().all(|leg| *leg
            == (
                label(format!(
                    "h_({left}) {HALF_EDGE_COLON_TYPST} a{}",
                    number(left)
                )),
                label(format!(
                    "h_({right}) {HALF_EDGE_COLON_TYPST} a{}",
                    number(right)
                ))
            )));
        // Every native half-edge is drawn once, with its leader: opened legs
        // keep one endpoint each.
        let svg = render_svg(&both);
        for mark in ["label", "leader"] {
            let class = format!(r#"class="linnet-half-edge-{mark}""#);
            assert_eq!(svg.matches(&class).count(), 18, "{mark}s");
            for half in ["source", "sink"] {
                let flow = format!(r#"{class} data-half-edge="{half}""#);
                assert_eq!(svg.matches(&flow).count(), 9, "{half} {mark}s");
            }
        }
    }

    /// A QED cross section whose numerator gives photon half-edge 4 the dimension
    /// `D`.
    fn xs_with_numerator_dimension() -> FeynmanDiagram {
        FeynmanDiagram::from_dot(
            Model::qed(),
            r#"digraph qed_xs {
                final_state="e-,e+|e-,e+,a";
                v1 [numerator="half_edge_labels::N(spenso::mink(D,gammalooprs::hedge(4,1)))"];
                v0 -> v1 [id=0, particle="e-", is_cut=0];
                v0 -> v1 [id=1, particle="e+", is_cut=1];
                v1 -> v2 [id=2, particle="a"];
                v2 -> v3 [id=3, particle="e-"];
                v3 -> v4 [id=4, particle="e-"];
                v4 -> v5 [id=5, particle="e-"];
                v5 -> v2 [id=6, particle="e-"];
                v3 -> v5 [id=7, particle="a"];
                v4 -> v0 [id=8, particle="a"];
            }"#,
        )
        .unwrap()
    }

    /// Every half-edge describes its indices when inspected, whether or not the
    /// drawing labels them and also in a cut drawing. Both opened halves of an
    /// initial state keep the details, of which each links only its own.
    #[test]
    fn every_half_edge_describes_its_indices_when_inspected() {
        let xs = xs_with_numerator_dimension();
        let numerator = xs.numerator().unwrap();
        for show_tensor_indices in [false, true] {
            let options = SceneOptions {
                show_tensor_indices,
                ..SceneOptions::default()
            };
            for scene in [
                xs.to_scene(None, &BTreeSet::new(), None, &options).unwrap(),
                xs.to_cut_scene(&xs.cuts()[0], None, &options).unwrap(),
            ] {
                assert_eq!(scene.edges.len(), 11, "two initial states open");
                for drawing in &scene.edges {
                    let field = |key: &str| drawing.details.get(key).unwrap();
                    let particle = xs.model().particle(field("particle").as_str().unwrap());
                    for (side, flow) in [("source", Flow::Source), ("sink", Flow::Sink)] {
                        let hedge = field(&format!("{side}-hedge")).as_u64().unwrap() as usize;
                        let mut expected = Details::default();
                        xs.half_edge_index_labels(Some(numerator), &options.tensor_display)
                            .inspect(&mut expected, particle.as_ref().unwrap(), hedge, flow);
                        let key = format!("{side}-details");
                        assert_eq!(drawing.details.get(&key), expected.get(&key));
                    }
                }
                let photon = scene
                    .edges
                    .iter()
                    .find(|drawing| drawing.details.get("source-hedge") == Some(&4.into()))
                    .unwrap();
                assert_eq!(
                    photon.details.get("source-details"),
                    Some(&json!({
                        "summary": "a · source · λ",
                        "properties": [["λ", "Lorentz (D)"]],
                        "expanded-properties": [["λ", "mink(D, hedge(4, 1))"]],
                    }))
                );
                assert_eq!(
                    photon.details.get("sink-details"),
                    Some(&json!({
                        "summary": "a · sink · τ",
                        "properties": [["τ", "Lorentz (4)"]],
                        "expanded-properties": [["τ", "mink(4, hedge(5, 1))"]],
                    }))
                );

                // Each drawn half-edge links its own details, and no edge any.
                let metrics: Vec<_> = scene
                    .pages
                    .iter()
                    .map(|page| page.estimated_metrics().unwrap())
                    .collect();
                let svg = scene
                    .render(&scene.typeset_mathml(&metrics).unwrap())
                    .unwrap();
                assert!(!svg.contains("source-details") && !svg.contains("sink-details"));
                for link in svg.split("href=\"").skip(1) {
                    let link = link.split('"').next().unwrap();
                    let Some(half) = link.strip_prefix("#linnet-halfedge-") else {
                        assert!(!link.contains("hedge("), "{link}");
                        continue;
                    };
                    let (hedge, _) = half.split_once('?').unwrap();
                    assert!(link.contains(&format!("hedge({hedge}, 1)")), "{link}");
                    assert_eq!(link.matches("hedge(").count(), 1, "{link}");
                }
            }
        }
    }

    #[test]
    fn process_legs_describe_their_half_edge_when_inspected() {
        let model = Model::qcd();
        let [quark, gluon] = ["u", "g"].map(|name| model.particle_id(name).unwrap());
        let scene = SceneOptions::default()
            .process_scene(&model, &[quark], &[gluon], &Default::default())
            .unwrap();
        let [incoming, outgoing] = [&scene.edges[0].details, &scene.edges[1].details];
        let color = |details: &Value| {
            [
                &details["properties"][1][1],
                &details["expanded-properties"][1][1],
            ]
            .map(Value::clone)
        };
        assert_eq!(
            color(incoming.get("sink-details").unwrap()),
            [
                json!("Color fundamental* (3)"),
                json!("dind(cof(3, hedge(0, 1)))")
            ]
        );
        assert!(incoming.get("source-details").is_none());
        assert_eq!(
            color(outgoing.get("source-details").unwrap()),
            [json!("Color adjoint (8)"), json!("coad(8, hedge(1, 1))")]
        );
        assert!(outgoing.get("sink-details").is_none());
    }

    /// `diagram` with a derived numerator whose fragments do not compose: three
    /// tensors share one index.
    fn with_uncomposable_numerator(diagram: FeynmanDiagram) -> FeynmanDiagram {
        let index = Minkowski {}.new_rep(4).to_symbolic([Atom::num(991)]);
        let [left, right, line] = [
            tensor_symbol!("scene_tests::left"),
            tensor_symbol!("scene_tests::right"),
            tensor_symbol!("scene_tests::line"),
        ]
        .map(|tensor| Arc::new(SymbolicTensor::infer(function!(tensor, index)).unwrap()));
        let vertices: Vec<_> = diagram.vertices().map(|(id, _)| id).take(2).collect();
        let edge = diagram.edges().find(|(_, _, edge)| edge.external.is_none());
        let edge = edge.unwrap().0;
        diagram
            .with_numerator_fragments(vertices.into_iter().zip([left, right]), [(edge, line)])
            .unwrap()
    }

    /// Only the indices of half-edges read the numerator, so a scalar diagram draws
    /// without composing it. One with indices still needs it to label them.
    #[test]
    fn scalar_diagrams_draw_without_composing_their_numerator() {
        let scalar = with_uncomposable_numerator(display_tests::one_loop());
        let indexed = with_uncomposable_numerator(xs_with_numerator_dimension());
        assert!(!scalar.has_half_edge_indices() && indexed.has_half_edge_indices());
        for diagram in [&scalar, &indexed] {
            assert!(diagram.numerator().is_err());
        }
        // A composed numerator would stay in its cell.
        let composable = display_tests::one_loop();
        let composed = |diagram: &FeynmanDiagram| match &diagram.numerator {
            DiagramNumerator::Derived(value) => value.get().is_some(),
            DiagramNumerator::Explicit(_) => true,
        };
        for show_tensor_indices in [false, true] {
            let options = SceneOptions {
                show_tensor_indices,
                ..SceneOptions::default()
            };
            let scene =
                |diagram: &FeynmanDiagram| diagram.to_scene(None, &BTreeSet::new(), None, &options);
            for diagram in [&scalar, &composable] {
                assert!(!composed(diagram));
                let drawn = scene(diagram).unwrap();
                assert!(!composed(diagram));
                assert_eq!(drawn.edges.len(), 4);
                let details = drawn.edges[1].details.get("source-details").unwrap();
                assert_eq!(
                    details["properties"][0],
                    json!(["Indices", "None (scalar)"])
                );
            }
            assert_eq!(scene(&indexed).is_err(), show_tensor_indices);
        }
        assert!(composable.numerator().is_ok() && composed(&composable));
    }

    #[test]
    fn inspection_replaces_invalid_tensor_display_settings() {
        let details = |index_style: &str| {
            let options = SceneOptions {
                tensor_display: TensorDisplaySettings {
                    index_style: index_style.to_owned(),
                    ..TensorDisplaySettings::default()
                },
                ..SceneOptions::default()
            };
            let scene = xs_with_numerator_dimension()
                .to_scene(None, &BTreeSet::new(), None, &options)
                .unwrap();
            let details = scene.edges.into_iter().map(|drawing| drawing.details);
            details.collect::<Vec<_>>()
        };
        assert_eq!(details("greek"), details("alphabet"));
        assert_ne!(details("graph"), details("alphabet"));
    }

    #[test]
    fn invalid_tensor_display_settings_keep_their_structured_error() {
        let options = SceneOptions {
            show_tensor_indices: true,
            tensor_display: TensorDisplaySettings {
                index_style: "greek".to_owned(),
                ..TensorDisplaySettings::default()
            },
            ..SceneOptions::default()
        };
        let model = Model::standard_model();
        let gluon = model.particle("g").unwrap();
        for error in [
            options.half_edge_label(Some(gluon), 4, Flow::Source).err(),
            display_tests::one_loop()
                .to_scene(None, &BTreeSet::new(), None, &options)
                .err(),
        ] {
            assert!(
                matches!(
                    error,
                    Some(DiagramError::TensorDisplay(
                        DisplaySettingsError::IndexStyle
                    ))
                ),
                "{error:?}"
            );
        }
    }

    /// Native half-edge labels print the indices that `to_linnest` hands the Typst
    /// style as trusted `tensor-index-labels`, byte for byte in every index style
    /// and dimension setting, and they read as the printed numerator: a numerator
    /// slot lends the photon half-edge 4 its dimension `D`, and the explicit index
    /// 5, which takes its letter `λ`, moves it to `τ`.
    #[test]
    fn half_edge_indices_match_the_typst_style_and_the_printed_numerator() {
        let numerator =
            r#"half_edge_labels::N(spenso::mink(D,gammalooprs::hedge(4,1)),spenso::mink(4,5))"#;
        let xs = FeynmanDiagram::from_dot(
            Model::qed(),
            &r#"digraph qed_xs {
                final_state="e-,e+|e-,e+,a";
                v1 [numerator="NUMERATOR"];
                v0 -> v1 [id=0, particle="e-", is_cut=0];
                v0 -> v1 [id=1, particle="e+", is_cut=1];
                v1 -> v2 [id=2, particle="a"];
                v2 -> v3 [id=3, particle="e-"];
                v3 -> v4 [id=4, particle="e-"];
                v4 -> v5 [id=5, particle="e-"];
                v5 -> v2 [id=6, particle="e-"];
                v3 -> v5 [id=7, particle="a"];
                v4 -> v0 [id=8, particle="a"];
            }"#
            .replace("NUMERATOR", &numerator.replace('"', "\\\"")),
        )
        .unwrap();
        let photon = DiagramHalfEdge {
            edge: EdgeId(2),
            endpoint: DiagramEndpoint::Source,
        };
        assert_eq!(xs.half_edge_id(photon), Some(Hedge(4)));
        let numerator = xs.numerator().unwrap().expression().clone();
        let prefix = format!("text(size: 0.60em, fill: rgb({HALF_EDGE_INK:?}))[$ ");
        // The index sources of each native half-edge, by style and dimensions.
        let mut native: BTreeMap<usize, BTreeMap<(&str, bool), Vec<String>>> = BTreeMap::new();
        for style in ["alphabet", "graph", "raw"] {
            for show_dimensions in [false, true] {
                let settings = TensorDisplaySettings {
                    index_style: style.to_owned(),
                    show_dimensions,
                    ..TensorDisplaySettings::default()
                };
                let options = SceneOptions {
                    show_tensor_indices: true,
                    tensor_display: settings.clone(),
                    ..SceneOptions::default()
                };
                let scene = xs.to_scene(None, &BTreeSet::new(), None, &options).unwrap();
                let printed = settings.format_atom(&numerator, TensorDisplayMode::Typst);
                for drawing in &scene.edges {
                    for (page, key) in [
                        (drawing.source_label, "source-hedge"),
                        (drawing.sink_label, "sink-hedge"),
                    ] {
                        let Some(page) = page else { continue };
                        let hedge =
                            drawing.details.get(key).and_then(Value::as_u64).unwrap() as usize;
                        let typst = scene.pages[page].typst.as_deref().unwrap();
                        let body = typst
                            .strip_prefix(&prefix)
                            .unwrap()
                            .strip_suffix(" $]")
                            .unwrap();
                        let sources: Vec<_> = body.split(", ").map(str::to_owned).collect();
                        if hedge == 4 {
                            assert!(
                                printed.contains(&sources[0]),
                                "{style}: {sources:?} in {printed}"
                            );
                        }
                        let previous = native
                            .entry(hedge)
                            .or_default()
                            .insert((style, show_dimensions), sources.clone());
                        // Opened initial-state legs repeat the labels of their half-edge.
                        assert!(previous.is_none_or(|previous| previous == sources));
                    }
                }
            }
        }
        assert_eq!(native.len(), 18);
        let photon = &native[&4];
        assert_eq!(photon[&("alphabet", false)], ["italic(τ)"]);
        assert_eq!(
            photon[&("graph", true)],
            [r#"class("normal","mink"_(D))^(italic(μ)_(4))"#]
        );
        assert_eq!(
            photon[&("raw", true)],
            [r#"class("normal","mink"_(D))^(⁴.¹)"#]
        );
        let linnest = xs.to_linnest(None, &BTreeSet::new(), None, "(:)").unwrap();
        // The labels are trusted math content in one top-level dictionary keyed
        // by half-edge ID; endpoint data, which imported graphs control, has none.
        let labels = linnest
            .lines()
            .find_map(|line| line.strip_prefix("#let tensor-index-labels = "))
            .unwrap();
        assert!(!linnest.contains("tensor-indices"));
        assert!(linnest.contains("tensor-index-labels: tensor-index-labels"));
        for (hedge, sources) in &native {
            let styles: Vec<_> = ["alphabet", "graph", "raw"]
                .map(|style| {
                    let settings = [false, true].map(|show_dimensions| {
                        let sources: String = sources[&(style, show_dimensions)]
                            .iter()
                            .map(|source| format!("${source}$,"))
                            .collect();
                        format!("\"{show_dimensions}\": ({sources})")
                    });
                    format!("\"{style}\": ({})", settings.join(", "))
                })
                .into();
            let entry = format!("\"{hedge}\": ({})", styles.join(", "));
            assert!(labels.contains(&entry), "{entry} in {labels}");
            assert!(linnest.contains(&format!("diagram-hedge: {hedge})")));
        }
    }

    #[test]
    fn displayed_half_edge_ids_name_their_inspection_targets() {
        // Edges listed out of ID order: a source/sink walk over edge IDs would
        // number these half-edges differently from the diagram.
        let diagram = FeynmanDiagram::from_dot(
            Model::qed(),
            r#"digraph permuted {
                ext0 [style=invis]; ext1 [style=invis];
                v1 -> ext1 [id=3, particle="e-"];
                v0 -> v1 [id=2, particle="a"];
                v0 -> v1 [id=1, particle="e-"];
                ext0 -> v0 [id=0, particle="e-"];
            }"#,
        )
        .unwrap();
        let native: Vec<[Option<usize>; 2]> = (0..4)
            .map(|edge| {
                [DiagramEndpoint::Source, DiagramEndpoint::Target].map(|endpoint| {
                    diagram
                        .half_edge_id(DiagramHalfEdge {
                            edge: EdgeId(edge),
                            endpoint,
                        })
                        .map(|hedge| hedge.0)
                })
            })
            .collect();
        let mut next = 0;
        let walked: Vec<_> = native
            .iter()
            .map(|ends| {
                ends.map(|end| {
                    end.map(|_| {
                        next += 1;
                        next - 1
                    })
                })
            })
            .collect();
        assert_ne!(native, walked, "the fixture must permute half-edges");

        let options = SceneOptions {
            show_half_edge_index: true,
            ..SceneOptions::default()
        };
        let scene = diagram
            .to_scene(None, &BTreeSet::new(), None, &options)
            .unwrap();
        for drawing in &scene.edges {
            let edge = drawing.details.get("edge").unwrap().as_u64().unwrap() as usize;
            let labels = [drawing.source_label, drawing.sink_label];
            for ((key, page), hedge) in ["source-hedge", "sink-hedge"]
                .into_iter()
                .zip(labels)
                .zip(native[edge])
            {
                assert_eq!(
                    drawing.details.get(key),
                    Some(&hedge.map_or(Value::Null, Into::into)),
                    "edge {edge} {key}"
                );
                assert_eq!(
                    page.map(|page| scene.pages[page].mathml.clone()),
                    hedge.map(|hedge| format!(
                        "<mstyle mathsize=\"60%\"><mrow><msub><mi>h</mi><mn>{hedge}</mn></msub></mrow></mstyle>"
                    )),
                    "edge {edge} {key}"
                );
            }
        }

        // Each SVG label links to the half-edge anchor it names.
        let metrics: Vec<_> = scene
            .title
            .iter()
            .chain(&scene.pages)
            .map(|page| page.estimated_metrics().unwrap())
            .collect();
        let svg = scene
            .render(&scene.typeset_mathml(&metrics).unwrap())
            .unwrap();
        let labels: Vec<_> = svg
            .split(r#"class="linnet-half-edge-label""#)
            .skip(1)
            .map(|label| {
                let (body, rest) = label.split_once("</g>").unwrap();
                let target = rest
                    .strip_prefix(r##"<a href="#linnet-halfedge-"##)
                    .unwrap();
                (body, target.split(['?', '"']).next().unwrap())
            })
            .collect();
        assert_eq!(labels.len(), 6);
        for (body, hedge) in labels {
            // The 60% size sits on `<math>` itself: Firefox sets a scaled inner
            // `<mstyle>` in the 9px `<math>` box, taller than its estimate.
            assert!(
                body.contains(&format!(
                    r#"<math xmlns="http://www.w3.org/1998/Math/MathML" mathsize="60%"><mrow><msub><mi>h</mi><mn>{hedge}</mn></msub></mrow></math>"#
                )),
                "label linked to half-edge {hedge}: {body}"
            );
        }
    }

    #[test]
    fn cross_section_cut_and_arbitrary_cut_scenes_render_cleanly() {
        let model = Model::qed();
        // Forward-scattering QED 2-loop cross-section (e+ e- -> gamma* -> e+ e- + photon exchange).
        let xs = crate::FeynmanDiagram::from_dot(
            model,
            r#"digraph qed_xs {
                final_state="e-,e+|e-,e+,a";
                v0 -> v1 [id=0, particle="e-", is_cut=0];
                v0 -> v1 [id=1, particle="e+", is_cut=1];
                v1 -> v2 [id=2, particle="a"];
                v2 -> v3 [id=3, particle="e-"];
                v3 -> v4 [id=4, particle="e-"];
                v4 -> v5 [id=5, particle="e-"];
                v5 -> v2 [id=6, particle="e-"];
                v3 -> v5 [id=7, particle="a"];
                v4 -> v0 [id=8, particle="a"];
            }"#,
        )
        .unwrap();
        assert!(
            !xs.cuts().is_empty(),
            "QED cross-section should have physical cuts"
        );
        let cut = xs
            .cuts()
            .iter()
            .max_by_key(|c| c.cut.len())
            .unwrap()
            .clone();

        let render_svg = |scene: &Scene| -> String {
            let metrics: Vec<_> = scene
                .title
                .iter()
                .chain(&scene.pages)
                .map(|p| p.estimated_metrics().unwrap())
                .collect();
            let typeset = scene.typeset_mathml(&metrics).unwrap();
            scene.render(&typeset).unwrap()
        };

        // 1. Default cross-section strip: blue IS seam rays + impred-external-length: 2.0.
        let xs_strip_scene = xs
            .to_scene(
                None,
                &BTreeSet::new(),
                None,
                &SceneOptions {
                    momentum_arrows: true,
                    ..SceneOptions::default()
                },
            )
            .unwrap();
        assert_eq!(
            xs_strip_scene.layout.get("impred-external-length"),
            Some(&json!(2.0))
        );
        assert!(xs_strip_scene.overlays.seam_cuts.is_some());
        let xs_strip_svg = render_svg(&xs_strip_scene);
        assert!(xs_strip_svg.contains(linnest::overlays::COLOR_SEAM));

        // 2. Physical cut strip: L hollow / R solid vertices + Option A bare split + red cut ray + blue seam rays.
        let cut_strip_scene = xs
            .to_cut_scene(
                &cut,
                None,
                &SceneOptions {
                    momentum_arrows: true,
                    ..SceneOptions::default()
                },
            )
            .unwrap();
        assert_eq!(cut_strip_scene.overlays.cuts.len(), 1);
        // A physical `DiagramCut` is oriented by its left half-edges: flagged.
        assert!(cut_strip_scene.overlays.cuts[0].flag);
        assert!(cut_strip_scene.nodes.iter().any(|n| n.fill == "#ffffff"));
        assert!(cut_strip_scene.nodes.iter().any(|n| n.fill == INK));
        let cut_strip_svg = render_svg(&cut_strip_scene);
        assert!(cut_strip_svg.contains(linnest::overlays::COLOR_CUT));
        assert!(cut_strip_svg.contains(linnest::overlays::COLOR_SEAM));
        // Viewers find the drawn cut by its physical edges, not their scene indices.
        let cut_edges: BTreeSet<_> = cut.cut.iter().map(|half| half.edge.0).collect();
        assert_ne!(
            cut_edges.iter().copied().collect::<Vec<_>>(),
            cut_strip_scene.overlays.cuts[0].edges
        );
        let cut_edges: Vec<_> = cut_edges.iter().map(usize::to_string).collect();
        let cut_group = format!(r#"data-linnet-cut-edges="{}""#, cut_edges.join(","));
        assert_eq!(cut_strip_svg.matches(&cut_group).count(), 1);

        // 3. Physical cut annulus: canonical conformal annulus + central puncture + blue IS & red FS rays.
        let cut_annulus_scene = xs
            .to_cut_scene(
                &cut,
                None,
                &SceneOptions {
                    momentum_arrows: true,
                    annulus: true,
                    ..SceneOptions::default()
                },
            )
            .unwrap();
        assert!(cut_annulus_scene.overlays.annulus.is_some());
        let cut_annulus_svg = render_svg(&cut_annulus_scene);
        assert_eq!(cut_annulus_svg.matches(&cut_group).count(), 1);
        assert!(cut_annulus_svg.contains(linnest::overlays::COLOR_CUT));
        assert!(cut_annulus_svg.contains(linnest::overlays::COLOR_SEAM));

        // 4. General arbitrary cut (`cut_edges`) on a non-cross-section 1-loop amplitude (auto-widened dashed phi).
        let bubble = display_tests::one_loop();
        let amp_cut_scene = bubble
            .to_scene(
                None,
                &BTreeSet::new(),
                None,
                &SceneOptions {
                    momentum_arrows: true,
                    cut_edges: Some(vec![1, 2]),
                    ..SceneOptions::default()
                },
            )
            .unwrap();
        assert_eq!(amp_cut_scene.overlays.cuts.len(), 1);
        // A plain `cut_edges` list is unoriented: no flag.
        assert!(!amp_cut_scene.overlays.cuts[0].flag);
        let amp_cut_svg = render_svg(&amp_cut_scene);
        assert!(amp_cut_svg.contains(linnest::overlays::COLOR_CUT));

        // 5. Record real ImPrEd + Conformal Wrap LayoutTrace & build upgraded interactive HTML gallery.
        let trace = cut_strip_scene
            .record_layout_trace(&linnest::svg::TraceOptions {
                progress_every: 4,
                max_frames: 72,
                include_annulus_morph: true,
                annulus_morph_frames: 24,
            })
            .unwrap();
        assert!(trace.frames.len() >= 25);
        assert_eq!(trace.frames[0].phase, "EC-planar seed");
        assert_eq!(trace.frames.last().unwrap().phase, "Conformal wrap");
        assert!(trace.overlays.cuts[0].flag);
        // Live half-edges carry the ids of the static `#linnet-halfedge-*` anchors,
        // and opened initial-state halves link back to their physical edge.
        for edge in &trace.edges {
            for (end, half_edge) in [
                (edge.source, edge.source_half_edge),
                (edge.sink, edge.sink_half_edge),
            ] {
                assert_eq!(end.is_some(), half_edge.is_some(), "{edge:?}");
                if let Some(half_edge) = half_edge {
                    let anchor = format!("#linnet-halfedge-{half_edge}?");
                    assert!(cut_strip_svg.contains(&anchor), "{anchor}");
                }
            }
        }
        assert!(trace.edges.iter().any(|edge| edge.link_id.is_some()));
        let amp_trace = amp_cut_scene.live_layout_trace(false).unwrap();
        assert!(!amp_trace.overlays.cuts[0].flag);

        let mut gallery = linnest::svg::HtmlGallery::new("QED Cross-Section — Live Layout & Cuts");
        gallery.options.subtitle = Some(
            "EC-planar → ImPrEd → Conformal wrap · Strip | Annulus | Both linked hover".to_owned(),
        );
        gallery.options.autoplay_trace = true;
        gallery.push(linnest::svg::HtmlCard {
            id: "cut-0".to_owned(),
            title: "Physical cut #0 — live ImPrEd + Conformal Wrap".to_owned(),
            section: Some("Physical cuts".to_owned()),
            subtitle: Some(format!(
                "{} frames · click '■ Final SVG' for Strip / Annulus / Both compare",
                trace.frames.len()
            )),
            tags: vec!["e3".to_owned(), "e5".to_owned(), "annulus".to_owned()],
            views: vec![
                linnest::svg::HtmlView::new("Strip", cut_strip_svg.clone()),
                linnest::svg::HtmlView::new("Annulus", cut_annulus_svg.clone()),
            ],
            trace: Some(trace),
        });
        gallery.push(linnest::svg::HtmlCard {
            id: "xs-overview".to_owned(),
            title: "QED 2-loop cross-section".to_owned(),
            section: Some("Overview".to_owned()),
            subtitle: Some("xs.render() · blue IS seams + external_length=2.0".to_owned()),
            tags: vec!["xs".to_owned(), "2-loop".to_owned()],
            views: vec![linnest::svg::HtmlView::new("Strip", xs_strip_svg.clone())],
            trace: None,
        });
        gallery.push(linnest::svg::HtmlCard {
            id: "amp-cut".to_owned(),
            title: "1-loop scalar bubble cut".to_owned(),
            section: Some("Amplitudes".to_owned()),
            subtitle: Some("cut_edges=[1, 2] · auto-widened dashed phi".to_owned()),
            tags: vec!["e1".to_owned(), "e2".to_owned(), "dashed".to_owned()],
            views: vec![linnest::svg::HtmlView::new("Strip", amp_cut_svg.clone())],
            trace: Some(amp_trace),
        });
        let gallery_html = gallery.render();
        assert!(gallery_html.contains("data-global-view=\"Annulus\""));
        assert!(gallery_html.contains("data-global-view=\"__both__\""));
        assert!(gallery_html.contains("class=\"trace-panel\""));
        assert!(gallery_html.contains("data-linnet-interactive=\"true\""));

        if let Ok(dir) = std::env::var("LINNEST_DUMP_SVG_DIR") {
            let dir = std::path::Path::new(&dir);
            std::fs::create_dir_all(dir).unwrap();
            std::fs::write(dir.join("py-xs-strip.svg"), &xs_strip_svg).unwrap();
            std::fs::write(dir.join("py-cut-strip.svg"), &cut_strip_svg).unwrap();
            std::fs::write(dir.join("py-cut-annulus.svg"), &cut_annulus_svg).unwrap();
            std::fs::write(dir.join("py-amp-cut.svg"), &amp_cut_svg).unwrap();
            std::fs::write(dir.join("linnest-gallery-demo.html"), &gallery_html).unwrap();
        }
    }

    /// The SVG of `scene`, with labels typeset from estimated MathML metrics.
    fn render_estimated(scene: &Scene) -> String {
        let metrics: Vec<_> = scene
            .title
            .iter()
            .chain(&scene.pages)
            .map(|page| page.estimated_metrics().unwrap())
            .collect();
        scene
            .render(&scene.typeset_mathml(&metrics).unwrap())
            .unwrap()
    }

    /// The label boxes `[left, top, width, height]` of a native SVG drawing, in
    /// points: each label is a translated top-level `foreignObject`.
    fn label_boxes(svg: &str) -> Vec<[f64; 4]> {
        svg.split(r#"transform="translate("#)
            .skip(1)
            .filter_map(|group| {
                let (at, rest) = group.split_once(r#")"><foreignObject x="0" y="0" width=""#)?;
                let (width, rest) = rest.split_once(r#"" height=""#)?;
                let (x, y) = at.split_once(' ')?;
                let height = rest.split('"').next()?;
                Some([x, y, width, height].map(|value| value.parse().unwrap()))
            })
            .collect()
    }

    /// The pairs of label boxes of `boxes` (see [`label_boxes`]) that overlap by
    /// more than 0.05pt on both axes.
    fn overlapping_labels(boxes: &[[f64; 4]]) -> Vec<([f64; 4], [f64; 4])> {
        let mut overlaps = Vec::new();
        for (at, a) in boxes.iter().enumerate() {
            for b in &boxes[at + 1..] {
                let overlap = |axis: usize| {
                    (a[axis] + a[axis + 2]).min(b[axis] + b[axis + 2]) - a[axis].max(b[axis])
                };
                if overlap(0) > 0.05 && overlap(1) > 0.05 {
                    overlaps.push((*a, *b));
                }
            }
        }
        overlaps
    }

    #[test]
    fn crowded_cross_section_labels_do_not_overlap() {
        // Forward scattering e+ e- -> photon -> d d~ g with every half-edge ID
        // and tensor index: 18 half-edge labels beside 11 particle labels, in
        // every index style.
        let xs = FeynmanDiagram::from_dot(
            Model::standard_model(),
            r#"digraph ee_ddx_xs {
                final_state="e-,e+|d,d~,g";
                v0 -> v1 [id=0, particle="e-", is_cut=0];
                v0 -> v1 [id=1, particle="e+", is_cut=1];
                v1 -> v2 [id=2, particle="a"];
                v2 -> v3 [id=3, particle="d"];
                v3 -> v4 [id=4, particle="d"];
                v4 -> v5 [id=5, particle="d"];
                v5 -> v2 [id=6, particle="d"];
                v3 -> v5 [id=7, particle="g"];
                v4 -> v0 [id=8, particle="a"];
            }"#,
        )
        .unwrap();
        let cut = xs.cuts().iter().max_by_key(|cut| cut.cut.len()).unwrap();
        let none = BTreeSet::new();
        let mut overlaps = Vec::new();
        for style in INDEX_STYLES {
            let strip = SceneOptions {
                show_half_edge_index: true,
                show_tensor_indices: true,
                tensor_display: TensorDisplaySettings {
                    index_style: style.to_owned(),
                    ..TensorDisplaySettings::default()
                },
                ..SceneOptions::default()
            };
            let annulus = SceneOptions {
                annulus: true,
                ..strip.clone()
            };
            for (layout, scene) in [
                ("strip", xs.to_scene(None, &none, None, &strip)),
                ("annulus", xs.to_scene(None, &none, None, &annulus)),
                ("cut strip", xs.to_cut_scene(cut, None, &strip)),
                ("cut annulus", xs.to_cut_scene(cut, None, &annulus)),
            ] {
                let boxes = label_boxes(&render_estimated(&scene.unwrap()));
                assert_eq!(boxes.len(), 29, "{style} {layout}");
                for (a, b) in overlapping_labels(&boxes) {
                    overlaps.push(format!("{style} {layout}: labels {a:?} and {b:?}"));
                }
            }
        }
        assert!(
            overlaps.is_empty(),
            "overlapping labels:\n{}",
            overlaps.join("\n")
        );
    }

    /// The QCD vertex correction to d d~ -> photon with every half-edge ID and
    /// tensor index, in every index style with and without dimensions: nine
    /// half-edge labels around three vertices beside six particle labels. With
    /// dimensions, a quark label such as `h₀ : (bis₄)_{a_0}, (cof₃*)_{i_0}`
    /// is about 70pt wide, and the labels of the incoming quark, the outgoing
    /// quark and the gluon crowd its first vertex; the labels of `h₀` and `h₃`
    /// once covered each other there by 52.6 x 14.4pt.
    #[test]
    fn vertex_correction_labels_with_dimensions_do_not_overlap() {
        let diagram = FeynmanDiagram::from_dot(
            Model::standard_model(),
            r#"digraph ddx_a {
                e0 [style=invis]; e1 [style=invis]; e2 [style=invis];
                e0 -> v0 [particle="d"];
                v1 -> e1 [particle="d"];
                v0 -> v2 [particle="d"];
                v2 -> v1 [particle="d"];
                v0 -> v1 [particle="g"];
                v2 -> e2 [particle="a"];
            }"#,
        )
        .unwrap();
        let none = BTreeSet::new();
        let mut overlaps = Vec::new();
        for style in INDEX_STYLES {
            for show_dimensions in [false, true] {
                let options = SceneOptions {
                    show_half_edge_index: true,
                    show_tensor_indices: true,
                    tensor_display: TensorDisplaySettings {
                        index_style: style.to_owned(),
                        show_dimensions,
                        ..TensorDisplaySettings::default()
                    },
                    ..SceneOptions::default()
                };
                let scene = diagram.to_scene(None, &none, None, &options).unwrap();
                if show_dimensions {
                    // The subscripted dimension and the attached lower index
                    // stay apart: `(bis₄)_{a_0}`.
                    let fenced = r#"<mo stretchy="false">(</mo></mrow><msub><mi>bis</mi>"#;
                    assert!(
                        scene.pages.iter().any(|page| page.mathml.contains(fenced)),
                        "{style}"
                    );
                }
                let boxes = label_boxes(&render_estimated(&scene));
                assert_eq!(boxes.len(), 15, "{style} {show_dimensions}");
                for (a, b) in overlapping_labels(&boxes) {
                    overlaps.push(format!("{style} {show_dimensions}: labels {a:?} and {b:?}"));
                }
            }
        }
        assert!(
            overlaps.is_empty(),
            "overlapping labels:\n{}",
            overlaps.join("\n")
        );
    }

    /// Assert that `svg` carries one copy of the light and dark palette.
    fn assert_themed(svg: &str) {
        assert!(
            svg.starts_with(r#"<svg class="feynkit-diagram-svg""#),
            "{svg}"
        );
        assert_eq!(svg.matches("<style>").count(), 1);
        for marker in [
            "--feynkit-surface:",
            "@media(prefers-color-scheme:dark)",
            r#":is(.dark,[data-theme="dark"],[data-jp-theme-light="false"]) .feynkit-diagram-svg"#,
            r#".feynkit-diagram-svg[data-theme="dark"]"#,
            r##".feynkit-diagram-svg [stroke="#3d2645"]{stroke:var(--feynkit-ink,#3d2645);}"##,
            ".feynkit-diagram-svg .linnet-math-label{color:var(--feynkit-ink)}",
        ] {
            assert!(svg.contains(marker), "missing {marker}");
        }
        assert_eq!(scene::themed_svg(svg.to_owned()), svg);
    }

    #[test]
    fn native_scenes_render_themed_svg() {
        let options = SceneOptions {
            show_half_edge_index: true,
            show_tensor_indices: true,
            ..SceneOptions::default()
        };
        let scene = display_tests::one_loop()
            .to_scene(None, &BTreeSet::new(), None, &options)
            .unwrap();
        let svg = render_estimated(&scene);
        assert_themed(&svg);
        // Half-edge labels use the secondary ink, light and dark.
        assert!(svg.contains(r#"class="linnet-half-edge-label""#));
        assert!(svg.contains(
            ".feynkit-diagram-svg .linnet-half-edge-label .linnet-math-label{color:var(--feynkit-half-edge)}"
        ));
        assert!(svg.contains(&format!("--feynkit-half-edge:{HALF_EDGE_INK};")));
        assert!(svg.contains("--feynkit-half-edge:#cbb8d9;"));
        // Their leaders' hairlines and dots follow the half-edge ink, and the
        // dots' halos the surface.
        let leaders = svg.matches(r#"<g class="linnet-half-edge-leader""#).count();
        assert!(leaders > 0);
        assert_eq!(
            leaders,
            svg.matches(r#"class="linnet-half-edge-label""#).count()
        );
        for (paint, color, name) in [
            ("stroke", HALF_EDGE_INK, "half-edge"),
            ("fill", HALF_EDGE_INK, "half-edge"),
            ("stroke", "#ffffff", "surface"),
        ] {
            assert!(svg.contains(&format!(r#"{paint}="{color}""#)));
            let rule = format!(".feynkit-diagram-svg [{paint}=\"{color}\"]");
            let themed = format!("{{{paint}:var(--feynkit-{name},{color});}}");
            assert!(
                svg.split(&rule).skip(1).any(|rest| rest
                    .trim_start_matches(":where(:not([data-linnet-literal-fill]))")
                    .starts_with(&themed)),
                "{paint}=\"{color}\" does not follow --feynkit-{name}"
            );
        }
        let leader = svg
            .split(r#"<g class="linnet-half-edge-leader""#)
            .nth(1)
            .and_then(|rest| rest.split("</g>").next())
            .unwrap();
        assert!(leader.contains(&format!(
            r#"stroke="{HALF_EDGE_INK}" stroke-width="0.55" stroke-opacity="0.65""#
        )));
        assert!(leader.contains(&format!(
            r##"fill="{HALF_EDGE_INK}" stroke="#ffffff" stroke-width="0.45""##
        )));
        // Leaders let clicks through by attribute and, should a sanitizer drop
        // it, by style; drawings without leaders need no such rule.
        assert!(leader.contains(r#"pointer-events="none""#));
        let transparent = ".feynkit-diagram-svg .linnet-half-edge-leader{pointer-events:none}";
        assert_eq!(svg.matches(transparent).count(), 1);
        assert!(!scene::themed_svg(r#"<svg viewBox="0 0 1 1"/>"#.to_owned()).contains(transparent));

        // Process schematics are themed too, their hatching included.
        let model = Model::phi4();
        let phi = model.particle_id("phi").unwrap();
        let process = SceneOptions::default()
            .process_scene(&model, &[phi, phi], &[phi, phi], &Default::default())
            .unwrap();
        let svg = render_estimated(&process);
        assert_themed(&svg);
        assert!(svg.contains(r##"<pattern id="linnest-process-hatch""##));
        assert!(svg.contains(r##"stroke="#3d2645" stroke-width="0.35""##));

        // Typst documents keep their own class and are themed once.
        // Their half-edge leader hairlines carry the leader ink's alpha.
        let typst = r##"<svg class="typst-doc" viewBox="0 0 1 1"><path fill="#6d597a"/><path stroke="#6d597aa6"/></svg>"##;
        let themed = scene::themed_svg(typst.to_owned());
        assert!(themed.starts_with(r#"<svg class="feynkit-diagram-svg typst-doc""#));
        assert!(themed.contains(
            r##".feynkit-diagram-svg [fill="#6d597a"]:where(:not([data-linnet-literal-fill])){fill:var(--feynkit-half-edge,#6d597a);}"##
        ));
        assert!(themed.contains(
            r##".feynkit-diagram-svg [stroke="#6d597aa6"]{stroke:var(--feynkit-half-edge-leader,#6d597aa6);}"##
        ));
        assert!(themed.contains("--feynkit-half-edge-leader:#cbb8d9a6;"));
        assert_eq!(scene::themed_svg(themed.clone()), themed);
    }

    #[test]
    fn themed_svg_merges_root_class_tokens() {
        let body = r##"<path fill="#3d2645"/></svg>"##;
        let themed_root = |root: &str| {
            let themed = scene::themed_svg(format!("{root}{body}"));
            let tag = &themed[..=themed
                .find("><style>")
                .expect("the theme style follows the root")];
            assert_eq!(themed.matches("<style>").count(), 1, "{themed}");
            assert_eq!(
                scene::themed_svg(themed.clone()),
                themed,
                "theming is idempotent"
            );
            tag.to_owned()
        };
        // Single quotes keep one class attribute.
        assert_eq!(
            themed_root("<svg class='typst-doc' viewBox='0 0 1 1'>"),
            "<svg class='feynkit-diagram-svg typst-doc' viewBox='0 0 1 1'>"
        );
        // A class after other attributes, an empty class, and a `>` in a value.
        assert_eq!(
            themed_root(r#"<svg data-note="a > b" class="typst-doc">"#),
            r#"<svg data-note="a > b" class="feynkit-diagram-svg typst-doc">"#
        );
        assert_eq!(
            themed_root(r#"<svg class="">"#),
            r#"<svg class="feynkit-diagram-svg">"#
        );
        assert_eq!(themed_root("<svg>"), r#"<svg class="feynkit-diagram-svg">"#);
        // Only a whole class token counts as themed.
        assert_eq!(
            themed_root(r#"<svg class="feynkit-diagram-svg-preview">"#),
            r#"<svg class="feynkit-diagram-svg feynkit-diagram-svg-preview">"#
        );
        // An SVG themed elsewhere, with the class not leading, stays as it is.
        for root in [
            r#"<svg class="typst-doc feynkit-diagram-svg">"#,
            "<svg class='typst-doc\tfeynkit-diagram-svg'>",
        ] {
            let svg = format!("{root}{body}");
            assert_eq!(scene::themed_svg(svg.clone()), svg);
        }
    }

    #[test]
    fn theme_fills_spare_literal_node_fills() {
        let css = scene::paint_theme(&[("surface", "#ffffff", "#18181b")]);
        assert!(css.contains(
            r##".feynkit-diagram-svg [fill="#ffffff"]:where(:not([data-linnet-literal-fill])){fill:var(--feynkit-surface,#ffffff);}"##
        ));
        assert!(css.contains(
            r##".feynkit-diagram-svg [stroke="#ffffff"]{stroke:var(--feynkit-surface,#ffffff);}"##
        ));
        assert!(!css.contains(r##"[fill="#ffffff"]{"##), "{css}");

        // A literal white node renders with the marker the selectors exclude.
        let mut scene = display_tests::one_loop()
            .to_scene(None, &BTreeSet::new(), None, &SceneOptions::default())
            .unwrap();
        scene.nodes[0].fill = "#ffffff".to_owned();
        scene.nodes[0].literal_fill = true;
        let svg = render_estimated(&scene);
        assert_themed(&svg);
        assert!(svg.contains(r#"data-linnet-literal-fill="true""#), "{svg}");
        assert!(svg.contains(r##"[fill="#ffffff"]:where(:not([data-linnet-literal-fill]))"##));
    }

    #[test]
    fn svg_style_finds_the_root_past_the_prolog_and_opens_empty_roots() {
        // Comments, processing instructions and declarations before the root,
        // even ones mentioning `<svg>` or unbalanced brackets inside a DOCTYPE
        // comment/PI, are not the root.
        let prolog = "<?xml version=\"1.0\"?><!-- <svg> -->\n<!DOCTYPE svg [<!ENTITY a \"<svg>\"><!-- [ --><?pi [ ?>]>";
        let svg = format!(r#"{prolog}<svg viewBox="0 0 1 1"><g/></svg>"#);
        assert_eq!(
            scene::with_svg_style(svg, "g{}"),
            format!(r#"{prolog}<svg viewBox="0 0 1 1"><style>g{{}}</style><g/></svg>"#)
        );
        let themed = scene::themed_svg(r#"<!-- <svg> --><svg viewBox="0 0 1 1"/>"#.to_owned());
        assert!(
            themed.starts_with(
                r#"<!-- <svg> --><svg class="feynkit-diagram-svg" viewBox="0 0 1 1"><style>"#
            ),
            "{themed}"
        );
        assert!(themed.ends_with("</style></svg>"), "{themed}");
        assert_eq!(scene::themed_svg(themed.clone()), themed);

        // An empty root opens to hold the style, with or without attributes.
        for (root, opened) in [
            ("<svg/>", "<svg><style>g{}</style></svg>"),
            (
                r#"<svg class="foo"/>"#,
                r#"<svg class="foo"><style>g{}</style></svg>"#,
            ),
            (
                "<svg class='a/b' />",
                "<svg class='a/b' ><style>g{}</style></svg>",
            ),
        ] {
            assert_eq!(scene::with_svg_style(root.to_owned(), "g{}"), opened);
        }
        let themed = scene::themed_svg(r#"<svg class="foo"/>"#.to_owned());
        assert!(
            themed.starts_with(r#"<svg class="feynkit-diagram-svg foo"><style>"#),
            "{themed}"
        );
        assert!(themed.ends_with("</style></svg>"), "{themed}");

        // Without an `svg` root, or with an unterminated prolog or a stray
        // `/` in the root tag, the document is left unchanged.
        for unchanged in [
            "<html><svg/></html>",
            "<!-- <svg/>",
            "<svg / >",
            "<svgx/>",
            "<?xml version=\"1.0\"",
        ] {
            assert_eq!(
                scene::with_svg_style(unchanged.to_owned(), "g{}"),
                unchanged
            );
            assert_eq!(scene::themed_svg(unchanged.to_owned()), unchanged);
        }
    }

    #[test]
    fn svg_style_scans_unicode_names_in_the_prolog() {
        // XML names and literals in a DOCTYPE may hold multi-byte characters,
        // which the declaration scan must step through without slicing them.
        let prolog = "<!DOCTYPE svg [<!ENTITY π \"pi\"><!ENTITY é 'é'><!-- ∂ --><?π ∂ ?>]>";
        assert_eq!(
            scene::with_svg_style(format!("{prolog}<svg/>"), "g{}"),
            format!("{prolog}<svg><style>g{{}}</style></svg>")
        );
        let themed = scene::themed_svg(format!("{prolog}<svg/>"));
        assert!(
            themed.starts_with(&format!(
                r#"{prolog}<svg class="feynkit-diagram-svg"><style>"#
            )),
            "{themed}"
        );
        assert!(themed.ends_with("</style></svg>"), "{themed}");
    }
}
