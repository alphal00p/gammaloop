use crate::error;
use crate::graph::PyFeynmanDiagram;
use feynkit_graph::{FeynmanDiagram, SceneOptions};
use feynkit_model::{Model, ModelError, Particle, ParticleId};
use linnest::svg::{Details, LabelSource, Scene};
use linnet_render_py::PyErrExt;
use linnet_render_py::PyRenderSettings;
use pyo3::exceptions::PyValueError;
use serde_json::Value;
use spynso3::display as tensor_display;
use spynso3::display::DisplaySettings;
use symbolica::api::python::PythonExpression;

use crate::render_settings::PyDiagramStyle;
use pyo3::{PyResult, Python};
use std::collections::BTreeMap;
use std::fmt::Write;
use std::mem;

use linnet_render_py::PyDiagramView;

mod tex;
pub(crate) use tex::{tex_to_mathml, text_mathml};

/// Scene indices of a diagram's physical vertices and edges.
///
/// Scenes list vertices and edges in diagram iteration order, which need not
/// match physical IDs: subgraphs and contracted results keep sparse IDs. Each
/// drawing records its physical ID in its `node` or `edge` detail.
pub(crate) struct SceneIndex {
    nodes: BTreeMap<usize, usize>,
    edges: BTreeMap<usize, usize>,
}

impl SceneIndex {
    pub(crate) fn new(scene: &Scene) -> Self {
        fn physical<'a>(
            key: &str,
            details: impl Iterator<Item = &'a Details>,
        ) -> BTreeMap<usize, usize> {
            details
                .enumerate()
                .filter_map(|(index, details)| {
                    let id = details.get(key).and_then(Value::as_u64)?;
                    Some((usize::try_from(id).ok()?, index))
                })
                .collect()
        }
        Self {
            nodes: physical("node", scene.nodes.iter().map(|drawing| &drawing.details)),
            edges: physical("edge", scene.edges.iter().map(|drawing| &drawing.details)),
        }
    }

    /// Scene indices of the drawn physical `vertices`, in order.
    pub(crate) fn nodes<'a>(&self, vertices: impl IntoIterator<Item = &'a usize>) -> Vec<usize> {
        vertices
            .into_iter()
            .filter_map(|vertex| self.nodes.get(vertex).copied())
            .collect()
    }

    /// Physical edge IDs with their scene indices.
    pub(crate) fn edges(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.edges.iter().map(|(&edge, &index)| (edge, index))
    }
}

/// Label each drawn edge with `labels`, by physical edge ID, whatever the
/// style chose, and drop the label pages nothing shows any more.
///
/// Explorers that paint their own edge labels where Rust placed these reserve
/// exactly the room they need. Edges missing from `labels` stay unlabeled.
pub(crate) fn relabel_edges(
    scene: &mut Scene,
    index: &SceneIndex,
    labels: &BTreeMap<usize, LabelSource>,
) {
    for (edge, drawing) in index.edges() {
        scene.edges[drawing].label = labels.get(&edge).map(|label| {
            scene.pages.push(label.clone());
            scene.pages.len() - 1
        });
    }
    let used: Vec<usize> = scene
        .nodes
        .iter()
        .map(|node| node.label)
        .chain(scene.edges.iter().map(|edge| edge.label))
        .flatten()
        .collect();
    let mut kept = vec![None; scene.pages.len()];
    let mut pages = Vec::new();
    for (page, source) in mem::take(&mut scene.pages).into_iter().enumerate() {
        if used.contains(&page) {
            kept[page] = Some(pages.len());
            pages.push(source);
        }
    }
    scene.pages = pages;
    let remap = |label: &mut Option<usize>| *label = label.and_then(|page| kept[page]);
    scene
        .nodes
        .iter_mut()
        .for_each(|node| remap(&mut node.label));
    scene
        .edges
        .iter_mut()
        .for_each(|edge| remap(&mut edge.label));
}

/// Energy representations reuse Linnet's layout with their own orientation marks.
///
/// `base` holds the view's own options. Edge and vertex indices are shown and
/// particles and momenta hidden unless `style` sets them. Initial states stay
/// sewn, since energies flow through the whole graph. `overlays` adds marks to
/// the scene, addressing physical IDs through the [`SceneIndex`].
pub(crate) fn energy_graph_view(
    py: Python<'_>,
    diagram: &FeynmanDiagram,
    base: &SceneOptions,
    style: Option<&PyDiagramStyle>,
    config: Option<&PyRenderSettings>,
    overlays: impl FnOnce(&mut Scene, &SceneIndex),
) -> PyResult<PyDiagramView> {
    let defaults = SceneOptions {
        show_particle: false,
        show_edge_index: true,
        show_node_index: true,
        show_momentum: Some(false),
        ..base.clone()
    };
    let options = SceneOptions {
        split_initial_state: false,
        ..PyDiagramStyle::resolve_over(style, defaults)
    };
    let mut scene = diagram
        .to_scene(None, &Default::default(), None, &options)
        .map_err(error::diagram)?;
    scene.title = None;
    // Particle-flow arrows would compete with the energy-routing annotations.
    for edge in &mut scene.edges {
        edge.flow = None;
        edge.pattern = None;
    }
    let index = SceneIndex::new(&scene);
    overlays(&mut scene, &index);
    PyDiagramView::from_scene(py, scene, config)?.map_svg(themed_svg)
}

pub(crate) fn escape_html(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len());
    for character in value.chars() {
        match character {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '"' => escaped.push_str("&quot;"),
            '\'' => escaped.push_str("&#39;"),
            _ => escaped.push(character),
        }
    }
    escaped
}

/// Use the website SVG palette from docs/assets/typst/theme.typ, including
/// the 45% lightened sink strokes from the shared physics style. Keep SVG
/// paint attributes as light-mode fallbacks for viewers without CSS support.
pub(crate) fn themed_svg(svg: String) -> String {
    let mut styles = paint_theme(&[
        ("ink", "#3d2645", "#f8effa"),
        ("accent", "#6f4d85", "#d8b9e3"),
        ("ink-sink", "#948899", "#fbf6fc"),
        ("accent-sink", "#b09dbc", "#ead9f0"),
        // Selection strokes stay visible over dark notebook backgrounds.
        ("highlight", "#ffd166", "#f0bb4f"),
        ("outside", "#77777773", "#aaaaaa73"),
        ("cut", "#dc2626", "#f87171"),
        ("seam", "#2563eb", "#60a5fa"),
        ("surface", "#ffffff", "#18181b"),
        ("grid", "#e4e4e7", "#3f3f46"),
    ]);
    if svg.contains("class=\"linnet-math-label\"") {
        styles.push_str(".feynkit-diagram-svg .linnet-math-label{color:var(--feynkit-ink)}");
    }
    with_svg_style(
        svg.replacen("<svg ", "<svg class=\"feynkit-diagram-svg\" ", 1),
        &styles,
    )
}

/// Insert `css` as the first child of a themed SVG's root element.
pub(crate) fn with_svg_style(svg: String, css: &str) -> String {
    svg.replacen('>', &format!("><style>{css}</style>"), 1)
}

/// CSS giving each light `fill` or `stroke` paint `(name, light, dark)` of a
/// themed SVG its dark counterpart, through `--feynkit-{name}`.
///
/// Explicit notebook themes override the browser preference for saved SVGs,
/// and an SVG's own `data-theme` overrides any ancestor's: its rules come last
/// at equal specificity. The interactive renderer mirrors an accessible iframe
/// parent's theme onto the SVG itself, so the same palette also applies inside
/// notebook frames.
pub(crate) fn paint_theme(palette: &[(&str, &str, &str)]) -> String {
    let mut styles = String::new();
    let mut light = String::new();
    let mut dark = String::new();
    for (name, light_color, dark_color) in palette {
        write!(light, "--feynkit-{name}:{light_color};")
            .expect("formatting into a String cannot fail");
        write!(dark, "--feynkit-{name}:{dark_color};")
            .expect("formatting into a String cannot fail");
        for paint in ["fill", "stroke"] {
            write!(
                styles,
                ".feynkit-diagram-svg [{paint}=\"{light_color}\"]{{{paint}:var(--feynkit-{name},{light_color});}}"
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

pub(crate) fn render_diagram_html(diagram: &FeynmanDiagram, svg: &str) -> String {
    format!(
        "<figure class=\"feynkit-diagram\" style=\"max-width:100%;margin:0\">\
         <div style=\"max-width:100%;overflow-x:auto\">{svg}</div>\
         <figcaption style=\"font-size:.85em;opacity:.75;text-align:center;margin-top:.2rem\">Feynman diagram {} \
         ({} loop{})</figcaption></figure>",
        escape_html(diagram.name().unwrap_or("Diagram")),
        diagram.loop_count(),
        if diagram.loop_count() == 1 { "" } else { "s" },
    )
}

pub(crate) const PREVIEW_LIMIT: usize = 6;

/// Compact collections share the graph renderer and Spenso's expression printer.
/// SVG templates remain inert until a row or thumbnail is selected.
#[allow(clippy::too_many_arguments)] // One shared collection boundary for title, terms and graph presentation.
pub(crate) fn collection_view(
    py: Python<'_>,
    title: &str,
    subtitle: &str,
    diagrams: impl ExactSizeIterator<Item = PyFeynmanDiagram>,
    terms: Option<&[String]>,
    config: Option<&PyRenderSettings>,
    style: Option<&PyDiagramStyle>,
    limit: usize,
) -> PyResult<PyDiagramView> {
    let count = diagrams.len();
    if terms.is_some_and(|terms| terms.len() < count.min(limit)) {
        return Err(PyValueError::new_err(
            "each displayed diagram requires a contribution",
        ));
    }
    let mut html = format!(
        "<style>{}</style><section class=\"feynkit-collection\" data-feynkit-notebook data-linnet-frame-owner><header><strong>{}</strong><small>{}</small></header>",
        include_str!("collection.css"),
        escape_html(title),
        escape_html(subtitle),
    );
    let mut templates = String::new();
    if terms.is_none() {
        html.push_str("<div class=\"fk-strip\" role=\"group\" aria-label=\"Choose diagram\">");
    }
    let mut drawings = Vec::new();
    for (index, diagram) in diagrams.take(limit).enumerate() {
        let drawing = diagram.render_view(py, None, config, style, false, None, None)?;
        write!(
            templates,
            "<template data-feynkit-drawing><!--linnet-svg-{index}--></template>"
        )
        .expect("formatting into a String cannot fail");
        drawings.push(drawing);
        let label = format!("Diagram {}", index + 1);
        let mut caption = format!(
            "{} · {} loop{}",
            diagram.inner.name().unwrap_or("Diagram"),
            diagram.inner.loop_count(),
            if diagram.inner.loop_count() == 1 {
                ""
            } else {
                "s"
            },
        );
        let cuts = diagram.inner.cuts().len();
        if cuts > 0 {
            write!(caption, " · {cuts} cut{}", if cuts == 1 { "" } else { "s" })
                .expect("formatting into a String cannot fail");
        }
        let caption = escape_html(&caption);
        let thumbnail = format!("<img class=\"fk-thumbnail\" alt=\"{label}\">");
        if let Some(terms) = terms {
            write!(html, "<details class=\"fk-row\"><summary>{thumbnail}<div class=\"fk-term\"><small>{label} · Contribution</small>{}</div></summary><div class=\"fk-stage\"></div><div class=\"fk-caption\">{caption}</div></details>", terms[index]).expect("formatting into a String cannot fail");
        } else {
            write!(html, "<button type=\"button\" aria-pressed=\"false\" data-caption=\"{caption}\">{thumbnail}{label}</button>").expect("formatting into a String cannot fail");
        }
    }
    if terms.is_none() {
        html.push_str("</div><div class=\"fk-stage\"></div><div class=\"fk-caption\" aria-live=\"polite\"></div>");
    }
    if count == 0 {
        html.push_str("<p>No diagrams retained.</p>");
    }
    if count > limit {
        write!(html, "<small>Showing {limit} of {count} diagrams. The source collection retains all diagrams.</small>").expect("formatting into a String cannot fail");
    }
    write!(
        html,
        "{templates}</section><script>{}</script><script>{}</script>",
        include_str!("collection.js"),
        include_str!("notebook.js")
    )
    .expect("formatting into a String cannot fail");
    PyDiagramView::from_views(drawings, Some(html))
}

/// Draw each process channel as a native star graph with a hatched interaction blob.
pub(crate) fn process_view(
    py: Python<'_>,
    model: &Model,
    incoming: &[ParticleId],
    outgoing: &[Vec<ParticleId>],
    config: Option<&PyRenderSettings>,
    style: Option<&PyDiagramStyle>,
) -> PyResult<PyDiagramView> {
    let options = PyDiagramStyle::resolve(style, false);
    let defaults = PyRenderSettings::default();
    let resolved_config = config.unwrap_or(&defaults).config()?;
    let scenes = outgoing
        .iter()
        .map(|state| {
            options
                .process_scene(model, incoming, state, &resolved_config)
                .map_err(|error| PyValueError::new_err(error.to_string()).with_rust_cause(&error))
        })
        .collect::<PyResult<Vec<_>>>()?;
    // process_scene resolves these settings before pinning legs around the blob.
    PyDiagramView::from_scenes(py, scenes, None)?.map_svg(themed_svg)
}

/// A particle's `texname` as MathML, or its escaped name when the label is
/// empty or not math-mode TeX the translator understands.
pub(crate) fn particle_mathml(particle: &Particle) -> String {
    let tex = particle.texname.trim();
    (!tex.is_empty())
        .then(|| tex_to_mathml(tex))
        .flatten()
        .unwrap_or_else(|| text_mathml(&particle.name))
}

/// The reaction `a + b → c + d | e + f` as an inline MathML formula.
pub(crate) fn process_mathml(
    model: &Model,
    incoming: &[ParticleId],
    outgoing: &[Vec<ParticleId>],
) -> Result<String, ModelError> {
    let state = |particles: &[ParticleId]| -> Result<String, ModelError> {
        if particles.is_empty() {
            return Ok("<mi mathvariant=\"normal\">\u{2205}</mi>".into());
        }
        Ok(particles
            .iter()
            .map(|id| model.particle_by_id(*id).map(particle_mathml))
            .collect::<Result<Vec<_>, _>>()?
            .join("<mo>+</mo>"))
    };
    let finals = if outgoing.is_empty() {
        vec![state(&[])?]
    } else {
        outgoing
            .iter()
            .map(|alternative| state(alternative))
            .collect::<Result<Vec<_>, _>>()?
    };
    Ok(format!(
        "<math display=\"inline\"><mrow>{}<mo stretchy=\"false\">\u{2192}</mo>{}</mrow></math>",
        state(incoming)?,
        finals.join("<mo lspace=\"0.6em\" rspace=\"0.6em\">|</mo>")
    ))
}

/// `11, -11 → 22, 22 | 13, -13`, with `∅` for an empty state.
fn process_pdg_signature(
    model: &Model,
    incoming: &[ParticleId],
    outgoing: &[Vec<ParticleId>],
) -> Result<String, ModelError> {
    let state = |particles: &[ParticleId]| -> Result<String, ModelError> {
        if particles.is_empty() {
            return Ok("\u{2205}".into());
        }
        Ok(particles
            .iter()
            .map(|id| Ok(model.particle_by_id(*id)?.pdg_code.to_string()))
            .collect::<Result<Vec<_>, ModelError>>()?
            .join(", "))
    };
    let finals = if outgoing.is_empty() {
        vec![state(&[])?]
    } else {
        outgoing
            .iter()
            .map(|alternative| state(alternative))
            .collect::<Result<Vec<_>, _>>()?
    };
    Ok(format!(
        "{} \u{2192} {}",
        state(incoming)?,
        finals.join(" | ")
    ))
}

/// `2 → 2`, or `2 → 2 | 2 (2 final-state alternatives)` for inclusive processes.
fn process_channel_summary(incoming: usize, outgoing: &[Vec<ParticleId>]) -> String {
    let counts = if outgoing.is_empty() {
        "0".into()
    } else {
        outgoing
            .iter()
            .map(|state| state.len().to_string())
            .collect::<Vec<_>>()
            .join(" | ")
    };
    let mut summary = format!("{incoming} \u{2192} {counts}");
    if outgoing.len() > 1 {
        write!(summary, " ({} final-state alternatives)", outgoing.len())
            .expect("formatting into a String cannot fail");
    }
    summary
}

// The schematic stays a compact thumbnail: side by side down to tablet widths,
// and smaller (never larger) once stacked on narrow screens. Sits flush inside
// the notebook cell without an extra card border, matching record_html and Spenso.
const PROCESS_CSS: &str = concat!(
    ".feynkit-process{container-type:inline-size;max-width:100%;padding:.35rem 0;color:inherit}",
    ".feynkit-process .fk-process-card{display:grid;grid-template-columns:minmax(180px,240px) minmax(0,1fr);",
    "gap:.65rem 1.25rem;align-items:center;padding:0;box-sizing:border-box;border:0;background:transparent}",
    ".feynkit-process[data-channels=\"multiple\"] .fk-process-card{grid-template-columns:minmax(220px,320px) minmax(0,1fr)}",
    ".feynkit-process .fk-process-schematic{min-width:0;width:100%;max-width:240px;margin-inline:auto;overflow:hidden;display:flex;",
    "flex-wrap:wrap;gap:.4rem;align-items:center;justify-content:center}",
    ".feynkit-process[data-channels=\"multiple\"] .fk-process-schematic{max-width:320px}",
    // The schematic box carries every size cap: the combined multi-channel SVG has an
    // inline `max-width:100%` that a selector on the SVG itself could never override.
    ".feynkit-process .fk-process-schematic>svg{width:100%;max-width:100%;height:auto}",
    ".feynkit-process .fk-process-record{min-width:0;max-width:100%}",
    ".feynkit-process .fk-process-head{display:flex;flex-wrap:wrap;align-items:baseline;gap:.2rem .7rem;margin-bottom:.35rem;min-width:0}",
    ".feynkit-process .fk-process-reaction{min-width:0;max-width:100%;overflow-x:auto;overflow-y:hidden;display:inline-flex;align-items:center;line-height:1.35;padding-block:1px}",
    ".feynkit-process .fk-process-reaction math{font-size:1.08rem;color:inherit}",
    ".feynkit-process .fk-process-kind{opacity:.65;font-size:.82em}",
    ".feynkit-process .fk-process-record code{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;",
    "font-size:.9em;background:none;color:inherit;padding:0}",
    // Stacked cards shrink the schematic box strictly below its desktop cap.
    "@container (max-width:520px){.feynkit-process[data-channels=\"multiple\"] .fk-process-card{grid-template-columns:minmax(0,1fr)}",
    ".feynkit-process[data-channels=\"multiple\"] .fk-process-schematic{max-width:min(100%,220px)}}",
    "@container (max-width:440px){.feynkit-process .fk-process-card{grid-template-columns:minmax(0,1fr)}",
    ".feynkit-process[data-channels=\"single\"] .fk-process-schematic{max-width:min(100%,160px)}}",
    "@media (max-width:540px){.feynkit-process[data-channels=\"multiple\"] .fk-process-card{grid-template-columns:minmax(0,1fr)}",
    ".feynkit-process[data-channels=\"multiple\"] .fk-process-schematic{max-width:min(100%,220px)}}",
    "@media (max-width:460px){.feynkit-process .fk-process-card{grid-template-columns:minmax(0,1fr)}",
    ".feynkit-process[data-channels=\"single\"] .fk-process-schematic{max-width:min(100%,160px)}}",
);

/// Split schematic and record card for `Process.render()`.
///
/// The `<!--linnet-svg-0-->` slot receives every channel's SVG; the record
/// side states the reaction in MathML with the model, PDG and multiplicities.
pub(crate) fn process_html(
    model: &Model,
    incoming: &[ParticleId],
    outgoing: &[Vec<ParticleId>],
) -> Result<String, ModelError> {
    let rows = [
        ("Model", escape_html(model.name())),
        (
            "PDG",
            format!(
                "<code>{}</code>",
                escape_html(&process_pdg_signature(model, incoming, outgoing)?)
            ),
        ),
        (
            "Channels",
            escape_html(&process_channel_summary(incoming.len(), outgoing)),
        ),
    ];
    let mut html = format!(
        "<style>{PROCESS_CSS}</style><section class=\"feynkit-process\" data-channels=\"{}\">\
         <div class=\"fk-process-card\"><div class=\"fk-process-schematic\"><!--linnet-svg-0--></div>\
         <div class=\"fk-process-record\"><div class=\"fk-process-head\"><span class=\"fk-process-reaction\">{}</span>\
         <span class=\"fk-process-kind\">Process</span></div>\
         <table style=\"border-collapse:collapse;width:auto;max-width:100%;margin:0\"><tbody>",
        if outgoing.len() > 1 {
            "multiple"
        } else {
            "single"
        },
        process_mathml(model, incoming, outgoing)?,
    );
    for (label, value) in rows {
        write!(html, r#"<tr style="background:transparent;border:0"><th scope="row" style="text-align:left;vertical-align:top;font-weight:500;opacity:.7;padding:.2rem 1rem .2rem 0;white-space:nowrap;border:0;background:transparent">{label}</th><td style="text-align:left;padding:.2rem 0;overflow-wrap:anywhere;border:0;background:transparent">{value}</td></tr>"#).expect("formatting into a String cannot fail");
    }
    html.push_str("</tbody></table></div></div></section>");
    Ok(html)
}

/// Values are escaped text or fragments from Symbolica's native expression printer.
pub(crate) fn record_html(kind: &str, name: &str, rows: &[(&str, String)]) -> String {
    let mut html = format!(
        r#"<style>.feynkit-record [data-spenso-math]{{display:inline-block;vertical-align:middle;padding:0;overflow:visible;}}</style><section class="feynkit-record" style="flex:0 0 auto;max-width:100%;overflow-x:auto;padding:.6rem 0;color:inherit"><div style="margin-bottom:.55rem"><strong>{}</strong><span style="margin-left:.6rem;opacity:.65">{}</span></div><table style="border-collapse:collapse;width:auto;max-width:100%"><tbody>"#,
        escape_html(name),
        escape_html(kind)
    );
    for (label, value) in rows {
        write!(html, r#"<tr><th scope="row" style="text-align:left;vertical-align:top;font-weight:500;opacity:.7;padding:.25rem 1rem .25rem 0;white-space:nowrap">{}</th><td style="text-align:left;padding:.25rem 0;overflow-wrap:anywhere">{value}</td></tr>"#, escape_html(label)).expect("formatting into a String cannot fail");
    }
    html.push_str("</tbody></table></section>");
    html
}

/// Domain formulas use Spenso's existing MathML/Typst printer without recooking indices.
pub(crate) fn expression_html(py: Python<'_>, expression: PythonExpression) -> PyResult<String> {
    tensor_display::atom_to_html(py, &expression.expr, &DisplaySettings::default(), None)
}

#[cfg(test)]
pub(crate) mod tests {
    use std::slice;

    use super::{
        escape_html, paint_theme, particle_mathml, process_html, process_mathml, record_html,
        tex_to_mathml, text_mathml,
    };
    use feynkit_model::{Model, ParticleId};

    const BAR: &str = "<mo stretchy=\"true\">\u{af}</mo>";
    const TILDE: &str = "<mo>\u{2dc}</mo>";

    fn ids(model: &Model, names: &[&str]) -> Vec<ParticleId> {
        names
            .iter()
            .map(|name| model.particle_id(name).unwrap())
            .collect()
    }

    fn mathml(model: &Model, name: &str) -> String {
        particle_mathml(model.particle(name).unwrap())
    }

    /// Notebook displays inherit the frontend's colors: no hexadecimal color
    /// literals may appear outside character references such as `&#39;`.
    pub(crate) fn assert_theme_neutral(fragment: &str) {
        let hardcoded = fragment
            .match_indices('#')
            .any(|(index, _)| !fragment[..index].ends_with('&'));
        assert!(!hardcoded, "hardcoded color in {fragment}");
    }

    /// Every MathML/HTML fragment must be balanced and free of raw markup
    /// characters inside text; a cheap structural check over our own output.
    pub(crate) fn assert_well_formed(fragment: &str) {
        let mut stack = Vec::new();
        let mut rest = fragment;
        while let Some(open) = rest.find('<') {
            let close = rest[open..].find('>').unwrap() + open;
            let tag = &rest[open + 1..close];
            rest = &rest[close + 1..];
            if tag.starts_with('!') || tag.ends_with('/') {
                continue;
            }
            let name = tag
                .trim_start_matches('/')
                .split([' ', '>'])
                .next()
                .unwrap();
            if let Some(closing) = tag.strip_prefix('/') {
                assert_eq!(stack.pop(), Some(closing.to_string()), "in {fragment}");
            } else if !matches!(name, "br" | "hr" | "img" | "meta") {
                stack.push(name.to_string());
            }
        }
        assert!(stack.is_empty(), "unclosed {stack:?} in {fragment}");
    }

    #[test]
    fn record_keeps_intrinsic_width_in_flex_rows() {
        let html = record_html("parameter", "aS", &[("value", "0.118".to_owned())]);
        assert!(html.contains("flex:0 0 auto;max-width:100%;overflow-x:auto"));
    }

    #[test]
    fn svg_theme_overrides_ancestor_theme() {
        let css = paint_theme(&[("ink", "#3d2645", "#f5eff8")]);
        let last_ancestor = css.rfind(":is(").expect("ancestor theme rules");
        // Equal specificity: the SVG's own data-theme must come after every
        // ancestor rule, so a pinned SVG keeps its ink inside any themed page.
        for theme in ["dark", "light"] {
            let own = css
                .find(&format!(".feynkit-diagram-svg[data-theme=\"{theme}\"]{{"))
                .expect("own theme rule");
            assert!(own > last_ancestor, "{theme}: {css}");
        }
    }

    #[test]
    fn escapes_html_metadata() {
        assert_eq!(
            escape_html("<script data-x='a&b'>\"x\"</script>"),
            "&lt;script data-x=&#39;a&amp;b&#39;&gt;&quot;x&quot;&lt;/script&gt;"
        );
    }

    #[test]
    fn standard_model_texnames_become_native_mathml() {
        let model = Model::standard_model();
        let expected = [
            ("g", "<mi>g</mi>".to_string()),
            ("H", "<mi>H</mi>".into()),
            ("a", "<mi>γ</mi>".into()),
            ("Z", "<mi>Z</mi>".into()),
            ("W+", "<msup><mi>W</mi><mo>+</mo></msup>".into()),
            ("W-", "<msup><mi>W</mi><mo>\u{2212}</mo></msup>".into()),
            ("e-", "<msup><mi>e</mi><mo>\u{2212}</mo></msup>".into()),
            ("e+", "<msup><mi>e</mi><mo>+</mo></msup>".into()),
            ("mu-", "<msup><mi>μ</mi><mo>\u{2212}</mo></msup>".into()),
            ("ta+", "<msup><mi>τ</mi><mo>+</mo></msup>".into()),
            (
                "b~",
                format!("<mover accent=\"true\"><mi>b</mi>{BAR}</mover>"),
            ),
            ("ve", "<msub><mi>ν</mi><mi>e</mi></msub>".into()),
            (
                "vm~",
                format!("<msub><mover accent=\"true\"><mi>ν</mi>{BAR}</mover><mi>μ</mi></msub>"),
            ),
            (
                "ghA~",
                format!(
                    "<mover accent=\"true\"><mover accent=\"true\"><mi>γ</mi>{TILDE}</mover>{BAR}</mover>"
                ),
            ),
            (
                "ghWp~",
                format!(
                    "<msup><mover accent=\"true\"><mover accent=\"true\"><mi>W</mi>{TILDE}</mover>{BAR}</mover><mo>+</mo></msup>"
                ),
            ),
            ("G0", "<msub><mi>G</mi><mn>0</mn></msub>".into()),
        ];
        for (name, mathml_expected) in expected {
            assert_eq!(mathml(&model, name), mathml_expected, "particle {name}");
        }
        // Every embedded particle label translates without the name fallback.
        for particle in model.particles() {
            let rendered = particle_mathml(particle);
            assert!(
                !rendered.contains("<mtext>"),
                "{}: {rendered}",
                particle.name
            );
            assert!(!rendered.contains('\\') && !rendered.contains('{'));
            assert_well_formed(&rendered);
        }
    }

    #[test]
    fn tex_translation_covers_scripts_accents_fonts_and_greek() {
        let cases = [
            (
                r"\Delta^{++}",
                "<msup><mi mathvariant=\"normal\">Δ</mi><mrow><mo>+</mo><mo>+</mo></mrow></msup>",
            ),
            (
                r"\Sigma_c^{0}",
                "<msubsup><mi mathvariant=\"normal\">Σ</mi><mi>c</mi><mn>0</mn></msubsup>",
            ),
            (
                r"\hat{q}",
                "<mover accent=\"true\"><mi>q</mi><mo>\u{2c6}</mo></mover>",
            ),
            (
                r"\chi^0_1",
                "<msubsup><mi>χ</mi><mn>1</mn><mn>0</mn></msubsup>",
            ),
            (r"Z'", "<msup><mi>Z</mi><mo>′</mo></msup>"),
            (
                r"\mathrm{h}_{12}",
                "<msub><mi mathvariant=\"normal\">h</mi><mn>12</mn></msub>",
            ),
            (r"\text{ghost}", "<mtext>ghost</mtext>"),
            (r"$\phi$", "<mi>ϕ</mi>"),
            (r"\psi\,\eta", "<mrow><mi>ψ</mi><mi>η</mi></mrow>"),
            (
                r"{}^3\mathrm{He}",
                "<mrow><msup><mrow></mrow><mn>3</mn></msup><mi mathvariant=\"normal\">He</mi></mrow>",
            ),
            (
                r"\Gamma\Phi\Psi\Theta\Pi\Xi\Lambda\Omega",
                "<mrow><mi mathvariant=\"normal\">Γ</mi><mi mathvariant=\"normal\">Φ</mi><mi mathvariant=\"normal\">Ψ</mi><mi mathvariant=\"normal\">Θ</mi><mi mathvariant=\"normal\">Π</mi><mi mathvariant=\"normal\">Ξ</mi><mi mathvariant=\"normal\">Λ</mi><mi mathvariant=\"normal\">Ω</mi></mrow>",
            ),
            (
                r"\rho\sigma\omega\lambda\alpha\beta\delta\epsilon\theta\zeta\xi\pi",
                "<mrow><mi>ρ</mi><mi>σ</mi><mi>ω</mi><mi>λ</mi><mi>α</mi><mi>β</mi><mi>δ</mi><mi>ϵ</mi><mi>θ</mi><mi>ζ</mi><mi>ξ</mi><mi>π</mi></mrow>",
            ),
        ];
        for (tex, expected) in cases {
            assert_eq!(tex_to_mathml(tex).as_deref(), Some(expected), "{tex}");
        }
        // Malformed TeX is rejected so callers fall back to the particle name.
        let deep = format!("{}x{}", "{".repeat(64), "}".repeat(64));
        let unbraced_accents = format!("{} x", r"\bar ".repeat(32));
        let unbraced_fonts = format!("{} x", r"\mathrm ".repeat(32));
        let mixed_chain = format!("{} x", r"\bar \mathrm \tilde ".repeat(10));
        let oversized = "a".repeat(300);
        for malformed in [
            "{e^-",
            "e^-}",
            "W^",
            r"\bar",
            "x_{",
            "x^a^b",
            "x_1_2",
            "x_1^a^b",
            "",
            "   ",
            deep.as_str(),
            unbraced_accents.as_str(),
            unbraced_fonts.as_str(),
            mixed_chain.as_str(),
            oversized.as_str(),
        ] {
            assert_eq!(tex_to_mathml(malformed), None, "{malformed:?}");
        }
        assert_eq!(
            tex_to_mathml(r"{}^3\mathrm{He}"),
            Some(
                "<mrow><msup><mrow></mrow><mn>3</mn></msup><mi mathvariant=\"normal\">He</mi></mrow>"
                    .into()
            )
        );
        assert_eq!(
            tex_to_mathml("x'^+"),
            Some("<msup><mi>x</mi><mrow><mo>′</mo><mo>+</mo></mrow></msup>".into())
        );
        assert_eq!(
            tex_to_mathml("x_1^2"),
            Some("<msubsup><mi>x</mi><mn>1</mn><mn>2</mn></msubsup>".into())
        );
        assert_eq!(
            tex_to_mathml("x^2_1"),
            Some("<msubsup><mi>x</mi><mn>1</mn><mn>2</mn></msubsup>".into())
        );
        assert_eq!(text_mathml("phi"), "<mtext>phi</mtext>");
        assert_eq!(text_mathml("φ"), "<mi>φ</mi>");
    }

    #[test]
    fn hostile_particle_text_never_injects_markup() {
        for hostile in [
            "<script>x</script>",
            "p<&\"'>",
            r"\mathrm{<img src=x onerror=alert(1)>}",
            r"\text{</mtext><script>}",
            r"\unknown<b>",
            r"a_{<i>}^{&amp;}",
            "\\<\\&",
        ] {
            for rendered in [tex_to_mathml(hostile), Some(text_mathml(hostile))]
                .into_iter()
                .flatten()
            {
                for tag in ["<script", "</script", "<img", "<b>", "<i>", "</mtext><"] {
                    assert!(!rendered.contains(tag), "{hostile:?} -> {rendered}");
                }
                assert_well_formed(&rendered);
            }
        }

        let mut definition: serde_json::Value =
            serde_json::from_str(&Model::standard_model().to_json().unwrap()).unwrap();
        definition["name"] = "sm<&\"'>".into();
        for particle in definition["particles"].as_array_mut().unwrap() {
            if particle["name"] == "Z" {
                particle["texname"] = "<script>x</script>".into();
            } else if particle["name"] == "H" {
                particle["texname"] = "{<b>".into();
            }
        }
        let model = Model::from_json(&definition.to_string()).unwrap();
        // Unbalanced TeX falls back to the escaped particle name.
        assert_eq!(mathml(&model, "H"), "<mi>H</mi>");
        let html = process_html(&model, &ids(&model, &["Z", "H"]), &[ids(&model, &["a"])]).unwrap();
        for tag in ["<script", "<b>"] {
            assert!(!html.contains(tag), "{tag} in {html}");
        }
        assert!(html.contains("<mo>&lt;</mo><mi>script</mi><mo>&gt;</mo>"));
        assert!(html.contains("sm&lt;&amp;&quot;&#39;&gt;"));
        assert_well_formed(&html);

        // An untitled particle with a hostile name falls back to escaped text.
        let mut definition: serde_json::Value = serde_json::from_str(
            &Model::phi4()
                .to_json()
                .unwrap()
                .replace("\"phi\"", r#""p<&\"'>""#),
        )
        .unwrap();
        definition["particles"][0]["texname"] = "".into();
        let model = Model::from_json(&definition.to_string()).unwrap();
        let hostile = model.particle_id("p<&\"'>").unwrap();
        assert_eq!(
            mathml(&model, "p<&\"'>"),
            "<mtext>p&lt;&amp;&quot;&#39;&gt;</mtext>"
        );
        let html = process_html(&model, &[hostile], &[vec![hostile]]).unwrap();
        assert!(!html.contains("p<&"), "{html}");
        assert_well_formed(&html);
    }

    #[test]
    fn process_card_states_reaction_model_pdg_and_channels() {
        let model = Model::standard_model();
        let incoming = ids(&model, &["e-", "e+"]);
        let photons = ids(&model, &["a", "a"]);
        let muons = ids(&model, &["mu-", "mu+"]);

        let html = process_html(&model, &incoming, slice::from_ref(&photons)).unwrap();
        assert_well_formed(&html);
        for needle in [
            "<section class=\"feynkit-process\" data-channels=\"single\">",
            "<!--linnet-svg-0-->",
            "<span class=\"fk-process-reaction\"><math display=\"inline\">",
            "grid-template-columns:minmax(180px,240px) minmax(0,1fr)",
            "[data-channels=\"multiple\"] .fk-process-card{grid-template-columns:minmax(220px,320px) minmax(0,1fr)}",
            "width:100%;max-width:240px;margin-inline:auto",
            "[data-channels=\"multiple\"] .fk-process-schematic{max-width:320px}",
            ".fk-process-schematic>svg{width:100%;max-width:100%;height:auto}",
            ".fk-process-reaction{min-width:0;max-width:100%;overflow-x:auto;overflow-y:hidden",
            "padding:0;box-sizing:border-box;border:0;background:transparent",
            "gap:.65rem 1.25rem",
            "math{font-size:1.08rem",
            "@container (max-width:520px)",
            "@container (max-width:440px)",
            "@media (max-width:540px)",
            "@media (max-width:460px)",
            // Stacked cards shrink the schematic box below its desktop size.
            "[data-channels=\"single\"] .fk-process-schematic{max-width:min(100%,160px)}}",
            "[data-channels=\"multiple\"] .fk-process-schematic{max-width:min(100%,220px)}}",
            ">Model</th>",
            ">sm</td>",
            ">PDG</th>",
            "<code>11, -11 \u{2192} 22, 22</code>",
            ">Channels</th>",
            ">2 \u{2192} 2</td>",
            "<span class=\"fk-process-kind\">Process</span>",
        ] {
            assert!(html.contains(needle), "missing {needle} in {html}");
        }
        // Medium widths keep the card side by side; no thumbnail exceeds 320px.
        for stale in ["640px", "680px", "560px", "340px"] {
            assert!(!html.contains(stale), "stale {stale} rule in {html}");
        }
        // The inline `max-width:100%` of the combined multi-channel SVG overrides any
        // SVG selector, so every cap lives on the schematic box instead.
        assert!(
            !html.contains("svg{max-width:min("),
            "SVG-level cap in {html}"
        );
        let caps = |selector: &str| -> Vec<u32> {
            html.split(selector)
                .skip(1)
                .filter_map(|rest| {
                    let rule = &rest[..rest.find('}')?];
                    let cap = rule.strip_prefix("{max-width:")?;
                    let px = cap.trim_start_matches("min(100%,");
                    px[..px.find("px")?].parse().ok()
                })
                .collect()
        };
        let multiple = caps("[data-channels=\"multiple\"] .fk-process-schematic");
        let stacked_single = caps("[data-channels=\"single\"] .fk-process-schematic");
        assert_eq!(multiple, [320, 220, 220]);
        assert_eq!(stacked_single, [160, 160]);
        assert!(multiple[1..].iter().all(|&stacked| stacked < multiple[0]));
        assert!(stacked_single.iter().all(|&stacked| stacked < 240));
        assert_eq!(html.matches("<!--linnet-svg-").count(), 1);
        assert!(!html.contains("<figure") && !html.contains("Process(\""));
        // Theme-neutral: ink and tints derive from the surrounding text colour.
        assert!(!html.contains('#'), "hardcoded colour in {html}");
        assert_eq!(
            process_mathml(&model, &incoming, slice::from_ref(&photons)).unwrap(),
            "<math display=\"inline\"><mrow><msup><mi>e</mi><mo>\u{2212}</mo></msup><mo>+</mo>\
             <msup><mi>e</mi><mo>+</mo></msup><mo stretchy=\"false\">\u{2192}</mo>\
             <mi>γ</mi><mo>+</mo><mi>γ</mi></mrow></math>"
        );

        let inclusive = process_html(&model, &incoming, &[photons.clone(), muons]).unwrap();
        assert_well_formed(&inclusive);
        assert!(inclusive.contains("data-channels=\"multiple\""));
        assert!(inclusive.contains("<code>11, -11 \u{2192} 22, 22 | 13, -13</code>"));
        assert!(inclusive.contains(">2 \u{2192} 2 | 2 (2 final-state alternatives)</td>"));
        assert!(inclusive.contains(">|</mo><msup><mi>μ</mi><mo>\u{2212}</mo></msup>"));

        let decay =
            process_html(&model, &ids(&model, &["H"]), &[ids(&model, &["b", "b~"])]).unwrap();
        assert!(decay.contains("<code>25 \u{2192} 5, -5</code>"));
        assert!(decay.contains(">1 \u{2192} 2</td>"));
        assert!(decay.contains(&format!(
            "<mi>H</mi><mo stretchy=\"false\">\u{2192}</mo><mi>b</mi><mo>+</mo><mover accent=\"true\"><mi>b</mi>{BAR}</mover>"
        )));

        for outgoing in [vec![vec![]], vec![]] {
            let vacuum = process_html(&model, &[], &outgoing).unwrap();
            assert_well_formed(&vacuum);
            assert!(vacuum.contains("<code>\u{2205} \u{2192} \u{2205}</code>"));
            assert!(vacuum.contains(">0 \u{2192} 0</td>"));
            assert!(vacuum.contains(
                "<mi mathvariant=\"normal\">\u{2205}</mi><mo stretchy=\"false\">\u{2192}</mo><mi mathvariant=\"normal\">\u{2205}</mi>"
            ));
        }
        assert!(process_html(&model, &[ParticleId::from_index(usize::MAX)], &[]).is_err());
    }
}
