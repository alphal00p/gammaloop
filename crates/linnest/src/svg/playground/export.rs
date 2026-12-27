//! The drawing on screen as SVG, DOT, or a Typst document.
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{Display, Write as _};

use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::NodeIndex;
use linnet::parser::{CompassPt, DotGraph};
use serde::Deserialize;
use serde_json::Value;

use super::{
    glue_seams, label_extent, node_extent, order, parse_dot, rooted, state_vertices, style, Cut,
    Playground, PlaygroundError, Result, Solver,
};
use crate::overlays;
use crate::streaming::ImpredStream;
use crate::svg::labels::LabelSource;
use crate::svg::overlays::AnnulusOverlay;
use crate::svg::{Dash, Drawing, EdgeDrawing, Laid, Pattern, Scene, Stroke, UNIT};
use crate::{LayoutConfig, TypstGraph};

/// Which positions an exported DOT source carries.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum Positions {
    /// Only vertices pinned in the playground.
    #[default]
    Pinned,
    /// Every vertex and edge, freezing the drawing.
    All,
}

/// How to write an SVG of the current geometry.
#[derive(Clone, Copy, Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct SvgOptions {
    /// Close the strip into its annulus, where the graph has one.
    pub annulus: bool,
    /// Embed the hover, selection and navigation runtime.
    pub interactive: bool,
}

/// The published package this crate ships as, whose version follows the crate's.
/// A test checks it against the package manifest.
const LINNEST_IMPORT: &str = concat!("@preview/linnest:", env!("CARGO_PKG_VERSION"));
/// Why a document holds every position: ImPrEd refuses the pins.
const UNREACHABLE_NOTE: &str = "\
// Linnest's own start cannot reach the pinned vertices without new crossings,
// so this source holds every position from the playground.";
/// Why a document holds every position: solving again moves the drawing.
const REARRANGED_NOTE: &str = "\
// Solved again from its pins alone, this graph settles into another arrangement
// than the playground's, so this source holds every position from the playground.";
/// The fraction of the distance to its nearest neighbor by which a vertex may
/// end elsewhere when the pinned source is solved again. Force solves that keep
/// the arrangement stay below a tenth of it and swapped or turned ones exceed
/// it. ImPrEd ones that drift further are frozen too, which keeps the drawing.
const REARRANGED: f64 = 0.25;
/// Curves only need enough digits to survive a reader's own rounding.
const PRECISION: f64 = 1e3;
/// How far a cut between the states reaches past its outermost edges.
const CUT_OVERHANG: f64 = 1.6;

fn rounded(value: f64) -> f64 {
    (value * PRECISION).round() / PRECISION
}

/// Forget where the author placed a vertex or an edge.
fn unplace(statements: &mut BTreeMap<String, String>) {
    statements.retain(|key, _| !matches!(key.trim_matches('"'), "pos" | "pin"));
}

/// Place an element where it is displayed, `[x, y]`, held there if `pin` is
/// `"!"`. Its `shift` goes: the force solver adds it to the position, but
/// ImPrEd and a frozen Typst drawing do not, so only a position without a
/// shift is displayed at the same point by all three. The DOT writers leave
/// out statements equal to the graph's `defaults`, so a shift the element
/// would inherit again on reading is cancelled by an explicit zero one.
fn place(
    statements: &mut BTreeMap<String, String>,
    defaults: &BTreeMap<String, String>,
    [x, y]: [f64; 2],
    pin: &str,
) {
    let is_shift = |key: &String| key.trim_matches('"') == "shift";
    statements.retain(|key, _| !is_shift(key));
    if defaults.keys().any(is_shift) {
        statements.insert("shift".to_owned(), "0,0".to_owned());
    }
    let [x, y] = [x, y].map(rounded);
    statements.insert("pos".to_owned(), format!("{x},{y}{pin}"));
}

/// Replace a position given relative to another element, which may have moved or
/// lost its own, by the displayed point it stands for.
fn spell_out_reference(
    statements: &mut BTreeMap<String, String>,
    defaults: &BTreeMap<String, String>,
    point: [f64; 2],
) {
    let Some(authored) = statements.get("pos") else {
        return;
    };
    let authored = authored.trim_matches('"').trim();
    if authored.starts_with("ref(") {
        let pin = if authored.ends_with('!') { "!" } else { "" };
        place(statements, defaults, point, pin);
    }
}

/// The side toward which an oriented cut's flag flies to point at its final
/// state, where `strip` has it. Typst's `cut-through` routes the cut through
/// the edge handles, so this does too.
fn flag_side(strip: &Laid, cut: &Cut, overhang: f64) -> Option<i8> {
    if cut.final_state.is_empty() {
        return None;
    }
    let records: Vec<_> = (cut.edges.iter())
        .filter_map(|&edge| strip.edges.iter().find(|record| record.edge == edge))
        .collect();
    let points: Vec<_> = (records.iter())
        .filter_map(|record| Some((record.edge, record.pos.as_ref()?)))
        .map(|(edge, pos)| (edge, [pos.x, pos.y]))
        .collect();
    // A single edge is cut across its chord, as Typst does.
    let tangent = match records.as_slice() {
        [record] => {
            let (source, sink) = (record.source.as_ref()?, record.sink.as_ref()?);
            let [a, b] = [source.node, sink.node].map(|node| strip.node(node));
            Some([b[0] - a[0], b[1] - a[1]])
        }
        _ => None,
    };
    let geometry = overlays::cut_through_geometry(
        &points, tangent, "bottom", true, false, overhang, None, false, 0.0, true, 1.0,
    )?;
    let count = cut.final_state.len() as f64;
    let target = cut.final_state.iter().fold([0.0; 2], |sum, &node| {
        let [x, y] = strip.node(node);
        [sum[0] + x / count, sum[1] + y / count]
    });
    Some(overlays::flag_side_toward(
        geometry.flag_tip,
        geometry.flag_dir,
        target,
    ))
}

impl Playground {
    /// Render the current geometry, with every drag and pin, as a themed SVG.
    ///
    /// # Errors
    /// Fails if the current geometry cannot be drawn.
    pub(crate) fn render_svg(&mut self, options: SvgOptions) -> Result<String> {
        // The scene keeps its annulus for the live view; a flat export hides it.
        let hidden = if options.annulus {
            None
        } else {
            self.scene.overlays.annulus.take()
        };
        let drawing = Drawing::new(&self.scene, &self.typeset, self.strip.clone())
            .and_then(|drawing| drawing.svg(&self.scene, &self.typeset));
        if hidden.is_some() {
            self.scene.overlays.annulus = hidden;
        }
        let svg = themed(&drawing?);
        if options.interactive {
            Ok(Scene::interactive_svg(&svg)?)
        } else {
            Ok(svg)
        }
    }

    /// The DOT source with the requested positions, and without those that were
    /// released here. If neither changes anything, this is the source as typed,
    /// comments included.
    ///
    /// # Errors
    /// Fails if the source no longer parses, which would be a kernel bug.
    pub(crate) fn export_dot(&self, positions: Positions) -> Result<String> {
        let placed = |node: usize| positions == Positions::All || self.pinned[node];
        let moved = |node: usize| placed(node) || self.authored[node] && !self.fixed[node];
        let nodes = 0..self.nodes.len();
        if !nodes.clone().any(moved) {
            return Ok(self.dot.clone());
        }
        let mut graph = parse_dot(&self.dot)?;
        glue_seams(&mut graph, &self.seams);
        let defaults = &graph.global_data.node_statements;
        for node in nodes {
            let point = self.strip.node(node);
            let statements = &mut graph.graph[NodeIndex(node)].statements;
            if moved(node) {
                unplace(statements);
            }
            if placed(node) {
                place(statements, defaults, point, "!");
            }
            spell_out_reference(statements, defaults, point);
        }
        let defaults = &graph.global_data.edge_statements;
        for edge in &self.strip.edges {
            let Some(position) = &edge.pos else { continue };
            let point = [position.x, position.y];
            let statements = &mut graph.graph[EdgeIndex(edge.edge)].statements;
            if positions == Positions::All {
                unplace(statements);
                place(statements, defaults, point, "");
            }
            spell_out_reference(statements, defaults, point);
        }
        Ok(graph.debug_dot())
    }

    /// A Typst document that lays out and draws the same graph with Linnest.
    ///
    /// # Errors
    /// Fails if the pinned positions cannot be written into the source.
    pub(crate) fn export_typst(&self, annulus: bool) -> Result<String> {
        let mut source = self.export_dot(Positions::Pinned)?;
        // Spell out what the playground infers: seams, and which way legs point.
        let mut graph = parse_dot(&source)?;
        glue_seams(&mut graph, &self.seams);
        let sides = if let Solver::Layered(direction) = self.solver {
            order::point_legs_onward(&mut graph, direction);
            order::leg_sides(&graph)
        } else {
            Vec::new()
        };
        // Flags point where the document draws the final states, which a fresh
        // solve may place on the other side of a cut than the frame on screen.
        let (positions, flags) = match self.typst_solve(&source, &graph)? {
            TypstSolve::Frozen(note) => {
                source = self.frozen_dot()?;
                let flags = self.flag_sides(&self.strip);
                (TypstPositions::Frozen { note }, flags)
            }
            TypstSolve::Solved(solved) => {
                if !self.seams.is_empty() {
                    source = graph.debug_dot();
                }
                let flags = self.flag_sides(solved.as_ref().unwrap_or(&self.strip));
                (TypstPositions::Solved { sides }, flags)
            }
        };
        let frozen = matches!(positions, TypstPositions::Frozen { .. });
        let annulus = self.annulus().filter(|_| annulus);
        let decorated = annulus.is_some() || !self.seams.is_empty() || !self.cuts.is_empty();
        let mut lines = TypstDocument::default();
        let mut imports = Vec::new();
        if annulus.is_none() {
            imports.push("draw");
        }
        imports.push("graph");
        if !frozen {
            imports.push("layout");
        }
        if decorated {
            imports.push("overlays");
        }
        lines.push(format!(
            "#import \"{LINNEST_IMPORT}\": {}",
            imports.join(", ")
        ));
        lines.push("#set page(width: auto, height: auto, margin: 6mm)");
        lines.push("#set text(size: 9pt)");
        lines.push("");
        if let TypstPositions::Frozen { note } = positions {
            lines.push(note);
        }
        let fence = fence(&source);
        lines.push(format!(
            "#let source = {fence}dot\n{}\n{fence}.text",
            source.trim_end()
        ));
        lines.push("");
        let labels = if annulus.is_some() {
            CurveLabels::All
        } else if frozen || matches!(self.solver, Solver::Layered(_)) {
            CurveLabels::Joined
        } else {
            CurveLabels::None
        };
        self.push_styles(&mut lines, labels);
        self.push_drawing(&mut lines, &positions, &flags, annulus);
        Ok(lines.0)
    }

    /// Whether Linnest's `layout`, started from `source` (parsed as `graph`), can
    /// stand for this drawing, and the geometry it ends in where that matters.
    ///
    /// ImPrEd in the Typst package starts from the planar embedding, so it
    /// refuses pins that this embedding cannot reach without new crossings. The
    /// playground drags vertices there instead, which has no Typst counterpart.
    /// Pins set here can also hold an arrangement that a solve from the pins
    /// alone does not settle into, after a drag or with a different start, and
    /// a drag settles even an unpinned drawing elsewhere. So a drawing that the
    /// reader pinned or moved is solved once more here. That solve converges
    /// along another path and so never ends exactly here. It keeps the drawing
    /// if every vertex ends within [`REARRANGED`] of the distance to its
    /// nearest neighbor on screen.
    ///
    /// The solve also places the final states that oriented cuts flag, so it
    /// runs for those even in a drawing nobody touched, which may still be on
    /// its way to that end.
    fn typst_solve(&self, source: &str, graph: &DotGraph) -> Result<TypstSolve> {
        if matches!(self.solver, Solver::Impred(_)) {
            let config: LayoutConfig =
                serde_json::from_value(self.layout.clone()).map_err(PlaygroundError::Settings)?;
            let graph = TypstGraph::from_dot_with_layout_config(graph.clone(), config);
            if ImpredStream::from_graph(graph, &self.layout).is_err() {
                return Ok(TypstSolve::Frozen(UNREACHABLE_NOTE));
            }
        }
        let moved = self.interacted || self.pinned.contains(&true);
        let flagged = self.cuts.iter().any(|cut| !cut.final_state.is_empty());
        if !moved && !flagged {
            return Ok(TypstSolve::Solved(None));
        }
        let mut solved = Playground::new(source.to_owned(), self.options.clone(), &[], None)?;
        solved.run_to_end()?;
        let shown: Vec<_> = (0..self.nodes.len())
            .map(|node| self.strip.node(node))
            .collect();
        let distance = |[ax, ay]: [f64; 2], [bx, by]: [f64; 2]| (ax - bx).hypot(ay - by);
        let rearranged = shown.iter().enumerate().any(|(node, &place)| {
            let nearest = (shown.iter().enumerate())
                .filter(|&(other, _)| other != node)
                .map(|(_, &there)| distance(place, there))
                .fold(f64::INFINITY, f64::min);
            distance(solved.strip.node(node), place) > REARRANGED * nearest
        });
        Ok(if moved && rearranged {
            TypstSolve::Frozen(REARRANGED_NOTE)
        } else {
            TypstSolve::Solved(Some(solved.strip))
        })
    }

    /// The side each cut's flag flies to in `strip`, by cut.
    fn flag_sides(&self, strip: &Laid) -> Vec<Option<i8>> {
        (self.cuts.iter())
            .map(|cut| flag_side(strip, cut, CUT_OVERHANG))
            .collect()
    }

    /// The DOT source with every vertex, edge middle and leg tip held in place.
    pub(super) fn frozen_dot(&self) -> Result<String> {
        let mut graph = parse_dot(&self.export_dot(Positions::All)?)?;
        for edge in 0..graph.graph.n_edges() {
            if let Some(position) = graph.graph[EdgeIndex(edge)].statements.get_mut("pos") {
                position.push('!');
            }
        }
        Ok(graph.debug_dot())
    }

    /// The active solver settings as named arguments of Linnest's `layout`,
    /// with the roots a layered layout starts its ranks from.
    fn layout_arguments(&self) -> Vec<(&'static str, String)> {
        let mut arguments = self.arguments.clone();
        if let Some(Value::Array(roots)) = self.layout.get("layout-roots") {
            arguments.push(("layout-roots", typst_array(roots)));
        }
        arguments
    }

    /// Lookup tables from vertex and edge indices to the styles drawn here.
    fn push_styles(&self, lines: &mut TypstDocument, labels: CurveLabels) {
        let used: BTreeSet<_> = self
            .edges
            .iter()
            .filter_map(|edge| edge.drawing.pattern.as_ref().map(pattern_name))
            .collect();
        lines.push("// Styles read from the DOT attributes, by vertex and edge index.");
        lines.push("#let line(paint, width, dash: none, ..style) = (");
        lines.push("  stroke: (paint: paint, thickness: width, cap: \"round\", dash: dash),");
        lines.push("  ..style.named(),");
        lines.push(")");
        for edge in &self.edges {
            if let Some(pattern) = &edge.drawing.pattern {
                if used.contains(pattern_name(pattern)) && !lines.defines(pattern_name(pattern)) {
                    lines.push(pattern_definition(pattern));
                }
            }
        }
        if self.edges.iter().any(|edge| edge.drawing.flow.is_some()) {
            lines.push("#let arrow = (");
            lines.push("  mark: (end: (symbol: \">\", fill: black, stroke: black + 0.3pt, anchor: \"center\", shorten-to: auto), scale: 1.05),");
            lines.push("  mark-position: \"center-if-dangling\",");
            lines.push("  mark-orientation: \"edge\",");
            lines.push(")");
        }
        lines.push("#let nodes = (");
        for node in &self.nodes {
            let mut label = typst_label(node.label.as_ref().map(|label| &label.source));
            if let Some(ink) = node.label.as_ref().and_then(|label| label.ink) {
                label = format!("text(fill: {}, {label})", typst_paint(ink));
            }
            let drawing = &node.drawing;
            let (fill, stroke) = (typst_paint(&drawing.fill), typst_stroke(&drawing.stroke));
            let style = match node.shape {
                "box" | "none" => {
                    let frame = if node.shape == "box" {
                        "\"rect\""
                    } else {
                        "none"
                    };
                    // Edges run under the opaque frame instead of stopping
                    // at a circle around the label.
                    let radius = if node.shape == "box" {
                        "radius: 0, "
                    } else {
                        ""
                    };
                    format!(
                        "style: ({radius}fill: none, stroke: none), \
                         text: (frame: {frame}, padding: 0.18, fill: {fill}, stroke: {stroke})"
                    )
                }
                "point" => format!(
                    "style: (radius: {}, fill: {fill}, stroke: {stroke})",
                    drawing.radius
                ),
                _ => format!("style: (fill: {fill}, stroke: {stroke})"),
            };
            let extent = typst_extent(Some(node_extent(node, &self.typeset)));
            lines.push(format!("  (label: {label}, {style}, extent: {extent}),"));
        }
        lines.push(")");
        lines.push("#let edges = (");
        for (edge, laid) in self.edges.iter().zip(&self.strip.edges) {
            let label = typst_label(edge.label.as_ref().map(|label| &label.source));
            let follows = edge.label.is_some()
                && match labels {
                    CurveLabels::None => false,
                    CurveLabels::Joined => laid.source.is_some() && laid.sink.is_some(),
                    CurveLabels::All => true,
                };
            lines.push(format!(
                "  (label: {label}, style: {}, extent: {}),",
                typst_line(&edge.drawing, follows),
                typst_extent(label_extent(edge, &self.typeset)),
            ));
        }
        lines.push(")\n");
    }

    /// Style, lay out and draw the graph. Linnest measures labels before the
    /// layout, which Typst only allows inside a context. Each cut's flag flies to
    /// its side in `flags`.
    fn push_drawing(
        &self,
        lines: &mut TypstDocument,
        positions: &TypstPositions,
        flags: &[Option<i8>],
        annulus: Option<&AnnulusOverlay>,
    ) {
        lines.push("#context {");
        lines.push("  let styled = graph.style(");
        lines.push("    graph.parse(source).first(),");
        lines.push(format!("    unit: {UNIT}pt,"));
        lines.push("    node-label: node => nodes.at(node.vid).label,");
        lines.push("    node-style: node => nodes.at(node.vid).style,");
        if self
            .nodes
            .iter()
            .any(|node| matches!(node.shape, "box" | "none"))
        {
            lines.push(
                "    node-label-style: node => nodes.at(node.vid).at(\"text\", default: (:)),",
            );
        }
        lines.push("    edge-label: edge => edges.at(edge.eid).label,");
        let crossed: Vec<_> = self.cuts.iter().flat_map(|cut| &cut.edges).collect();
        if crossed.is_empty() {
            lines.push("    edge-style: edge => edges.at(edge.eid).style,");
        } else {
            lines.push(format!(
                "    ..overlays.cut-edge-style(edge => edges.at(edge.eid).style, {}),",
                typst_array(&crossed)
            ));
        }
        lines.push("  )");
        match positions {
            TypstPositions::Frozen { .. } => lines.push("  let solved = styled"),
            TypstPositions::Solved { sides } => {
                if sides.iter().any(Option::is_some) {
                    let sides: Vec<_> = sides
                        .iter()
                        .map(|side| side.map_or("none".to_owned(), |side| format!("\"{side}\"")))
                        .collect();
                    lines.push(
                        "  // Legs run along the layers, from these sides of their vertices.",
                    );
                    lines.push(format!("  let sides = {}", typst_array(&sides)));
                    lines.push("  let turn = half => {");
                    lines.push("    let side = sides.at(half.edge.edge)");
                    lines.push("    if side != none { (compass: side) }");
                    lines.push("  }");
                    lines.push("  let styled = graph.map(styled, source: turn, sink: turn)");
                }
                lines.push(
                    "  // The layout reserves the sizes the playground measured, not Typst's own.",
                );
                lines.push("  let styled = graph.map(");
                lines.push("    styled,");
                lines.push("    node: node => (statements: nodes.at(node.node).extent),");
                lines.push("    edge: edge => {");
                lines.push("      let extent = edges.at(edge.edge).extent");
                lines.push("      if extent != none { (statements: extent) }");
                lines.push("    },");
                lines.push("  )");
                lines.push("  let solved = layout(");
                lines.push("    styled,");
                for (name, value) in self.layout_arguments() {
                    lines.push(format!("    {name}: {value},"));
                }
                lines.push("  )");
            }
        }

        // A cut without a left and right side has no direction to flag.
        let cuts: Vec<_> = self
            .cuts
            .iter()
            .map(|cut| {
                let flag = if cut.oriented { "" } else { ", flag: false" };
                (typst_array(&cut.edges), flag)
            })
            .collect();
        if let Some(AnnulusOverlay { options, .. }) = annulus {
            lines.push("  overlays.draw-annulus(");
            lines.push("    solved,");
            lines.push(format!("    unit: {UNIT}pt,"));
            lines.push(format!(
                "    r-in: {}, r-out: {},",
                options.r_in, options.r_out
            ));
            lines.push("    canonical: true, conformal: true, root: \"bottom\",");
            lines.push("    node-label: node => nodes.at(node.vid).label,");
            lines.push("    node-style: node => nodes.at(node.vid).style,");
            // The annulus does not measure labels, so fit the widest one here.
            let radius = self
                .nodes
                .iter()
                .map(|node| node.drawing.size(&self.typeset).0)
                .fold(0.0, f64::max);
            lines.push(format!("    node-radius: {},", rounded(radius)));
            if !cuts.is_empty() {
                let cuts: String = cuts
                    .iter()
                    .map(|(edges, flag)| format!("(edges: {edges}{flag}), "))
                    .collect();
                lines.push(format!("    cuts: ({}),", cuts.trim_end()));
            }
        } else if self.seams.is_empty() && cuts.is_empty() {
            lines.push("  draw(");
            lines.push("    solved,");
            lines.push(format!("    unit: {UNIT}pt,"));
        } else {
            lines.push("  let rays = (solved, bounds) => {");
            if !self.seams.is_empty() {
                lines.push("    overlays.seam-cuts(solved, bounds)");
            }
            // Cuts between the states run across the drawing, from no root.
            let states = state_vertices(&self.strip.edges, &self.seams);
            let puncture = if rooted(&states) {
                ""
            } else {
                ", show-puncture: false"
            };
            for ((edges, flag), side) in cuts.into_iter().zip(flags) {
                // Flags fly toward the final state, wherever the drawing put it.
                let side = side.map_or_else(String::new, |side| format!(", side: {side}"));
                lines.push(format!(
                    "    overlays.cut-through(solved, {edges}, overhang: {CUT_OVERHANG}{flag}{side}{puncture})"
                ));
            }
            lines.push("  }");
            lines.push("  draw(");
            lines.push("    solved,");
            lines.push(format!("    unit: {UNIT}pt,"));
            lines.push("    draw-after: rays,");
            lines.push("    label-avoid: rays,");
        }
        lines.push("  )");
        lines.push("}");
    }
}

/// Whether a Typst document can solve the layout itself.
enum TypstSolve {
    /// It cannot, for this reason, and holds every position from the screen.
    Frozen(&'static str),
    /// It can, and ends in this geometry, if anything needed it solved here.
    Solved(Option<Laid>),
}

/// Where a Typst document takes its positions from.
enum TypstPositions {
    /// Every position is in the DOT source, for the reason `note` gives.
    Frozen { note: &'static str },
    /// Linnest solves the layout. Its DOT source cannot carry the `sides` that
    /// layered legs leave from, so they are listed by edge index.
    Solved { sides: Vec<Option<CompassPt>> },
}

/// Which labels Linnest places along their curves while drawing. The others
/// stay where the layout put them, or past the tip of their leg.
#[derive(Clone, Copy)]
enum CurveLabels {
    /// The layout places every label.
    None,
    /// Labels of edges that join two vertices, for layouts without labels.
    Joined,
    /// Every label: the annulus bends curves away from their flat labels.
    All,
}

/// Typst source, one statement or argument per line.
#[derive(Default)]
struct TypstDocument(String);

impl TypstDocument {
    fn push(&mut self, line: impl AsRef<str>) {
        self.0.push_str(line.as_ref());
        self.0.push('\n');
    }

    fn defines(&self, name: &str) -> bool {
        self.0.contains(&format!("#let {name} = "))
    }
}

/// Scope the drawing to the shared stylesheet and embed that sheet, so the file
/// follows the reader's light or dark scheme on its own.
fn themed(svg: &str) -> String {
    let open = svg.find('>').map_or(svg.len(), |end| end + 1);
    format!(
        "{}<style>{}</style>{}",
        svg[..open].replacen("<svg ", &format!("<svg class=\"{}\" ", style::SVG_CLASS), 1),
        style::stylesheet(),
        &svg[open..]
    )
}

/// A raw-block fence longer than any run of backticks in `source`.
fn fence(source: &str) -> String {
    let longest = source
        .split(|character| character != '`')
        .map(str::len)
        .max()
        .unwrap_or(0);
    "`".repeat((longest + 1).max(3))
}

fn typst_label(source: Option<&LabelSource>) -> String {
    source
        .and_then(|source| source.typst.clone())
        .unwrap_or_else(|| "none".to_owned())
}

/// Layout statements as a Typst dictionary of the exact strings the playground
/// gives its own solver, or `none`.
fn typst_extent(statements: Option<[(&str, String); 2]>) -> String {
    statements.map_or_else(
        || "none".to_owned(),
        |[(width, w), (height, h)]| format!("(\"{width}\": \"{w}\", \"{height}\": \"{h}\")"),
    )
}

fn typst_paint(paint: &str) -> String {
    if paint.starts_with('#') {
        format!("rgb(\"{paint}\")")
    } else {
        "none".to_owned()
    }
}

fn typst_stroke(stroke: &Stroke) -> String {
    if stroke.paint.starts_with('#') {
        format!("{} + {}pt", typst_paint(&stroke.paint), stroke.width)
    } else {
        "none".to_owned()
    }
}

fn typst_array(items: &[impl Display]) -> String {
    let mut array = String::from("(");
    for edge in items {
        let _ = write!(array, "{edge}, ");
    }
    array.truncate(array.trim_end().len());
    array.push(')');
    array
}

fn pattern_name(pattern: &Pattern) -> &'static str {
    match pattern {
        Pattern::Coil { .. } => "coil",
        Pattern::Wave { .. } => "wave",
        Pattern::Zigzag { .. } => "zigzag",
    }
}

fn pattern_definition(pattern: &Pattern) -> String {
    let name = pattern_name(pattern);
    let (amplitude, wavelength, fit) = match *pattern {
        Pattern::Coil {
            amplitude,
            wavelength,
            longitudinal_scale,
        } => (
            amplitude,
            wavelength,
            format!(
                ", pattern-coil-longitudinal-scale: {longitudinal_scale}, \
                 pattern-natural-endpoints: true"
            ),
        ),
        Pattern::Wave {
            amplitude,
            wavelength,
        }
        | Pattern::Zigzag {
            amplitude,
            wavelength,
        } => (amplitude, wavelength, String::new()),
    };
    format!(
        "#let {name} = (pattern: \"{name}\", pattern-amplitude: {amplitude}, \
         pattern-wavelength: {wavelength}{fit})"
    )
}

/// The style of one edge, whose label can follow the curve that is drawn.
fn typst_line(drawing: &EdgeDrawing, label_follows: bool) -> String {
    let mut line = format!(
        "line({}, {}pt",
        typst_paint(&drawing.stroke.paint),
        drawing.stroke.width
    );
    match drawing.stroke.dash {
        Dash::Solid => {}
        Dash::Dashed(on, off) => {
            let _ = write!(line, ", dash: ({on}pt, {off}pt)");
        }
        Dash::Dotted => line.push_str(", dash: \"dotted\""),
    }
    if let Some(pattern) = &drawing.pattern {
        let _ = write!(line, ", ..{}", pattern_name(pattern));
    }
    if drawing.flow.is_some() {
        line.push_str(", ..arrow");
    }
    if label_follows {
        line.push_str(", label: auto");
    }
    line.push(')');
    line
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_import_names_the_package_built_from_this_crate() {
        let manifest = include_str!("../../../typst/typst.toml");
        let field = |key: &str| {
            manifest
                .lines()
                .find_map(|line| line.strip_prefix(&format!("{key} = \"")))
                .and_then(|value| value.strip_suffix('"'))
                .unwrap()
        };
        assert_eq!(
            LINNEST_IMPORT,
            format!("@preview/{}:{}", field("name"), field("version"))
        );
    }

    #[test]
    fn fences_outgrow_backticks_in_the_source() {
        assert_eq!(fence("a -> b"), "```");
        assert_eq!(fence("a [label=\"```\"]"), "````");
        assert_eq!(typst_array(&[2]), "(2,)");
        assert_eq!(typst_array(&[2, 5]), "(2, 5,)");
    }
}
