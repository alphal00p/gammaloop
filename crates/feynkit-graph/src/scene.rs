//! Native drawing of a diagram: the physics scene `to_linnest` describes in
//! Typst, laid out and painted by `linnest::svg`, with native MathML labels.
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use feynkit_model::{LineKind, Model, Particle, ParticleId};
use linnest::svg::{
    AnnulusOverlay, Config, CutOverlay, Dash, Details, EdgeDrawing, LabelSource, NodeDrawing,
    Pattern, Scene, SceneOverlays, SeamOverlay, Stroke,
};
use linnest::{TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec, TypstNodeSpec};
use linnet::half_edge::EdgeAccessors;
use linnet::half_edge::involution::{EdgeIndex, Orientation};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use serde_json::{Map, Value};

use crate::{DiagramCut, DiagramEndpoint, DiagramError, FeynmanDiagram, LoopMomentumBasis};

/// The physics palette of `physics-edge-style.typ` and the highlight paints.
const INK: &str = "#3d2645";
const ACCENT: &str = "#6f4d85";
const HIGHLIGHT: &str = "#ffd166";
const OUTSIDE: &str = "#77777773";
/// External legs start one layout group either side, ten units apart.
const EXTERNAL_SPACING: f64 = 10.0;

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
    /// Returns a diagram error when a supplied momentum basis is inconsistent.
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

        let mut pages: Vec<LabelSource> = Vec::new();
        let mut hedge = 0;
        let mut edges = Vec::new();
        for (id, ends, edge) in self.edges() {
            let particle = self
                .model()
                .particle_by_id(edge.particle)
                .expect("validated diagram particle IDs resolve in the owned model");
            let direction = self.underlying().orientation(EdgeIndex(id.0));
            let orientation = orientation_name(direction);
            // Builder half-edges follow source/sink input order.
            let mut endpoint = |vertex: Option<_>| {
                vertex.map(|vertex| {
                    hedge += 1;
                    (
                        hedge - 1,
                        TypstEndpointSpec {
                            node: dense[&vertex],
                            statement: None,
                            id: None,
                            data: None,
                            port_label: None,
                            compass: None,
                            in_subgraph: false,
                            route_points: Vec::new(),
                        },
                    )
                })
            };
            let (source, sink) = (endpoint(ends.source), endpoint(ends.target));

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
                    pages
                        .iter()
                        .position(|page| *page == content)
                        .unwrap_or_else(|| {
                            pages.push(content);
                            pages.len() - 1
                        })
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
                    source.as_ref().map_or(Value::Null, |(h, _)| (*h).into()),
                ),
                (
                    "sink-hedge",
                    sink.as_ref().map_or(Value::Null, |(h, _)| (*h).into()),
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

            edges.push((
                TypstEdgeSpec {
                    name: None,
                    source: source.map(|(_, end)| end),
                    sink: sink.map(|(_, end)| end),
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
            details: Details::default(),
        }
    }

    /// A process is a star graph with a finite interaction region.
    /// Incoming and outgoing slices preserve their external-state order.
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
    /// Returns a model error for unknown particle IDs, or
    /// [`DiagramError::SceneConfiguration`] for invalid drawing settings.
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
        };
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
                drawing.details = [
                    ("particle", Value::from(particle.name.clone())),
                    ("pdg", particle.pdg_code.into()),
                    (
                        "external-state",
                        if is_incoming { "incoming" } else { "outgoing" }.into(),
                    ),
                    ("external-index", rank.into()),
                ]
                .into_iter()
                .collect();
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
    use std::collections::BTreeSet;
    use std::f64::consts::PI;

    use feynkit_model::{Model, ParticleId};
    use linnest::svg::{Config, Dash, Scene};
    use linnet::half_edge::involution::Hedge;
    use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};

    use crate::DiagramError;

    use super::{
        HIGHLIGHT, INK, OUTSIDE, PROCESS_BLOB_RADIUS, process_leg_angle, process_leg_reach,
    };
    use crate::SceneOptions;
    use crate::display::tests::one_loop;

    #[test]
    fn describes_amplitudes_as_the_typst_layout_prepares_them() {
        let diagram = one_loop();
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
        // Half-edges are numbered in builder order, as Typst's `build` does.
        assert_eq!(scalar.details.get("source-hedge"), Some(&1.into()));
        assert_eq!(scalar.details.get("sink-hedge"), Some(&2.into()));
        let document = scene.label_document().unwrap();
        assert!(!document.contains("#import"));
        assert!(document.contains("[$ \"phi\" $]"));
    }

    #[test]
    fn labels_momenta_and_highlights_regions() {
        let diagram = one_loop();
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
        let diagram = one_loop();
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
        let diagram = one_loop();
        let mut definition: serde_json::Value = serde_json::from_str(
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
        let reach = process_leg_reach(PROCESS_BLOB_RADIUS);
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
        assert!(close(process_leg_angle(true, 0, 1), PI / 2.0));
        assert!(close(process_leg_angle(true, 0, 2), PI / 4.0));
        assert!(close(process_leg_angle(true, 1, 2), 3.0 * PI / 4.0));
        for (rank, degrees) in [30.0, 90.0, 150.0].into_iter().enumerate() {
            assert!(close(
                process_leg_angle(true, rank, 3),
                degrees * PI / 180.0
            ));
        }
        // One-sided states spread evenly over the full ring.
        for rank in 0..4 {
            assert!(close(
                process_leg_angle(false, rank, 4),
                rank as f64 * PI / 2.0
            ));
        }
        // Enlarged blobs keep at least 65% of their radius exposed; tiny radii
        // are clamped to the unit blob.
        assert!(close(process_leg_reach(0.1), 3.15));
        assert!(close(process_leg_reach(5.0), 8.25));
        assert!(close(process_leg_reach(6.0), 9.9));
        for radius in [0.5, 1.15, 2.0, 3.5, 5.0, 10.0] {
            let reach = process_leg_reach(radius);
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
            Some(&serde_json::json!(2.0))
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
        let bubble = one_loop();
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
}
