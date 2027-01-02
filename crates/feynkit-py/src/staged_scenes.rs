//! Native drawings of the stages before numerator construction: skeletons, prepared
//! field assignments and signed routed geometries.
//!
//! The layout and paint conventions are those of `FeynmanDiagram::to_scene`, so one
//! diagram keeps its appearance from discovery to the constructed amplitude. Nothing
//! here builds a `FeynmanDiagram`, a local Feynman rule or a projector.
use std::collections::{BTreeMap, BTreeSet};
use std::mem;

use feynkit_generator::{ExternalLabel, PreparedDiagram, PreparedEndpoint, SignedRoutedDiagram};
use feynkit_graph::{DiagramError, ExternalState, MomentumSignature, SceneOptions};
use feynkit_model::{Model, Particle, ParticleId};
use linnest::svg::{Dash, Details, EdgeDrawing, LabelSource, NodeDrawing, Scene, Stroke};
use linnest::{TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec, TypstNodeSpec};
use linnet::half_edge::generate::SkeletonSnapshot;
use linnet::half_edge::involution::{Flow, Orientation};
use serde_json::Value;

/// The ink and selection paints of `feynkit_graph`'s native scenes. `themed_svg`
/// replaces exactly these values by its light and dark palette.
const INK: &str = "#3d2645";
const HIGHLIGHT: &str = "#ffd166";
const VERTEX_RADIUS: f64 = 0.16;
/// External legs start one layout group either side, ten units apart.
const EXTERNAL_SPACING: f64 = 10.0;
/// Vertical distance of the opened initial states of a sewn cross section.
const SEWN_SPACING: f64 = 4.0;
/// Extra width of the edges carrying the independent loop momenta.
const CARRIER_WIDTH: f64 = 1.1;
/// Stroke width that survives the reduction to a list thumbnail.
const THUMBNAIL_WIDTH: f64 = 1.8;

/// One physical external state attached to an edge.
struct External {
    state: Option<ExternalState>,
    index: Option<usize>,
}

impl External {
    fn state_name(&self) -> &'static str {
        self.state.map_or("crossed", |state| state.as_str())
    }
}

/// An edge before placement. A leg lacks one endpoint; an edge with both endpoints
/// and an external state is a sewn initial state of a cross section.
struct EdgeSketch {
    source: Option<usize>,
    sink: Option<usize>,
    /// Fermion-flow orientation relative to `source -> sink`, as finalization assigns it.
    orientation: Orientation,
    /// Half-edges at the source and sink ends: the finalized graph's native ones,
    /// or [`Sketch::number_half_edges`] input order for earlier stages.
    hedges: [Option<usize>; 2],
    external: Option<External>,
    drawing: EdgeDrawing,
}

impl EdgeSketch {
    fn is_leg(&self) -> bool {
        self.source.is_none() != self.sink.is_none()
    }

    /// Sewn and unlabelled legs fall back to the half that is present.
    fn incoming(&self) -> bool {
        match self.external.as_ref().and_then(|external| external.state) {
            Some(state) => state == ExternalState::Incoming,
            None => self.source.is_none(),
        }
    }
}

/// Drawable parts in vertex and edge order, independent of the stage they come from.
#[derive(Default)]
struct Sketch {
    name: Option<String>,
    /// Inspection details of each vertex, beyond its identity and incident edges.
    nodes: Vec<Details>,
    edges: Vec<EdgeSketch>,
    pages: Vec<LabelSource>,
    vertex_width: f64,
    filled_vertices: bool,
    /// Half-edges numbered so far in input order.
    numbered: usize,
}

impl Sketch {
    /// Number the present ends of the next edge in input order, as stages without a
    /// finalized graph name their half-edges.
    fn number_half_edges(
        &mut self,
        source: Option<usize>,
        sink: Option<usize>,
    ) -> [Option<usize>; 2] {
        [source, sink].map(|end| {
            end.map(|_| {
                self.numbered += 1;
                self.numbered - 1
            })
        })
    }

    /// Give `drawing` the half-edge labels `options` requests at the source and sink
    /// ends and the inspection details of both, as `FeynmanDiagram::to_scene` does.
    ///
    /// # Errors
    /// Returns the error of [`SceneOptions::half_edge_label`].
    fn label_half_edges(
        &mut self,
        drawing: &mut EdgeDrawing,
        options: &SceneOptions,
        particle: &Particle,
        [source, sink]: [Option<usize>; 2],
    ) -> Result<(), DiagramError> {
        for (page, hedge, flow) in [
            (&mut drawing.source_label, source, Flow::Source),
            (&mut drawing.sink_label, sink, Flow::Sink),
        ] {
            let Some(hedge) = hedge else { continue };
            options.inspect_half_edge(&mut drawing.details, particle, hedge, flow)?;
            *page = options
                .half_edge_label(Some(particle), hedge, flow)?
                .map(|label| self.page(label));
        }
        Ok(())
    }

    /// Equal labels share one page, and therefore one measurement.
    fn page(&mut self, label: LabelSource) -> usize {
        match self.pages.iter().position(|page| *page == label) {
            Some(index) => index,
            None => {
                self.pages.push(label);
                self.pages.len() - 1
            }
        }
    }

    /// The legs of one side from top to bottom, in edge order.
    fn side(&self, incoming: bool) -> Vec<usize> {
        (0..self.edges.len())
            .filter(|&edge| self.edges[edge].is_leg() && self.edges[edge].incoming() == incoming)
            .collect()
    }

    /// Layout statements pinning every leg: incoming states left, outgoing states right.
    fn placements(&self) -> Vec<BTreeMap<String, String>> {
        let mut placements = vec![BTreeMap::new(); self.edges.len()];
        for (edge, statements) in self.edges.iter().zip(&mut placements) {
            if edge.is_leg() {
                statements.insert("pos-z".to_owned(), "0".to_owned());
                statements.insert("pos-z-mode".to_owned(), "pin".to_owned());
            }
        }
        let (incoming, outgoing) = (self.side(true), self.side(false));
        if incoming.is_empty() || outgoing.is_empty() {
            return placements;
        }
        for (legs, group, x) in [
            (incoming, "-left", -EXTERNAL_SPACING),
            (outgoing, "+right", EXTERNAL_SPACING),
        ] {
            for (rank, &edge) in legs.iter().enumerate() {
                let y = ((legs.len() as f64 - 1.0) / 2.0 - rank as f64) * EXTERNAL_SPACING;
                for (key, value) in [
                    ("group-start-x", "true".to_owned()),
                    ("pin", format!("x:@{group}")),
                    ("pos", format!("{x},{y}")),
                    ("pos-mode", "pin".to_owned()),
                    ("pos-x-set", "true".to_owned()),
                    ("pos-y-set", "true".to_owned()),
                ] {
                    placements[edge].insert(key.to_owned(), value);
                }
            }
        }
        placements
    }

    fn node_drawings(&self) -> Vec<NodeDrawing> {
        self.nodes
            .iter()
            .enumerate()
            .map(|(index, stage_details)| {
                let incident: Vec<Value> = self
                    .edges
                    .iter()
                    .enumerate()
                    .filter(|(_, edge)| edge.source == Some(index) || edge.sink == Some(index))
                    .map(|(edge, _)| edge.into())
                    .collect();
                let mut details = stage_details.clone();
                details.insert("node", index);
                details.insert("edges", incident);
                NodeDrawing {
                    radius: VERTEX_RADIUS,
                    label_padding: Some(0.25),
                    label: None,
                    rectangular: false,
                    fill: if self.filled_vertices { INK } else { "none" }.to_owned(),
                    literal_fill: false,
                    stroke: Stroke {
                        paint: INK.to_owned(),
                        width: self.vertex_width,
                        dash: Dash::Solid,
                        round_cap: false,
                    },
                    details,
                }
            })
            .collect()
    }

    /// Assemble the scene, opening sewn initial states when requested.
    fn into_scene(self, options: &SceneOptions) -> Scene {
        let placements = self.placements();
        let nodes = self.node_drawings();
        let node_specs = (0..nodes.len())
            .map(|index| TypstNodeSpec {
                name: Some(format!("v{index}")),
                index: Some(index),
                data: None,
                pos: None,
                statements: [("layout-width", "0.16"), ("layout-height", "0.16")]
                    .map(|(key, value)| (key.to_owned(), value.to_owned()))
                    .into(),
            })
            .collect();

        let is_sewn = |edge: &EdgeSketch| {
            options.split_initial_state
                && edge.external.is_some()
                && edge.source.is_some()
                && edge.sink.is_some()
        };
        let sewn_count = self.edges.iter().filter(|edge| is_sewn(edge)).count();
        let mut sewn = 0;
        let mut edge_specs = Vec::with_capacity(self.edges.len());
        let mut edge_drawings = Vec::with_capacity(self.edges.len());
        for (index, (edge, statements)) in self.edges.into_iter().zip(placements).enumerate() {
            let split = is_sewn(&edge);
            let EdgeSketch {
                source,
                sink,
                orientation,
                hedges,
                external,
                mut drawing,
            } = edge;
            // Half-edges keep their ids, also on both opened halves.
            let [source_hedge, sink_hedge] =
                hedges.map(|hedge| hedge.map_or(Value::Null, Value::from));
            let vertex = |vertex: Option<usize>| vertex.map_or(Value::Null, Value::from);
            drawing.details.insert("edge", index);
            drawing.details.insert("name", format!("e{index}"));
            drawing.details.insert("source", vertex(source));
            drawing.details.insert("sink", vertex(sink));
            drawing.details.insert("source-hedge", source_hedge);
            drawing.details.insert("sink-hedge", sink_hedge);
            if let Some(external) = &external {
                drawing
                    .details
                    .insert("external-state", external.state_name());
                if let Some(external_index) = external.index {
                    drawing.details.insert("external-index", external_index);
                }
            }
            let spec = TypstEdgeSpec {
                name: None,
                source: source.map(endpoint),
                sink: sink.map(endpoint),
                data: None,
                orientation: Some(orientation_name(orientation).to_owned()),
                flow: None,
                id: None,
                pos: None,
                statements,
            };
            if split {
                // Both halves keep the inspection identity of the sewn edge.
                let y = (sewn as f64 - (sewn_count - 1) as f64 / 2.0) * SEWN_SPACING;
                sewn += 1;
                let (mut left, mut right) = (spec.clone(), spec);
                left.sink = None;
                right.source = None;
                for (mut half, x, suffix) in [
                    (left, -EXTERNAL_SPACING, "source"),
                    (right, EXTERNAL_SPACING, "sink"),
                ] {
                    for (key, value) in [
                        ("pos", format!("{x},{y}")),
                        ("pos-mode", "pin".to_owned()),
                        ("pos-z", "0".to_owned()),
                        ("pos-z-mode", "pin".to_owned()),
                    ] {
                        half.statements.insert(key.to_owned(), value);
                    }
                    let mut half_drawing = drawing.clone();
                    half_drawing
                        .details
                        .insert("name", format!("e{index}-{suffix}"));
                    edge_specs.push(half);
                    edge_drawings.push(half_drawing);
                }
            } else {
                edge_specs.push(spec);
                edge_drawings.push(drawing);
            }
        }
        for (index, edge) in edge_specs.iter_mut().enumerate() {
            edge.id = Some(index);
        }

        Scene {
            graph: TypstGraphSpec {
                name: self.name,
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: node_specs,
                edges: edge_specs,
            },
            nodes,
            edges: edge_drawings,
            preamble: format!("#set text(size: 9pt, fill: rgb({INK:?}))"),
            title: None,
            pages: self.pages,
            layout: options.layout.clone(),
            layout_passes: Vec::new(),
            layout_edges: None,
            label_feedback: options.label_feedback,
            overlays: Default::default(),
            svg_theme: None,
        }
    }
}

/// The Typst `orientation` statement value of a native edge orientation.
fn orientation_name(orientation: Orientation) -> &'static str {
    match orientation {
        Orientation::Default => "default",
        Orientation::Reversed => "reversed",
        Orientation::Undirected => "undirected",
    }
}

/// The orientation finalization gives an edge displaying `particle`: undirected, or
/// against an antiparticle's edge so that directed edges follow the particle flow.
fn particle_orientation(particle: &Particle, directed: bool) -> Orientation {
    if !directed {
        Orientation::Undirected
    } else if particle.is_antiparticle() {
        Orientation::Reversed
    } else {
        Orientation::Default
    }
}

fn endpoint(node: usize) -> TypstEndpointSpec {
    TypstEndpointSpec {
        node,
        statement: None,
        id: None,
        data: None,
        port_label: None,
        compass: None,
        in_subgraph: false,
        route_points: Vec::new(),
    }
}

/// Paired MathML and Typst content of an edge label, or `None` without components.
fn joined_label(components: &[LabelSource]) -> Option<LabelSource> {
    if components.is_empty() {
        return None;
    }
    let mathml: Vec<&str> = components
        .iter()
        .map(|label| label.mathml.as_str())
        .collect();
    let typst: Vec<&str> = components
        .iter()
        .map(|label| {
            label
                .typst
                .as_deref()
                .expect("stage labels carry Typst source")
        })
        .collect();
    Some(LabelSource {
        mathml: format!("<mrow>{}</mrow>", mathml.join("<mspace width=\"1em\"/>")),
        typst: Some(format!("[$ {} $]", typst.join(" quad "))),
    })
}

/// The particle's MathML notation, with its name as an escaped Typst string literal.
///
/// Imported `typstname` metadata is executable Typst source, so it never enters a
/// staged drawing: only the literal name crosses this boundary. The MathML label is
/// parsed from the LaTeX name, as in full diagram scenes, falling back to the name.
fn particle_label(particle: &Particle) -> LabelSource {
    let mut label = LabelSource::text(&particle.name);
    if let Some(mathml) = particle.mathml_label() {
        label.mathml = mathml;
    }
    label
}

fn edge_index_label(index: usize) -> LabelSource {
    LabelSource {
        mathml: format!("<msub><mi mathvariant=\"normal\">e</mi><mn>{index}</mn></msub>"),
        typst: Some(format!("upright(e)_{index}")),
    }
}

/// The signed combination of `k_i` and `p_i` as `FeynmanDiagram::to_scene` prints it.
fn momentum_label(momentum: &MomentumSignature) -> LabelSource {
    let (loops, external) = momentum.integer_coefficients();
    let mut terms = Vec::new();
    let mut mathml = String::new();
    for (head, coefficients) in [("k", loops), ("p", external)] {
        for (index, coefficient) in coefficients.into_iter().enumerate() {
            if coefficient == 0 {
                continue;
            }
            let sign = match (coefficient < 0, terms.is_empty()) {
                (true, _) => "-",
                (false, true) => "",
                (false, false) => "+",
            };
            match sign {
                "-" => mathml.push_str("<mo>−</mo>"),
                "+" => mathml.push_str("<mo>+</mo>"),
                _ => {}
            }
            let factor = match coefficient.unsigned_abs() {
                1 => String::new(),
                magnitude => magnitude.to_string(),
            };
            if !factor.is_empty() {
                mathml.push_str(&format!("<mn>{factor}</mn>"));
            }
            mathml.push_str(&format!("<msub><mi>{head}</mi><mn>{index}</mn></msub>"));
            terms.push(format!("{sign}{factor} {head}_{index}"));
        }
    }
    if terms.is_empty() {
        mathml.push_str("<mn>0</mn>");
        terms.push("0".to_owned());
    }
    LabelSource {
        mathml: format!("<mrow>{mathml}</mrow>"),
        typst: Some(terms.join(" ")),
    }
}

fn add_node_labels(scene: &mut Scene) {
    for (index, node) in scene.nodes.iter_mut().enumerate() {
        node.label = Some(scene.pages.len());
        scene.pages.push(LabelSource {
            mathml: format!("<msub><mi mathvariant=\"normal\">v</mi><mn>{index}</mn></msub>"),
            typst: Some(format!("[$ upright(v)_{index} $]")),
        });
    }
}

/// Append the requested edge, node, and half-edge labels to a finished skeleton
/// drawing. Half-edges keep the input-order IDs of their inspection details; only
/// legs have particles, so internal lines show IDs without tensor indices, and only
/// the half-edges of legs gain details of their own.
///
/// # Errors
/// Returns a model error if a leg names a particle outside `model`, or the error
/// of [`SceneOptions::half_edge_label`].
pub(crate) fn add_index_labels(
    scene: &mut Scene,
    model: &Model,
    options: &SceneOptions,
) -> Result<(), DiagramError> {
    for (spec, edge) in scene.graph.edges.iter().zip(&mut scene.edges) {
        let particle = match edge.details.get("particle").and_then(Value::as_str) {
            Some(name) => Some(model.particle(name)?),
            None => None,
        };
        let ends = [
            (spec.source.is_some(), "source-hedge", Flow::Source),
            (spec.sink.is_some(), "sink-hedge", Flow::Sink),
        ];
        let pages = [&mut edge.source_label, &mut edge.sink_label];
        for (page, (present, key, flow)) in pages.into_iter().zip(ends) {
            let hedge = edge.details.get(key).and_then(Value::as_u64);
            let hedge = hedge.and_then(|hedge| usize::try_from(hedge).ok());
            let Some(hedge) = hedge.filter(|_| present) else {
                *page = None;
                continue;
            };
            if let Some(particle) = particle {
                options.inspect_half_edge(&mut edge.details, particle, hedge, flow)?;
            }
            *page = options
                .half_edge_label(particle, hedge, flow)?
                .map(|label| {
                    scene.pages.push(label);
                    scene.pages.len() - 1
                });
        }
    }
    if options.show_edge_index {
        for (index, edge) in scene.edges.iter_mut().enumerate() {
            let index = edge_index_label(index);
            let label = match edge.label.map(|page| &scene.pages[page]) {
                Some(particle) => LabelSource {
                    mathml: format!(
                        "<mrow>{}<mspace width=\"1em\"/>{}</mrow>",
                        particle.mathml, index.mathml
                    ),
                    typst: particle
                        .typst
                        .as_ref()
                        .zip(index.typst)
                        .map(|(left, right)| {
                            format!("{} quad {right} $]", left.trim_end_matches(" $]"))
                        }),
                },
                None => joined_label(&[index]).expect("one component makes a label"),
            };
            edge.label = Some(scene.pages.len());
            scene.pages.push(label);
        }
    }
    if options.show_node_index {
        add_node_labels(scene);
    }
    Ok(())
}

/// The physical particle of a skeleton leg.
///
/// A leg stores the field at its vertex with the direction it has there. The generator
/// records both states as entering particles, so an outgoing state is conjugated back.
fn leg_particle(
    model: &Model,
    field: ParticleId,
    flow: Option<Flow>,
    state: Option<ExternalState>,
) -> Result<&Particle, DiagramError> {
    let particle = model.particle_by_id(field)?;
    let points_out = flow == Some(Flow::Source);
    let is_outgoing = state == Some(ExternalState::Outgoing);
    if flow.is_some() && points_out != is_outgoing {
        Ok(model.particle_by_id(particle.antiparticle)?)
    } else {
        Ok(particle)
    }
}

/// Draw the untyped wireframe of a skeleton: uniform lines and vertex dots.
///
/// External legs are labelled by their particle. `compact` drops every label and
/// strengthens the strokes, so the drawing survives at thumbnail size.
///
/// # Errors
/// Returns a model error if a leg refers to a particle outside `model`.
pub(crate) fn skeleton_scene(
    skeleton: &SkeletonSnapshot<ParticleId, ExternalLabel>,
    model: &Model,
    compact: bool,
) -> Result<Scene, DiagramError> {
    let view = skeleton.view();
    let width = if compact { THUMBNAIL_WIDTH } else { 1.35 };
    let mut sketch = Sketch {
        vertex_width: width,
        filled_vertices: true,
        ..Sketch::default()
    };
    let drawing = |label, details| EdgeDrawing {
        stroke: Stroke {
            paint: INK.to_owned(),
            width,
            dash: Dash::Solid,
            round_cap: true,
        },
        pattern: None,
        flow: None,
        momentum: false,
        momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
        split_gap: 0.0,
        label,
        source_label: None,
        sink_label: None,
        details,
    };
    for vertex in 0..view.n_vertices() {
        for (label, stub) in view.legs(vertex) {
            let external = match label {
                ExternalLabel::Exact { state, index } => External {
                    state: Some(*state),
                    index: Some(*index),
                },
                ExternalLabel::WithinState(state) => External {
                    state: Some(*state),
                    index: None,
                },
                ExternalLabel::AcrossStates => External {
                    state: None,
                    index: None,
                },
            };
            let particle = leg_particle(model, *stub.field, stub.flow, external.state)?;
            let details: Details = [
                ("particle", Value::from(particle.name.clone())),
                ("pdg", particle.pdg_code.into()),
            ]
            .into_iter()
            .collect();
            let page = if compact {
                None
            } else {
                joined_label(&[particle_label(particle)]).map(|label| sketch.page(label))
            };
            let outgoing = external.state == Some(ExternalState::Outgoing);
            let (source, sink) = (outgoing.then_some(vertex), (!outgoing).then_some(vertex));
            let hedges = sketch.number_half_edges(source, sink);
            sketch.edges.push(EdgeSketch {
                source,
                sink,
                orientation: Orientation::Undirected,
                hedges,
                external: Some(external),
                drawing: drawing(page, details),
            });
        }
    }
    for edge in view.edges() {
        let [source, sink] = edge.vertices.map(Some);
        let hedges = sketch.number_half_edges(source, sink);
        sketch.edges.push(EdgeSketch {
            source,
            sink,
            orientation: Orientation::Undirected,
            hedges,
            external: None,
            drawing: drawing(None, Details::default()),
        });
    }
    let automorphisms = skeleton
        .automorphisms()
        .map_or_else(|| "> 2^128".to_owned(), |order| order.to_string());
    sketch.nodes = (0..view.n_vertices())
        .map(|_| {
            [
                ("loops", Value::from(view.loops())),
                ("automorphisms", automorphisms.clone().into()),
            ]
            .into_iter()
            .collect()
        })
        .collect();
    Ok(sketch.into_scene(&SceneOptions::default()))
}

/// Draw a prepared field and interaction assignment with its physical particle lines.
///
/// Prepared diagrams have no momentum routing yet: momentum options are ignored.
///
/// # Errors
/// Returns a model error if the assignment refers to entities outside `model`.
pub(crate) fn prepared_diagram_scene(
    diagram: &PreparedDiagram,
    model: &Model,
    options: &SceneOptions,
) -> Result<Scene, DiagramError> {
    let mut sketch = Sketch {
        vertex_width: 1.45,
        ..Sketch::default()
    };
    for rule in diagram.rules() {
        let name = model.vertex_rule_by_id(rule)?.name.clone();
        sketch.nodes.push([("rule", name)].into_iter().collect());
    }
    for (index, edge) in diagram.edges().enumerate() {
        let mut particle = model.particle_by_id(edge.particle)?;
        let mut external = None;
        let mut attach = |end| match end {
            PreparedEndpoint::Vertex(vertex) => Some(vertex),
            PreparedEndpoint::External(leg) => {
                external = Some(External {
                    state: Some(leg.state),
                    index: Some(leg.index),
                });
                None
            }
        };
        let (mut source, mut sink) = (attach(edge.source), attach(edge.sink));
        // Preparation stores a leg along its particle line. Finalization normalizes a leg
        // to its physical state, entering on the incoming side, and conjugates the field
        // of a leg it reverses; the orientation then follows the displayed particle.
        if let Some(External {
            state: Some(state), ..
        }) = &external
            && source.is_none() != (*state == ExternalState::Incoming)
        {
            mem::swap(&mut source, &mut sink);
            particle = model.particle_by_id(particle.antiparticle)?;
        }
        let orientation = particle_orientation(particle, edge.directed);
        let mut components = Vec::new();
        if options.show_particle {
            components.push(particle_label(particle));
        }
        if options.show_edge_index {
            components.push(edge_index_label(index));
        }
        let hedges = sketch.number_half_edges(source, sink);
        let mut drawing = options.particle_drawing(particle, model, orientation);
        drawing.momentum = false;
        drawing.label = joined_label(&components).map(|label| sketch.page(label));
        drawing.details = [
            ("particle", Value::from(particle.name.clone())),
            ("pdg", particle.pdg_code.into()),
        ]
        .into_iter()
        .collect();
        sketch.label_half_edges(&mut drawing, options, particle, hedges)?;
        sketch.edges.push(EdgeSketch {
            source,
            sink,
            orientation,
            hedges,
            external,
            drawing,
        });
    }
    let mut scene = sketch.into_scene(options);
    if options.show_node_index {
        add_node_labels(&mut scene);
    }
    Ok(scene)
}

/// Draw a signed routed geometry with its exact momentum flow.
///
/// `highlight_lmb` thickens and recolours the independent loop-momentum carriers;
/// every other edge keeps its physical style.
///
/// # Errors
/// Returns a model error if the geometry refers to entities outside `model`.
pub(crate) fn routed_diagram_scene(
    diagram: &SignedRoutedDiagram,
    model: &Model,
    options: &SceneOptions,
    highlight_lmb: bool,
) -> Result<Scene, DiagramError> {
    let basis = diagram.loop_momentum_basis();
    let carriers: BTreeSet<_> = basis.loop_edges.iter().copied().collect();
    let show_momentum = options.show_momentum.unwrap_or(options.momentum_arrows);
    let mut sketch = Sketch {
        name: diagram.name().map(str::to_owned),
        vertex_width: 1.45,
        ..Sketch::default()
    };
    let mut dense = BTreeMap::new();
    for (id, vertex) in diagram.vertices() {
        dense.insert(id, dense.len());
        let mut details: Details = [
            ("name", Value::from(vertex.name.to_owned())),
            ("sign", diagram.sign().into()),
            (
                "automorphism_order",
                diagram.automorphism_order().to_string().into(),
            ),
        ]
        .into_iter()
        .collect();
        if let Some(rule) = vertex.interaction {
            details.insert("rule", model.vertex_rule_by_id(rule)?.name.clone());
        }
        sketch.nodes.push(details);
    }
    for (id, ends, edge) in diagram.edges() {
        let particle = model.particle_by_id(edge.particle)?;
        let orientation = edge.orientation;
        let momentum = &basis.edge_signatures[&id];
        let mut components = Vec::new();
        if options.show_particle {
            components.push(particle_label(particle));
        }
        if show_momentum {
            components.push(momentum_label(momentum));
        }
        if options.show_edge_index {
            components.push(edge_index_label(id.0));
        }
        let is_lmb = carriers.contains(&id);
        let mut drawing = options.particle_drawing(particle, model, orientation);
        if is_lmb && highlight_lmb {
            drawing.stroke.paint = HIGHLIGHT.to_owned();
            drawing.stroke.width += CARRIER_WIDTH;
        }
        drawing.label = joined_label(&components).map(|label| sketch.page(label));
        let hedges = [edge.source_hedge, edge.target_hedge];
        drawing.details = [
            ("particle", Value::from(particle.name.clone())),
            ("pdg", particle.pdg_code.into()),
            ("momentum", momentum.format_momentum().into()),
            ("is_lmb", is_lmb.into()),
        ]
        .into_iter()
        .collect();
        sketch.label_half_edges(&mut drawing, options, particle, hedges)?;
        if let Some(external) = edge.external {
            drawing
                .details
                .insert("external-name", external.name.clone());
            if ends.source.is_some() && ends.target.is_some() {
                drawing.details.insert("is_cut", external.connection);
            }
        }
        sketch.edges.push(EdgeSketch {
            source: ends.source.map(|vertex| dense[&vertex]),
            sink: ends.target.map(|vertex| dense[&vertex]),
            orientation,
            hedges,
            external: edge.external.map(|leg| External {
                state: Some(leg.state),
                index: Some(leg.index),
            }),
            drawing,
        });
    }
    let mut scene = sketch.into_scene(options);
    if options.show_node_index {
        add_node_labels(&mut scene);
    }
    Ok(scene)
}

/// Reduce any scene to a label-free wireframe for thumbnails.
///
/// Placement is untouched; particle styles, arrows, labels and inspection data go.
/// So does the theme: thumbnails paint in the surrounding text colour, and a
/// themed `<style>` inlined beside other diagrams would restyle them too.
pub(crate) fn thumbnail_scene(mut scene: Scene) -> Scene {
    let stroke = |round_cap| Stroke {
        paint: INK.to_owned(),
        width: THUMBNAIL_WIDTH,
        dash: Dash::Solid,
        round_cap,
    };
    for node in &mut scene.nodes {
        node.stroke = stroke(false);
        node.fill = INK.to_owned();
        node.label = None;
        node.details = Details::default();
    }
    for edge in &mut scene.edges {
        edge.stroke = stroke(true);
        edge.pattern = None;
        edge.flow = None;
        edge.momentum = false;
        edge.label = None;
        edge.source_label = None;
        edge.sink_label = None;
        edge.details = Details::default();
    }
    scene.pages.clear();
    scene.title = None;
    scene.label_feedback = false;
    scene.svg_theme = None;
    scene
}

#[cfg(test)]
mod tests {
    use super::*;
    use feynkit_generator::{Loops, NumeratorOptions, Process, Run};
    use idenso::display::TensorDisplaySettings;
    use std::sync::Arc;

    /// An end of a fermion line: an open external leg, or the vertex holding these legs.
    #[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
    enum End {
        Leg(u64),
        Vertex(Vec<u64>),
    }

    /// One end of a drawn line: where it attaches, and its half-edge label with the
    /// half-edge number blanked, since earlier stages number in input order.
    type LineEnd = (End, String);

    /// Each edge as its particle label, its particle name, and the ends its arrow joins:
    /// tail then head for a fermion-flow arrow, sorted for an undirected line.
    fn flow_lines(scene: &Scene) -> Vec<(String, String, Option<bool>, LineEnd, LineEnd)> {
        let index = |drawing: &EdgeDrawing| drawing.details.get("external-index").cloned();
        let mut legs = BTreeMap::<usize, Vec<u64>>::new();
        for (spec, drawing) in scene.graph.edges.iter().zip(&scene.edges) {
            if let (Some(end), Some(index)) = (
                spec.source.as_ref().xor(spec.sink.as_ref()),
                index(drawing).and_then(|index| index.as_u64()),
            ) {
                legs.entry(end.node).or_default().push(index);
            }
        }
        let end = |spec: Option<&TypstEndpointSpec>, drawing: &EdgeDrawing| match spec {
            Some(end) => {
                let mut attached = legs.get(&end.node).cloned().unwrap_or_default();
                attached.sort_unstable();
                End::Vertex(attached)
            }
            None => End::Leg(index(drawing).and_then(|i| i.as_u64()).expect("leg index")),
        };
        let half = |page: Option<usize>| {
            page.map(|page| {
                scene.pages[page]
                    .mathml
                    .replace(|c: char| c.is_ascii_digit(), "")
            })
            .unwrap_or_default()
        };
        let mut lines: Vec<_> = scene
            .graph
            .edges
            .iter()
            .zip(&scene.edges)
            .map(|(spec, drawing)| {
                let label = drawing
                    .label
                    .map(|page| scene.pages[page].mathml.clone())
                    .unwrap_or_default();
                let particle = drawing.details.get("particle").unwrap().to_string();
                let (source, sink) = (
                    (
                        end(spec.source.as_ref(), drawing),
                        half(drawing.source_label),
                    ),
                    (end(spec.sink.as_ref(), drawing), half(drawing.sink_label)),
                );
                let (tail, head) = match drawing.flow {
                    Some(true) => (source, sink),
                    Some(false) => (sink, source),
                    None => (source.clone().min(sink.clone()), source.max(sink)),
                };
                (label, particle, drawing.flow.map(|_| true), tail, head)
            })
            .collect();
        lines.sort();
        lines
    }

    /// The source and sink half-edge label of each drawn edge, as MathML.
    fn half_edge_labels(scene: &Scene) -> Vec<[Option<&str>; 2]> {
        scene
            .edges
            .iter()
            .map(|drawing| {
                [drawing.source_label, drawing.sink_label]
                    .map(|page| page.map(|page| scene.pages[page].mathml.as_str()))
            })
            .collect()
    }

    fn assert_stages_match_full_diagram(model: Model, incoming: [&str; 2], outgoing: [&str; 2]) {
        let run = Run::default().threads(1);
        let model = Arc::new(model);
        let prepared = Process::new(incoming, outgoing)
            .amplitude(Loops::total(0..=0))
            .generate(Arc::clone(&model), &run)
            .unwrap();
        let routed = prepared.route(&NumeratorOptions::default(), &run).unwrap();
        let built = routed.numerators_ref(&run).unwrap();
        assert!(!routed.is_empty());
        assert_eq!(built.sources(), routed.sources());
        let mut charged = 0;
        for ((show_half_edge_index, show_tensor_indices), index_style) in
            [(false, false), (true, false), (false, true), (true, true)]
                .into_iter()
                .flat_map(|flags| ["alphabet", "graph"].map(|style| (flags, style)))
        {
            let options = SceneOptions {
                momentum_arrows: false,
                show_momentum: Some(false),
                show_particle: true,
                show_edge_index: false,
                show_node_index: false,
                show_half_edge_index,
                show_tensor_indices,
                tensor_display: TensorDisplaySettings {
                    index_style: index_style.to_owned(),
                    ..TensorDisplaySettings::default()
                },
                ..SceneOptions::default()
            };
            for (position, routed_diagram) in routed.iter().enumerate() {
                let full = built
                    .get(position)
                    .unwrap()
                    .to_scene(None, &BTreeSet::new(), None, &options)
                    .unwrap();
                let expected = flow_lines(&full);
                charged += expected.iter().filter(|line| line.2.is_some()).count();
                let routed_scene =
                    routed_diagram_scene(routed_diagram, &model, &options, false).unwrap();
                assert_eq!(flow_lines(&routed_scene), expected, "routed {position}");
                let source = prepared.get(routed.sources()[position]).unwrap();
                let prepared_scene = prepared_diagram_scene(source, &model, &options).unwrap();
                // Prepared half-edges are numbered by drawing, so the comparison
                // ignores label digits. Alphabet symbols encode those numbers as
                // well; only the graph style compares across numberings.
                if index_style == "graph" {
                    assert_eq!(flow_lines(&prepared_scene), expected, "prepared {position}");
                }
                // Routed half-edges are the finalized graph's own, not a drawing count,
                // so routed inspection and labels match the finalized scene exactly.
                for ((_, _, edge), drawing) in routed_diagram.edges().zip(&routed_scene.edges) {
                    let hedge = |hedge: Option<usize>| hedge.map_or(Value::Null, Value::from);
                    assert_eq!(
                        drawing.details.get("source-hedge"),
                        Some(&hedge(edge.source_hedge))
                    );
                    assert_eq!(
                        drawing.details.get("sink-hedge"),
                        Some(&hedge(edge.target_hedge))
                    );
                }
                for (drawing, finalized) in routed_scene.edges.iter().zip(&full.edges) {
                    for key in [
                        "edge",
                        "source-hedge",
                        "sink-hedge",
                        "source-details",
                        "sink-details",
                    ] {
                        assert_eq!(drawing.details.get(key), finalized.details.get(key));
                    }
                }
                assert_eq!(half_edge_labels(&routed_scene), half_edge_labels(&full));
                // Prepared labels and details name the half-edges their inspection
                // data names.
                for (drawing, labels) in prepared_scene
                    .edges
                    .iter()
                    .zip(half_edge_labels(&prepared_scene))
                {
                    for (side, label) in ["source", "sink"].into_iter().zip(labels) {
                        let hedge = drawing.details.get(&format!("{side}-hedge"));
                        let own = drawing.details.get(&format!("{side}-details"));
                        let Some(hedge) = hedge.and_then(Value::as_u64) else {
                            assert!(own.is_none());
                            continue;
                        };
                        // Every particle of the process carries spin.
                        let slot = own.unwrap()["expanded-properties"][0][1].as_str().unwrap();
                        assert!(slot.ends_with(&format!("hedge({hedge}, 1))")), "{slot}");
                        let Some(label) = label.filter(|_| show_half_edge_index) else {
                            continue;
                        };
                        assert!(
                            label.contains(&format!("<mi>h</mi><mn>{hedge}</mn>")),
                            "{label}"
                        );
                    }
                }
                let labelled = half_edge_labels(&full).iter().flatten().flatten().count();
                assert_eq!(labelled > 0, show_half_edge_index || show_tensor_indices);
            }
        }
        assert!(charged > 0, "the process draws fermion-flow arrows");
    }

    #[test]
    fn staged_fermion_flow_and_labels_match_the_full_diagram() {
        assert_stages_match_full_diagram(Model::qed(), ["e-", "e+"], ["a", "a"]);
        assert_stages_match_full_diagram(Model::qcd(), ["u", "u~"], ["g", "g"]);
    }

    #[test]
    fn skeleton_half_edge_labels_show_ids_and_leg_indices() {
        let run = Run::default().threads(1);
        let model = Arc::new(Model::qcd());
        let prepared = Process::new(["u", "u~"], ["g", "g"])
            .amplitude(Loops::total(0..=0))
            .generate(Arc::clone(&model), &run)
            .unwrap();
        let skeleton = prepared.get(0).unwrap().skeleton();
        for (show_half_edge_index, show_tensor_indices) in
            [(false, false), (true, false), (false, true), (true, true)]
        {
            let options = SceneOptions {
                show_half_edge_index,
                show_tensor_indices,
                ..SceneOptions::default()
            };
            let mut scene = skeleton_scene(skeleton, &model, false).unwrap();
            add_index_labels(&mut scene, &model, &options).unwrap();
            let mut internal = 0;
            for ((spec, drawing), labels) in scene
                .graph
                .edges
                .iter()
                .zip(&scene.edges)
                .zip(half_edge_labels(&scene))
            {
                // Only legs have particles, hence tensor indices.
                let leg = drawing.details.get("particle").is_some();
                internal += usize::from(!leg);
                let ends = [spec.source.is_some(), spec.sink.is_some()];
                for ((present, side), label) in ends.into_iter().zip(["source", "sink"]).zip(labels)
                {
                    let own = drawing.details.get(&format!("{side}-details"));
                    assert_eq!(own.is_some(), present && leg, "{side} details");
                    let shown = present && (show_half_edge_index || (leg && show_tensor_indices));
                    assert_eq!(label.is_some(), shown, "{side} of {:?}", drawing.details);
                    let Some(label) = label else { continue };
                    let hedge = drawing.details.get(&format!("{side}-hedge"));
                    let hedge = hedge.and_then(Value::as_u64).unwrap();
                    let id = format!("<msub><mi>h</mi><mn>{hedge}</mn></msub>");
                    assert_eq!(label.contains(&id), show_half_edge_index, "{label}");
                    // Index symbols are identifiers besides the ID's `h`.
                    assert_eq!(
                        label.replace(&id, "").contains("<mi"),
                        leg && show_tensor_indices,
                        "{label}"
                    );
                }
            }
            assert!(
                internal > 0,
                "a tree skeleton with four legs has an internal line"
            );
        }
    }

    #[test]
    fn constructed_thumbnails_carry_no_theme_style() {
        let run = Run::default().threads(1);
        let model = Arc::new(Model::qed());
        let prepared = Process::new(["e-", "e+"], ["a", "a"])
            .amplitude(Loops::total(0..=0))
            .generate(Arc::clone(&model), &run)
            .unwrap();
        let routed = prepared.route(&NumeratorOptions::default(), &run).unwrap();
        let built = routed.numerators_ref(&run).unwrap();
        let scene = built
            .get(0)
            .unwrap()
            .to_scene(None, &BTreeSet::new(), None, &SceneOptions::default())
            .unwrap();
        assert!(scene.svg_theme.is_some(), "constructed scenes are themed");
        let thumbnail = thumbnail_scene(scene);
        assert!(thumbnail.svg_theme.is_none());
        let svg = thumbnail.render(&thumbnail.typeset(&[]).unwrap()).unwrap();
        assert!(svg.contains("<svg"));
        assert!(!svg.contains("feynkit-diagram-svg"), "{svg}");
        assert!(!svg.contains("<style"), "{svg}");
    }

    #[test]
    fn staged_particle_labels_never_carry_imported_typst_source() {
        let model = Model::qed();
        let electron = model.particle_id("e-").unwrap();
        let injected = "#panic(\"typst\")";
        let mut particle = model.particle_by_id(electron).unwrap().clone();
        particle.typstname = Some(injected.to_owned());
        assert_eq!(particle.typst_label(), injected);
        let label = particle_label(&particle);
        assert_eq!(label.typst.as_deref(), Some("\"e-\""));
        assert!(!label.typst.unwrap().contains(injected));
    }
}
