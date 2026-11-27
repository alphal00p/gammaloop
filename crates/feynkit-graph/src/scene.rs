//! Native drawing of a diagram: the physics scene `to_linnest` describes in
//! Typst, laid out and painted by `linnest::svg`, with native MathML labels.
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use feynkit_model::{LineKind, Model, Particle, ParticleId};
use linnest::svg::{
    Config, Dash, Details, EdgeDrawing, HighlightDetails, HighlightOverlap, HighlightPalette,
    HighlightRegion, HighlightStyle, HullOptions, LabelSource, NodeDrawing, Pattern, Scene, Stroke,
};
use linnest::{TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec, TypstNodeSpec};
use linnet::half_edge::EdgeAccessors;
use linnet::half_edge::involution::{EdgeIndex, Orientation};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use serde_json::{Map, Value};

use crate::{AMBER_HIGHLIGHT_PAINT, DiagramError, FeynmanDiagram, LoopMomentumBasis, VertexId};

/// The physics palette of `physics-edge-style.typ` and the highlight paints.
const INK: &str = "#3d2645";
const ACCENT: &str = "#6f4d85";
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

/// One highlighted physics region. See [`FeynmanDiagram::to_scene_with_highlights`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct HighlightLayer<'a> {
    /// Original half-edges. Either half selects the entire drawn edge.
    pub hedges: &'a SuBitGraph,
    /// Original vertex IDs selected independently of half-edges.
    pub isolated: &'a BTreeSet<usize>,
    /// Paint and node treatment.
    pub style: HighlightStyle,
    /// Optional hover details and counterterm treatment.
    pub details: HighlightDetails,
}

impl<'a> HighlightLayer<'a> {
    /// Select original half-edges and isolated nodes. See [`FeynmanDiagram::to_scene_with_highlights`].
    pub fn new(
        hedges: &'a SuBitGraph,
        isolated: &'a BTreeSet<usize>,
        style: HighlightStyle,
    ) -> Self {
        Self {
            hedges,
            isolated,
            style,
            details: HighlightDetails::default(),
        }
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
    /// Fade and dot drawing elements outside all highlights.
    pub mute_outside: bool,
    /// Overlap geometry for highlighted regions.
    pub overlap: HighlightOverlap,
    /// Hull radius and nesting step.
    pub hulls: HullOptions,
    /// Refine the layout around drawn labels in short warm passes.
    pub label_feedback: bool,
    /// Explicit `impred-*` layout options.
    pub layout: Map<String, Value>,
    /// Line weight multiplier of recoloured miniature stamps; see
    /// [`MINIATURE_STAMP_WEIGHT`]. It must be positive and finite when
    /// [`HighlightOverlap::Recolour`] is selected, or drawing fails with
    /// [`DiagramError::SceneConfiguration`].
    pub stamp_weight: f64,
}

/// Default line weight multiplier of miniature stamps drawn at about 28 points,
/// where the reading-size weights look thin.
pub const MINIATURE_STAMP_WEIGHT: f64 = 1.35;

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
            mute_outside: true,
            overlap: HighlightOverlap::Auto,
            hulls: HullOptions::default(),
            label_feedback: false,
            layout: Map::new(),
            stamp_weight: 1.0,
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
        let layers = highlight.map(|hedges| HighlightLayer {
            hedges,
            isolated,
            style: HighlightStyle::Amber,
            details: HighlightDetails::default(),
        });
        self.to_scene_with_highlights(layers.as_slice(), lmb, options)
    }

    /// Draw several regions in order, keeping earlier strokes visible as casings.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::{DiagramError, FeynmanDiagram, HighlightLayer, HighlightStyle, SceneOptions};
    /// use linnet::half_edge::subgraph::SuBitGraph;
    /// use std::collections::BTreeSet;
    /// # fn scene(diagram: &FeynmanDiagram, outer: &SuBitGraph, inner: &SuBitGraph) -> Result<(), DiagramError> {
    /// let isolated = BTreeSet::new();
    /// let layers = [
    ///     HighlightLayer::new(outer, &isolated, HighlightStyle::ActedOn),
    ///     HighlightLayer::new(inner, &isolated, HighlightStyle::Treated),
    /// ];
    /// let scene = diagram.to_scene_with_highlights(&layers, None, &SceneOptions::default())?;
    /// assert_eq!(scene.graph.edges.len(), diagram.edges().count());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns a diagram error when a supplied momentum basis is inconsistent.
    ///
    /// # Panics
    /// Panics if a layer contains half-edges outside this diagram's arena.
    pub fn to_scene_with_highlights(
        &self,
        layers: &[HighlightLayer<'_>],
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

        let nodes = self
            .vertices()
            .map(|(id, vertex)| {
                let incident: Vec<Value> = self
                    .edges()
                    .filter(|(_, ends, _)| ends.source == Some(id) || ends.target == Some(id))
                    .map(|(edge, _, _)| edge.0.into())
                    .collect();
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
                        highlight_ring: Vec::new(),
                        radius: 0.16,
                        label_padding: Some(0.25),
                        label: None,
                        rectangular: false,
                        fill: "none".into(),
                        stroke: Stroke {
                            paint: INK.to_owned(),
                            width: 1.45,
                            dash: Dash::Solid,
                            round_cap: false,
                        },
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

            let vertex = |vertex: Option<VertexId>| vertex.map_or(Value::Null, |v| v.0.into());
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
                    highlight_strokes: Vec::new(),
                    stroke: drawing.stroke,
                    pattern: drawing.pattern,
                    flow: drawing.flow,
                    momentum: options.momentum_arrows,
                    momentum_offset: options.momentum_arrow_offset,
                    label,
                    details,
                },
            ));
        }

        // Open sewn initial-state connections into their two original halves.
        // The inspection IDs remain those of the unsplit physics graph.
        if options.split_initial_state {
            let initial_count = edges
                .iter()
                .filter(|(spec, drawing)| {
                    spec.source.is_some()
                        && spec.sink.is_some()
                        && drawing.details.get("external-state").is_some()
                })
                .count();
            let mut initial_index = 0;
            let mut opened = Vec::new();
            for (spec, drawing) in edges {
                let initial = drawing
                    .details
                    .get("external-state")
                    .and_then(Value::as_str)
                    .is_some();
                if initial && spec.source.is_some() && spec.sink.is_some() {
                    let mut left = spec.clone();
                    left.sink = None;
                    let mut right = spec;
                    right.source = None;
                    let y = (initial_index as f64 - (initial_count - 1) as f64 / 2.0) * 4.0;
                    initial_index += 1;
                    for (edge, side) in [(&mut left, -1.0), (&mut right, 1.0)] {
                        edge.statements
                            .insert("pos".into(), format!("{},{y}", side * EXTERNAL_SPACING));
                        edge.statements.insert("pos-mode".into(), "pin".into());
                        edge.statements.insert("pos-z".into(), "0".into());
                        edge.statements.insert("pos-z-mode".into(), "pin".into());
                    }
                    let mut left_drawing = drawing.clone();
                    let mut right_drawing = drawing;
                    let name = left_drawing
                        .details
                        .get("name")
                        .and_then(Value::as_str)
                        .unwrap_or("edge")
                        .to_owned();
                    left_drawing
                        .details
                        .insert("name", format!("{name}-source"));
                    right_drawing.details.insert("name", format!("{name}-sink"));
                    opened.push((left, left_drawing));
                    opened.push((right, right_drawing));
                } else {
                    opened.push((spec, drawing));
                }
            }
            edges = opened;
        }
        let regions: Vec<_> = layers
            .iter()
            .map(|layer| {
                let mut selected_edges = BTreeSet::new();
                let mut selected_nodes = BTreeSet::new();
                for hedge in layer.hedges.included_iter() {
                    selected_nodes.insert(dense[&VertexId(self.graph.node_id(hedge).0)]);
                    selected_edges.insert(self.graph[&hedge].0);
                }
                // Both drawn halves of a sewn initial-state edge retain its paint.
                let mut region = HighlightRegion::new(
                    edges
                        .iter()
                        .enumerate()
                        .filter_map(|(index, (edge, _))| {
                            edge.id
                                .filter(|id| selected_edges.contains(id))
                                .map(|_| index)
                        })
                        .collect(),
                    selected_nodes
                        .into_iter()
                        .chain(dense.iter().filter_map(|(id, &index)| {
                            layer.isolated.contains(&id.0).then_some(index)
                        }))
                        .collect(),
                    layer.style,
                );
                region.details = layer.details.clone();
                region
            })
            .collect();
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
        let mut scene = Scene {
            highlights: Default::default(),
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
            layout: options.layout.clone(),
            layout_passes: Vec::new(),
            layout_edges: None,
            label_feedback: options.label_feedback,
        };
        scene.apply_highlights_with_hulls(
            &regions,
            &HighlightPalette::new(AMBER_HIGHLIGHT_PAINT),
            options.mute_outside,
            options.overlap,
            options.hulls,
        );
        if options.overlap == HighlightOverlap::Recolour {
            if !(options.stamp_weight.is_finite() && options.stamp_weight > 0.0) {
                return Err(DiagramError::SceneConfiguration(format!(
                    "stamp_weight must be positive and finite, not {}",
                    options.stamp_weight
                )));
            }
            for edge in &mut scene.edges {
                edge.stroke.width *= options.stamp_weight;
            }
            for node in &mut scene.nodes {
                node.stroke.width *= options.stamp_weight;
            }
        }
        Ok(scene)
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
            highlight_strokes: Vec::new(),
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
            highlights: Default::default(),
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
                highlight_ring: Vec::new(),
                // A compact interaction region: about 1.15 drawing units
                // (≈ 15.5pt at 13.5pt per unit), so the schematic reads as
                // legs meeting a blob rather than a blob with stubs.
                radius: PROCESS_BLOB_RADIUS,
                label_padding: Some(0.25),
                label: None,
                rectangular: false,
                fill: "url(#linnest-process-hatch)".into(),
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
    use idenso::tensor::SymbolicTensor;
    use linnest::svg::{Config, Dash, HighlightOverlap, HighlightPalette, HighlightStyle, Scene};
    use linnet::half_edge::involution::Hedge;
    use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};
    use symbolica::atom::Atom;

    use crate::{
        DiagramEdge, DiagramError, DiagramVertex, ExternalLeg, ExternalState, FeynmanDiagram,
    };

    use super::{
        AMBER_HIGHLIGHT_PAINT, HighlightLayer, INK, PROCESS_BLOB_RADIUS, process_leg_angle,
        process_leg_reach,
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
        assert_eq!(scene.edges[1].stroke.paint, AMBER_HIGHLIGHT_PAINT);
        assert_eq!(scene.edges[1].stroke.dash, Dash::Dashed(0.9, 4.05));
        assert_eq!(scene.edges[2].stroke.paint, HighlightPalette::OUTSIDE_PAINT);
        assert_eq!(scene.edges[2].stroke.dash, Dash::Dotted);
        assert_eq!(scene.nodes[0].stroke.paint, AMBER_HIGHLIGHT_PAINT);
        assert_eq!(scene.nodes[1].stroke.paint, HighlightPalette::OUTSIDE_PAINT);
    }

    #[test]
    fn highlights_external_edges_dummy_loops_and_isolated_nodes() {
        let model = Model::phi4();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "highlight-regions");
        let vertex = |name: &str| DiagramVertex {
            name: name.into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
        };
        let a = builder.add_vertex(vertex("a"));
        let isolated = builder.add_vertex(vertex("isolated"));
        let mut incoming = DiagramEdge::new(particle, false);
        incoming.external = Some(ExternalLeg {
            name: "p".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        builder.add_edge(None, a, incoming).unwrap();
        let mut dummy = DiagramEdge::new(particle, false);
        dummy.is_dummy = true;
        builder.add_edge(a, a, dummy).unwrap();
        let diagram = builder.build().unwrap();
        let mut first = diagram.graph.empty_subgraph::<SuBitGraph>();
        let mut second = first.clone();
        first.add(Hedge(0));
        second.add(Hedge(1));
        let none = BTreeSet::new();
        let extra = BTreeSet::from([isolated.0]);
        let layers = [
            HighlightLayer::new(&first, &none, HighlightStyle::ActedOn),
            HighlightLayer::new(&second, &extra, HighlightStyle::Amber),
        ];
        let scene = diagram
            .to_scene_with_highlights(
                &layers,
                None,
                &SceneOptions {
                    overlap: HighlightOverlap::Casings,
                    ..SceneOptions::default()
                },
            )
            .unwrap();
        assert_eq!(scene.edges.len(), 2);
        let external = &scene.edges[0].highlight_strokes[0];
        assert_eq!(external.layer, 0);
        assert_eq!(
            external.stroke.paint,
            HighlightStyle::ActedOn.light_paint().unwrap()
        );
        let dummy = &scene.edges[1].highlight_strokes[0];
        assert_eq!(dummy.layer, 1);
        assert_eq!(dummy.stroke.paint, AMBER_HIGHLIGHT_PAINT);
        assert_eq!(scene.nodes[isolated.0].stroke.paint, AMBER_HIGHLIGHT_PAINT);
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
}
