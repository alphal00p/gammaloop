use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use crate::{DiagramEndpoint, DiagramError, DiagramHalfEdge, FeynmanDiagram, LoopMomentumBasis};
use linnet::half_edge::EdgeAccessors;
use linnet::half_edge::involution::{EdgeIndex, Flow, Orientation};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use symbolica::atom::AtomCore;

/// The Typst dictionary of the `entries`, each `key: value` in Typst source.
pub(crate) fn typst_dictionary(entries: &[String]) -> String {
    if entries.is_empty() {
        "(:)".to_owned()
    } else {
        format!("({})", entries.join(", "))
    }
}

pub(crate) fn typst_string(value: &str) -> String {
    let mut output = String::with_capacity(value.len() + 2);
    output.push('"');
    for character in value.chars() {
        match character {
            '\\' => output.push_str("\\\\"),
            '"' => output.push_str("\\\""),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            character if character.is_control() => {
                write!(output, "\\u{{{:x}}}", character as u32)
                    .expect("writing to a string cannot fail");
            }
            character => output.push(character),
        }
    }
    output.push('"');
    output
}

impl FeynmanDiagram {
    /// The `particle-map` binding of the shared physics styles for this diagram's particles.
    pub(crate) fn typst_particle_map(&self) -> String {
        let mut output = String::from("#let particle-map = (\n");
        let particles = self
            .edges()
            .map(|(_, _, edge)| edge.particle)
            .collect::<BTreeSet<_>>();
        if particles.is_empty() {
            output.push(':');
        }
        for particle in particles {
            let particle = self
                .model()
                .particle_by_id(particle)
                .expect("validated particle ID");
            writeln!(
                output,
                "  {}: {},",
                typst_string(&particle.name),
                particle.generate_edge_typst_dict(self.model())
            )
            .expect("writing to a string cannot fail");
        }
        output.push_str(")\n");
        output
    }

    /// Emit a complete Typst document that renders this diagram with Linnest.
    ///
    /// The document imports the canonical Linnest package tree at
    /// `crates/linnest/typst`, which must be available below the Typst project
    /// root together with its sibling Kurvst package and the shared physics
    /// styles in `assets/embedded/drawing/templates`. Particle spin, color,
    /// charge, mass, and TeX names select line patterns, arrows, and labels.
    /// Interaction vertices retain their native identifiers. Amplitude external
    /// legs are dangling half-edges and retain their names, indices, and
    /// incoming/outgoing states as edge data.
    ///
    /// GammaLoop's shared physics layout owns particle styling, label measurement,
    /// force settings, and left/right amplitude placement. Finalized cross sections
    /// contain paired initial-state edges, opened for drawing by default with the
    /// templates' `open-initial-states`, which also opens them in DOT drawings. Set
    /// `options.split-initial-state` to false to retain their sewn appearance.
    /// Inspection and highlighting always refer to the original diagram.
    ///
    /// The document binds `tensor-index-labels`, the labels of every half-edge
    /// with tensor indices in every index style, with and without dimensions, as
    /// the tensor display prints them together with the numerator: trusted math
    /// content keyed by native half-edge ID. It reaches the physics style as the
    /// `tensor-index-labels` render option, which selects them with its
    /// `index-style` and `show-dimensions` options; endpoint data carries none.
    ///
    /// It also binds `half-edge-details`, what inspecting each half-edge shows in
    /// every index style: its particle, side, indices, representations and Spenso
    /// slots. Edges refer to them in their `inspection` data, whether or not the
    /// drawing labels the indices.
    ///
    /// A native half-edge selection highlights the corresponding structural
    /// halves while retaining the complete graph and its particle styles.
    /// The complement is faded and dotted; an empty selection fades everything.
    /// Selected isolated vertices are supplied separately from the half-edges.
    /// `config` is a trusted native Typst configuration expression, serialized by
    /// Linnet at the Python boundary. The optional basis is validated against this
    /// graph; its signatures supply momentum labels and SVG inspection metadata.
    pub fn to_linnest(
        &self,
        highlight: Option<&SuBitGraph>,
        isolated: &BTreeSet<usize>,
        lmb: Option<&LoopMomentumBasis>,
        config: &str,
    ) -> Result<String, DiagramError> {
        let basis = lmb.unwrap_or_else(|| self.loop_momentum_basis());
        if lmb.is_some() {
            basis.validate(self)?;
        }
        let internal_vertices: Vec<_> = self.vertices().collect();
        let internal_ids: BTreeMap<_, _> = internal_vertices
            .iter()
            .map(|(id, _)| (*id, id.0))
            .collect();

        let mut output = String::from(
            r##"#set page(width: auto, height: auto, margin: (x: 2mm, y: 2mm), fill: none)
#set text(size: 9pt)
#import "crates/linnest/typst/src/graph.typ" as graph
#import "crates/linnest/typst/src/subgraph.typ" as subgraph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "assets/embedded/drawing/templates/layout-core.typ" as physics-layout
#import "assets/embedded/drawing/templates/physics-edge-style.typ" as physics
#import physics: palette, massive, massless, dashed, dotted, source-stroke, sink-stroke, fermion-flow, wave, coil, zigzag
#import graph: build, edge, node, sink, source
#set text(fill: palette.ink)

"##,
        );
        // Half-edge indices in every index style, as the tensor display prints them
        // with the numerator, so that the Typst styles also show its collisions.
        // Trusted math content reaches the physics style through the render
        // options, never through endpoint data, which imported graphs control.
        let index_labels = self.styled_index_labels()?;
        writeln!(
            output,
            "#let tensor-index-labels = {}\n#let half-edge-details = {}",
            self.typst_tensor_index_labels(&index_labels),
            self.typst_half_edge_details(&index_labels),
        )
        .expect("writing to a string cannot fail");
        output.push_str(&self.typst_particle_map());
        write!(
            output,
            r##"
#context {{
  let config = {config}
  let options = config.at("options", default: (:))
  let options = (label-fill: palette.ink, tensor-index-labels: tensor-index-labels) + if options == none {{ (:) }} else {{ options }}
  // Inspecting a half-edge names its indices in the index style of the labels.
  let half-edge-details = half-edge-details.at(options.at("index-style", default: "alphabet"), default: (:))
  let raw = build({{
"##
        )
        .expect("writing to a string cannot fail");

        for (id, vertex) in &internal_vertices {
            let dense_id = internal_ids[id];
            let interaction = vertex
                .interaction
                .and_then(|rule| self.model().vertex_rule_by_id(rule).ok())
                .map(|rule| typst_string(&rule.name))
                .unwrap_or_else(|| "none".to_owned());
            let incident = self
                .edges()
                .filter(|(_, endpoints, _)| {
                    endpoints.source == Some(*id) || endpoints.target == Some(*id)
                })
                .map(|(edge, _, _)| format!("{},", edge.0))
                .collect::<String>();
            writeln!(
                output,
                "    node(<v{dense_id}>, id: {dense_id}, inspection: (node: {}, edges: ({incident})), feynkit-name: {}, interaction: {}, numerator: {})",
                id.0,
                typst_string(&vertex.name),
                interaction,
                typst_string(&crate::NumeratorInterface::export(&vertex.numerator).0.to_canonical_string()),
            )
            .expect("writing to a string cannot fail");
        }

        for (id, endpoints, edge) in self.edges() {
            let particle = self
                .model()
                .particle_by_id(edge.particle)
                .expect("validated diagram particle IDs resolve in the owned model");
            let source_internal = endpoints.source.map(|vertex| internal_ids[&vertex]);
            let target_internal = endpoints.target.map(|vertex| internal_ids[&vertex]);
            let orientation = match self.underlying().orientation(EdgeIndex(id.0)) {
                Orientation::Default => "default",
                Orientation::Reversed => "reversed",
                Orientation::Undirected => "undirected",
            };
            // Typst numbers the rebuilt half-edges in edge order; endpoint data
            // and inspection keep the native IDs that half-edge labels, numerators
            // and `FeynmanDiagram::subgraph` use.
            let native_hedge = |endpoint| self.half_edge_id(DiagramHalfEdge { edge: id, endpoint });
            let diagram_hedge = |endpoint| {
                native_hedge(endpoint)
                    .expect("an endpoint with a vertex has a native half-edge")
                    .0
            };
            let inspection_hedge = |endpoint| {
                native_hedge(endpoint)
                    .map_or_else(|| "none".to_owned(), |hedge| hedge.0.to_string())
            };
            let half_edge_details = [
                ("source", DiagramEndpoint::Source),
                ("sink", DiagramEndpoint::Target),
            ]
            .into_iter()
            .filter_map(|(side, endpoint)| {
                let hedge = native_hedge(endpoint)?.0;
                Some(format!(
                    ", {side}-details: half-edge-details.at(\"{hedge}\", default: none)"
                ))
            })
            .collect::<String>();
            let source_spec = |vertex: usize| {
                let hedge = diagram_hedge(DiagramEndpoint::Source);
                format!("source(<v{vertex}>, diagram-hedge: {hedge})")
            };
            let sink_spec = |vertex: usize| {
                let hedge = diagram_hedge(DiagramEndpoint::Target);
                format!("sink(<v{vertex}>, diagram-hedge: {hedge})")
            };
            let endpoint_spec = match (source_internal, target_internal) {
                (Some(source), Some(target)) => {
                    format!(
                        "{}, <e{}>, {}",
                        source_spec(source),
                        id.0,
                        sink_spec(target)
                    )
                }
                (Some(source), None) => format!("{}, <e{}>", source_spec(source), id.0),
                (None, Some(target)) => format!("<e{}>, {}", id.0, sink_spec(target)),
                (None, None) => unreachable!("every native edge has an incident interaction"),
            };
            let external_metadata = edge.external.as_ref().map(|external| format!(
                ", external-state: {:?}, external-index: {}, external-name: {}, external-connection: {}",
                external.state.as_str(), external.index, typst_string(&external.name), external.connection,
            )).unwrap_or_default();
            let cut_metadata = edge
                .external
                .as_ref()
                .filter(|_| endpoints.source.is_some() && endpoints.target.is_some())
                .map(|external| format!(", is_cut: {}", external.connection))
                .unwrap_or_default();
            let momentum = &basis.edge_signatures[&id];
            let (loops, external) = momentum.integer_coefficients();
            let loops = loops
                .iter()
                .map(|value| format!("{value},"))
                .collect::<String>();
            let external = external
                .iter()
                .map(|value| format!("{value},"))
                .collect::<String>();
            writeln!(
                output,
                "    edge({endpoint_spec}, id: {}, orientation: {orientation:?}, particle: {}, pdg: {}, directed: {}, numerator: {}, inspection: (edge: {edge_id}, source: {}, sink: {}, source-hedge: {}, sink-hedge: {}{half_edge_details}), momentum: {}, momentum-signature: (loops: ({loops}), external: ({external})){external_metadata}{cut_metadata})",
                id.0,
                typst_string(&particle.name),
                particle.pdg_code,
                edge.directed,
                typst_string(&crate::NumeratorInterface::export(&edge.numerator).0.to_canonical_string()),
                endpoints.source.map(|vertex| vertex.0.to_string()).unwrap_or_else(|| "none".to_owned()),
                endpoints.target.map(|vertex| vertex.0.to_string()).unwrap_or_else(|| "none".to_owned()),
                inspection_hedge(DiagramEndpoint::Source),
                inspection_hedge(DiagramEndpoint::Target),
                typst_string(&momentum.format_momentum()),
                edge_id = id.0,
            )
            .expect("writing to a string cannot fail");
        }

        writeln!(
            output,
            "  }}, name: {}, data: (symmetry-factor: {}, overall-factor: {}, numerator: {}, loop-count: {}))",
            typst_string(self.name().unwrap_or_default()),
            self.symmetry_factor(),
            typst_string(&self.overall_factor().to_canonical_string()),
            typst_string(&crate::NumeratorInterface::export(self.numerator()?).0.to_canonical_string()),
            self.loop_count(),
        )
        .expect("writing to a string cannot fail");
        let (highlight_options, node_style) = if let Some(highlight) = highlight {
            let mut source = String::new();
            let mut sink = String::new();
            let mut nodes = isolated.clone();
            for hedge in highlight.included_iter() {
                nodes.insert(self.graph.node_id(hedge).0);
                let selected = match self.graph.flow(hedge) {
                    Flow::Source => &mut source,
                    Flow::Sink => &mut sink,
                };
                write!(selected, "{}, ", self.graph[&hedge].0)
                    .expect("writing to a string cannot fail");
            }
            // Typst rebuilds the graph in edge order. Structural edge halves
            // preserve selection identity even when native hedge IDs differ.
            writeln!(
                output,
                "  let highlighted = subgraph.select(raw, source: ({source}), sink: ({sink}))"
            )
            .expect("writing to a string cannot fail");
            let nodes = nodes
                .into_iter()
                .map(|node| format!("{node}, "))
                .collect::<String>();
            writeln!(
                output,
                r##"  let selected-nodes = ({nodes})
  let selected-stroke = rgb("#ffd166") + 1.2pt
  let selected-edge-style = edge => (stroke: physics.source-style(edge, map: particle-map).stroke + (paint: rgb("#ffd166")))
  let outside-stroke = (paint: rgb("#777777").transparentize(55%), thickness: 0.6pt, dash: "dotted")"##
            )
            .expect("writing to a string cannot fail");
            (
                "    draw: (subgraph: ((subgraph: subgraph.complement(raw, highlighted), edge-style: (stroke: outside-stroke)), (subgraph: highlighted, edge-style: selected-edge-style)), subgraph-edge-underlay: false),\n",
                "node-style: node => physics.node-style + if node.vid in selected-nodes { (stroke: selected-stroke) } else { (stroke: outside-stroke) }",
            )
        } else {
            ("    :\n", ":")
        };
        write!(
            output,
            r##"
  if not ("mode", "amplitude-mode", "cross-section-mode").any(key => options.keys().contains(key)) {{
    options += (mode: "{}",)
  }}
  // GammaLoop's shared layout opens the sewn initial-state connections; open
  // them here first so the selection can follow the opened halves.
  if options.at("split-initial-state", default: true) {{
    let opened = physics-layout.open-initial-states(raw, graph: graph, subgraph: subgraph)
{remap_highlight}    raw = opened
  }}
  let style = config.at("style", default: (:))
  let node-label-default = if options.at("show-node-index", default: false) or options.at("debug", default: false) {{ (:) }} else {{ (node-label: none) }}
  let style = node-label-default + ({node_style}) + if style == none {{ (:) }} else {{ style }}
  let draw = config.at("draw", default: (:))
  let draw = if draw == none {{ (:) }} else {{ draw }}
  let drawing = (
{highlight_options}  )
  physics-layout.render-layout(
    config + (options: options, style: style, draw: drawing.at("draw", default: (:)) + draw),
    input: raw,
    graph: graph,
    subgraph: subgraph,
    renderer: renderer,
    physics: physics,
    edge-style: (map: particle-map, default-edge: physics.default-edge),
  )
}}
"##,
            if self.cuts().is_empty() && !self.is_selection_only() {
                "amplitude"
            } else {
                "cross-section"
            },
            remap_highlight = if highlight.is_some() {
                "    highlighted = subgraph.select(opened, hedges: graph.edges(opened).map(e => (e.source, e.sink).filter(h => h != none and subgraph.contains(highlighted, h.at(\"origin\", default: h.hedge))).map(h => h.hedge)).flatten())\n"
            } else { "" },
        )
        .expect("writing to a string cannot fail");
        Ok(output)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use std::collections::BTreeSet;
    use std::sync::Arc;

    use linnet::half_edge::involution::Hedge;
    use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};

    use crate::{
        DiagramEdge, DiagramEndpoint, DiagramHalfEdge, DiagramVertex, EdgeId, ExternalLeg,
        ExternalState, FeynmanDiagram,
    };
    use feynkit_model::Model;

    fn display_model() -> Arc<Model> {
        Arc::new(Model::from_json(
            r#"{
                "name":"display","restriction":null,"orders":[],
                "parameters":[
                    {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null},
                    {"name":"M","lhablock":"MASS","lhacode":[25],"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null}
                ],
                "particles":[{"pdg_code":25,"name":"phi","antiname":"phi","spin":1,"color":1,"mass":"M","width":"ZERO","texname":"phi","antitexname":"phi","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0}],
                "propagators":[{"name":"phi_prop","particle":"phi","numerator":"1","denominator":"P^2-M^2"}],
                "lorentz_structures":[
                    {"name":"L3","spins":[1,1,1],"structure":"1"},
                    {"name":"L1","spins":[1],"structure":"1"}
                ],
                "couplings":[],
                "vertex_rules":[
                    {"name":"V_1","particles":["phi","phi","phi"],"color_structures":["1"],"lorentz_structures":["L3"],"couplings":[[null]]},
                    {"name":"V_3","particles":["phi","phi","phi"],"color_structures":["1"],"lorentz_structures":["L3"],"couplings":[[null]]},
                    {"name":"V\"1","particles":["phi"],"color_structures":["1"],"lorentz_structures":["L1"],"couplings":[[null]]}
                ]
            }"#,
        ).unwrap())
    }

    pub(crate) fn one_loop() -> FeynmanDiagram {
        let model = display_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "bubble");
        let mut incoming = DiagramEdge::new(particle, false);
        incoming.external = Some(ExternalLeg {
            name: "p1".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        let mut outgoing = DiagramEdge::new(particle, false);
        outgoing.external = Some(ExternalLeg {
            name: "p2".into(),
            index: 1,
            state: ExternalState::Outgoing,
            connection: 1,
        });
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let scalar = || DiagramEdge::new(particle, false);
        builder.add_edge(None, left, incoming).unwrap();
        builder.add_edge(left, right, scalar()).unwrap();
        builder.add_edge(left, right, scalar()).unwrap();
        builder.add_edge(right, None, outgoing).unwrap();
        builder.build().unwrap()
    }

    #[test]
    fn emits_deterministic_complete_linnest_source_for_a_loop() {
        let diagram = one_loop();
        let source = diagram
            .to_linnest(None, &BTreeSet::new(), None, "(:)")
            .unwrap();

        assert_eq!(
            source,
            diagram
                .to_linnest(None, &BTreeSet::new(), None, "(:)")
                .unwrap()
        );
        assert!(source.starts_with("#set page(width: auto"));
        assert!(source.contains("#import \"crates/linnest/typst/src/graph.typ\" as graph"));
        assert_eq!(source.matches("    node(").count(), 2);
        assert!(source.contains("node(<v0>, id: 0"));
        assert!(source.contains("node(<v1>, id: 1"));
        // Endpoints carry the native half-edges that numerators and labels name.
        let hedge = |edge, endpoint| {
            diagram
                .half_edge_id(DiagramHalfEdge {
                    edge: EdgeId(edge),
                    endpoint,
                })
                .unwrap()
                .0
        };
        let incoming = hedge(0, DiagramEndpoint::Target);
        let outgoing = hedge(3, DiagramEndpoint::Source);
        assert!(source.contains(&format!(
            "edge(<e0>, sink(<v0>, diagram-hedge: {incoming}), id: 0"
        )));
        assert!(source.contains(&format!(
            "edge(source(<v1>, diagram-hedge: {outgoing}), <e3>, id: 3"
        )));
        // Inspection targets the same native half-edges, not Typst's rebuild order.
        assert!(source.contains(&format!(
            "inspection: (edge: 0, source: none, sink: 0, source-hedge: none, sink-hedge: {incoming}, sink-details: half-edge-details.at(\"{incoming}\", default: none))"
        )));
        assert!(source.contains(&format!(
            "inspection: (edge: 3, source: 1, sink: none, source-hedge: {outgoing}, sink-hedge: none, source-details: half-edge-details.at(\"{outgoing}\", default: none))"
        )));
        assert!(!source.contains("e.source.hedge"));
        // Scalars carry no tensor indices, yet the render options bind the
        // trusted labels, and endpoint data never carries any.
        assert!(source.contains("#let tensor-index-labels = (:)\n"));
        assert!(source.contains("tensor-index-labels: tensor-index-labels)"));
        // Inspecting a half-edge names its particle and side in every index style.
        let details = source
            .lines()
            .find_map(|line| line.strip_prefix("#let half-edge-details = "))
            .unwrap();
        for style in ["alphabet", "graph", "raw"] {
            assert!(details.contains(&format!("\"{style}\": (\"0\": (summary: ")));
        }
        assert!(details.contains(&format!("\"{incoming}\": (summary: \"phi · sink\", ")));
        assert!(details.contains(&format!("\"{outgoing}\": (summary: \"phi · source\", ")));
        assert!(!source.contains("tensor-indices"));
        for edge in [1, 2] {
            let (source_hedge, sink_hedge) = (
                hedge(edge, DiagramEndpoint::Source),
                hedge(edge, DiagramEndpoint::Target),
            );
            assert!(source.contains(&format!(
                "edge(source(<v0>, diagram-hedge: {source_hedge}), <e{edge}>, sink(<v1>, diagram-hedge: {sink_hedge}), id: {edge}"
            )));
        }
        assert!(source.contains("physics-layout.render-layout("));
        assert!(source.contains("mode: \"amplitude\""));
        assert!(!source.contains("is_cut:"));
        assert!(!source.contains("pos: graph.pos"));
        assert!(source.contains("dash: dashed"));
        assert!(source.ends_with("}\n"));
    }

    #[test]
    fn focuses_exact_native_halves_without_changing_graph_or_layout() {
        let diagram = one_loop();
        let baseline = diagram
            .to_linnest(None, &BTreeSet::new(), None, "(:)")
            .unwrap();
        let empty = diagram.graph.empty_subgraph::<SuBitGraph>();
        let empty_source = diagram
            .to_linnest(Some(&empty), &BTreeSet::new(), None, "(:)")
            .unwrap();
        assert_ne!(empty_source, baseline);
        assert!(
            empty_source
                .contains("  let highlighted = subgraph.select(raw, source: (), sink: ())\n")
        );
        assert!(empty_source.contains("  let selected-nodes = ()\n"));

        // Select the incoming and outgoing dangling legs, plus opposite halves
        // of the two parallel internal edges. Their partners stay unselected.
        let mut selected = empty;
        for hedge in [Hedge(0), Hedge(1), Hedge(4), Hedge(5)] {
            selected.add(hedge);
        }
        let source = diagram
            .to_linnest(Some(&selected), &BTreeSet::new(), None, "(:)")
            .unwrap();
        let selection =
            "  let highlighted = subgraph.select(raw, source: (1, 3, ), sink: (0, 2, ))\n";
        assert!(source.contains(selection));
        assert!(source.contains("  let selected-nodes = (0, 1, )\n"));
        assert!(source.contains("subgraph.complement(raw, highlighted)"));
        assert!(source.contains("subgraph-edge-underlay: false"));
        assert!(source.contains("transparentize(55%)"));
        assert!(source.contains("dash: \"dotted\""));
        assert!(source.contains("physics.source-style(edge, map: particle-map).stroke"));

        // The complete topology and particle styles precede the selection
        // decoration; the same layout settings follow it.
        let (graph_source, _) = baseline.split_once("  if not (").unwrap();
        assert!(source.starts_with(graph_source.trim_end()));
        assert!(source.contains("input: raw"));
        assert!(source.contains("config.at(\"draw\", default: (:))"));
        assert_eq!(
            diagram
                .to_linnest(None, &BTreeSet::new(), None, "(:)")
                .unwrap(),
            baseline
        );
    }

    #[test]
    fn focuses_selected_isolated_vertices_in_the_complete_graph() {
        let mut builder = FeynmanDiagram::builder(display_model(), "isolated");
        for name in ["selected", "outside"] {
            builder.add_vertex(DiagramVertex {
                name: name.to_owned(),
                interaction: None,
                numerator: idenso::tensor::SymbolicTensor::infer(symbolica::atom::Atom::one())
                    .unwrap()
                    .into(),
            });
        }
        let diagram = builder.build().unwrap();
        let empty = diagram.graph.empty_subgraph::<SuBitGraph>();
        let selected = diagram
            .to_linnest(Some(&empty), &BTreeSet::from([0]), None, "(:)")
            .unwrap();
        assert_eq!(selected.matches("    node(").count(), 2);
        assert!(selected.contains("  let selected-nodes = (0, )\n"));
        assert!(selected.contains("node.vid in selected-nodes"));
        assert!(selected.contains("else { (stroke: outside-stroke) }"));
    }

    #[test]
    fn delegates_external_placement_without_reordering_edges() {
        let model = display_model();
        let rule = model.vertex_rule_id("V_3").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "one-to-two");
        let interaction = builder.add_vertex(DiagramVertex::interaction("v", rule));
        for (name, index, state) in [
            ("in", 0, ExternalState::Incoming),
            ("out-high", 2, ExternalState::Outgoing),
            ("out-low", 1, ExternalState::Outgoing),
        ] {
            let mut edge = DiagramEdge::new(particle, false);
            edge.external = Some(ExternalLeg {
                name: name.into(),
                index,
                state,
                connection: index,
            });
            match state {
                ExternalState::Incoming => builder.add_edge(None, interaction, edge),
                ExternalState::Outgoing => builder.add_edge(interaction, None, edge),
            }
            .unwrap();
        }
        let source = builder
            .build()
            .unwrap()
            .to_linnest(None, &BTreeSet::new(), None, "(:)")
            .unwrap();

        let low = source.find("external-name: \"out-low\"").unwrap();
        let high = source.find("external-name: \"out-high\"").unwrap();
        assert!(low > high, "edge emission remains stable by edge id");
        assert!(source.contains("mode: \"amplitude\""));
        assert!(!source.contains("pos: graph.pos"));
    }

    #[test]
    fn escapes_typst_strings_and_preserves_directed_orientation() {
        let model = display_model();
        let rule = model.vertex_rule_id("V\"1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "quote \" and \\ slash");
        let interaction = builder.add_vertex(DiagramVertex::interaction("v", rule));
        let mut incoming = DiagramEdge::new(particle, true);
        incoming.external = Some(ExternalLeg {
            name: "p\n1".into(),
            index: 0,
            state: ExternalState::Incoming,
            connection: 0,
        });
        builder.add_edge(None, interaction, incoming).unwrap();
        builder.edge_orientations =
            Some(vec![linnet::half_edge::involution::Orientation::Reversed]);
        let source = builder
            .build()
            .unwrap()
            .to_linnest(None, &BTreeSet::new(), None, "(:)")
            .unwrap();

        assert!(source.contains("name: \"quote \\\" and \\\\ slash\""));
        assert!(source.contains("feynkit-name: \"v\""));
        assert!(source.contains("interaction: \"V\\\"1\""));
        assert!(source.contains("external-name: \"p\\n1\""));
        assert!(source.contains("orientation: \"reversed\""));
        assert!(!source.contains("p\n1"));
    }
}
