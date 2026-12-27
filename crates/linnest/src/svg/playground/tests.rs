use kurbo::{BezPath, ParamCurve, ParamCurveNearest, PathSeg, Point};
use roxmltree::Document;

use super::*;
use crate::overlays::{COLOR_CUT, COLOR_SEAM, SEAM_CLEARANCE};
use crate::svg::overlays;

const TRIANGLE: &str = r#"digraph {
  ext [style=invis];
  a -> b [label="k_1"]; b -> c; c -> a;
  ext -> a [label="p_1"]; c -> ext;
}"#;

fn open(dot: &str, solver: &str, options: Value) -> Result<Playground> {
    let request = json!({ "dot": dot, "solver": solver, "options": options });
    Playground::from_json(request.to_string().as_bytes())
}

/// The solvers that share Linnest's spring energy, as a request selects them.
fn steered() -> [(&'static str, Value); 3] {
    [
        ("force", json!({})),
        ("anneal", json!({ "method": "basin_hopping" })),
        ("anneal", json!({ "method": "stochastic_fire" })),
    ]
}

fn impred(dot: &str) -> Playground {
    open(dot, "impred", json!({})).unwrap()
}

fn preset(id: &str) -> Playground {
    let preset = PRESETS.iter().find(|preset| preset.id == id).unwrap();
    let request = json!({ "dot": preset.dot, "solver": preset.solver });
    Playground::from_json(request.to_string().as_bytes()).unwrap()
}

/// Step until the solver reports that it is done.
fn settle(playground: &mut Playground) -> Frame {
    for _ in 0..2_000 {
        let frame = playground.step(20).unwrap();
        if frame.done {
            return frame;
        }
    }
    panic!("the layout never finishes");
}

fn distance([ax, ay]: [f64; 2], [bx, by]: [f64; 2]) -> f64 {
    (ax - bx).hypot(ay - by)
}

/// The corner points of a path made of straight lines.
fn corners(path: &str) -> Vec<[f64; 2]> {
    let numbers: Vec<f64> = path
        .split(|character: char| character.is_ascii_uppercase() || character == ' ')
        .filter(|number| !number.is_empty())
        .map(|number| number.parse().unwrap())
        .collect();
    numbers
        .chunks(2)
        .map(|point| [point[0], point[1]])
        .collect()
}

fn error(dot: &str) -> String {
    match open(dot, "impred", json!({})) {
        Ok(_) => panic!("{dot:?} should not open"),
        Err(error) => error.to_string(),
    }
}

#[test]
fn every_preset_settles_and_renders() {
    for preset in PRESETS {
        let request = json!({ "dot": preset.dot, "solver": preset.solver });
        let mut playground = Playground::from_json(request.to_string().as_bytes()).unwrap();
        let first = playground.frame().unwrap();
        // Force layouts first leave the line that their start lies on.
        if preset.solver != SolverKind::Force {
            assert_eq!(first.iteration, 0, "{}", preset.id);
        }
        assert_eq!(
            first.done,
            preset.solver == SolverKind::Layered,
            "{}",
            preset.id
        );

        let frame = settle(&mut playground);
        let description = playground.describe();
        assert_eq!(frame.nodes.len(), description.nodes.len());
        assert_eq!(frame.paths.len(), description.edges.len());
        assert_eq!(frame.edges.len(), description.edges.len());
        let [left, bottom, right, top] = frame.bounds;
        for [x, y] in &frame.nodes {
            assert!((left..=right).contains(x) && (bottom..=top).contains(y));
        }
        for (path, edge) in frame.paths.iter().zip(&description.edges) {
            assert!(path.d.starts_with('M'), "{} edge {}", preset.id, edge.index);
            assert_eq!(path.label.is_some(), edge.label.is_some());
            assert_eq!(path.head.is_some(), edge.directed);
        }

        let svg = playground.render_svg(SvgOptions::default()).unwrap();
        Document::parse(&svg).unwrap();
        assert!(svg.contains("<math"), "{} has MathML labels", preset.id);
        assert!(svg.contains(style::SVG_CLASS));
    }
}

#[test]
fn the_catalog_defaults_are_the_solver_defaults() {
    let catalog = catalog();
    for solver in ["impred", "force", "anneal", "layered"] {
        open(TRIANGLE, solver, catalog["defaults"][solver].clone()).unwrap();
    }
    assert_eq!(catalog["defaults"]["anneal"]["method"], "basin_hopping");
    let ids: Vec<_> = PRESETS.iter().map(|preset| preset.id).collect();
    assert_eq!(catalog["presets"].as_array().unwrap().len(), ids.len());
    assert_eq!(catalog["presets"][0]["solver"], "impred");
}

/// With default settings the force solver ends exactly where Linnest's own
/// `layout` does with the options the playground resolves.
#[test]
fn default_force_layouts_match_standalone_linnest() {
    let bipartite =
        "graph { a -- x; a -- y; a -- z; b -- x; b -- y; b -- z; c -- x; c -- y; c -- z; }";
    let banana = "digraph { ext [style=invis]; ext -> a; a -> b; a -> b; a -> b; b -> ext; }";
    let presets = PRESETS.iter().map(|preset| preset.dot);
    for dot in presets.chain([bipartite, banana]) {
        let mut playground = open(dot, "force", json!({})).unwrap();
        settle(&mut playground);

        let mut parsed = parse_dot(dot).unwrap();
        let seams = seam_pairs(&parsed);
        glue_seams(&mut parsed, &seams);
        let config: LayoutConfig = serde_json::from_value(playground.layout.clone()).unwrap();
        let mut graph = TypstGraph::from_dot_with_layout_config(parsed, config);
        // The start reserves the drawn boxes, as it does once Typst measured them.
        for (node, record) in playground.strip.nodes.iter().enumerate() {
            graph.graph[NodeIndex(node)].statements = record.statements.clone();
        }
        graph.layout();
        for node in 0..playground.nodes.len() {
            let expected = graph[NodeIndex(node)].pos;
            let position = playground.strip.node(node);
            assert_eq!(position, [expected.x, expected.y], "vertex {node} of {dot}");
        }
    }
}

/// With default settings both annealing methods end exactly where Linnest's
/// own `layout` does with the options the playground resolves.
#[test]
fn default_anneal_layouts_match_standalone_linnest() {
    for method in ["basin_hopping", "stochastic_fire"] {
        for preset in PRESETS {
            let options = json!({ "method": method });
            let mut playground = open(preset.dot, "anneal", options).unwrap();
            settle(&mut playground);

            let mut parsed = parse_dot(preset.dot).unwrap();
            let seams = seam_pairs(&parsed);
            glue_seams(&mut parsed, &seams);
            let config: LayoutConfig = serde_json::from_value(playground.layout.clone()).unwrap();
            let mut graph = TypstGraph::from_dot_with_layout_config(parsed, config);
            for (node, record) in playground.strip.nodes.iter().enumerate() {
                graph.graph[NodeIndex(node)].statements = record.statements.clone();
            }
            graph.layout();
            for node in 0..playground.nodes.len() {
                let expected = graph[NodeIndex(node)].pos;
                let position = playground.strip.node(node);
                assert_eq!(
                    position,
                    [expected.x, expected.y],
                    "{method}: vertex {node} of {}",
                    preset.id
                );
            }
        }
    }
}

#[test]
fn descriptions_carry_the_dot_attributes() {
    let playground = impred(
        r##"digraph {
          ext [style=invis];
          a [shape=box, label="source", fillcolor=blue];
          b [shape=point];
          a -> b [style=dashed, color="#123456", label="k_1"];
          a -> b [particle=gluon];
          b -> a [style=wave, penwidth=2];
          b -> ext [style=dotted, arrowhead=none];
        }"##,
    );
    let description = serde_json::to_value(playground.describe()).unwrap();
    let nodes = description["nodes"].as_array().unwrap();
    assert_eq!(nodes[0]["name"], "a");
    assert_eq!(nodes[0]["shape"], "box");
    assert_eq!(nodes[0]["label"]["text"], "source");
    assert_eq!(nodes[1]["shape"], "point");
    assert_eq!(nodes[1]["label"], Value::Null);

    let edges = description["edges"].as_array().unwrap();
    let with = |pattern: &str| {
        edges
            .iter()
            .find(|edge| edge["stroke_pattern"] == pattern)
            .unwrap_or_else(|| panic!("no {pattern} edge in {edges:?}"))
    };
    assert_eq!(with("dashed")["color"], "#123456");
    assert_eq!(with("dashed")["label"]["text"], "k_1");
    assert_eq!(with("coil")["directed"], false);
    assert_eq!(with("wave")["is_dangling"], false);
    assert!(with("wave")["stroke_width"].as_f64() > with("dashed")["stroke_width"].as_f64());
    assert_eq!(with("dotted")["is_dangling"], true);
    assert_eq!(with("dotted")["directed"], false);
    assert_eq!(with("dotted")["sink"], Value::Null);
}

#[test]
fn only_layered_layouts_cannot_be_dragged_pinned_or_reheated() {
    for (solver, supported) in [
        ("impred", true),
        ("force", true),
        ("anneal", true),
        ("layered", false),
    ] {
        let mut playground = open(TRIANGLE, solver, json!({})).unwrap();
        assert_eq!(playground.describe().supports_drag, supported);
        settle(&mut playground);
        assert_eq!(playground.set_pinned(0, true).is_ok(), supported);
        playground.drag_node(1, [9.0, 9.0]);
        assert_eq!(!playground.frame().unwrap().done, supported, "{solver}");
        playground.clear_drag();
        playground.step(1).unwrap();
        assert!(playground.clear_pins().is_ok());
        settle(&mut playground);
        playground.reheat(0.25);
        assert_eq!(!playground.frame().unwrap().done, supported, "{solver}");
    }
}

/// A dragged vertex of a force or annealing layout follows the pointer on the
/// plane, even after the layout settled, and the layout relaxes around it once
/// it is dropped.
#[test]
fn steered_vertices_edges_and_legs_follow_the_pointer() {
    for (solver, options) in steered() {
        let mut playground = open(TRIANGLE, solver, options.clone()).unwrap();
        let settled = settle(&mut playground);
        let target = [settled.nodes[1][0] + 2.0, settled.nodes[1][1] - 1.0];
        playground.drag_node(1, target);
        let frame = playground.step(30).unwrap();
        assert!(!frame.done);
        assert!(
            distance(frame.nodes[1], target) < 1e-3,
            "{solver} {options}: {:?}",
            frame.nodes[1]
        );
        // The others follow instead of waiting for the drop.
        assert!(distance(frame.nodes[0], settled.nodes[0]) > 1e-3);
        playground.clear_drag();
        assert!(!playground.frame().unwrap().done);
        let dropped = settle(&mut playground);
        assert!(dropped
            .nodes
            .iter()
            .flatten()
            .all(|value| value.is_finite()));

        // A leg's tip and an edge's middle are handles too.
        let tip = [dropped.edges[3][0] - 1.5, dropped.edges[3][1] + 0.5];
        playground.drag_edge(3, tip);
        assert!(distance(playground.step(30).unwrap().edges[3], tip) < 1e-3);
        let middle = [dropped.edges[0][0] + 0.7, dropped.edges[0][1] + 0.7];
        playground.drag_edge(0, middle);
        assert!(distance(playground.step(30).unwrap().edges[0], middle) < 1e-3);
        playground.clear_drag();
        settle(&mut playground);
    }
}

/// Force and annealing pins hold through steps and drags of other vertices,
/// are exported like ImPrEd's, and let the vertex drift back once released.
#[test]
fn pinned_steered_vertices_hold_until_they_are_released() {
    for (solver, options) in steered() {
        pinned_vertex_holds_until_it_is_released(solver, options);
    }
}

fn pinned_vertex_holds_until_it_is_released(solver: &str, options: Value) {
    let mut playground = open(TRIANGLE, solver, options.clone()).unwrap();
    settle(&mut playground);
    let start = playground.frame().unwrap().nodes[0];
    playground.drag_node(0, [start[0] + 1.5, start[1] + 1.0]);
    playground.step(40).unwrap();
    playground.clear_drag();
    playground.set_pinned(0, true).unwrap();
    let held = playground.frame().unwrap().nodes[0];
    playground.drag_node(2, [held[0] - 3.0, held[1]]);
    playground.step(40).unwrap();
    playground.clear_drag();
    assert_eq!(settle(&mut playground).nodes[0], held);
    assert!(playground.describe().nodes[0].pinned);

    let dot = playground.export_dot(Positions::Pinned).unwrap();
    assert_eq!(dot.matches("!\"").count(), 1, "{dot}");
    let typst = playground.export_typst(false).unwrap();
    // Dragging another vertex turned the drawing about the pin, which a solve
    // from the pin alone cannot know, so the document holds every position.
    assert!(
        typst.contains("settles into another arrangement") && embedded_dot(&typst).contains("!\"")
    );
    assert!(
        open(&dot, solver, options.clone())
            .unwrap()
            .describe()
            .nodes[0]
            .fixed
    );

    playground.set_pinned(0, false).unwrap();
    assert!(
        !playground.frame().unwrap().done,
        "{solver} {options}: releasing resumes the layout"
    );
    let released = settle(&mut playground).nodes[0];
    assert!(
        distance(released, held) > 0.05,
        "{solver} {options}: {released:?} {held:?}"
    );
    assert!(playground.set_pinned(99, true).is_err());
}

/// The glued copies of a cross-section's leg move to the pointer's height
/// together, in the strip and in the rolled view.
#[test]
fn steered_seam_pairs_move_together() {
    for (solver, options) in steered() {
        let mut playground = open(PRESETS[3].dot, solver, options.clone()).unwrap();
        let [left, right] = playground.seams[0];
        let settled = settle(&mut playground);
        let height = settled.edges[left][1] + 1.0;
        playground.drag_seam_pair(left, right, [0.0, height]);
        let frame = playground.step(40).unwrap();
        assert!(
            (frame.edges[left][1] - height).abs() < 1e-3,
            "{solver} {options}"
        );
        assert_eq!(frame.edges[left][1], frame.edges[right][1]);
        playground.clear_drag();
        settle(&mut playground);
        playground.set_roll(1.0);
        playground.frame().unwrap();
    }
}

#[test]
fn layered_ranks_follow_the_arrows() {
    let playground = open("digraph { z -> m; m -> a; z -> a; }", "layered", json!({})).unwrap();
    let height = |name: &str| {
        let nodes = &playground.strip.nodes;
        let node = nodes.iter().find(|node| node.name.as_deref() == Some(name));
        node.unwrap().pos.as_ref().unwrap().y
    };
    assert!(height("z") > height("m") && height("m") > height("a"));

    let right = open(
        "digraph { z -> a; }",
        "layered",
        json!({ "direction": "right" }),
    )
    .unwrap();
    let [a, z] = [right.strip.node(0), right.strip.node(1)];
    assert!(z[0] < a[0]);
}

#[test]
fn layered_ranks_follow_reversed_arrows() {
    // Ranks advance against `y` when they go down, and along `x` to the right.
    for (direction, axis, sign) in [("down", 1, -1.0), ("right", 0, 1.0)] {
        let options = json!({ "direction": direction });
        let playground = open("digraph { a -> b [dir=back]; }", "layered", options).unwrap();
        let [a, b] = [0, 1].map(|node| sign * playground.strip.node(node)[axis]);
        assert!(b < a, "the arrow starts at b: {direction}");
    }
}

#[test]
fn layered_legs_run_along_the_ranks() {
    let source = "digraph { ext [style=invis]; ext -> a; a -> b; b -> ext; }";
    for (direction, axis, sign) in [("down", 1, -1.0), ("right", 0, 1.0)] {
        let options = json!({ "direction": direction });
        let mut playground = open(source, "layered", options).unwrap();
        let frame = playground.frame().unwrap();
        let tip = |incoming: bool| {
            let mut edges = playground.strip.edges.iter();
            let leg = edges.find(|edge| match incoming {
                true => edge.source.is_none(),
                false => edge.sink.is_none(),
            });
            frame.edges[leg.unwrap().edge]
        };
        let path = [tip(true), frame.nodes[0], frame.nodes[1], tip(false)];
        let ranks = path.map(|point| sign * point[axis]);
        assert!(ranks.is_sorted_by(|a, b| a < b), "{direction}: {path:?}");
        // Alone on its rank, every leg is straight.
        for point in path {
            assert!((point[1 - axis] - path[1][1 - axis]).abs() < 1e-3);
        }
    }
}

#[test]
fn a_dragged_vertex_reaches_the_pointer() {
    let mut playground = impred(TRIANGLE);
    let start = settle(&mut playground).nodes[1];
    let target = [start[0] + 1.5, start[1] + 1.0];
    playground.drag_node(1, target);
    let mut frame = playground.step(1).unwrap();
    assert!(!frame.done, "dragging resumes a finished layout");
    for _ in 0..200 {
        frame = playground.step(2).unwrap();
    }
    assert!(
        distance(frame.nodes[1], target) < 1e-3,
        "{:?}",
        frame.nodes[1]
    );
    playground.clear_drag();
    assert!(settle(&mut playground).done);
}

#[test]
fn dangling_tips_and_edge_middles_can_be_dragged() {
    let mut playground = impred(TRIANGLE);
    let frame = settle(&mut playground);
    let description = serde_json::to_value(playground.describe()).unwrap();
    for (edge, info) in description["edges"].as_array().unwrap().iter().enumerate() {
        let start = frame.edges[edge];
        let target = [1.15 * start[0], 1.15 * start[1]];
        playground.drag_edge(edge, target);
        let mut moved = playground.step(1).unwrap();
        for _ in 0..150 {
            moved = playground.step(2).unwrap();
        }
        assert!(
            distance(moved.edges[edge], target) < distance(start, target),
            "edge {edge} ({info}) follows the pointer"
        );
        playground.clear_drag();
        settle(&mut playground);
    }
}

#[test]
fn pinned_vertices_hold_until_they_are_released() {
    let mut playground = impred(TRIANGLE);
    let start = settle(&mut playground).nodes[0];
    playground.set_pinned(0, true).unwrap();
    playground.drag_node(1, [start[0] + 4.0, start[1] + 4.0]);
    let frame = playground.step(200).unwrap();
    assert!(distance(frame.nodes[0], start) < 1e-9);
    playground.clear_drag();

    playground.clear_pins().unwrap();
    playground.drag_node(0, [start[0] - 1.0, start[1]]);
    let frame = playground.step(200).unwrap();
    assert!(distance(frame.nodes[0], start) > 0.1);
}

#[test]
fn positions_in_the_source_stay_pinned() {
    let mut playground = impred(r#"digraph { a [pos="0,0!"]; a -> b; b -> c; c -> a; }"#);
    let frame = settle(&mut playground);
    assert!(distance(frame.nodes[0], [0.0, 0.0]) < 1e-9);
    let description = playground.describe();
    assert!(description.nodes[0].fixed && description.nodes[0].pinned);
    assert!(!description.nodes[1].pinned);
    let message = playground.set_pinned(0, false).unwrap_err().to_string();
    assert!(message.contains("DOT source"), "{message}");
}

/// ImPrEd itself refuses these: pulling the embedding's vertices straight to
/// their pins would cross its edges.
#[test]
fn distant_positions_in_the_source_are_reached_without_crossings() {
    let source = r#"digraph { a [pos="2,3!"]; b [pos="-6,1!"]; a -> b; b -> c; c -> a; c -> d; }"#;
    let mut playground = impred(source);
    let frame = settle(&mut playground);
    assert!(
        distance(frame.nodes[0], [2.0, 3.0]) < 1e-3,
        "{:?}",
        frame.nodes[0]
    );
    assert!(
        distance(frame.nodes[1], [-6.0, 1.0]) < 1e-3,
        "{:?}",
        frame.nodes[1]
    );
    let description = playground.describe();
    assert!(description.nodes[0].pinned && !description.nodes[0].fixed);
    assert!(description.nodes[1].pinned && !description.nodes[2].pinned);
    playground.clear_pins().unwrap();
    assert!(!playground.describe().nodes[0].pinned);
}

/// The page stops stepping once a frame is done, so whatever resumes the layout
/// has to show in the next frame, before any step.
#[test]
fn reheating_and_releasing_resume_a_finished_layout() {
    let mut playground = impred(TRIANGLE);
    type Resume = fn(&mut Playground);
    let resumes: [(&str, Resume); 3] = [
        ("reheat", |playground| playground.reheat(0.25)),
        ("unpin", |playground| {
            playground.set_pinned(0, false).unwrap();
        }),
        ("unpin all", |playground| playground.clear_pins().unwrap()),
    ];
    for (name, resume) in resumes {
        settle(&mut playground);
        playground.set_pinned(0, true).unwrap();
        assert!(playground.frame().unwrap().done, "pinning moves nothing");
        resume(&mut playground);
        let resumed = playground.frame().unwrap();
        assert!(!resumed.done, "{name}");
        let next = playground.step(1).unwrap();
        assert_eq!(next.iteration, resumed.iteration + 1, "{name}");
        assert!(!next.done, "{name}");
    }

    settle(&mut playground);
    playground.clear_pins().unwrap();
    playground.set_pinned(0, false).unwrap();
    assert!(playground.frame().unwrap().done, "nothing was released");
}

#[test]
fn a_released_vertex_moves_back_into_the_layout() {
    let mut playground = impred(TRIANGLE);
    let start = settle(&mut playground).nodes[1];
    playground.drag_node(1, [start[0] + 1.5, start[1] + 1.0]);
    playground.step(200).unwrap();
    playground.set_pinned(1, true).unwrap();
    playground.clear_drag();
    let held = settle(&mut playground).nodes[1];
    playground.clear_pins().unwrap();
    let relaxed = settle(&mut playground).nodes[1];
    assert!(distance(held, relaxed) > 0.05, "{held:?} {relaxed:?}");
}

#[test]
fn indices_outside_the_graph_are_ignored() {
    let mut playground = impred(TRIANGLE);
    playground.drag_node(99, [0.0, 0.0]);
    playground.drag_edge(99, [0.0, 0.0]);
    playground.drag_seam_pair(99, 0, [0.0, 0.0]);
    playground.step(2).unwrap();
    playground.clear_drag();
    assert!(playground.set_pinned(99, true).is_err());
    playground.step(2).unwrap();
}

#[test]
fn cross_sections_know_their_seams_and_cuts() {
    let playground = preset("cross-section");
    let description = serde_json::to_value(playground.describe()).unwrap();
    assert_eq!(description["supports_annulus"], true);
    assert_eq!(description["seams"].as_array().unwrap().len(), 2);
    assert_eq!(description["cuts"][0]["name"], "R");
    assert_eq!(description["cuts"][0]["edges"].as_array().unwrap().len(), 3);
    for seam in description["seams"].as_array().unwrap() {
        let (left, right) = (seam[0].as_u64().unwrap(), seam[1].as_u64().unwrap());
        assert_eq!(description["edges"][left as usize]["seam_pair"], right);
        assert_eq!(description["edges"][right as usize]["seam_pair"], left);
    }

    let plain = impred(TRIANGLE).describe().supports_annulus;
    assert!(!plain, "graphs without a seam have no annulus");
}

/// Only the legs that share an `is_cut` meet at the seam; any other leg may
/// reach past them.
#[test]
fn unrelated_legs_leave_the_seam_closed() {
    let mut playground = impred(
        "digraph {
          ext [style=invis];
          ext -> a [is_cut=1]; b -> ext [is_cut=1];
          a -> b; ext -> c; c -> a;
        }",
    );
    let strip = settle(&mut playground);
    let [left, right] = playground.seams[0];
    let mut rays: Vec<_> = (strip.over.iter().chain(&strip.under))
        .filter(|shape| shape.stroke == COLOR_SEAM && shape.fill == "none")
        .map(|shape| corners(&shape.d)[0][0])
        .collect();
    rays.sort_by(f64::total_cmp);
    assert_eq!(rays.len(), 2);
    for (ray, tip) in rays.into_iter().zip([left, right]) {
        assert!((ray - strip.edges[tip][0]).abs() < 1e-3, "{ray}");
    }

    playground.set_roll(1.0);
    let mut annulus = playground.frame().unwrap();
    while annulus.settling {
        annulus = playground.frame().unwrap();
    }
    let tips = [left, right].map(|edge| annulus.edges[edge]);
    for [x, y] in tips {
        assert!(x.abs() < 1e-3 && y < 0.0, "off the seam ray: {tips:?}");
    }
    assert!(distance(tips[0], tips[1]) < 1e-3, "{tips:?}");
}

/// Whether the frame and the exported SVG flag their final-state cuts.
fn flags(playground: &mut Playground) -> [bool; 2] {
    let frame = playground.frame().unwrap();
    let mut shapes = frame.over.iter().chain(&frame.under);
    let svg = playground.render_svg(SvgOptions::default()).unwrap();
    [
        shapes.any(|shape| shape.fill == COLOR_CUT),
        svg.contains(&format!("<path fill=\"{COLOR_CUT}\"")),
    ]
}

#[test]
fn only_cuts_between_the_states_have_a_flag() {
    let mut cross_section = preset("cross-section");
    assert_eq!(flags(&mut cross_section), [true; 2]);
    for annulus in [false, true] {
        let typst = cross_section.export_typst(annulus).unwrap();
        assert!(!typst.contains("flag: false"), "{typst}");
    }

    for dot in [
        "digraph { a -> b [cut=R]; }",
        // One of two propagators: the states stay connected.
        "digraph {
          ext [style=invis];
          ext -> a [is_cut=1]; b -> ext [is_cut=1];
          a -> b [cut=R]; a -> b;
        }",
    ] {
        let mut playground = impred(dot);
        assert_eq!(playground.cuts.len(), 1);
        assert_eq!(flags(&mut playground), [false; 2], "{dot}");
        let typst = playground.export_typst(false).unwrap();
        assert!(typst.contains("overhang: 1.6, flag: false"), "{typst}");
    }
}

/// Without glued seams, an amplitude's own legs are its states: a cut between
/// them flies its flag, and no cut between states starts at a root puncture.
#[test]
fn cuts_between_the_legs_of_an_amplitude_are_oriented() {
    let source = |cut: &str| {
        format!(
            "digraph {{
              ext [style=invis];
              ext -> a; a -> b [cut={cut}]; a -> c [cut=R]; b -> d; c -> d; d -> ext;
            }}"
        )
    };
    for (cut, oriented) in [("R", true), ("S", false)] {
        let mut playground = impred(&source(cut));
        assert_eq!(flags(&mut playground), [oriented; 2], "cut {cut}");
        let frame = playground.frame().unwrap();
        assert!(
            frame.over.iter().all(|shape| shape.fill != "#ffffff"),
            "cut {cut} has no root puncture"
        );
        let typst = playground.export_typst(false).unwrap();
        assert!(typst.contains("show-puncture: false"), "{typst}");
        assert_eq!(!typst.contains("flag: false"), oriented, "{typst}");
    }
}

/// A cut's flag flies toward the outgoing state wherever the drawing puts it,
/// even to the left of a cut rooted at the bottom, in the live frame and in
/// the Typst export.
#[test]
fn cut_flags_fly_toward_the_outgoing_state() {
    let mut playground = impred(
        r#"digraph {
          ext [style=invis];
          a [pos="3,0!"]; b [pos="-3,0!"];
          ext -> a; a -> b [cut=R]; b -> a [cut=R]; b -> ext;
        }"#,
    );
    let vertex = |playground: &Playground, name: &str| {
        (playground.strip.nodes.iter())
            .position(|node| node.name.as_deref() == Some(name))
            .unwrap()
    };
    let (incoming, outgoing) = (vertex(&playground, "a"), vertex(&playground, "b"));
    let frame = playground.frame().unwrap();
    let [start, end] = [incoming, outgoing].map(|node| frame.nodes[node]);
    assert!(end[0] < start[0], "the outgoing vertex is on the left");

    let flag = (frame.over.iter())
        .find(|shape| shape.fill == COLOR_CUT)
        .expect("the cut separates the states");
    let [tip, base, fly]: [[f64; 2]; 3] = corners(&flag.d)[..3].try_into().unwrap();
    let pole = [(tip[0] + base[0]) / 2.0, (tip[1] + base[1]) / 2.0];
    let toward = |target: [f64; 2]| {
        (fly[0] - pole[0]) * (target[0] - pole[0]) + (fly[1] - pole[1]) * (target[1] - pole[1])
    };
    assert!(fly[0] < pole[0], "the flag flies left: {:?}", flag.d);
    assert!(toward(end) > 0.0 && toward(start) < 0.0);

    let typst = playground.export_typst(false).unwrap();
    assert!(typst.contains("side: -1"), "{typst}");
}

/// A Typst document that solves its own layout flies its flags toward the
/// final state where that solve puts it, not where an unfinished frame on
/// screen has it.
#[test]
fn solved_typst_flags_follow_the_converged_layout() {
    let dot = "digraph {
      ext [style=invis];
      ext -> a; a -> b; b -> a;
      b -> c [cut=R]; c -> b [cut=R]; c -> ext;
    }";
    fn side(typst: &str) -> Option<&str> {
        let line = (typst.lines())
            .find(|line| line.contains("overlays.cut-through("))
            .unwrap_or_else(|| panic!("{typst}"));
        let (_, rest) = line.split_once(", side: ")?;
        rest.split([',', ')']).next()
    }
    let mut playground = open(dot, "force", json!({})).unwrap();
    playground.step(50).unwrap();
    let early = playground.export_typst(false).unwrap();
    assert!(
        !early.contains("let solved = styled"),
        "solved by Linnest: {early}"
    );
    settle(&mut playground);
    let converged = playground.export_typst(false).unwrap();
    assert_eq!(side(&early), Some("1"), "{early}");
    assert_eq!(side(&converged), Some("1"), "{converged}");
    assert_eq!(early, converged);
}

/// Arrows on legs point where the particle goes: into the vertex when it comes
/// in, away from it when it leaves, and the other way round with `dir=back`.
#[test]
fn arrowheads_on_legs_point_along_the_flow() {
    let source = "digraph {
      ext [style=invis];
      ext -> a; a -> b; b -> ext;
      ext -> a [dir=back]; b -> ext [dir=back];
    }";
    let [double_box, cross_section] = ["double-box", "cross-section"].map(preset);
    let mut drawings = vec![double_box, cross_section];
    drawings.extend(
        ["impred", "force", "layered"].map(|solver| open(source, solver, json!({})).unwrap()),
    );
    for mut playground in drawings {
        let frame = settle(&mut playground);
        let mut heads = Vec::new();
        for (edge, path) in playground.strip.edges.iter().zip(&frame.paths) {
            let Some(head) = &path.head else { continue };
            let head = corners(head);
            let &[first, tip, last] = &head[..] else {
                panic!("a head is a triangle: {head:?}");
            };
            heads.extend([first, tip, last]);
            let (vertex, incoming) = match (&edge.source, &edge.sink) {
                (None, Some(sink)) => (sink.node, true),
                (Some(source), None) => (source.node, false),
                _ => continue,
            };
            let base = [0.5 * (first[0] + last[0]), 0.5 * (first[1] + last[1])];
            let vertex = frame.nodes[vertex];
            let inward = distance(tip, vertex) < distance(base, vertex);
            let expected = incoming != (edge.orientation == "reversed");
            assert_eq!(inward, expected, "edge {} of {}", edge.edge, playground.dot);
        }

        // The styled SVG draws the same heads, shifted and with `y` down.
        let svg = playground.render_svg(SvgOptions::default()).unwrap();
        let document = Document::parse(&svg).unwrap();
        let drawn: Vec<_> = document
            .descendants()
            .filter(|node| node.attribute("stroke-linejoin") == Some("miter"))
            .flat_map(|node| corners(node.attribute("d").unwrap()))
            .collect();
        assert_eq!(drawn.len(), heads.len());
        let origins: Vec<_> = (heads.iter().zip(&drawn))
            .map(|([x, y], [svg_x, svg_y])| [svg_x - UNIT * x, svg_y + UNIT * y])
            .collect();
        for origin in &origins {
            assert!(distance(*origin, origins[0]) < 0.02, "{origins:?}");
        }
    }
}

#[test]
fn rolling_moves_the_strip_into_its_annulus() {
    let mut playground = preset("cross-section");
    let strip = settle(&mut playground);
    let [inner, outer] = playground.describe().annulus_radii.unwrap();
    playground.set_roll(1.0);
    let mut annulus = playground.frame().unwrap();
    while annulus.settling {
        annulus = playground.frame().unwrap();
    }
    for &[x, y] in &annulus.nodes {
        let radius = x.hypot(y);
        assert!((inner - 1e-6..=outer + 1e-6).contains(&radius), "{radius}");
    }
    for [left, right] in playground.seams.clone() {
        let gap = distance(annulus.edges[left], annulus.edges[right]);
        assert!(gap < 0.8, "both copies of a leg end at the seam ray: {gap}");
        assert!((strip.edges[left][1] - strip.edges[right][1]).abs() < 1e-6);
    }

    playground.set_roll(0.0);
    let flat = playground.frame().unwrap();
    for (flat, strip) in flat.nodes.iter().zip(&strip.nodes) {
        assert!(distance(*flat, *strip) < 1e-9);
    }
}

/// The cross-section with its cut moved off `u -> v` onto `a -> u` and `u -> b`,
/// whose annulus meets the cut edges in another order than its strip.
fn recut_cross_section() -> String {
    let preset = PRESETS
        .iter()
        .find(|preset| preset.id == "cross-section")
        .unwrap();
    (preset.dot)
        .replace("u -> v [cut=R, ", "u -> v [")
        .replace("a -> u [style", "a -> u [cut=R, style")
        .replace("u -> b [style", "u -> b [cut=R, style")
}

/// Draw frames until the annulus stops following the strip, and how many that
/// took.
fn settled_frame(playground: &mut Playground) -> (Frame, usize) {
    for count in 1..=1_000 {
        let frame = playground.frame().unwrap();
        if !frame.settling {
            return (frame, count);
        }
    }
    panic!("the annulus never settles");
}

/// The dashed cut curves of a frame, without their flags.
fn cut_segments(frame: &Frame) -> Vec<PathSeg> {
    (frame.over.iter())
        .filter(|shape| shape.stroke == COLOR_CUT && shape.fill == "none")
        .flat_map(|shape| {
            BezPath::from_svg(&shape.d)
                .unwrap()
                .segments()
                .collect::<Vec<_>>()
        })
        .collect()
}

fn miss(path: &[PathSeg], point: Point) -> f64 {
    (path.iter())
        .map(|segment| segment.nearest(point, 1e-9).distance_sq.sqrt())
        .fold(f64::INFINITY, f64::min)
}

/// Farthest that any point of either path lies from the other, sampled along
/// every segment, including between the corners of a polyline.
fn hausdorff(a: &[PathSeg], b: &[PathSeg]) -> f64 {
    let farthest = |from: &[PathSeg], to: &[PathSeg]| {
        (from.iter())
            .flat_map(|segment| (0..=32).map(|step| segment.eval(f64::from(step) / 32.0)))
            .map(|point| miss(to, point))
            .fold(0.0, f64::max)
    };
    farthest(a, b).max(farthest(b, a))
}

/// All the way into its annulus, a cut crosses each of its edges in the middle
/// of the gap that edge opens for it, and the seam and puncture come along.
/// This holds even where the annulus meets the cut edges in another order than
/// the strip, which the layered layout of the recut cross-section does.
#[test]
fn rolling_cuts_cross_their_edges_in_the_gaps() {
    let dot = recut_cross_section();
    for solver in ["impred", "layered"] {
        let mut playground = open(&dot, solver, json!({})).unwrap();
        assert_eq!(playground.cuts[0].edges.len(), 4, "{dot}");
        settle(&mut playground);
        let mut rolled = |roll: f64| {
            playground.set_roll(roll);
            let (frame, _) = settled_frame(&mut playground);
            let crossings = View::new(&playground).unwrap().crossings().unwrap();
            (frame, crossings)
        };
        let mut ends = Vec::new();
        for roll in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let (frame, crossings) = rolled(roll);
            let shapes: Vec<_> = frame.over.iter().chain(&frame.under).collect();
            for shape in &shapes {
                let finite = !shape.d.is_empty() && !shape.d.contains("NaN");
                assert!(finite && BezPath::from_svg(&shape.d).is_ok(), "{shape:?}");
            }
            let drawn = cut_segments(&frame);
            assert!(!drawn.is_empty(), "{solver} roll {roll} draws the cut");
            assert_eq!(crossings.len(), 4, "{solver} roll {roll}");
            for (edge, &[x, y]) in &crossings {
                let miss = miss(&drawn, Point::new(x, y));
                assert!(
                    miss <= 0.05,
                    "{solver} roll {roll}: the cut misses edge {edge} by {miss}"
                );
            }
            let flags = shapes
                .iter()
                .filter(|shape| shape.fill == COLOR_CUT)
                .count();
            assert_eq!(flags, 1, "{solver} roll {roll} flags the cut once");
            assert!(
                shapes.iter().any(|shape| shape.stroke == COLOR_SEAM),
                "{solver} roll {roll} draws the seam"
            );
            let puncture = (shapes.iter())
                .filter(|shape| shape.fill == "#ffffff")
                .map(|shape| shape.opacity)
                .fold(0.0, f64::max);
            if roll == 0.0 || roll == 1.0 {
                assert_eq!(puncture, roll, "the puncture shows only in the annulus");
                ends.push(frame);
            }
        }

        // Just past either end, the cut and its flag are where that end draws
        // them, between the sampled points as well as at them.
        for (roll, end) in [(1e-4, &ends[0]), (1.0 - 1e-4, &ends[1])] {
            let (frame, _) = rolled(roll);
            let apart = hausdorff(&cut_segments(&frame), &cut_segments(end));
            assert!(
                apart < 0.01,
                "{solver} roll {roll} leaves the end's cut by {apart}"
            );
            let flag = |frame: &Frame| {
                let flag = frame.over.iter().find(|shape| shape.fill == COLOR_CUT);
                corners(&flag.unwrap().d)
            };
            for (near, at) in flag(&frame).into_iter().zip(flag(end)) {
                assert!(
                    distance(near, at) < 0.02,
                    "{solver} roll {roll} moves the flag"
                );
            }
        }
    }
}

/// Rolling up a drawing frame by frame, as the stage animates it while the
/// layout runs, the annulus catches up with the strip and stops asking for
/// frames. Layered layouts end their strip inside its core.
#[test]
fn animated_rolls_settle() {
    let preset = PRESETS
        .iter()
        .find(|preset| preset.id == "cross-section")
        .unwrap();
    for dot in [preset.dot.to_owned(), recut_cross_section()] {
        for solver in ["layered", "impred"] {
            let mut playground = open(&dot, solver, json!({})).unwrap();
            for step in 1..=30 {
                playground.set_roll(f64::from(step) / 30.0);
                playground.step(5).unwrap();
            }
            settle(&mut playground);
            let (_, frames) = settled_frame(&mut playground);
            assert!(frames <= 120, "{solver} settles after {frames} frames");
        }
    }
}

#[test]
fn dragging_works_in_the_rolled_view() {
    let mut playground = preset("cross-section");
    settle(&mut playground);
    playground.set_roll(1.0);
    let start = playground.frame().unwrap().nodes[0];
    // Along its circle, so neither rail is in the way.
    let (sin, cos) = 0.12_f64.sin_cos();
    let target = [
        cos * start[0] + sin * start[1],
        cos * start[1] - sin * start[0],
    ];
    playground.drag_node(0, target);
    let mut frame = playground.step(1).unwrap();
    for _ in 0..150 {
        frame = playground.step(2).unwrap();
    }
    assert!(
        distance(frame.nodes[0], target) < 1e-3,
        "{:?}",
        frame.nodes[0]
    );
    let gap =
        |frame: &Frame, [left, right]: [usize; 2]| distance(frame.edges[left], frame.edges[right]);
    let seam = playground.seams[0];
    assert!(
        gap(&frame, seam) < 0.8,
        "the seam stays closed while dragging"
    );

    // Letting go eases the annulus back onto the relaxed strip.
    playground.clear_drag();
    let mut last = frame;
    for _ in 0..400 {
        let next = playground.step(2).unwrap();
        for (next, last) in next.nodes.iter().zip(&last.nodes) {
            assert!(distance(*next, *last) < 1.0, "no vertex jumps");
        }
        last = next;
    }
    assert!(last.done && !last.settling);
}

#[test]
fn a_seam_pair_moves_together() {
    let mut playground = preset("cross-section");
    let start = settle(&mut playground);
    let [left, right] = playground.seams[0];
    let [x, y] = start.edges[left];
    playground.drag_seam_pair(left, right, [x, y + 0.8]);
    let mut frame = playground.step(1).unwrap();
    for _ in 0..150 {
        frame = playground.step(2).unwrap();
    }
    assert!((frame.edges[left][1] - frame.edges[right][1]).abs() < 1e-6);
    assert!((frame.edges[left][1] - y).abs() > 0.2);
}

#[test]
fn mistakes_are_explained() {
    assert!(
        error("digraph { a -> ; }").contains("line 1"),
        "{}",
        error("digraph { a -> ; }")
    );
    assert!(error("// nothing yet").contains("expected `digraph` or `graph`"));
    assert!(error("digraph { }").contains("empty"));
    let long: String = (0..300).map(|i| format!("n{i} -> n{};", i + 1)).collect();
    assert!(error(&format!("digraph {{ {long} }}")).contains("400"));

    let unknown = open(TRIANGLE, "impred", json!({ "stesp": 3 }));
    assert!(matches!(unknown, Err(PlaygroundError::Settings(_))));
    let garbage = Playground::from_json(b"\xff not json");
    assert!(matches!(garbage, Err(PlaygroundError::Request(_))));
}

/// The editor opens whatever has been typed so far.
#[test]
fn half_typed_sources_never_panic() {
    for preset in PRESETS {
        for (end, _) in preset.dot.char_indices() {
            let request = json!({ "dot": &preset.dot[..end], "solver": preset.solver });
            if let Ok(mut playground) = Playground::from_json(request.to_string().as_bytes()) {
                playground.frame().unwrap();
            }
        }
    }
}

#[test]
fn unusual_graphs_draw_with_every_solver() {
    for dot in [
        "digraph { a; }",
        "digraph { a -> a; }",
        "graph { a -- b; c -- d; e; }",
        "digraph { a -> b; a -> b; a -> b; b -> a; }",
        r#"digraph { ext [style=invis]; ext -> a; a -> ext; }"#,
        r#"digraph { "" -> "a b"; }"#,
        r#"digraph { a [shape=none, label=""]; a -> b [penwidth=0, label="\\frac{1}{2} _^"]; }"#,
        r#"digraph { ext [style=invis]; ext -> a [is_cut=1]; ext -> a [is_cut=1]; a -> b [cut=x]; }"#,
    ] {
        let solvers = [("impred", json!({})), ("layered", json!({}))];
        for (solver, options) in solvers.into_iter().chain(steered()) {
            let mut playground = match open(dot, solver, options.clone()) {
                Ok(playground) => playground,
                Err(error) => panic!("{dot} with {solver} {options}: {error}"),
            };
            settle(&mut playground);
            playground.render_svg(SvgOptions::default()).unwrap();
            playground.export_typst(false).unwrap();
        }
    }
}

#[test]
fn labels_cannot_inject_markup() {
    let mut playground = impred(
        r#"digraph { a [label="<script>x</script>"]; a -> b [label="\"><img src=x>&"]; b -> a; }"#,
    );
    let svg = playground.render_svg(SvgOptions::default()).unwrap();
    let document = Document::parse(&svg).unwrap();
    for element in ["script", "img"] {
        assert!(!document
            .descendants()
            .any(|node| node.has_tag_name(element)));
    }
    let description = serde_json::to_value(playground.describe()).unwrap();
    let mathml = description["nodes"][0]["label"]["mathml"].as_str().unwrap();
    assert!(!mathml.contains("<script"), "{mathml}");
}

#[test]
fn svg_exports_show_the_current_view() {
    let mut playground = preset("cross-section");
    settle(&mut playground);
    let strip = playground.render_svg(SvgOptions::default()).unwrap();
    let annulus = playground
        .render_svg(SvgOptions {
            annulus: true,
            interactive: false,
        })
        .unwrap();
    assert_ne!(strip, annulus);
    assert!(!strip.contains("data-linnet-interactive"));
    assert!(playground.describe().supports_annulus, "rendering keeps it");

    let interactive = playground
        .render_svg(SvgOptions {
            annulus: true,
            interactive: true,
        })
        .unwrap();
    assert!(interactive.contains("data-linnet-interactive"));
    assert!(interactive.contains("<script"));
    Document::parse(&interactive).unwrap();
}

#[test]
fn svg_exports_keep_drags() {
    let mut playground = impred(TRIANGLE);
    settle(&mut playground);
    let before = playground.render_svg(SvgOptions::default()).unwrap();
    let [x, y] = playground.strip.node(0);
    playground.drag_node(0, [x + 1.0, y + 1.0]);
    playground.step(100).unwrap();
    playground.clear_drag();
    assert_ne!(
        before,
        playground.render_svg(SvgOptions::default()).unwrap()
    );
}

#[test]
fn dot_exports_reopen_with_their_positions() {
    let mut playground = impred(TRIANGLE);
    let frame = settle(&mut playground);
    assert_eq!(playground.export_dot(Positions::Pinned).unwrap(), TRIANGLE);

    playground.set_pinned(1, true).unwrap();
    let pinned = impred(&playground.export_dot(Positions::Pinned).unwrap());
    let flags: Vec<_> = pinned
        .describe()
        .nodes
        .iter()
        .map(|node| node.pinned)
        .collect();
    assert_eq!(flags, [false, true, false]);
    assert!(distance(pinned.strip.node(1), frame.nodes[1]) < 1e-3);

    let mut all = impred(&playground.export_dot(Positions::All).unwrap());
    for (reopened, original) in all.frame().unwrap().nodes.iter().zip(&frame.nodes) {
        assert!(distance(*reopened, *original) < 1e-3);
    }
}

#[test]
fn typst_exports_name_the_solver_the_pins_and_the_overlays() {
    let options = json!({ "iterations": 321, "pull": 0.25 });
    let mut playground = open(TRIANGLE, "impred", options).unwrap();
    settle(&mut playground);
    let typst = playground.export_typst(false).unwrap();
    let import = format!(
        "#import \"@preview/linnest:{}\": draw, graph, layout\n",
        env!("CARGO_PKG_VERSION")
    );
    for expected in [
        import.as_str(),
        "    algorithm: \"impred\",\n",
        "    iterations: 321,\n",
        "    pull: 0.25,\n",
        "$k_(1)$",
    ] {
        assert!(typst.contains(expected), "{expected} in\n{typst}");
    }
    assert!(!typst.contains("overlays") && !typst.contains("spacing"));

    // Defaults are left to Linnest, except where the playground departs from them.
    let force = open(TRIANGLE, "force", json!({})).unwrap();
    let typst = force.export_typst(false).unwrap();
    fn arguments(typst: &str) -> Vec<&str> {
        let start = typst.find("  let solved = layout(\n    styled,\n").unwrap();
        let end = start + typst[start..].find("  )\n").unwrap();
        typst[start..end]
            .lines()
            .skip(2)
            .map(str::trim)
            .collect::<Vec<_>>()
    }
    assert_eq!(
        arguments(&typst),
        [
            "algorithm: \"force\",",
            "external-pull: 0.45,",
            "iterations: 40,",
            "epochs: 15,",
            "step: 0.025,",
            "g-center: 0.005,",
        ]
    );
    let options = json!({
        "spacing": 1.3, "external_length": 1.5, "attraction": 0.8, "spread": 1.2,
        "pull": 0.5, "edge_clearance": 2.0, "iterations": 60, "depth_scale": 0.5, "seed": 7,
    });
    let tuned = open(TRIANGLE, "force", options).unwrap();
    assert_eq!(
        arguments(&tuned.export_typst(false).unwrap()),
        [
            "algorithm: \"force\",",
            "spacing: 1.3,",
            "external-length: 1.5,",
            "attraction: 0.8,",
            "spread: 1.2,",
            "external-pull: 0.45,",
            "pull: 0.5,",
            "edge-clearance: 2.0,",
            "iterations: 60,",
            "depth-scale: 0.5,",
            "seed: 7,",
            "epochs: 15,",
            "step: 0.020833333333333336,",
            "g-center: 0.005,",
        ]
    );
    let anneal = open(TRIANGLE, "anneal", json!({})).unwrap();
    assert_eq!(
        arguments(&anneal.export_typst(false).unwrap()),
        [
            "algorithm: \"anneal\",",
            "external-pull: 0.45,",
            "iterations: 40,",
            "epochs: 20,",
            "g-center: 0.005,",
        ]
    );
    let options = json!({
        "method": "stochastic_fire", "attraction": 2.0, "temp": 0.5,
        "crossing_penalty": 12.0, "iterations": 60, "seed": 9,
    });
    let fire = open(TRIANGLE, "anneal", options).unwrap();
    assert_eq!(
        arguments(&fire.export_typst(false).unwrap()),
        [
            "algorithm: \"stochastic-fire\",",
            "attraction: 2.0,",
            "external-pull: 0.45,",
            "iterations: 60,",
            "epochs: 20,",
            "temp: 0.5,",
            "crossing-penalty: 12.0,",
            "seed: 9,",
            "step: 0.0125,",
            "g-center: 0.005,",
        ]
    );
    let options = json!({ "spacing": 1.5, "rank_stretch": 1.1, "direction": "right" });
    let layered = open(TRIANGLE, "layered", options).unwrap();
    let typst = layered.export_typst(false).unwrap();
    let layered = arguments(&typst);
    assert_eq!(
        layered[..4],
        [
            "algorithm: \"dot\",",
            "spacing: 1.5,",
            "layout-direction: \"right\",",
            "tree-dy: 1.76,",
        ]
    );

    let cross_section = preset("cross-section");
    let strip = cross_section.export_typst(false).unwrap();
    assert!(strip.contains("overlays.seam-cuts(") && strip.contains("overlays.cut-through("));
    assert!(
        strip.contains("y:@seam0"),
        "the inferred seam is spelled out"
    );
    let annulus = cross_section.export_typst(true).unwrap();
    assert!(annulus.contains("overlays.draw-annulus("));
    // Bent curves leave the flat label positions behind.
    assert!(annulus.contains("label: auto") && !strip.contains("label: auto"));

    let layered = preset("workflow").export_typst(false).unwrap();
    assert!(layered.contains("layout-roots: ("));
    assert!(!layered.contains("compass"), "no outgoing leg to turn");
}

/// The DOT source cannot carry ports, so the document sets the side of each leg.
#[test]
fn typst_exports_list_the_sides_of_layered_legs() {
    let source = "digraph { ext [style=invis]; ext -> a; a -> b; b -> ext; }";
    for (direction, incoming, outgoing) in [("down", "none", "\"s\""), ("right", "\"w\"", "\"e\"")]
    {
        let options = json!({ "direction": direction });
        let playground = open(source, "layered", options).unwrap();
        let sides: String = (playground.strip.edges.iter())
            .map(|edge| match (&edge.source, &edge.sink) {
                (None, _) => format!("{incoming}, "),
                (_, None) => format!("{outgoing}, "),
                _ => "none, ".to_owned(),
            })
            .collect();
        let typst = playground.export_typst(false).unwrap();
        let expected = format!("let sides = ({})", sides.trim_end());
        assert!(typst.contains(&expected), "{expected} in\n{typst}");
    }
}

/// Dark fills need light labels wherever the drawing goes.
#[test]
fn labels_on_dark_fills_are_light_in_every_output() {
    let mut playground = impred(r##"digraph { a [fillcolor="#000000", label="A"]; a -> b; }"##);
    let description = serde_json::to_value(playground.describe()).unwrap();
    assert_eq!(description["nodes"][0]["label"]["ink"], "#ffffff");
    assert_eq!(description["nodes"][1]["label"]["ink"], Value::Null);
    let svg = playground.render_svg(SvgOptions::default()).unwrap();
    assert_eq!(svg.matches("color:#ffffff").count(), 1);
    let typst = playground.export_typst(false).unwrap();
    assert!(typst.contains("text(fill: rgb(\"#ffffff\"), "), "{typst}");

    let light = impred(r##"digraph { a [fillcolor="#ffd700"]; a -> b; }"##);
    let description = serde_json::to_value(light.describe()).unwrap();
    assert_eq!(description["nodes"][0]["label"]["ink"], "#000000");
}

/// Relative luminance of an opaque `#rrggbb` color, as WCAG defines it.
fn luminance(color: &str) -> f64 {
    let channel = |index: usize| {
        let encoded = f64::from(u8::from_str_radix(&color[index..index + 2], 16).unwrap()) / 255.0;
        if encoded <= 0.04045 {
            encoded / 12.92
        } else {
            ((encoded + 0.055) / 1.055).powf(2.4)
        }
    };
    0.2126 * channel(1) + 0.7152 * channel(3) + 0.0722 * channel(5)
}

/// WCAG AA text contrast on every literal fill, hardest near the ink crossover.
#[test]
fn labels_on_literal_fills_have_readable_contrast() {
    let named = ["#777777", "#7b7b7b", "#3d2645", "#000000", "#999999"].map(str::to_owned);
    let grays = (0..=255).map(|level| format!("#{level:02x}{level:02x}{level:02x}"));
    for fill in named.into_iter().chain(grays) {
        let playground = impred(&format!("digraph {{ a [fillcolor=\"{fill}\"]; a -> b; }}"));
        let description = serde_json::to_value(playground.describe()).unwrap();
        let ink = description["nodes"][0]["label"]["ink"].as_str().unwrap();
        let (ink, paper) = (luminance(ink), luminance(&fill));
        let contrast = (ink.max(paper) + 0.05) / (ink.min(paper) + 0.05);
        assert!(contrast >= 4.5, "{fill}: {contrast:.2}");
    }
}

/// A hex fill stays as typed next to its label ink, even where it equals a paint
/// that the theme recolors. Color names and default fills follow the theme.
#[test]
fn literal_fills_are_marked_against_theming() {
    let mut playground = impred(
        r##"digraph {
          a [fillcolor="#3d2645"]; b [fillcolor="#000000"]; c [fillcolor="#999999", shape=box];
          d [fillcolor=black]; e; f [shape=point, fillcolor="#000000"];
          a -> b -> c -> d -> e -> f;
        }"##,
    );
    let expected = [
        (true, Some("#ffffff")),
        (true, Some("#ffffff")),
        (true, Some("#000000")),
        (false, None),
        (false, None),
        (false, None),
    ];
    let description = serde_json::to_value(playground.describe()).unwrap();
    let svg = playground.render_svg(SvgOptions::default()).unwrap();
    for (index, (literal, ink)) in expected.into_iter().enumerate() {
        let node = &description["nodes"][index];
        assert_eq!(node["literal_fill"], literal, "{node}");
        assert_eq!(node["label"]["ink"].as_str(), ink, "{node}");
        let marked = format!("data-linnet-node=\"{index}\" data-linnet-literal-fill=\"true\"");
        assert_eq!(svg.contains(&marked), literal, "{node}");
    }
}

/// The DOT source inside an exported Typst document.
fn embedded_dot(typst: &str) -> &str {
    let (_, source) = typst.split_once("dot\n").unwrap();
    source.split_once("```").unwrap().0
}

/// Vertices walked to authored positions can be released, and then neither
/// export may put them back.
#[test]
fn released_positions_leave_the_exports() {
    for authored in [r#"pos="10,10!""#, r#"pin="10,10""#] {
        let mut playground = impred(&format!(
            "digraph {{ a [{authored}]; a -> b; b -> c; c -> a; }}"
        ));
        let node = &playground.describe().nodes[0];
        assert!(node.pinned && !node.fixed);
        let dot = playground.export_dot(Positions::Pinned).unwrap();
        assert!(dot.contains("10,10!"), "{dot}");

        playground.clear_pins().unwrap();
        settle(&mut playground);
        let dot = playground.export_dot(Positions::Pinned).unwrap();
        let typst = playground.export_typst(false).unwrap();
        for text in [&dot, &typst] {
            assert!(!text.contains("10,10") && !text.contains("!\""), "{text}");
        }
        assert!(typst.contains("algorithm: \"impred\""), "{typst}");
        assert!(!impred(&dot).describe().nodes[0].pinned);

        // Pinned again, the vertex keeps the place where it is now.
        playground.set_pinned(0, true).unwrap();
        let dot = playground.export_dot(Positions::Pinned).unwrap();
        assert!(!dot.contains("10,10") && dot.contains("!\""), "{dot}");
    }
}

/// The other pins survive, even one placed relative to the released vertex.
#[test]
fn releasing_one_vertex_keeps_the_other_positions() {
    let source = r#"digraph {
      a [id=0, pos="2,3!"]; b [id=1, pos="ref(node:0)+-8,-2!"];
      a -> b; b -> c; c -> a; c -> d;
    }"#;
    let mut playground = impred(source);
    let nodes = &playground.describe().nodes;
    assert!(nodes[0].pinned && nodes[1].pinned && !nodes[0].fixed);
    playground.set_pinned(0, false).unwrap();
    settle(&mut playground);
    let dot = playground.export_dot(Positions::Pinned).unwrap();
    assert!(!dot.contains("2,3") && !dot.contains("ref("), "{dot}");
    assert!(dot.contains("-6,1!"), "{dot}");
    let reopened = impred(&dot);
    let pinned: Vec<_> = (reopened.describe().nodes.iter())
        .map(|node| node.pinned)
        .collect();
    assert_eq!(pinned, [false, true, false, false]);
    assert!(playground.export_typst(false).is_ok());
}

#[test]
fn typst_exports_hold_pins_that_linnest_can_start_from() {
    let authored = r#"digraph { a [pos="0,0!"]; a -> b; b -> c; c -> a; }"#;
    let double_box = PRESETS[0].dot;
    let mut outcomes = Vec::new();
    for (source, node) in [(authored, None), (TRIANGLE, Some(2)), (double_box, Some(1))] {
        let mut playground = impred(source);
        settle(&mut playground);
        if let Some(node) = node {
            playground.set_pinned(node, true).unwrap();
        }
        let typst = playground.export_typst(false).unwrap();
        let solved = typst.contains("algorithm: \"impred\"");
        // Either the package solves the layout again around the pins, or the
        // document holds all positions; ImPrEd must never be asked to fail.
        let dot = embedded_dot(&typst);
        let config: LayoutConfig = serde_json::from_value(playground.layout.clone()).unwrap();
        let graph = TypstGraph::from_dot_with_layout_config(parse_dot(dot).unwrap(), config);
        let held = dot.matches("!\"").count();
        if solved {
            assert_eq!(held, 1, "{dot}");
            assert!(ImpredStream::from_graph(graph, &playground.layout).is_ok());
        } else {
            let points = playground.strip.nodes.len() + playground.strip.edges.len();
            assert_eq!(held, points, "{dot}");
            assert!(typst.contains("let solved = styled") && typst.contains("every position"));
        }
        outcomes.push(solved);
    }
    // The double box settles far from its planar start, so its pin is refused.
    assert_eq!(outcomes, [true, true, false]);
}

/// The index of the vertex named `name`.
fn vertex(playground: &Playground, name: &str) -> usize {
    let nodes = &playground.strip.nodes;
    let node = nodes
        .iter()
        .position(|node| node.name.as_deref() == Some(name));
    node.unwrap_or_else(|| panic!("no vertex {name}"))
}

/// Run the whole schedule from a fresh drawing.
fn settled(dot: &str, solver: &str, options: Value) -> Playground {
    let mut playground = open(dot, solver, options).unwrap();
    playground.run_to_end().unwrap();
    playground
}

/// The default of a named argument of Linnest's Typst `layout`.
fn typst_default(name: &str) -> f64 {
    let source = include_str!("../../../typst/src/layout.typ");
    let line = source
        .lines()
        .find_map(|line| line.strip_prefix(&format!("  {name}: ")));
    line.and_then(|value| value.trim_end_matches(',').parse().ok())
        .unwrap_or_else(|| panic!("no default for {name}"))
}

/// The layered view lays out with exactly the lengths a document's `layout`
/// resolves from its own defaults and arguments.
#[test]
fn layered_lengths_match_the_typst_layout() {
    let chain = "digraph { a -> b; b -> c; }";
    let sources = PRESETS.iter().map(|preset| preset.dot).chain([chain]);
    for (dot, spacing) in sources.flat_map(|dot| [(dot, 1.0), (dot, 2.0)]) {
        let playground = open(dot, "layered", json!({ "spacing": spacing })).unwrap();
        let typst = playground.export_typst(false).unwrap();
        let rank = typst
            .lines()
            .find_map(|line| line.trim().strip_prefix("tree-dy: "));
        let rank: f64 = rank.unwrap().trim_end_matches(',').parse().unwrap();
        let layout = &playground.layout;
        assert_eq!(
            layout["length-scale"],
            typst_default("length-scale") * spacing
        );
        assert_eq!(layout["tree-dx"], typst_default("tree-dx") * spacing);
        assert_eq!(layout["tree-dy"], rank * spacing);
    }
}

/// Documents hand Linnest's `layout` the vertex and label sizes the playground
/// reserved, so both solve with the same boxes.
#[test]
fn typst_layouts_reserve_the_measured_sizes() {
    for solver in ["force", "anneal", "impred", "layered"] {
        let playground = open(TRIANGLE, solver, json!({})).unwrap();
        let typst = playground.export_typst(false).unwrap();
        for (node, record) in playground.nodes.iter().zip(&playground.strip.nodes) {
            let [(_, width), (_, height)] = node_extent(node, &playground.typeset);
            assert_eq!(record.statements["layout-width"], width);
            let extent =
                format!("extent: (\"layout-width\": \"{width}\", \"layout-height\": \"{height}\")");
            assert!(typst.contains(&extent), "{extent} in {typst}");
        }
        let labels = (playground.edges.iter())
            .filter_map(|edge| label_extent(edge, &playground.typeset))
            .map(|[(_, width), (_, height)]| {
                format!("(\"label-width\": \"{width}\", \"label-height\": \"{height}\")")
            });
        let labels: Vec<_> = labels.collect();
        assert_eq!(labels.len(), 2);
        assert!(labels.iter().all(|extent| typst.contains(extent)));
        assert!(typst.contains("node: node => (statements: nodes.at(node.node).extent),"));
    }
}

/// A pinned drawing that a solve from its pins alone does not reproduce is
/// copied with every position; one it does reproduce is left to the solver.
#[test]
fn typst_exports_freeze_drawings_their_pins_cannot_reproduce() {
    const REARRANGED: &str = "settles into another arrangement";
    let mut pinned = settled(TRIANGLE, "force", json!({}));
    pinned.set_pinned(vertex(&pinned, "a"), true).unwrap();
    let typst = pinned.export_typst(false).unwrap();
    assert!(typst.contains("algorithm: \"force\"") && !typst.contains(REARRANGED));
    assert!(embedded_dot(&typst).contains("!\""));

    let dragged = |solver: &str, options: Value, name: &str, [dx, dy]: [f64; 2]| {
        let mut playground = settled(PRESETS[1].dot, solver, options);
        let node = vertex(&playground, name);
        let [x, y] = playground.strip.node(node);
        playground.drag_node(node, [x + dx, y + dy]);
        playground.step(1_000).unwrap();
        playground.clear_drag();
        playground.set_pinned(node, true).unwrap();
        playground.run_to_end().unwrap();
        playground.export_typst(false).unwrap()
    };
    let force = dragged("force", json!({}), "c", [1.5, 1.0]);
    assert!(force.contains(REARRANGED) && force.contains("let solved = styled"));
    let impred = dragged("impred", json!({ "attraction": 2.5 }), "a", [3.0, 2.0]);
    assert!(impred.contains(REARRANGED) && impred.contains("let solved = styled"));
}

/// Force layouts open already spread over the plane and then settle without
/// stepping back and forth, at every iteration and at the browser's cadence.
#[test]
fn force_layouts_open_unfolded_and_settle_without_oscillating() {
    for attraction in [1.0, 3.0] {
        let options = json!({ "attraction": attraction });
        let mut playground = open(PRESETS[0].dot, "force", options).unwrap();
        let typst = playground.export_typst(false).unwrap();
        assert!(typst.contains(&format!("step: {:?},", FORCE_STEP / attraction)));
        assert_eq!(playground.layout["step"], FORCE_STEP / attraction);

        let free: Vec<_> = (0..playground.nodes.len())
            .map(|node| playground.strip.node(node))
            .collect();
        let span = |axis: usize| {
            let values = free.iter().map(|point| point[axis]);
            values.clone().fold(f64::MIN, f64::max) - values.fold(f64::MAX, f64::min)
        };
        assert!(
            span(0) > FLAT * span(1) && span(1) > FLAT * span(0),
            "{free:?}"
        );

        let points = |playground: &Playground| -> Vec<[f64; 2]> {
            (0..playground.nodes.len())
                .map(|node| playground.strip.node(node))
                .collect()
        };
        // A move against the previous one, of the same order, is an oscillation.
        let reverses = |before: &[[f64; 2]], now: &[[f64; 2]], threshold: f64| {
            before.iter().zip(now).any(|(&[px, py], &[x, y])| {
                let dot = px * x + py * y;
                x.hypot(y) > threshold && dot < -0.5 * x.hypot(y) * px.hypot(py)
            })
        };
        let moves = |before: &[[f64; 2]], now: &[[f64; 2]]| -> Vec<[f64; 2]> {
            before
                .iter()
                .zip(now)
                .map(|(&[bx, by], &[x, y])| [x - bx, y - by])
                .collect()
        };
        // The live view runs 400 iterations a second, about 7 a frame at 60 Hz.
        const FRAME: usize = 7;
        let mut last = points(&playground);
        let mut step = vec![[0.0; 2]; last.len()];
        let mut sampled = last.clone();
        let mut sample = step.clone();
        for iteration in 1..=3_000 {
            playground.advance(1).unwrap();
            let now = points(&playground);
            let moved = moves(&last, &now);
            assert!(
                iteration <= 50 || !reverses(&step, &moved, 0.01),
                "iteration {iteration}"
            );
            (last, step) = (now, moved);
            if iteration % FRAME == 0 {
                let moved = moves(&sampled, &last);
                // The start takes its shape in a lurch over the first frames.
                assert!(
                    iteration <= 3 * FRAME || !reverses(&sample, &moved, 0.05),
                    "frame at iteration {iteration}"
                );
                (sampled, sample) = (last.clone(), moved);
            }
            if playground.done() {
                break;
            }
        }
        assert!(playground.done());
    }
}

/// Exchanges along a constrained line leave pinned vertices where they are.
#[test]
fn pinned_vertices_on_a_constrained_line_never_swap() {
    let dot = r#"digraph {
  a [pos="x:0!,y:-4"]; b [pos="x:0!,y:4"];
  c [pos="4,4!"]; d [pos="4,-4!"];
  a -> c [pos="2,4!"]; b -> d [pos="2,-4!"];
}"#;
    let mut playground = open(dot, "force", json!({})).unwrap();
    let (a, b) = (vertex(&playground, "a"), vertex(&playground, "b"));
    playground.set_pinned(a, true).unwrap();
    playground.set_pinned(b, true).unwrap();
    let held = [playground.strip.node(a), playground.strip.node(b)];
    while !playground.done() {
        playground.advance(5).unwrap();
        assert_eq!([playground.strip.node(a), playground.strip.node(b)], held);
    }
}

/// A dragged vertex reaches the pointer even against a saturated spring, and
/// stays there.
#[test]
fn dragged_vertices_reach_the_pointer() {
    let dot = r#"digraph { a [pos="0,0!"]; a -> b [pos="2,0!"]; }"#;
    for (options, settle_first) in [(json!({}), false), (json!({ "step": 0.81 }), true)] {
        let mut playground = open(dot, "force", options.clone()).unwrap();
        if settle_first {
            playground.run_to_end().unwrap();
        }
        let b = vertex(&playground, "b");
        playground.drag_node(b, [15.0, 0.0]);
        // Within one of the browser's frames.
        let gap = distance(playground.step(25).unwrap().nodes[b], [15.0, 0.0]);
        assert!(gap < 1e-3, "{options}: {gap}");
        for _ in 0..20 {
            assert!(distance(playground.step(25).unwrap().nodes[b], [15.0, 0.0]) < 1e-3);
        }
    }
}

/// The position that the DOT `source` gives the vertex `name`, which must hold
/// it there.
fn held_position(source: &str, name: &str) -> [f64; 2] {
    let graph = parse_dot(source).unwrap();
    let (_, _, data) = (graph.graph.iter_nodes())
        .find(|(_, _, data)| data.name.as_deref() == Some(name))
        .unwrap_or_else(|| panic!("no vertex {name} in {source}"));
    let pos = data.statements["pos"].trim_matches('"');
    let (x, y) = pos.strip_suffix('!').unwrap().split_once(',').unwrap();
    [x.parse().unwrap(), y.parse().unwrap()]
}

/// Exported positions of shifted vertices reopen, and draw in a frozen
/// document, where they were shown. Only the force and annealing solvers add a
/// `shift` to a position, so a placed vertex loses its shift.
#[test]
fn shifted_pins_reopen_where_they_were_shown() {
    let dot = r#"digraph { a [shift="2,3"]; a -> b; b -> c; c -> a; }"#;
    for solver in ["force", "anneal", "impred"] {
        let mut playground = settled(dot, solver, json!({}));
        let a = vertex(&playground, "a");
        playground.set_pinned(a, true).unwrap();
        let shown: Vec<_> = (0..3).map(|node| playground.strip.node(node)).collect();
        let pinned = playground.export_dot(Positions::Pinned).unwrap();
        assert!(!pinned.contains("shift"), "{pinned}");
        let reopened = open(&pinned, solver, json!({})).unwrap();
        assert!(
            distance(reopened.strip.node(a), shown[a]) < 1e-3,
            "{solver}: {pinned}"
        );
        let typst = playground.export_typst(false).unwrap();
        let reopened = open(embedded_dot(&typst), solver, json!({})).unwrap();
        assert!(
            distance(reopened.strip.node(a), shown[a]) < 1e-3,
            "{solver}"
        );
        // A frozen document draws every vertex at its position as written.
        let frozen = playground.frozen_dot().unwrap();
        assert!(!frozen.contains("shift"), "{frozen}");
        for (node, name) in ["a", "b", "c"].into_iter().enumerate() {
            let drawn = held_position(&frozen, name);
            assert!(distance(drawn, shown[node]) < 1e-3, "{solver}: {frozen}");
        }
        let all = playground.export_dot(Positions::All).unwrap();
        let reopened = open(&all, solver, json!({})).unwrap();
        for (node, &place) in shown.iter().enumerate() {
            assert!(
                distance(reopened.strip.node(node), place) < 1e-3,
                "{solver}: {all}"
            );
        }
    }
    // Unplaced vertices keep their shift.
    let mut playground = settled(dot, "force", json!({}));
    playground
        .set_pinned(vertex(&playground, "b"), true)
        .unwrap();
    let pinned = playground.export_dot(Positions::Pinned).unwrap();
    assert!(pinned.contains("shift=\"2,3\""), "{pinned}");
}

/// The `shift` of a vertex `name` in the DOT `source`, defaults included.
fn vertex_shift(source: &str, name: &str) -> Option<String> {
    let graph = parse_dot(source).unwrap();
    let (_, _, data) = (graph.graph.iter_nodes())
        .find(|(_, _, data)| data.name.as_deref() == Some(name))
        .unwrap_or_else(|| panic!("no vertex {name} in {source}"));
    data.statements.get("shift").cloned()
}

/// A shift inherited from the graph's defaults does not come back when the
/// source is read again: placed vertices and edges cancel it, so they reopen
/// and draw where they were shown, and unplaced ones keep it.
#[test]
fn inherited_shifts_do_not_move_placed_elements() {
    let dot = r#"digraph { node [shift="2,3"]; a -> b; b -> c; c -> a; }"#;
    for solver in ["force", "anneal", "impred"] {
        let mut playground = settled(dot, solver, json!({}));
        let a = vertex(&playground, "a");
        playground.set_pinned(a, true).unwrap();
        let shown: Vec<_> = (0..3).map(|node| playground.strip.node(node)).collect();
        let pinned = playground.export_dot(Positions::Pinned).unwrap();
        assert_eq!(
            vertex_shift(&pinned, "a").as_deref(),
            Some("0,0"),
            "{pinned}"
        );
        assert_eq!(
            vertex_shift(&pinned, "b").as_deref(),
            Some("2,3"),
            "{pinned}"
        );
        let reopened = open(&pinned, solver, json!({})).unwrap();
        let gap = distance(reopened.strip.node(a), shown[a]);
        assert!(gap < 1e-3, "{solver}: {gap} {pinned}");
        let typst = playground.export_typst(false).unwrap();
        let reopened = open(embedded_dot(&typst), solver, json!({})).unwrap();
        let gap = distance(reopened.strip.node(a), shown[a]);
        assert!(gap < 1e-3, "{solver}: {gap} {typst}");
        let frozen = playground.frozen_dot().unwrap();
        for (node, name) in ["a", "b", "c"].into_iter().enumerate() {
            assert!(distance(held_position(&frozen, name), shown[node]) < 1e-3);
            assert_eq!(vertex_shift(&frozen, name).as_deref(), Some("0,0"));
        }
    }

    // Only the force solver adds a shift, and ImPrEd routes unpinned edges
    // afresh, so a frozen source is the one that holds edges for both.
    let dot = r#"digraph { edge [shift="1,2"]; a -> b; b -> c; c -> a; }"#;
    let playground = settled(dot, "force", json!({}));
    let all = playground.export_dot(Positions::All).unwrap();
    let frozen = playground.frozen_dot().unwrap();
    for (source, solver) in [(&all, "force"), (&frozen, "force"), (&frozen, "impred")] {
        let reopened = open(source, solver, json!({})).unwrap();
        for node in 0..3 {
            let gap = distance(reopened.strip.node(node), playground.strip.node(node));
            assert!(gap < 1e-3, "{solver}: {gap} {source}");
        }
        for (shown, reopened) in playground.strip.edges.iter().zip(&reopened.strip.edges) {
            let [shown, reopened] = [shown, reopened].map(|edge| {
                let pos = edge.pos.as_ref().unwrap();
                [pos.x, pos.y]
            });
            let gap = distance(reopened, shown);
            assert!(gap < 1e-3, "{solver}: {gap} {source}");
        }
    }
}

/// A pin carried into another solver holds its vertex only where the reader
/// put it. One that the edges stop short of, or that a fixed axis keeps away,
/// lapses and leaves the drawing as if it had never been carried.
#[test]
fn carried_pins_never_hold_vertices_elsewhere() {
    let reopen = |dot: &str, solver: &str, pins: &[Pin]| {
        let request = json!({ "dot": dot, "solver": solver, "pins": pins });
        Playground::from_json(request.to_string().as_bytes()).unwrap()
    };
    let petersen = PRESETS.iter().find(|preset| preset.id == "petersen");
    let petersen = petersen.unwrap().dot;
    let mut force = settled(petersen, "force", json!({ "seed": 1 }));
    let i2 = vertex(&force, "i2");
    force.set_pinned(i2, true).unwrap();
    let pins = force.pins();
    let impred = reopen(petersen, "impred", &pins);
    for pin in impred.pins() {
        assert!(distance(pin.pos, pins[0].pos) < 1e-2, "{pin:?}");
    }
    // This one cannot be reached without crossings.
    assert!(!impred.pinned[i2] && !impred.describe().nodes[i2].pinned);
    let fresh = open(petersen, "impred", json!({})).unwrap();
    for node in 0..fresh.nodes.len() {
        assert_eq!(impred.strip.node(node), fresh.strip.node(node));
    }
    // So switching back to the force solver carries nothing.
    assert!(reopen(petersen, "force", &impred.pins()).pins().is_empty());

    let dot = r#"digraph { a [pos="x:0!,y:1"]; a -> b; b -> c; c -> a; }"#;
    let off_axis = [Pin {
        node: 0,
        name: Some("a".to_owned()),
        pos: [3.0, 2.0],
    }];
    let force = reopen(dot, "force", &off_axis);
    assert!(force.pins().is_empty());
    let fresh = open(dot, "force", json!({})).unwrap();
    assert_eq!(force.strip.node(0), fresh.strip.node(0));
}

/// A drawing that the reader dragged into another arrangement is copied with
/// every position, even if only the DOT source pins anything, while an
/// untouched one is still left to the solver.
#[test]
fn typst_exports_freeze_drags_around_authored_pins() {
    let dot = r#"digraph { a [pos="0,0!"]; a -> b; b -> c; c -> a; }"#;
    let untouched = settled(dot, "force", json!({}))
        .export_typst(false)
        .unwrap();
    assert!(untouched.contains("let solved = layout("), "{untouched}");

    let mut playground = settled(dot, "force", json!({}));
    let b = vertex(&playground, "b");
    let [x, y] = playground.strip.node(b);
    assert!(y < 0.0);
    // Across the authored vertex at the origin, to the other side.
    playground.drag_node(b, [x, -y]);
    playground.step(1_000).unwrap();
    playground.clear_drag();
    playground.run_to_end().unwrap();
    let shown = playground.strip.node(b);
    assert!(shown[1] > 0.0);
    let typst = playground.export_typst(false).unwrap();
    assert!(
        typst.contains("settles into another arrangement") && typst.contains("let solved = styled"),
        "{typst}"
    );
    let drawn = held_position(embedded_dot(&typst), "b");
    assert!(distance(drawn, shown) < 1e-3, "{typst}");
}

/// Force layouts of small cycles open spread across the plane, and graphs
/// without three free vertices open at once.
#[test]
fn small_force_cycles_open_unfolded() {
    let triangle = open("digraph { a -> b; b -> c; c -> a; }", "force", json!({})).unwrap();
    let xs = (0..3).map(|node| triangle.strip.node(node)[0]);
    let span = xs.clone().fold(f64::MIN, f64::max) - xs.fold(f64::MAX, f64::min);
    assert!(span >= 0.1, "{span}");
    assert!(triangle.progress.iteration <= UNFOLD_LIMIT);
    let edge = open("digraph { a -> b; }", "force", json!({})).unwrap();
    assert_eq!(edge.progress.iteration, 0);
}

/// Stiff ImPrEd settings settle instead of swinging back and forth until the
/// schedule ends, so the drawing does not depend on the last bit of a
/// platform's floating point: Typst's WebAssembly plugin lays out what the
/// playground shows. The Typst arguments resolve to exactly its options.
#[test]
fn stiff_impred_layouts_do_not_depend_on_rounding() {
    let chain = "digraph { a -> b; b -> c; }";
    for dot in [chain, PRESETS[0].dot, PRESETS[2].dot] {
        for (attraction, spread) in [(2.5, 1.0), (3.0, 3.0), (1.0, 3.0)] {
            let options = |spread: f64| json!({ "attraction": attraction, "spread": spread });
            let exact = settled(dot, "impred", options(spread));
            let rounded = settled(dot, "impred", options(spread * (1.0 + 1e-12)));
            let gap = (0..exact.nodes.len())
                .map(|node| distance(exact.strip.node(node), rounded.strip.node(node)))
                .fold(0.0, f64::max);
            assert!(gap < 1e-3, "{attraction} {spread}: {gap}");
        }
    }
    let playground = settled(chain, "impred", json!({ "attraction": 2.5 }));
    assert_eq!(
        typst_impred_options(&playground.export_typst(false).unwrap()),
        resolved_impred_options(&playground)
    );
}

/// Edge clearance and leg pull stiffen ImPrEd as well, so it divides its
/// forces by them too: the Petersen graph and the X-box settle at the sliders'
/// extremes, and a document's own `layout` solves with exactly the options
/// that the playground shows.
#[test]
fn clearance_and_pull_do_not_make_impred_depend_on_rounding() {
    let combinations = [
        (2.5, 0.1, 3.0, 1.0),
        (3.0, 0.1, 3.0, 3.0),
        (1.0, 1.0, 3.0, 3.0),
    ];
    for id in ["petersen", "x-box"] {
        let dot = PRESETS.iter().find(|preset| preset.id == id).unwrap().dot;
        for (attraction, spread, clearance, pull) in combinations {
            let options = |nudge: f64| {
                json!({
                    "attraction": attraction * nudge,
                    "spread": spread * nudge,
                    "edge_clearance": clearance * nudge,
                    "pull": pull * nudge,
                })
            };
            let settings = format!("{id} {attraction} {spread} {clearance} {pull}");
            let exact = settled(dot, "impred", options(1.0));
            let rounded = settled(dot, "impred", options(1.0 + 1e-12));
            let gap = (0..exact.nodes.len())
                .map(|node| distance(exact.strip.node(node), rounded.strip.node(node)))
                .fold(0.0, f64::max);
            assert!(gap < 1e-3, "{settings}: {gap}");
            let typst = exact.export_typst(false).unwrap();
            assert!(typst.contains("let solved = layout("), "{settings}");
            assert_eq!(
                typst_impred_options(&typst),
                resolved_impred_options(&exact),
                "{settings}"
            );
        }
    }
}

/// The attraction, repulsion, pull and node-edge strength that the playground
/// lays out with, in the order of [`typst_impred_options`].
fn resolved_impred_options(playground: &Playground) -> [f64; 4] {
    let option = |name: &str| playground.layout[name].as_f64().unwrap();
    [
        option("impred-attraction"),
        option("impred-repulsion"),
        option("impred-pull"),
        option("impred-node-edge-strength"),
    ]
}

/// The attraction, repulsion, pull and node-edge strength that Linnest's
/// `layout` resolves from the ImPrEd arguments of `typst`, by its formulas.
fn typst_impred_options(typst: &str) -> [f64; 4] {
    let argument = |name: &str| {
        typst.lines().find_map(|line| {
            let value = line.trim().strip_prefix(&format!("{name}: "))?;
            value.trim_end_matches(',').parse::<f64>().ok()
        })
    };
    let base = ImpredConfig::default();
    let scale = |name: &str| argument(name).unwrap_or(1.0);
    let strength = argument("impred-node-edge-strength").unwrap_or(base.node_edge_strength);
    [
        base.attraction * scale("attraction"),
        base.repulsion * scale("spread"),
        base.pull * scale("pull"),
        strength * scale("edge-clearance"),
    ]
}

/// Pins passed to a new drawing of the same graph hold across settings and
/// solvers, and lapse for vertices they no longer name.
#[test]
fn pins_carry_over_to_new_settings() {
    let mut playground = settled(TRIANGLE, "force", json!({}));
    let a = vertex(&playground, "a");
    let [x, y] = playground.strip.node(a);
    playground.drag_node(a, [x + 1.0, y + 0.5]);
    playground.step(500).unwrap();
    playground.clear_drag();
    playground.set_pinned(a, true).unwrap();
    let pins = playground.pins();
    assert_eq!(pins.len(), 1);
    let reopen = |dot: &str, solver: &str, options: Value, pins: &Value| {
        let request = json!({ "dot": dot, "solver": solver, "options": options, "pins": pins });
        Playground::from_json(request.to_string().as_bytes()).unwrap()
    };
    let carried = json!(pins);
    for (solver, options) in [
        ("force", json!({ "spacing": 1.5 })),
        ("anneal", json!({ "temp": 0.5 })),
        (
            "anneal",
            json!({ "method": "stochastic_fire", "spread": 1.5 }),
        ),
        ("impred", json!({ "attraction": 2.0 })),
    ] {
        let mut reopened = reopen(TRIANGLE, solver, options, &carried);
        assert!(reopened.describe().nodes[a].pinned, "{solver}");
        assert!(
            distance(reopened.strip.node(a), pins[0].pos) < 1e-3,
            "{solver}"
        );
        reopened.run_to_end().unwrap();
        assert!(
            distance(reopened.strip.node(a), pins[0].pos) < 1e-3,
            "{solver}"
        );
        assert_eq!(reopened.pins().len(), 1);
    }
    let renamed = TRIANGLE.replace("a ->", "z ->").replace("-> a", "-> z");
    let lapsed = [
        reopen(&renamed, "force", json!({}), &carried),
        reopen(
            TRIANGLE,
            "force",
            json!({}),
            &json!([{ "node": 99, "pos": [0.0, 0.0] }]),
        ),
        reopen(
            &TRIANGLE.replace("ext [style=invis];", "ext [style=invis]; a [pos=\"1,1!\"];"),
            "force",
            json!({}),
            &carried,
        ),
        reopen(TRIANGLE, "layered", json!({}), &carried),
    ];
    for playground in lapsed {
        assert!(playground.pins().is_empty());
    }
}

/// Settings that would break the solvers are refused up front.
#[test]
fn out_of_range_settings_are_refused() {
    for (solver, options) in [
        ("force", json!({ "step": -1 })),
        ("force", json!({ "cool": -1 })),
        ("force", json!({ "flattening_end": 2 })),
        ("force", json!({ "iterations": 0 })),
        ("force", json!({ "depth_scale": 1e9 })),
        ("force", json!({ "spacing": 1e308 })),
        ("impred", json!({ "spacing": 1e308 })),
        ("layered", json!({ "rank_stretch": 1e308 })),
        ("impred", json!({ "external_max_points": 99 })),
        ("impred", json!({ "parallel_balance": -1 })),
        ("impred", json!({ "iterations": 1_000_000_000 })),
        ("anneal", json!({ "method": "simulated" })),
        ("anneal", json!({ "temp": -0.1 })),
        ("anneal", json!({ "temp": 1e9 })),
        ("anneal", json!({ "crossing_penalty": -1 })),
        ("anneal", json!({ "crossing_penalty": 1e308 })),
        ("anneal", json!({ "iterations": 0 })),
        ("anneal", json!({ "iterations": MAX_HOPS + 1 })),
        (
            "anneal",
            json!({ "method": "stochastic_fire", "iterations": 1_000_000 }),
        ),
        ("anneal", json!({ "seed": -1 })),
        ("anneal", json!({ "spread": 1e9 })),
        ("anneal", json!({ "step": 0.1 })),
    ] {
        let refused = open(TRIANGLE, solver, options.clone());
        assert!(
            matches!(refused, Err(PlaygroundError::Settings(_))),
            "{solver} {options}"
        );
    }
    let not_a_number = ForceOptions {
        attraction: f64::NAN,
        ..ForceOptions::default()
    };
    assert!(matches!(
        not_a_number.check(),
        Err(PlaygroundError::Settings(_))
    ));
    let not_a_number = ImpredOptions {
        spacing: f64::NAN,
        ..ImpredOptions::default()
    };
    assert!(matches!(
        not_a_number.check(),
        Err(PlaygroundError::Settings(_))
    ));
    let not_a_number = ForceOptions {
        step: f64::NAN,
        ..ForceOptions::default()
    };
    assert!(matches!(
        not_a_number.check(),
        Err(PlaygroundError::Settings(_))
    ));
    for not_a_number in [
        AnnealOptions {
            temp: f64::NAN,
            ..AnnealOptions::default()
        },
        AnnealOptions {
            crossing_penalty: f64::NAN,
            ..AnnealOptions::default()
        },
        AnnealOptions {
            edge_clearance: f64::NAN,
            ..AnnealOptions::default()
        },
    ] {
        assert!(matches!(
            not_a_number.check(),
            Err(PlaygroundError::Settings(_))
        ));
    }
}

/// Both copies of a glued leg follow the pointer's height on screen, also when
/// one of them is shifted.
#[test]
fn shifted_seam_legs_meet_at_the_pointer() {
    let plain = r#"c -> ext [is_cut=1, label="p_1"];"#;
    let shifted = r#"c -> ext [is_cut=1, label="p_1", shift="0,2"];"#;
    let dot = PRESETS[3].dot.replace(plain, shifted);
    assert_ne!(dot, PRESETS[3].dot);
    for solver in ["force", "anneal", "impred"] {
        let mut playground = settled(&dot, solver, json!({}));
        let shifted = |edge: usize| {
            playground.strip.edges[edge]
                .statements
                .contains_key("shift")
        };
        let seam = playground
            .seams
            .iter()
            .find(|pair| pair.iter().any(|&edge| shifted(edge)));
        let [left, right] = *seam.unwrap();
        playground.drag_seam_pair(left, right, [0.0, 3.0]);
        let frame = playground.step(1_000).unwrap();
        for leg in [left, right] {
            assert!(
                (frame.edges[leg][1] - 3.0).abs() < 1e-3,
                "{solver}: {:?}",
                frame.edges
            );
        }
    }
}

/// A request that continues from `frame`, with extra statements on some edges.
fn continue_from(dot: &str, solver: &str, frame: &Frame, edges: Value) -> Result<Playground> {
    let start = json!({ "nodes": frame.nodes, "edges": frame.edges });
    start_at(dot, solver, start, edges)
}

fn start_at(dot: &str, solver: &str, start: Value, edges: Value) -> Result<Playground> {
    start_with(dot, solver, &json!({}), start, edges)
}

fn start_with(
    dot: &str,
    solver: &str,
    options: &Value,
    start: Value,
    edges: Value,
) -> Result<Playground> {
    let request = json!({
        "dot": dot,
        "solver": solver,
        "options": options,
        "start": start,
        "edge_attributes": edges,
    });
    Playground::from_json(request.to_string().as_bytes())
}

/// Every interactive solver, as a request selects it.
fn interactive() -> impl Iterator<Item = (&'static str, Value)> {
    steered().into_iter().chain([("impred", json!({}))])
}

/// A drawing can pick up where an earlier one stopped: its first frame is the
/// geometry it was handed, and the solver relaxes from there.
#[test]
fn a_start_continues_an_earlier_drawing() {
    for solver in ["impred", "force"] {
        let mut earlier = open(TRIANGLE, solver, json!({})).unwrap();
        let settled = settle(&mut earlier);
        let mut next = continue_from(TRIANGLE, solver, &settled, json!({})).unwrap();
        let first = next.frame().unwrap();
        for (point, expected) in
            (first.nodes.iter().chain(&first.edges)).zip(settled.nodes.iter().chain(&settled.edges))
        {
            assert!(distance(*point, *expected) < 1e-3, "{solver}: {point:?}");
        }
        assert!(!first.done, "{solver}: a continued drawing relaxes again");
        let last = settle(&mut next);
        for (point, expected) in last.nodes.iter().zip(&settled.nodes) {
            assert!(distance(*point, *expected) < 0.5, "{solver}: {point:?}");
        }
    }
}

/// Longer springs on the edges of a cut push its two sides apart.
#[test]
fn cut_springs_pull_a_continued_drawing_apart() {
    let dot = "digraph {
      ext [style=invis];
      ext -> a; a -> b; a -> c; b -> d; c -> d; b -> c; d -> ext;
    }";
    let mut earlier = impred(dot);
    let settled = settle(&mut earlier);
    let cut = json!({ "1": { "cut": "R", "spring-length": "1.55" },
                      "3": { "cut": "R", "spring-length": "1.55" } });
    let mut next = continue_from(dot, "impred", &settled, cut).unwrap();
    assert_eq!(next.describe().cuts.len(), 1);
    let sliced = settle(&mut next);
    let span = |frame: &Frame| distance(frame.nodes[0], frame.nodes[3]);
    assert!(
        span(&sliced) > span(&settled) * 1.1,
        "{} vs {}",
        span(&sliced),
        span(&settled)
    );
}

/// Per-edge statements keep every edge at its index, parallel edges, legs and
/// reversed arrows included. Internal edges come first, in source order.
#[test]
fn edge_statements_keep_the_edge_order() {
    let dot = "digraph { node [shape=point];
      ext [style=invis];
      ext -> a [particle=gluon]; a -> b [particle=fermion, label=\"q\"];
      a -> b [particle=gluon]; b -> a [particle=photon];
      b -> ext [particle=fermion, dir=back];
    }";
    let mut plain = impred(dot);
    let request = json!({
        "dot": dot,
        "solver": "impred",
        "edge_attributes": { "1": { "cut": "R" }, "2": { "cut": "R" } },
    });
    let mut marked = Playground::from_json(request.to_string().as_bytes()).unwrap();
    let edges = |playground: &mut Playground| {
        let description = serde_json::to_value(playground.describe()).unwrap();
        let frame = playground.frame().unwrap();
        (description["edges"].as_array().unwrap().iter())
            .zip(frame.paths)
            .map(|(edge, path)| {
                let keys = ["source", "sink", "label", "stroke_pattern", "directed"];
                (keys.map(|key| edge[key].clone()), path.head)
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(edges(&mut plain), edges(&mut marked));
    let description = serde_json::to_value(marked.describe()).unwrap();
    assert_eq!(description["cuts"][0]["edges"], json!([1, 2]));
}

#[test]
fn starts_and_edge_statements_are_checked() {
    let mut earlier = impred(TRIANGLE);
    let settled = settle(&mut earlier);
    let short = json!({ "nodes": settled.nodes[1..], "edges": settled.edges });
    let failures = [
        start_at(TRIANGLE, "impred", short, json!({})),
        continue_from(TRIANGLE, "layered", &settled, json!({})),
        continue_from(TRIANGLE, "impred", &settled, json!({ "9": { "cut": "R" } })),
    ];
    let messages = failures.map(|result| match result {
        Ok(_) => panic!("the request should fail"),
        Err(error) => error.to_string(),
    });
    assert!(
        messages[0].contains("one position for every vertex and edge"),
        "{}",
        messages[0]
    );
    assert!(messages[1].contains("layered layouts"), "{}", messages[1]);
    assert!(messages[2].contains("no edge 9"), "{}", messages[2]);
}

/// A continued drawing starts exactly at the geometry it was handed, however
/// far that lies from the size and place its solver prefers: nothing places,
/// jitters or relaxes it before the first step, which moves by a clamped step.
#[test]
fn continued_drawings_start_exactly_where_they_were_handed() {
    let pair = "digraph { a -> b; }";
    let longer = json!({ "0": { "spring-length": "1.55" } });
    for (solver, options) in interactive() {
        let mut earlier = open(TRIANGLE, solver, options.clone()).unwrap();
        let mut dragged = settle(&mut earlier);
        if solver != "impred" {
            // A vertex dragged far away, as a reader might leave it.
            dragged.nodes[0] = [11.0, 13.0];
        }
        let mut earlier = open(pair, solver, options.clone()).unwrap();
        let settled = settle(&mut earlier);
        for (dot, frame, edges) in [
            (TRIANGLE, &dragged, json!({})),
            (pair, &settled, longer.clone()),
        ] {
            let start = json!({ "nodes": frame.nodes, "edges": frame.edges });
            let mut next = start_with(dot, solver, &options, start, edges).unwrap();
            let first = next.frame().unwrap();
            assert_eq!(first.iteration, 0, "{solver} {options}");
            for (point, expected) in
                (first.nodes.iter().chain(&first.edges)).zip(frame.nodes.iter().chain(&frame.edges))
            {
                assert!(
                    distance(*point, *expected) < 1e-9,
                    "{solver} {options}: {point:?} instead of {expected:?}"
                );
            }
            assert!(
                !first.done,
                "{solver} {options}: a continued drawing relaxes again"
            );
            let second = next.step(1).unwrap();
            let moved = (second.nodes.iter())
                .zip(&first.nodes)
                .map(|(point, start)| distance(*point, *start))
                .fold(0.0, f64::max);
            // A step of basin hopping is a whole relaxation burst; the others
            // take one clamped iteration.
            if options["method"] != "basin_hopping" {
                assert!(moved < 1.0, "{solver} {options}: jumped by {moved}");
            }
        }
    }
}

/// An ImPrEd pin carried to where its vertex starts holds the vertex there
/// without a step: the first frame of the continued drawing is still its start,
/// as for the request that the live view sends, and for an earlier drawing
/// continued with the pins that it exports.
#[test]
fn carried_impred_pins_at_their_start_take_no_step() {
    let request = json!({
        "dot": "digraph { a -> b; }",
        "solver": "impred",
        "start": { "nodes": [[9, 10], [13, 14]], "edges": [[11, 12]] },
        "pins": [{ "node": 0, "name": "a", "pos": [9, 10] }],
    });
    let mut playground = Playground::from_json(request.to_string().as_bytes()).unwrap();
    let first = playground.frame().unwrap();
    assert_eq!(first.iteration, 0);
    assert_eq!(first.nodes, [[9.0, 10.0], [13.0, 14.0]]);
    assert_eq!(first.edges, [[11.0, 12.0]]);
    assert!(playground.describe().nodes[0].pinned);
    assert!(!first.done);

    let mut earlier = impred(TRIANGLE);
    let settled = settle(&mut earlier);
    let a = vertex(&earlier, "a");
    earlier.set_pinned(a, true).unwrap();
    let request = json!({
        "dot": TRIANGLE,
        "solver": "impred",
        "start": { "nodes": settled.nodes, "edges": settled.edges },
        "pins": earlier.pins(),
    });
    let mut next = Playground::from_json(request.to_string().as_bytes()).unwrap();
    let first = next.frame().unwrap();
    assert_eq!(first.iteration, 0);
    for (point, expected) in
        (first.nodes.iter().chain(&first.edges)).zip(settled.nodes.iter().chain(&settled.edges))
    {
        assert!(
            distance(*point, *expected) < 1e-9,
            "{point:?} != {expected:?}"
        );
    }
    assert!(next.describe().nodes[a].pinned);
    assert_eq!(next.pins().len(), 1);
}

/// An ImPrEd pin within the rounding of a displayed frame, four decimals, of
/// where its vertex starts holds it there without a step. A pin any farther
/// off, however near, names another position: its vertex walks there, and the
/// drawing exports the pin where it arrived.
#[test]
fn carried_impred_pins_walk_to_nearby_targets() {
    let request = |pos: [f64; 2]| {
        json!({
            "dot": "digraph { a -> b; }",
            "solver": "impred",
            "start": { "nodes": [[9, 10], [13, 14]], "edges": [[11, 12]] },
            "pins": [{ "node": 0, "name": "a", "pos": pos }],
        })
        .to_string()
    };
    for rounded in [
        [9.0, 10.0],
        [9.00005, 10.0],
        [8.99995, 10.00005],
        [9.000_049, 9.999_951],
    ] {
        let mut playground = Playground::from_json(request(rounded).as_bytes()).unwrap();
        let first = playground.frame().unwrap();
        assert_eq!(first.iteration, 0, "{rounded:?}");
        assert_eq!(first.nodes, [[9.0, 10.0], [13.0, 14.0]], "{rounded:?}");
        assert!(playground.describe().nodes[0].pinned, "{rounded:?}");
    }
    for target in [
        [9.0001, 10.0],
        [9.005, 10.0],
        [9.0099, 10.0],
        [9.0, 10.0001],
    ] {
        let mut playground = Playground::from_json(request(target).as_bytes()).unwrap();
        let first = playground.frame().unwrap();
        assert!(first.iteration > 0, "{target:?} took no step");
        assert!(
            distance(first.nodes[0], target) < 1e-5,
            "{target:?}: stopped at {:?}",
            first.nodes[0]
        );
        assert!(playground.describe().nodes[0].pinned, "{target:?}");
        let pins = playground.pins();
        assert_eq!(pins.len(), 1, "{target:?}");
        assert!(
            distance(pins[0].pos, target) < 1e-5,
            "{target:?}: exported {:?}",
            pins[0].pos
        );
    }
}

/// A start never moves an axis that the source fixes: the vertex stays at its
/// `pos` in every interactive solver, and the exports keep it there.
#[test]
fn starts_keep_the_axes_the_source_fixes() {
    let dot = r#"digraph { a [pos="1,2!"]; a -> b; }"#;
    let start = json!({ "nodes": [[9.0, 10.0], [13.0, 14.0]], "edges": [[11.0, 12.0]] });
    for (solver, options) in interactive() {
        let mut next = start_with(dot, solver, &options, start.clone(), json!({})).unwrap();
        let first = next.frame().unwrap();
        assert_eq!(first.nodes[0], [1.0, 2.0], "{solver} {options}");
        assert!(
            distance(first.nodes[1], [13.0, 14.0]) < 1e-9,
            "{solver} {options}: {:?}",
            first.nodes[1]
        );
        let last = settle(&mut next);
        assert_eq!(last.nodes[0], [1.0, 2.0], "{solver} {options}");
        for positions in [Positions::Pinned, Positions::All] {
            let exported = next.export_dot(positions).unwrap();
            assert!(exported.contains("1,2!"), "{solver} {options}: {exported}");
        }
    }
}

/// A released ImPrEd drag settles in small steps: levelling keeps its step cap
/// to the end instead of turning the whole drawing on the last step, and the
/// reported movement includes the turn.
#[test]
fn released_impred_drags_settle_without_a_final_jump() {
    let dot = "digraph { ext [style=invis]; ext -> a; a -> b; b -> ext; }";
    let mut playground = open(dot, "impred", json!({ "iterations": 50 })).unwrap();
    settle(&mut playground);
    playground.drag_edge(1, [0.0, 10.0]);
    for _ in 0..25 {
        playground.step(1).unwrap();
    }
    playground.clear_drag();
    let mut previous = playground.frame().unwrap();
    for _ in 0..500 {
        let frame = playground.step(1).unwrap();
        let moved = (frame.nodes.iter())
            .zip(&previous.nodes)
            .map(|(point, before)| distance(*point, *before))
            .fold(0.0, f64::max);
        assert!(
            moved <= frame.max_movement + 1e-6,
            "moved {moved}, reported {}",
            frame.max_movement
        );
        assert!(moved < 1.0, "jumped by {moved}");
        if frame.done {
            return;
        }
        previous = frame;
    }
    panic!("the released drawing never settles");
}

/// Extra edge statements keep the compass ports of the source: a leg leaving
/// `a:w` still leaves westward in a layered drawing.
#[test]
fn edge_statements_keep_compass_ports() {
    let dot = "digraph { ext [style=invis]; a -> b; a:w -> ext; }";
    let mut plain = open(dot, "layered", json!({})).unwrap();
    let request = json!({
        "dot": dot,
        "solver": "layered",
        "edge_attributes": { "0": { "cut": "R" } },
    });
    let mut marked = Playground::from_json(request.to_string().as_bytes()).unwrap();
    assert!(marked.dot.contains(":w"), "{}", marked.dot);
    let [plain, marked] = [&mut plain, &mut marked].map(|playground| playground.frame().unwrap());
    assert_eq!(plain.edges, marked.edges);
    assert_eq!(plain.nodes, marked.nodes);
    let [tip, a] = [marked.edges[1], marked.nodes[0]];
    assert!(tip[0] < a[0] - 0.5, "the leg leaves {tip:?} from {a:?}");
}

const BANANA: &str = "digraph { ext [style=invis]; ext -> a; a -> b; a -> b; a -> b; b -> ext; }";

/// The relaxing solvers as a request selects them, ImPrEd first.
fn relaxing() -> impl Iterator<Item = (&'static str, Value)> {
    std::iter::once(("impred", json!({}))).chain(steered())
}

fn with(mut options: Value, extra: Value) -> Value {
    for (name, value) in extra.as_object().unwrap() {
        options[name] = value.clone();
    }
    options
}

/// Edge repulsion is a unified setting of ImPrEd, force and both annealing
/// methods, from zero up, and refused where Linnest's `layout` refuses it.
#[test]
fn edge_repulsion_is_a_unified_setting_of_the_relaxing_solvers() {
    for (solver, base) in relaxing() {
        for value in [0.0, 0.25, 1.0, 2.5, 4.0] {
            let options = with(base.clone(), json!({ "edge_repulsion": value }));
            let mut playground = open(BANANA, solver, options.clone()).unwrap();
            settle(&mut playground);
            for node in 0..playground.nodes.len() {
                let [x, y] = playground.strip.node(node);
                assert!(x.is_finite() && y.is_finite(), "{solver} {options}");
            }
        }
        for value in [json!(-0.25), json!(MAX_MULTIPLIER * 1.01), json!("2")] {
            let options = with(base.clone(), json!({ "edge_repulsion": value }));
            assert!(
                matches!(
                    open(BANANA, solver, options.clone()),
                    Err(PlaygroundError::Settings(_))
                ),
                "{solver} {options}"
            );
        }
    }
    let layered = open(BANANA, "layered", json!({ "edge_repulsion": 2.0 }));
    assert!(matches!(layered, Err(PlaygroundError::Settings(_))));
    let impred = ImpredOptions {
        edge_repulsion: f64::NAN,
        ..ImpredOptions::default()
    };
    assert!(matches!(impred.check(), Err(PlaygroundError::Settings(_))));
    let force = ForceOptions {
        edge_repulsion: f64::INFINITY,
        ..ForceOptions::default()
    };
    assert!(matches!(force.check(), Err(PlaygroundError::Settings(_))));
    for method in [AnnealMethod::BasinHopping, AnnealMethod::StochasticFire] {
        let anneal = AnnealOptions {
            method,
            edge_repulsion: f64::NAN,
            ..AnnealOptions::default()
        };
        assert!(matches!(anneal.check(), Err(PlaygroundError::Settings(_))));
    }
}

/// _Copy Typst_ writes `edge-repulsion` unless it is the default, and the
/// options it resolves to are exactly those the playground lays out with.
#[test]
fn typst_exports_carry_edge_repulsion() {
    let argument = |typst: &str, name: &str| {
        typst.lines().find_map(|line| {
            let value = line.trim().strip_prefix(&format!("{name}: "))?;
            value.trim_end_matches(',').parse::<f64>().ok()
        })
    };
    for (solver, base) in relaxing() {
        let default = open(BANANA, solver, base.clone()).unwrap();
        let typst = default.export_typst(false).unwrap();
        assert!(!typst.contains("edge-repulsion"), "{solver}\n{typst}");
        for value in [0.0, 0.25, 2.5, 4.0] {
            let options = with(base.clone(), json!({ "edge_repulsion": value }));
            let playground = open(BANANA, solver, options.clone()).unwrap();
            let typst = playground.export_typst(false).unwrap();
            assert_eq!(
                argument(&typst, "edge-repulsion"),
                Some(value),
                "{options}\n{typst}"
            );
            let option = |name: &str| playground.layout[name].as_f64().unwrap();
            if solver == "impred" {
                // Linnest's `layout`: the routing default times the unified knob.
                assert_eq!(option("impred-edge-repulsion"), 1.0 * value, "{options}");
                assert_eq!(
                    typst_impred_options(&typst),
                    resolved_impred_options(&playground),
                    "{options}"
                );
            } else {
                // Linnest's `layout`: its `gamma-ee` default times the knob.
                let gamma_ee = typst_default("gamma-ee");
                assert_eq!(option("gamma-ee"), gamma_ee * value, "{options}");
                if let Some(step) = argument(&typst, "step") {
                    assert_eq!(Some(step), playground.layout["step"].as_f64());
                }
            }
        }
    }
}

/// Strong edge repulsion on top of strong spread stiffens ImPrEd and the
/// force step alike, and their scaling keeps the layouts independent of the
/// last bit of the settings; at the default the scaling is unchanged. Stochastic
/// FIRE gates its kicks on Metropolis draws, so its basin depends on the last
/// bit at any settings and it is left out.
#[test]
fn strong_edge_repulsion_does_not_make_layouts_depend_on_rounding() {
    let unchanged = ImpredOptions {
        spread: 3.0,
        edge_repulsion: 1.0,
        ..ImpredOptions::default()
    };
    assert_eq!(unchanged.force_scale(), 3.0);
    let stiff = ImpredOptions {
        spread: 3.0,
        edge_repulsion: 4.0,
        ..ImpredOptions::default()
    };
    assert_eq!(stiff.force_scale(), 12.0);
    let springs = ForceOptions::default().springs();
    assert_eq!(springs.solver_step(1.0), 1.0);
    // Relative to `gamma-ee`, edge repulsion outgrows the spread only far
    // beyond the slider.
    let gamma_ee = LayoutConfig::default().spring.gamma_ee;
    let edge_bound = Springs {
        spread: 2.0,
        edge_repulsion: 50.0,
        ..springs
    };
    assert_eq!(edge_bound.solver_step(1.0), 1.0 / (2.0 * 50.0 * gamma_ee));
    let spread_bound = Springs {
        spread: 3.0,
        edge_repulsion: 4.0,
        ..springs
    };
    assert_eq!(spread_bound.solver_step(1.0), 1.0 / 3.0);

    let petersen = PRESETS
        .iter()
        .find(|preset| preset.id == "petersen")
        .unwrap();
    for dot in [BANANA, petersen.dot] {
        for (spread, edge_repulsion) in [(2.5, 3.0), (3.0, 4.0), (1.0, 0.0)] {
            let deterministic = relaxing().filter(|(_, base)| base["method"] != "stochastic_fire");
            for (solver, base) in deterministic {
                let options = |nudge: f64| {
                    with(
                        base.clone(),
                        json!({ "spread": spread * nudge, "edge_repulsion": edge_repulsion * nudge }),
                    )
                };
                let exact = settled(dot, solver, options(1.0));
                let rounded = settled(dot, solver, options(1.0 + 1e-12));
                let gap = (0..exact.nodes.len())
                    .map(|node| distance(exact.strip.node(node), rounded.strip.node(node)))
                    .fold(0.0, f64::max);
                assert!(
                    gap < 1e-3,
                    "{solver} {base} {spread} {edge_repulsion}: {gap}"
                );
            }
        }
    }
}

/// Raising edge repulsion widens the bubble of a three-edge banana in every
/// relaxing solver.
#[test]
fn edge_repulsion_widens_bubbles() {
    for (solver, base) in relaxing() {
        let widths = [0.0, 1.0, 4.0].map(|value| {
            let options = with(base.clone(), json!({ "edge_repulsion": value }));
            let playground = settled(BANANA, solver, options);
            let [a, b] = [vertex(&playground, "a"), vertex(&playground, "b")]
                .map(|node| playground.strip.node(node));
            let length = distance(a, b);
            let normal = [(a[1] - b[1]) / length, (b[0] - a[0]) / length];
            let offsets: Vec<f64> = playground
                .strip
                .edges
                .iter()
                .filter(|edge| edge.source.is_some() && edge.sink.is_some())
                .map(|edge| {
                    let middle = edge.pos.as_ref().unwrap();
                    (middle.x - a[0]) * normal[0] + (middle.y - a[1]) * normal[1]
                })
                .collect();
            let spread = offsets.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                - offsets.iter().copied().fold(f64::INFINITY, f64::min);
            spread / length
        });
        eprintln!("{solver} {base}: bubble width / vertex distance {widths:?}");
        assert!(
            widths[0] < widths[1] && widths[1] < widths[2],
            "{solver} {base}: {widths:?}"
        );
    }
}

/// A cross-section whose four parallel gluons from `a` to `u` fan out beyond
/// `a`, the leftmost one even beyond the seam tips of its strip.
const FOUR_COILS_LEFT: &str = r#"digraph cross_section {
  ext [style=invis];

  ext -> a [is_cut=1, label="p_1"];
  ext -> b [is_cut=2, label="p_2"];
  c -> ext [is_cut=1, label="p_1"];
  d -> ext [is_cut=2, label="p_2"];

  a -> c [cut=R, label="k_1"];
  b -> d [cut=R, label="k_2"];
  u -> v [cut=R, label="k_3", style=coil];

  a -> u [style=coil];
  a -> u [style=coil];
  a -> u [style=coil];
  a -> u [style=coil];
  u -> b [style=coil];
  c -> v [style=coil];
  v -> d [style=coil];
}"#;

/// The same cross-section with its four parallel gluons on the right.
const FOUR_COILS_RIGHT: &str = r#"digraph cross_section {
  ext [style=invis];

  ext -> a [is_cut=1, label="p_1"];
  ext -> b [is_cut=2, label="p_2"];
  c -> ext [is_cut=1, label="p_1"];
  d -> ext [is_cut=2, label="p_2"];

  a -> c [cut=R, label="k_1"];
  b -> d [cut=R, label="k_2"];
  u -> v [cut=R, label="k_3", style=coil];

  a -> u [style=coil];
  u -> b [style=coil];
  c -> v [style=coil];
  c -> v [style=coil];
  c -> v [style=coil];
  c -> v [style=coil];
  v -> d [style=coil];
}"#;

/// Least angle, in degrees, between an internal edge and the seam ray.
const SEAM_MARGIN: f64 = 10.0;

/// The angle swept from the seam ray to `point` in the annulus' direction, in
/// `[0, 360)` degrees.
fn seam_turn(transform: &AnnulusTransform, [x, y]: [f64; 2]) -> f64 {
    let angle = y.atan2(x).to_degrees() - transform.seam_angle_deg;
    (angle * f64::from(transform.direction)).rem_euclid(360.0)
}

/// `points`, in order along an internal edge, stay clear of the seam ray and
/// sweep around the annulus without jumping across it.
fn assert_clear_of_seam(transform: &AnnulusTransform, points: &[[f64; 2]], context: &str) {
    let turns: Vec<_> = points.iter().map(|&p| seam_turn(transform, p)).collect();
    for (&turn, point) in turns.iter().zip(points) {
        assert!(
            (SEAM_MARGIN..=360.0 - SEAM_MARGIN).contains(&turn),
            "{context}: {point:?} lies {turn} degrees past the seam"
        );
    }
    for pair in turns.windows(2) {
        assert!(
            (pair[1] - pair[0]).abs() < 60.0,
            "{context}: jumps from {} to {} degrees",
            pair[0],
            pair[1]
        );
    }
}

/// Points sampled along every segment of an SVG path.
fn path_points(d: &str) -> Vec<[f64; 2]> {
    (BezPath::from_svg(d).unwrap().segments())
        .flat_map(|segment| (0..=8).map(move |step| segment.eval(f64::from(step) / 8.0)))
        .map(|point| [point.x, point.y])
        .collect()
}

fn is_internal(playground: &Playground, edge: usize) -> bool {
    let record = &playground.strip.edges[edge];
    record.source.is_some() && record.sink.is_some()
}

/// Both copies of every initial-state leg end at one point on the seam ray.
fn assert_seam_closed(transform: &AnnulusTransform, seams: &[[usize; 2]], tips: &[[f64; 2]]) {
    let (sin, cos) = transform.seam_angle_deg.to_radians().sin_cos();
    for &[left, right] in seams {
        let (a, b) = (tips[left], tips[right]);
        assert!(
            distance(a, b) < 1e-6,
            "legs {left} and {right}: {a:?} != {b:?}"
        );
        let along = a[0] * cos + a[1] * sin;
        let across = a[1] * cos - a[0] * sin;
        assert!(
            along > 0.0 && across.abs() < 1e-6,
            "{a:?} is off the seam ray"
        );
    }
}

/// Internal edges that bulge beyond the outermost vertex, and even beyond the
/// seam tips of the strip, stay inside the annulus without wrapping across its
/// seam, in the live view and in the exported drawing alike, and the seam legs
/// still meet on the seam ray. Layered layouts, which end their legs at the
/// outermost vertices and run an internal edge right along them, move the
/// seam out beyond every vertex and edge.
#[test]
fn bulging_edges_stay_clear_of_the_annulus_seam() {
    for dot in [FOUR_COILS_LEFT, FOUR_COILS_RIGHT] {
        for solver in ["impred", "layered"] {
            let mut playground = open(dot, solver, json!({})).unwrap();
            settle(&mut playground);
            assert_clear_annulus(&mut playground, &format!("{solver} {dot}"));
        }
    }
}

/// The checks of [`bulging_edges_stay_clear_of_the_annulus_seam`] on a settled
/// drawing with an annulus.
fn assert_clear_annulus(playground: &mut Playground, context: &str) {
    let annulus = playground.annulus().unwrap().clone();
    let fitted = overlays::resolve_annulus(&playground.strip, &annulus).unwrap();
    let [left, right] = fitted.seam_xs();
    let strip_xs = (playground.strip.carriers.iter().enumerate())
        .filter(|&(edge, _)| is_internal(playground, edge))
        .flat_map(|(_, carrier)| carrier.iter().map(|point| point[0]))
        .chain((0..playground.strip.nodes.len()).map(|node| playground.strip.node(node)[0]));
    for x in strip_xs {
        assert!(
            left < x && x < right,
            "{context}: {x} lies outside ({left}, {right})"
        );
        assert!((fitted.x_core_left..=fitted.x_core_right).contains(&x));
    }

    // The exported drawing.
    let (laid, transform) =
        overlays::transform_laid_to_annulus(&playground.strip, &annulus).unwrap();
    for (edge, carrier) in laid.carriers.iter().enumerate() {
        if is_internal(playground, edge) {
            let context = format!("{context}: exported edge {edge}");
            assert_clear_of_seam(&transform, carrier, &context);
        }
    }
    for (node, at) in laid.nodes.iter().enumerate() {
        let at = at.pos.as_ref().map(|pos| [pos.x, pos.y]).unwrap();
        assert_clear_of_seam(
            &transform,
            &[at],
            &format!("{context}: exported node {node}"),
        );
    }
    let tips: Vec<_> = (laid.edges.iter())
        .map(|edge| edge.pos.as_ref().map_or([0.0; 2], |pos| [pos.x, pos.y]))
        .collect();
    assert_seam_closed(&transform, &playground.seams, &tips);
    let svg = playground
        .render_svg(SvgOptions {
            annulus: true,
            interactive: false,
        })
        .unwrap();
    Document::parse(&svg).unwrap();

    // The live view.
    playground.set_roll(1.0);
    let (frame, _) = settled_frame(playground);
    let transform = playground.transform.clone().unwrap();
    let ends = [transform.seam_xs(), fitted.seam_xs()];
    assert!(
        distance(ends[0], ends[1]) < 1e-9,
        "the live fit is the exported one"
    );
    for (edge, path) in frame.paths.iter().enumerate() {
        if is_internal(playground, edge) {
            let points = path_points(path.hit.as_deref().unwrap_or(&path.d));
            let context = format!("{context}: live edge {edge}");
            assert_clear_of_seam(&transform, &points, &context);
        }
    }
    assert_seam_closed(&transform, &playground.seams, &frame.edges);
    // Frames round their coordinates, and layered vertices sit on the rails.
    let [inner, outer] = [transform.r_in, transform.r_out];
    for (node, &[x, y]) in frame.nodes.iter().enumerate() {
        assert!(
            (inner - 1e-3..=outer + 1e-3).contains(&x.hypot(y)),
            "{context}: live node {node} at {x}, {y} lies outside radii {inner}..{outer}"
        );
        assert_clear_of_seam(
            &transform,
            &[[x, y]],
            &format!("{context}: live node {node}"),
        );
    }
}

/// Rolling such a strip into its annulus moves every vertex, edge handle and
/// path continuously, without NaNs, and ends with the seam closed.
#[test]
fn bulging_edges_roll_continuously() {
    let solvers = [FOUR_COILS_LEFT, FOUR_COILS_RIGHT]
        .map(|dot| ["impred", "layered"].map(|solver| (dot, solver)));
    for (dot, solver) in solvers.into_iter().flatten() {
        let mut playground = open(dot, solver, json!({})).unwrap();
        let strip = settle(&mut playground);
        let mut previous = strip;
        for step in 1..=50 {
            playground.set_roll(f64::from(step) / 50.0);
            let (frame, _) = settled_frame(&mut playground);
            for path in &frame.paths {
                assert!(!path.d.contains("NaN") && BezPath::from_svg(&path.d).is_ok());
            }
            let moved = (frame.nodes.iter().zip(&previous.nodes))
                .chain(frame.edges.iter().zip(&previous.edges))
                .map(|(next, last)| distance(*next, *last))
                .fold(0.0, f64::max);
            assert!(moved < 1.0, "{solver}: step {step} jumps by {moved}");
            previous = frame;
        }
        let transform = playground.transform.clone().unwrap();
        assert_seam_closed(&transform, &playground.seams, &previous.edges);
    }
}

/// A plain graph, the cross-section with four parallel gluons, and an unnamed
/// undirected graph, in one source.
fn three_graphs() -> String {
    format!("digraph first {{ a -> b; b -> c; c -> a; }}\n{FOUR_COILS_LEFT}\ngraph {{ x -- y; }}\n")
}

fn open_graph(dot: &str, graph: usize) -> Result<Playground> {
    let request = json!({ "dot": dot, "graph": graph, "solver": "impred" });
    Playground::from_json(request.to_string().as_bytes())
}

#[test]
fn sources_with_several_graphs_list_them_and_draw_the_selected_one() {
    let dot = three_graphs();
    let description =
        |playground: &Playground| serde_json::to_value(playground.describe()).unwrap();
    let first = description(&open(&dot, "impred", json!({})).unwrap());
    assert_eq!(first["graph_index"], 0);
    assert_eq!(
        first["graphs"],
        json!([
            { "index": 0, "name": "first", "nodes": 3, "edges": 3 },
            { "index": 1, "name": "cross_section", "nodes": 6, "edges": 14 },
            { "index": 2, "name": null, "nodes": 2, "edges": 1 },
        ])
    );
    assert_eq!(first["nodes"].as_array().unwrap().len(), 3);
    assert_eq!(first["supports_annulus"], false);

    let second = open_graph(&dot, 1).unwrap();
    let described = description(&second);
    assert_eq!(described["graph_index"], 1);
    assert_eq!(described["graphs"], first["graphs"]);
    assert_eq!(described["nodes"].as_array().unwrap().len(), 6);
    assert_eq!(described["supports_annulus"], true);
    assert_eq!(second.seams.len(), 2);

    // Editing out a trailing graph never selects one that is gone.
    let past = description(&open_graph(&dot, 7).unwrap());
    assert_eq!(past["graph_index"], 2);
    assert_eq!(past["edges"].as_array().unwrap().len(), 1);

    // A source with one graph lists just that one.
    let single = description(&open(TRIANGLE, "impred", json!({})).unwrap());
    assert_eq!(single["graph_index"], 0);
    assert_eq!(single["graphs"].as_array().unwrap().len(), 1);
}

/// The exports of a drawing from a source with several graphs hold only the
/// drawn one, so they reopen and typeset on their own.
#[test]
fn exports_of_one_of_several_graphs_hold_only_that_graph() {
    let dot = three_graphs();
    let mut playground = open_graph(&dot, 1).unwrap();
    settle(&mut playground);
    let pinned = playground.export_dot(Positions::Pinned).unwrap();
    let frozen = playground.export_dot(Positions::All).unwrap();
    let typst = playground.export_typst(true).unwrap();
    for source in [pinned.as_str(), frozen.as_str(), embedded_dot(&typst)] {
        let graphs = DotGraphSet::from_string(source).unwrap();
        assert_eq!(graphs.set.len(), 1, "{source}");
        assert_eq!(graphs.set[0].n_live(), 6, "{source}");
    }
    assert!(typst.contains("draw-annulus"), "{typst}");
    let reopened = open(&frozen, "impred", json!({})).unwrap();
    assert_eq!(reopened.seams, playground.seams);

    for annulus in [false, true] {
        let svg = (playground.render_svg(SvgOptions {
            annulus,
            interactive: false,
        }))
        .unwrap();
        Document::parse(&svg).unwrap();
    }
    let mut plain = open_graph(&dot, 2).unwrap();
    settle(&mut plain);
    assert!(!plain.export_typst(false).unwrap().contains("cross_section"));
}

#[test]
fn graphs_that_cannot_be_drawn_still_list_the_others() {
    let long: String = (0..300).map(|i| format!("n{i} -> n{};", i + 1)).collect();
    let dot = format!("digraph {{ a -> b; }} digraph {{ }} digraph {{ {long} }}");
    let outline = |graph: usize| {
        let request = json!({ "dot": dot, "graph": graph });
        Outline::of_request(request.to_string().as_bytes()).unwrap()
    };
    assert!(open_graph(&dot, 0).is_ok());
    let empty = open_graph(&dot, 1).err().unwrap().to_string();
    assert!(empty.contains("empty"), "{empty}");
    assert_eq!(outline(1).graph_index, 1);
    assert_eq!(outline(1).graphs.len(), 3);
    let large = open_graph(&dot, 2).err().unwrap().to_string();
    assert!(large.contains("400"), "{large}");
    assert_eq!(outline(2).graphs[2].nodes, 301);

    // Sources that do not parse have no graphs to list.
    for broken in ["", "// nothing yet", "digraph { a -> ; } digraph { b; }"] {
        assert!(open_graph(broken, 0).is_err());
        let request = json!({ "dot": broken });
        assert_eq!(Outline::of_request(request.to_string().as_bytes()), None);
    }
}

/// The source of one of several graphs is its own text, comments included, so
/// that it never takes names that writing it out would give its legs.
#[test]
fn selected_graphs_keep_their_source_as_typed() {
    let first = "digraph first { ext [style=invis]; ext -> ext0; ext0 -> z; }";
    let second = "digraph second { /* kept } */ a [label=<<B>{</B>>]; // kept\n}";
    let dot = format!("// before\n{first}\n# between {{\n{second}\n");
    assert_eq!(open(first, "impred", json!({})).unwrap().dot, first);
    let mut playground = open_graph(&dot, 0).unwrap();
    assert_eq!(playground.dot, first);
    assert_eq!(playground.strip.nodes.len(), 2);
    assert_eq!(open_graph(&dot, 1).unwrap().dot, second);

    // Exports, and extra edge attributes, write the graph out, legs and all.
    settle(&mut playground);
    for positions in [Positions::Pinned, Positions::All] {
        let exported = playground.export_dot(positions).unwrap();
        let reopened = open(&exported, "impred", json!({})).unwrap();
        assert_eq!(reopened.strip.nodes.len(), 2, "{exported}");
        assert_eq!(reopened.strip.edges.len(), 2, "{exported}");
    }
    let request = json!({
        "dot": dot,
        "graph": 0,
        "edge_attributes": { "1": { "color": "red" } },
    });
    let attributed = Playground::from_json(request.to_string().as_bytes()).unwrap();
    assert_eq!(attributed.strip.nodes.len(), 2, "{}", attributed.dot);
}

/// A leg moved off the seam by its own `shift` still meets its glued copy on
/// the seam ray, in the exported drawing and in the live view.
#[test]
fn shifted_seam_legs_meet_their_copies_on_the_seam() {
    let dot = FOUR_COILS_RIGHT.replace(
        r#"ext -> b [is_cut=2, label="p_2"]"#,
        r#"ext -> b [is_cut=2, label="p_2", shift="0.5,0"]"#,
    );
    for solver in ["impred", "layered"] {
        let mut playground = open(&dot, solver, json!({})).unwrap();
        settle(&mut playground);
        let tip = |edge: usize| {
            let pos = playground.strip.edges[edge].pos.as_ref().unwrap();
            [pos.x, pos.y]
        };
        let left: Vec<_> = (playground.seams.iter())
            .map(|&[a, b]| tip(a)[0].min(tip(b)[0]))
            .collect();
        assert!(
            (left[0] - left[1]).abs() > 0.25,
            "{solver}: the shifted leg ends off the seam: {left:?}"
        );

        let annulus = playground.annulus().unwrap().clone();
        let (laid, transform) =
            overlays::transform_laid_to_annulus(&playground.strip, &annulus).unwrap();
        let tips: Vec<_> = (laid.edges.iter())
            .map(|edge| edge.pos.as_ref().map_or([0.0; 2], |pos| [pos.x, pos.y]))
            .collect();
        assert_seam_closed(&transform, &playground.seams, &tips);

        playground.set_roll(1.0);
        let (frame, _) = settled_frame(&mut playground);
        let transform = playground.transform.clone().unwrap();
        assert_seam_closed(&transform, &playground.seams, &frame.edges);
    }
}

/// A declared seam pair of an incoming and an outgoing leg ends incoming on
/// the left seam and outgoing on the right one, as in Typst, however far a
/// `shift` moves one tip past the other, and the fit moves continuously as it
/// does.
#[test]
fn shifted_seam_pairs_keep_incoming_legs_on_the_left() {
    for base in [FOUR_COILS_LEFT, FOUR_COILS_RIGHT] {
        let mut previous: Option<[f64; 2]> = None;
        for shift in ["1.285", "1.287", "1.5", "3"] {
            let dot = base.replace(
                r#"ext -> b [is_cut=2, label="p_2"]"#,
                &format!(r#"ext -> b [is_cut=2, label="p_2", shift="{shift},0"]"#),
            );
            let mut playground = open(&dot, "layered", json!({})).unwrap();
            settle(&mut playground);
            let context = format!("layered shift {shift}: {base}");
            let [left, right] = overlays::seam_legs(&playground.strip, &playground.seams);
            for &[a, b] in &playground.seams {
                let incoming = |edge: usize| playground.strip.edges[edge].source.is_none();
                let (into, out) = if incoming(a) { (a, b) } else { (b, a) };
                assert!(incoming(into) && !incoming(out), "{context}");
                assert!(left.contains(&into) && right.contains(&out), "{context}");
            }
            let annulus = playground.annulus().unwrap().clone();
            let seam = overlays::resolve_annulus(&playground.strip, &annulus)
                .unwrap()
                .seam_xs();
            if let (Some(last), "1.287") = (previous, shift) {
                assert!(
                    distance(last, seam) < 0.05,
                    "{context}: {last:?} -> {seam:?}"
                );
            }
            previous = Some(seam);
            assert_clear_annulus(&mut playground, &context);
        }
    }
}

/// A layered cross-section whose incoming and outgoing legs are pinned at
/// `in_x` and `out_x`, with an internal gluon running straight along both
/// vertices.
fn pinned_legs(in_x: &str, out_x: &str) -> String {
    format!(
        r#"digraph {{
  ext [style=invis];
  a [pos="-1,0!"]; b [pos="-1,1!"];
  ext -> a [is_cut=1, pos="{in_x},-1!"];
  b -> ext [is_cut=1, pos="{out_x},-1!"];
  a -> b [style=coil, pos="-1,0.5!"];
}}"#
    )
}

/// The seam keeps its clearance from an internal edge along the outermost
/// vertex whether the seam tip ends on that vertex or just beyond it, and the
/// drawing does not jump between the two.
#[test]
fn seam_tips_just_beyond_a_vertex_keep_the_edges_clear() {
    let fits = ["-1", "-1.000001"].map(|leg_x| {
        let mut playground = open(&pinned_legs(leg_x, "2"), "layered", json!({})).unwrap();
        settle(&mut playground);
        let annulus = playground.annulus().unwrap().clone();
        let fitted = overlays::resolve_annulus(&playground.strip, &annulus).unwrap();
        let [left, _] = fitted.seam_xs();
        let coil = (playground.strip.carriers.iter().enumerate())
            .filter(|&(edge, _)| is_internal(&playground, edge))
            .flat_map(|(_, carrier)| carrier.iter().map(|point| point[0]))
            .reduce(f64::min)
            .unwrap();
        assert!(
            coil - left >= SEAM_CLEARANCE - 1e-9,
            "{leg_x}: the coil at {coil} is within {} of the seam at {left}",
            coil - left
        );
        assert_clear_annulus(&mut playground, leg_x);
        let (laid, _) = overlays::transform_laid_to_annulus(&playground.strip, &annulus).unwrap();
        (fitted.seam_xs(), laid.carriers)
    });
    let [(seam_on, carriers_on), (seam_beyond, carriers_beyond)] = fits;
    assert!(
        distance(seam_on, seam_beyond) < 1e-5,
        "{seam_on:?} -> {seam_beyond:?}"
    );
    for (on, beyond) in carriers_on.iter().zip(&carriers_beyond) {
        for (&p, &q) in on.iter().zip(beyond) {
            assert!(distance(p, q) < 1e-4, "{p:?} -> {q:?}");
        }
    }
}

/// Seam tips that coincide fit the same strip as tips that nearly do: the
/// strip falls back to a unit half-width only when nothing separates its ends.
#[test]
fn coinciding_seam_tips_fit_continuously() {
    let fits = ["0", "0.000002"].map(|out_x| {
        let mut playground = open(&pinned_legs("0", out_x), "layered", json!({})).unwrap();
        settle(&mut playground);
        let annulus = playground.annulus().unwrap().clone();
        let fitted = overlays::resolve_annulus(&playground.strip, &annulus).unwrap();
        assert_clear_annulus(&mut playground, out_x);
        let (laid, _) = overlays::transform_laid_to_annulus(&playground.strip, &annulus).unwrap();
        (fitted.seam_xs(), laid.carriers)
    });
    let [(seam_on, carriers_on), (seam_beside, carriers_beside)] = fits;
    assert!(
        distance(seam_on, seam_beside) < 1e-5,
        "{seam_on:?} -> {seam_beside:?}"
    );
    for (on, beside) in carriers_on.iter().zip(&carriers_beside) {
        for (&p, &q) in on.iter().zip(beside) {
            assert!(distance(p, q) < 1e-4, "{p:?} -> {q:?}");
        }
    }
}
