//! The Feynman graphs of the portal hero, drawn by this kernel into
//! `docs/assets/hero-graphs.json`. The homepage draws that geometry at once and
//! continues it live in the browser kernel, so both have to come from here:
//! Kurvst's coils, waves and flow arrows, every propagator also split open by
//! the bare cut gap, and every canonical cut with its curve and flag.
//!
//! Regenerate the asset after changing a graph, the styles or the kernel with
//! `UPDATE_HERO_GRAPHS=1 just backend=cargo test linnest --features svg -E 'test(hero_graphs)'`;
//! the Cargo backend passes the variable through to the test.
use std::env;
use std::fs;

use kurbo::{BezPath, ParamCurveNearest, Point};
use serde::Serialize;
use serde_json::{json, Map, Value};

use super::live::{EdgePath, Shape};
use super::{Frame, Playground, SolverKind};
use crate::svg::overlays::CutOverlay;

/// One graph of the pile.
struct HeroGraph {
    key: &'static str,
    /// The process, as the page's readout names it.
    name: &'static str,
    /// Loop order.
    order: &'static str,
    solver: SolverKind,
    dot: &'static str,
    /// The vertices on the incoming side of each canonical cut, in the order a
    /// click cycles through them.
    cuts: &'static [&'static [&'static str]],
}

/// Incoming legs come from `ext`, outgoing ones go to it, and `dir=back` turns
/// the fermion arrow of an antiparticle leg without changing its side.
const GRAPHS: [HeroGraph; 15] = [
    HeroGraph {
        key: "doubleTri",
        name: "γ* → q q̄ (+g)",
        order: "2L",
        solver: SolverKind::Impred,
        dot: "digraph doubleTri { node [shape=point]; ext [style=invis];
  ext -> a [particle=photon, label=\"γ*\"]; d -> ext [particle=photon, label=\"γ*\"];
  a -> b [particle=fermion]; b -> d [particle=fermion]; d -> c [particle=fermion];
  c -> a [particle=fermion]; b -> c [particle=gluon]; }",
        cuts: &[&["a", "c"], &["a"], &["a", "b", "c"]],
    },
    HeroGraph {
        key: "gghhh",
        name: "gg → HHH",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph gghhh { node [shape=point]; ext [style=invis];
  ext -> a [particle=gluon, label=g]; ext -> b [particle=gluon, label=g];
  a -> b -> c -> d -> e -> a [particle=fermion];
  c -> ext [particle=higgs, label=H]; d -> ext [particle=higgs, label=H];
  e -> ext [particle=higgs, label=H]; }",
        cuts: &[&["a", "b"], &["a", "b", "c"]],
    },
    HeroGraph {
        key: "tripleBox",
        name: "γγ → γγ",
        order: "3L",
        solver: SolverKind::Impred,
        dot: "digraph tripleBox { node [shape=point]; ext [style=invis];
  ext -> a [particle=photon, label=\"γ\"]; ext -> b [particle=photon, label=\"γ\"];
  g -> ext [particle=photon, label=\"γ\"]; h -> ext [particle=photon, label=\"γ\"];
  a -> c -> e -> g -> h -> f -> d -> b -> a [particle=fermion];
  c -> d [particle=gluon]; e -> f [particle=gluon]; }",
        cuts: &[&["a", "b", "d", "f"], &["a", "b", "c", "d"]],
    },
    HeroGraph {
        key: "pentabox",
        name: "q q̄ → γγγ",
        order: "2L",
        solver: SolverKind::Impred,
        dot: "digraph pentabox { node [shape=point]; ext [style=invis];
  ext -> a [particle=fermion, label=q]; ext -> b [particle=fermion, dir=back, label=\"q̄\"];
  a -> c -> e -> f -> g -> d -> b [particle=fermion];
  a -> b [particle=gluon]; c -> d [particle=gluon];
  e -> ext [particle=photon, label=\"γ\"]; f -> ext [particle=photon, label=\"γ\"];
  g -> ext [particle=photon, label=\"γ\"]; }",
        cuts: &[&["a", "b", "d"], &["a", "b", "c", "d"]],
    },
    HeroGraph {
        key: "doubleBox",
        name: "gg → gg",
        order: "2L",
        solver: SolverKind::Impred,
        dot: "digraph doubleBox { node [shape=point]; edge [particle=gluon]; ext [style=invis];
  ext -> a [label=g]; ext -> b [label=g]; e -> ext [label=g]; f -> ext [label=g];
  a -> c -> e -> f -> d -> b -> a; c -> d; }",
        cuts: &[&["a", "b", "d"], &["a", "b"]],
    },
    HeroGraph {
        key: "hgg",
        name: "H → γγ",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph hgg { node [shape=point]; ext [style=invis];
  ext -> a [particle=higgs, label=H];
  a -> b -> c -> a [particle=fermion];
  b -> ext [particle=photon, label=\"γ\"]; c -> ext [particle=photon, label=\"γ\"]; }",
        cuts: &[&["a"], &["a", "c"]],
    },
    HeroGraph {
        key: "epem",
        name: "e⁺e⁻ → b b̄",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph epem { node [shape=point]; ext [style=invis];
  ext -> a [particle=fermion, label=\"e⁻\"]; ext -> a [particle=fermion, dir=back, label=\"e⁺\"];
  a -> b [particle=photon]; b -> c [particle=fermion]; d -> b [particle=fermion];
  c -> d [particle=gluon];
  c -> ext [particle=fermion, label=b]; d -> ext [particle=fermion, dir=back, label=\"b̄\"]; }",
        cuts: &[&["a", "b"]],
    },
    HeroGraph {
        key: "sunrise",
        name: "2L sunrise",
        order: "2L",
        solver: SolverKind::Impred,
        dot: "digraph sunrise { node [shape=point]; ext [style=invis];
  ext -> a [particle=higgs, label=p]; b -> ext [particle=higgs, label=p];
  a -> b [particle=fermion]; a -> b [particle=gluon]; b -> a [particle=fermion]; }",
        cuts: &[&["a"]],
    },
    HeroGraph {
        key: "bubble",
        name: "g → q q̄ → g",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph bubble { node [shape=point]; ext [style=invis];
  ext -> a [particle=gluon, label=g]; b -> ext [particle=gluon, label=g];
  a -> b [particle=fermion]; b -> a [particle=fermion]; }",
        cuts: &[&["a"]],
    },
    HeroGraph {
        key: "crossedBox",
        name: "2L non-planar",
        order: "2L",
        solver: SolverKind::Force,
        // The two-loop crossed box of gg → t t̄: the top line runs through all
        // six vertices, and a gluon and a Higgs cross its right-hand box.
        dot: "digraph crossedBox { node [shape=point]; ext [style=invis];
  ext -> a [particle=gluon, label=g]; ext -> b [particle=gluon, label=g];
  e -> ext [particle=fermion, label=t]; f -> ext [particle=fermion, dir=back, label=\"t̄\"];
  f -> c -> a -> b -> d -> e [particle=fermion];
  c -> e [particle=gluon]; d -> f [particle=higgs]; }",
        cuts: &[&["a", "b", "c", "d"], &["a", "b"]],
    },
    HeroGraph {
        key: "kite",
        name: "2L kite",
        order: "2L",
        solver: SolverKind::Impred,
        dot: "digraph kite { node [shape=point]; ext [style=invis];
  ext -> a [particle=photon, label=\"γ\"]; d -> ext [particle=photon, label=\"γ\"];
  a -> b -> d -> c -> a [particle=fermion]; b -> c [particle=photon]; }",
        cuts: &[&["a", "c"], &["a"]],
    },
    HeroGraph {
        key: "box1L",
        name: "γγ → γγ",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph box1L { node [shape=point]; ext [style=invis];
  ext -> a [particle=photon, label=\"γ\"]; ext -> b [particle=photon, label=\"γ\"];
  c -> ext [particle=photon, label=\"γ\"]; d -> ext [particle=photon, label=\"γ\"];
  a -> c -> d -> b -> a [particle=fermion]; }",
        cuts: &[&["a", "b"], &["a", "b", "c"]],
    },
    HeroGraph {
        key: "ggH",
        name: "gg → H",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph ggH { node [shape=point]; ext [style=invis];
  ext -> a [particle=gluon, label=g]; ext -> b [particle=gluon, label=g];
  a -> b -> c -> a [particle=fermion]; c -> ext [particle=higgs, label=H]; }",
        cuts: &[&["a", "b"]],
    },
    HeroGraph {
        key: "ttBox",
        name: "q q̄ → t t̄",
        order: "1L",
        solver: SolverKind::Impred,
        dot: "digraph ttBox { node [shape=point]; ext [style=invis];
  ext -> a [particle=fermion, label=q]; ext -> b [particle=fermion, dir=back, label=\"q̄\"];
  a -> b [particle=fermion]; d -> c [particle=fermion];
  a -> c [particle=gluon]; b -> d [particle=gluon];
  c -> ext [particle=fermion, label=t]; d -> ext [particle=fermion, dir=back, label=\"t̄\"]; }",
        cuts: &[&["a", "b"]],
    },
    HeroGraph {
        key: "doubleBubble",
        name: "2L double bubble",
        order: "2L",
        solver: SolverKind::Impred,
        dot: "digraph doubleBubble { node [shape=point]; ext [style=invis];
  ext -> a [particle=gluon, label=g]; c -> ext [particle=gluon, label=g];
  a -> b [particle=fermion]; b -> a [particle=fermion];
  b -> c [particle=fermion]; c -> b [particle=fermion]; }",
        cuts: &[&["a"], &["a", "b"]],
    },
];

/// The cuts the page opens with, by graph and canonical cut. The asset holds
/// each also relaxed apart, as the browser kernel relaxes a cut, so the first
/// frame shows what a click would.
const OPENING_CUTS: [(&str, usize); 1] = [("doubleTri", 0)];

/// How the page relaxes a cut diagram, as `RELAX` in `site.js`: longer springs
/// on its cut propagators, for at most `RELAX_FRAMES` frames of
/// `RELAX_ITERATIONS` solver steps.
const CUT_SPRING: &str = "1.55";
const RELAX_ITERATIONS: usize = 5;
const RELAX_FRAMES: usize = 40;

/// Half extents of the page's local frame that a graph fills: as wide as
/// `HALF_WIDTH`, unless that would make it taller than `HALF_HEIGHT`.
const HALF_WIDTH: f64 = 1.2;
const HALF_HEIGHT: f64 = 0.92;
/// Decimals of the layout-unit positions in the asset, a few thousandths of a
/// pixel on the page.
const DECIMALS: i32 = 3;
/// Decimals of its path data: a hundredth of a layout unit is about a fifth of
/// a pixel on the page.
const PATH_DECIMALS: i32 = 2;

/// One graph as the page reads it. Coordinates are layout units with `y` up,
/// as the browser kernel's frames give them.
#[derive(Serialize)]
struct Entry {
    key: &'static str,
    name: &'static str,
    order: &'static str,
    solver: SolverKind,
    dot: &'static str,
    /// `[cx, cy, scale]`: the page draws a point at `((x - cx) scale, (cy - y) scale)`.
    frame: [f64; 3],
    nodes: Vec<[f64; 2]>,
    edges: Vec<Edge>,
    /// The canonical cuts, in the order a click cycles through them.
    cuts: Vec<Cut>,
}

#[derive(Serialize)]
struct Edge {
    /// Vertex the edge leaves; legs coming in have none.
    #[serde(skip_serializing_if = "Option::is_none")]
    source: Option<usize>,
    /// Vertex the edge enters; legs going out have none.
    #[serde(skip_serializing_if = "Option::is_none")]
    sink: Option<usize>,
    particle: String,
    /// The fermion arrow follows the DOT orientation (1), points against it under
    /// `dir=back` (-1), or is absent (0).
    flow: i8,
    #[serde(skip_serializing_if = "Option::is_none")]
    label: Option<String>,
    /// The edge handle a continued layout starts from.
    anchor: [f64; 2],
    #[serde(flatten)]
    stroke: Stroke,
    /// The two halves that a cut through an internal edge leaves, the bare cut
    /// gap apart, each with its share of the pattern.
    #[serde(skip_serializing_if = "Option::is_none")]
    split: Option<[Path; 2]>,
    /// The flow arrow of the split edge, clear of the gap.
    #[serde(rename = "splitHead", skip_serializing_if = "Option::is_none")]
    split_head: Option<Path>,
}

/// How the kernel draws an edge.
#[derive(Serialize)]
struct Stroke {
    /// The undecorated, unbroken centre line, trimmed at the vertices, where a
    /// blade crosses the edge.
    path: Path,
    /// Kurvst's stroke where it is not the centre line: a gluon's coils, a
    /// photon's waves, or the halves of a cut edge.
    #[serde(skip_serializing_if = "Option::is_none")]
    d: Option<Path>,
    /// The flow arrow.
    #[serde(skip_serializing_if = "Option::is_none")]
    head: Option<Path>,
}

#[derive(Serialize)]
struct Cut {
    /// Edge indices of the propagators the cut puts on shell.
    edges: Vec<usize>,
    #[serde(flatten)]
    marks: Marks,
    /// The diagram relaxed apart along the cut, for the cuts the page opens with.
    #[serde(skip_serializing_if = "Option::is_none")]
    relaxed: Option<Relaxed>,
}

/// Linnest's marks of a cut: the dashed curve through its gaps and, if the cut
/// separates the incoming from the outgoing legs, the flag at its end, flying
/// toward the final state.
#[derive(Serialize)]
struct Marks {
    curve: Path,
    #[serde(skip_serializing_if = "Option::is_none")]
    flag: Option<Path>,
}

/// A cut diagram where the browser kernel's relaxation brings it.
#[derive(Serialize)]
struct Relaxed {
    nodes: Vec<[f64; 2]>,
    /// The edge handles a continued layout starts from.
    anchors: Vec<[f64; 2]>,
    /// Every edge, the cut ones split.
    edges: Vec<Stroke>,
    #[serde(flatten)]
    marks: Marks,
}

fn round_to(value: f64, decimals: i32) -> f64 {
    let scale = 10_f64.powi(decimals);
    let rounded = (value * scale).round() / scale;
    // Avoid writing `-0`.
    if rounded == 0.0 {
        0.0
    } else {
        rounded
    }
}

fn round(value: f64) -> f64 {
    round_to(value, DECIMALS)
}

/// The commands of path data with only absolute commands, as frames write it.
fn commands(path: &str) -> impl Iterator<Item = (char, Vec<f64>)> + '_ {
    let starts: Vec<_> = (path.char_indices())
        .filter(|(_, character)| character.is_ascii_alphabetic())
        .map(|(index, _)| index)
        .chain([path.len()])
        .collect();
    (0..starts.len() - 1).map(move |rank| {
        let command = &path[starts[rank]..starts[rank + 1]];
        let numbers = (command[1..].split(' '))
            .filter(|number| !number.is_empty())
            .map(|number| number.parse().expect("frames write plain decimals"))
            .collect();
        (char::from(command.as_bytes()[0]), numbers)
    })
}

/// A number of hundredths, as short as path data allows: `-.05`, `1.5`, `0`.
fn short(hundredths: i64) -> String {
    let sign = if hundredths < 0 { "-" } else { "" };
    let (whole, fraction) = (
        hundredths.unsigned_abs() / 100,
        hundredths.unsigned_abs() % 100,
    );
    let fraction = match fraction {
        0 => String::new(),
        tenths if tenths % 10 == 0 => format!(".{}", tenths / 10),
        fraction => format!(".{fraction:02}"),
    };
    let whole = if whole == 0 && !fraction.is_empty() {
        String::new()
    } else {
        whole.to_string()
    };
    format!("{sign}{whole}{fraction}")
}

/// Path data in layout units with `y` up, rounded to [`PATH_DECIMALS`] and with
/// absolute commands, as frames write it. The asset stores it shorter, with
/// every segment relative to where the previous one ends.
#[derive(Clone, Debug, PartialEq)]
struct Path(String);

impl Path {
    /// Frame path data rounded, without the moves to where the previous
    /// segment already ends once rounded.
    fn new(path: &str) -> Self {
        let mut out = String::with_capacity(path.len());
        let mut current = None;
        for (letter, numbers) in commands(path) {
            let numbers: Vec<_> = (numbers.into_iter())
                .map(|value| round_to(value, PATH_DECIMALS))
                .collect();
            let end = (numbers.len().checked_sub(2)).map(|at| [numbers[at], numbers[at + 1]]);
            if letter == 'M' && end.is_some() && end == current {
                continue;
            }
            current = if letter == 'Z' { None } else { end };
            out.push(letter);
            let numbers: Vec<_> = numbers.iter().map(f64::to_string).collect();
            out.push_str(&numbers.join(" "));
        }
        Self(out)
    }

    /// Each subpath, which only a move starts.
    fn subpaths(&self) -> Vec<Self> {
        (self.0.split('M'))
            .filter(|subpath| !subpath.is_empty())
            .map(|subpath| Self(format!("M{subpath}")))
            .collect()
    }

    fn points(&self) -> Vec<[f64; 2]> {
        path_points(&self.0)
    }

    /// The same path with every segment but a move relative to the point it
    /// starts from, and numbers without leading zeros: `M1.45 -.2c.01-.03 …`.
    /// Relative to rounded points, the segments add up exactly.
    fn relative(&self) -> String {
        let scale = 10_f64.powi(PATH_DECIMALS);
        let mut out = String::with_capacity(self.0.len());
        let (mut current, mut start) = ([0_i64; 2], [0_i64; 2]);
        for (letter, numbers) in commands(&self.0) {
            let absolute = letter == 'M';
            out.push(if absolute {
                letter
            } else {
                letter.to_ascii_lowercase()
            });
            let mut end = current;
            for (index, pair) in numbers.chunks(2).enumerate() {
                end = [0, 1].map(|axis| (pair[axis] * scale).round() as i64);
                for axis in 0..2 {
                    let number = short(end[axis] - if absolute { 0 } else { current[axis] });
                    if index + axis > 0 && !number.starts_with('-') {
                        out.push(' ');
                    }
                    out.push_str(&number);
                }
            }
            (current, start) = match letter {
                'M' => (end, end),
                'Z' => (start, start),
                _ => (end, start),
            };
        }
        out
    }
}

impl Serialize for Path {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.relative())
    }
}

/// The coordinate pairs of path data that has only absolute commands.
pub(super) fn path_points(path: &str) -> Vec<[f64; 2]> {
    let numbers: Vec<f64> = path
        .split(|character: char| character.is_ascii_alphabetic() || character == ' ')
        .filter(|number| !number.is_empty())
        .map(|number| number.parse().expect("frames write plain decimals"))
        .collect();
    numbers.chunks(2).map(|pair| [pair[0], pair[1]]).collect()
}

fn stroke(path: &EdgePath) -> Stroke {
    let d = Path::new(&path.d);
    let centre = path.hit.as_deref().map_or_else(|| d.clone(), Path::new);
    Stroke {
        d: (d != centre).then_some(d),
        path: centre,
        head: path.head.as_deref().map(Path::new),
    }
}

/// The marks of the one cut a frame draws.
fn marks(over: &[Shape]) -> Marks {
    let (curves, flags): (Vec<_>, Vec<_>) = over.iter().partition(|shape| shape.fill == "none");
    let [curve] = curves.as_slice() else {
        panic!("a cut draws one curve, not {}", curves.len())
    };
    assert!(flags.len() <= 1, "a cut flies one flag at most");
    Marks {
        curve: Path::new(&curve.d),
        flag: flags.first().map(|flag| Path::new(&flag.d)),
    }
}

/// Lay out a graph to the end of its schedule and continue it from there, as
/// the page does: from the asset's rounded positions. The asset holds the first
/// frame of that continuation, so a live layout picks up exactly the drawing on
/// screen.
fn drawing(graph: &HeroGraph) -> (Playground, Frame) {
    let mut settled = open(&json!({ "dot": graph.dot, "solver": graph.solver }));
    settled.run_to_end().unwrap();
    let frame = settled.frame().unwrap();
    let [nodes, anchors] = [&frame.nodes, &frame.edges].map(|points| {
        points
            .iter()
            .map(|point| point.map(round))
            .collect::<Vec<_>>()
    });
    let mut continued = open(&cut_request(graph, &nodes, &anchors, &[]));
    let frame = continued.frame().unwrap();
    (continued, frame)
}

/// The request with which the page relaxes a graph from `nodes` and `anchors`,
/// cut along the `cut` edges.
fn cut_request(
    graph: &HeroGraph,
    nodes: &[[f64; 2]],
    anchors: &[[f64; 2]],
    cut: &[usize],
) -> Value {
    let edges: Map<String, Value> = (cut.iter())
        .map(|edge| {
            let attributes = json!({ "cut": "R", "spring-length": CUT_SPRING });
            (edge.to_string(), attributes)
        })
        .collect();
    json!({
        "dot": graph.dot,
        "solver": graph.solver,
        "start": { "nodes": nodes, "edges": anchors },
        "edge_attributes": edges,
    })
}

fn open(request: &Value) -> Playground {
    Playground::from_json(request.to_string().as_bytes()).unwrap()
}

/// Relax a cut diagram as the page does and draw it where it comes to rest.
fn relax(playground: &mut Playground) -> Relaxed {
    let mut frame = playground.frame().unwrap();
    for _ in 0..RELAX_FRAMES {
        frame = playground.step(RELAX_ITERATIONS).unwrap();
        if frame.done {
            break;
        }
    }
    Relaxed {
        nodes: frame.nodes.iter().map(|point| point.map(round)).collect(),
        anchors: frame.edges.iter().map(|point| point.map(round)).collect(),
        edges: frame.paths.iter().map(stroke).collect(),
        marks: marks(&frame.over),
    }
}

fn entry(graph: &HeroGraph) -> Entry {
    let (mut playground, whole) = drawing(graph);
    // Every internal edge split at once: a cut gap depends only on its edge.
    let internal = |edge: &crate::TypstDotEdge| edge.source.is_some() && edge.sink.is_some();
    let split_all = (playground.strip.edges.iter())
        .filter(|edge| internal(edge))
        .map(|edge| edge.edge)
        .collect();
    playground.scene.overlays.cuts = vec![CutOverlay {
        flag: false,
        show_puncture: false,
        ..CutOverlay::new(split_all)
    }];
    let split = playground.frame().unwrap();

    let nodes: Vec<_> = whole.nodes.iter().map(|point| point.map(round)).collect();
    let edges: Vec<_> = (playground.strip.edges.iter().zip(&playground.edges))
        .zip(whole.paths.iter().zip(&split.paths))
        .map(|((record, style), (whole_path, split_path))| {
            let internal = internal(record);
            Edge {
                source: record.source.as_ref().map(|end| end.node),
                sink: record.sink.as_ref().map(|end| end.node),
                particle: record.statements["particle"].clone(),
                flow: style
                    .drawing
                    .flow
                    .map_or(0, |forward| if forward { 1 } else { -1 }),
                label: record
                    .statements
                    .get("label")
                    .map(|label| label.trim_matches('"').to_owned()),
                anchor: whole.edges[record.edge].map(round),
                stroke: stroke(whole_path),
                split: internal.then(|| {
                    (Path::new(&split_path.d).subpaths().try_into())
                        .expect("a cut splits an edge in two")
                }),
                split_head: split_path
                    .head
                    .as_deref()
                    .filter(|_| internal)
                    .map(Path::new),
            }
        })
        .collect();
    let anchors: Vec<_> = edges.iter().map(|edge| edge.anchor).collect();

    let points = nodes
        .iter()
        .copied()
        .chain(edges.iter().flat_map(|edge| edge.stroke.path.points()));
    let (low, high) = points.fold(
        ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
        |(low, high), [x, y]| {
            (
                [low[0].min(x), low[1].min(y)],
                [high[0].max(x), high[1].max(y)],
            )
        },
    );
    let half = [(high[0] - low[0]) / 2.0, (high[1] - low[1]) / 2.0];
    let scale = (HALF_WIDTH / half[0]).min(HALF_HEIGHT / half[1]);
    let center = [(low[0] + high[0]) / 2.0, (low[1] + high[1]) / 2.0];

    let vertex = |name: &str| {
        (playground.strip.nodes.iter())
            .position(|node| node.name.as_deref() == Some(name))
            .unwrap_or_else(|| panic!("{} has no vertex {name}", graph.key))
    };
    let cuts = (graph.cuts.iter().enumerate())
        .map(|(index, incoming)| {
            let incoming: Vec<_> = incoming.iter().map(|name| vertex(name)).collect();
            let crossed: Vec<_> = (edges.iter().enumerate())
                .filter(|(_, edge)| match (edge.source, edge.sink) {
                    (Some(source), Some(sink)) => {
                        incoming.contains(&source) != incoming.contains(&sink)
                    }
                    _ => false,
                })
                .map(|(index, _)| index)
                .collect();
            assert!(
                !crossed.is_empty(),
                "a cut of {} crosses no edge",
                graph.key
            );
            let mut cut = open(&cut_request(graph, &nodes, &anchors, &crossed));
            let marks = marks(&cut.frame().unwrap().over);
            let relaxed = OPENING_CUTS
                .contains(&(graph.key, index))
                .then(|| relax(&mut cut));
            Cut {
                edges: crossed,
                marks,
                relaxed,
            }
        })
        .collect();

    Entry {
        key: graph.key,
        name: graph.name,
        order: graph.order,
        solver: graph.solver,
        dot: graph.dot,
        frame: [
            round(center[0]),
            round(center[1]),
            (scale * 1e5).round() / 1e5,
        ],
        nodes,
        edges,
        cuts,
    }
}

/// The asset: every graph of the pile, as compact JSON.
fn bundle() -> String {
    let graphs: Vec<_> = GRAPHS.iter().map(entry).collect();
    let mut text = serde_json::to_string(&json!({ "graphs": graphs })).unwrap();
    text.push('\n');
    text
}

/// The vertices that the incoming legs still reach without the `cut` edges.
fn initial_state(entry: &Entry, cut: &[usize]) -> Vec<bool> {
    let mut neighbors = vec![Vec::new(); entry.nodes.len()];
    let mut incoming = Vec::new();
    for (index, edge) in entry.edges.iter().enumerate() {
        match (edge.source, edge.sink) {
            (Some(source), Some(sink)) if !cut.contains(&index) => {
                neighbors[source].push(sink);
                neighbors[sink].push(source);
            }
            (None, Some(sink)) => incoming.push(sink),
            _ => {}
        }
    }
    let mut reached = vec![false; entry.nodes.len()];
    while let Some(node) = incoming.pop() {
        if !reached[node] {
            reached[node] = true;
            incoming.extend(&neighbors[node]);
        }
    }
    reached
}

/// Whether removing the `cut` edges leaves no path from a vertex with an
/// incoming leg to one with an outgoing leg, the rule the page's flag follows.
fn separates_states(entry: &Entry, cut: &[usize]) -> bool {
    let reached = initial_state(entry, cut);
    !(entry.edges.iter())
        .any(|edge| edge.sink.is_none() && edge.source.is_some_and(|node| reached[node]))
}

/// The middle of the gap between the two halves of a split edge path.
fn gap_middle(split: &str) -> [f64; 2] {
    let halves: [Path; 2] = (Path::new(split).subpaths().try_into())
        .unwrap_or_else(|_| panic!("a cut splits an edge in two: {split}"));
    let ends = halves.each_ref().map(|half| {
        let points = half.points();
        [points[0], points[points.len() - 1]]
    });
    let (a, b) = (ends[0].iter())
        .flat_map(|&a| ends[1].map(|b| (a, b)))
        .min_by(|(a, b), (c, d)| {
            let length = |[x0, y0]: [f64; 2], [x1, y1]: [f64; 2]| (x0 - x1).hypot(y0 - y1);
            length(*a, *b).total_cmp(&length(*c, *d))
        })
        .expect("halves have ends");
    [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0]
}

/// How far the cut curve of `frame` passes from the middle of the gap it opens
/// in each of its `cut` edges, by edge.
fn gap_misses(frame: &Frame, cut: &[usize]) -> Vec<(usize, f64)> {
    let curves: Vec<_> = (frame.over.iter())
        .filter(|shape| shape.fill == "none")
        .collect();
    let [curve] = curves.as_slice() else {
        panic!("a cut draws one curve, not {}", curves.len())
    };
    let curve = BezPath::from_svg(&curve.d).expect("frames write SVG path data");
    (cut.iter())
        .map(|&edge| {
            let [x, y] = gap_middle(&frame.paths[edge].d);
            let miss = (curve.segments())
                .map(|segment| segment.nearest(Point::new(x, y), 1e-9).distance_sq)
                .fold(f64::INFINITY, f64::min)
                .sqrt();
            (edge, miss)
        })
        .collect()
}

#[test]
fn hero_graphs_asset_matches_the_kernel() {
    const ASSET: &str = include_str!("../../../../../docs/assets/hero-graphs.json");
    let bundle = bundle();
    if env::var_os("UPDATE_HERO_GRAPHS").is_some() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../docs/assets/hero-graphs.json"
        );
        fs::write(path, &bundle).unwrap();
        return;
    }
    assert!(
        bundle == ASSET,
        "docs/assets/hero-graphs.json is stale; regenerate it with \
         `UPDATE_HERO_GRAPHS=1 just backend=cargo test linnest --features svg \
         -E 'test(hero_graphs)'`"
    );
    assert!(
        !ASSET.contains("</"),
        "the asset can sit in a script element"
    );
}

#[test]
fn hero_graphs_keep_their_legs_and_cuts() {
    for graph in &GRAPHS {
        let entry = entry(graph);
        let legs = |incoming: bool| {
            (entry.edges.iter())
                .filter(|edge| edge.source.is_none() == incoming && edge.sink.is_none() != incoming)
                .count()
        };
        assert!(
            legs(true) > 0 && legs(false) > 0,
            "{} has legs on both sides",
            graph.key
        );
        assert!(
            entry
                .edges
                .iter()
                .all(|edge| edge.source.is_some() || edge.sink.is_some()),
            "{}",
            graph.key
        );
        assert_eq!(entry.cuts.len(), graph.cuts.len(), "{}", graph.key);
    }
    // The pile opens on the real-emission cut of γ* → q q̄ g: quark, gluon and
    // antiquark, between the photons.
    let double_triangle = entry(&GRAPHS[0]);
    let cut = &double_triangle.cuts[0];
    assert_eq!(cut.edges.len(), 3);
    let mut particles: Vec<_> = (cut.edges.iter())
        .map(|&edge| double_triangle.edges[edge].particle.as_str())
        .collect();
    particles.sort_unstable();
    assert_eq!(particles, ["fermion", "fermion", "gluon"]);
    assert!(separates_states(&double_triangle, &cut.edges));
    assert!(cut.relaxed.is_some(), "the opening cut ships relaxed");
    // A cut that leaves an outgoing photon on the incoming side has no flag.
    let hgg = entry(&GRAPHS[5]);
    assert!(separates_states(&hgg, &hgg.cuts[0].edges));
    assert!(!separates_states(&hgg, &hgg.cuts[1].edges));
}

/// Every graph has the loop order the page shows: internal edges, less
/// vertices, plus one, for a connected graph.
#[test]
fn hero_graphs_have_the_loop_order_they_show() {
    for graph in &GRAPHS {
        let entry = entry(graph);
        let internal = (entry.edges.iter())
            .filter(|edge| edge.source.is_some() && edge.sink.is_some())
            .count();
        let loops: usize = graph
            .order
            .trim_end_matches('L')
            .parse()
            .expect("orders are written as a loop count and L");
        assert_eq!(
            internal + 1,
            entry.nodes.len() + loops,
            "{}: {internal} internal edges, {} vertices",
            graph.key,
            entry.nodes.len()
        );
    }
}

/// The page relaxes a graph by continuing its asset geometry, cut open or not,
/// and the opening cut from where its relaxation stopped: the first frame is
/// that geometry, so nothing jumps before the first step.
#[test]
fn hero_graphs_continue_exactly_from_the_asset() {
    for graph in &GRAPHS {
        let entry = entry(graph);
        let anchors: Vec<_> = entry.edges.iter().map(|edge| edge.anchor).collect();
        let relaxed = (entry.cuts.iter())
            .filter_map(|cut| Some((cut.relaxed.as_ref()?, &cut.edges[..])))
            .map(|(relaxed, cut)| (&relaxed.nodes, &relaxed.anchors, cut));
        let starts = [
            (&entry.nodes, &anchors, &[][..]),
            (&entry.nodes, &anchors, &entry.cuts[0].edges[..]),
        ]
        .into_iter()
        .chain(relaxed);
        for (nodes, anchors, cut) in starts {
            let first = open(&cut_request(graph, nodes, anchors, cut))
                .frame()
                .unwrap();
            for (point, expected) in
                (first.nodes.iter().chain(&first.edges)).zip(nodes.iter().chain(anchors))
            {
                let moved = (point[0] - expected[0]).hypot(point[1] - expected[1]);
                assert!(
                    moved < 1e-9,
                    "{}: {point:?} instead of {expected:?}",
                    graph.key
                );
            }
        }
    }
}

/// The page composes a cut diagram from the asset before the kernel draws it:
/// split halves for the cut edges, whole strokes for the others, and the cut's
/// marks. That is exactly the kernel's first frame of the cut.
#[test]
fn hero_graphs_compose_their_cuts_from_split_edges() {
    for graph in &GRAPHS {
        let entry = entry(graph);
        let anchors: Vec<_> = entry.edges.iter().map(|edge| edge.anchor).collect();
        for cut in &entry.cuts {
            let frame = open(&cut_request(graph, &entry.nodes, &anchors, &cut.edges))
                .frame()
                .unwrap();
            for (index, (edge, path)) in entry.edges.iter().zip(&frame.paths).enumerate() {
                let drawn = stroke(path);
                let (d, head) = if cut.edges.contains(&index) {
                    let split = edge.split.as_ref().expect("cut edges are internal");
                    let whole = split.iter().map(|half| half.0.as_str()).collect();
                    (Path(whole), edge.split_head.clone())
                } else {
                    let d = edge.stroke.d.clone();
                    (
                        d.unwrap_or_else(|| edge.stroke.path.clone()),
                        edge.stroke.head.clone(),
                    )
                };
                assert_eq!(
                    drawn.d.unwrap_or(drawn.path),
                    d,
                    "{} edge {index}",
                    graph.key
                );
                assert_eq!(drawn.head, head, "{} edge {index}", graph.key);
            }
        }
    }
}

/// Split halves are the bare cut gap apart, widened on dashed lines.
#[test]
fn hero_graphs_split_their_edges_by_the_bare_gap() {
    use crate::overlays::{effective_cut_gap, DEFAULT_CUT_GAP};
    for graph in &GRAPHS {
        for (index, edge) in entry(graph).edges.iter().enumerate() {
            let Some(halves) = &edge.split else {
                assert!(edge.source.is_none() || edge.sink.is_none());
                continue;
            };
            let ends = halves.each_ref().map(|half| {
                let points = half.points();
                [points[0], points[points.len() - 1]]
            });
            let width = (ends[0].iter())
                .flat_map(|a| ends[1].map(|b| (a[0] - b[0]).hypot(a[1] - b[1])))
                .fold(f64::INFINITY, f64::min);
            let bare = effective_cut_gap(DEFAULT_CUT_GAP, edge.particle == "higgs", None);
            assert!(
                (width - bare).abs() < 0.03,
                "{} edge {index} opens {width} instead of {bare}",
                graph.key
            );
        }
    }
}

/// A canonical cut flies its flag exactly when it separates the incoming from
/// the outgoing legs, and then toward the final state.
#[test]
fn hero_graphs_flag_their_cuts_toward_the_final_state() {
    for graph in &GRAPHS {
        let entry = entry(graph);
        for cut in &entry.cuts {
            let relaxed = cut
                .relaxed
                .as_ref()
                .map(|relaxed| (&relaxed.nodes, &relaxed.marks));
            for (nodes, marks) in std::iter::once((&entry.nodes, &cut.marks)).chain(relaxed) {
                assert_eq!(
                    marks.flag.is_some(),
                    separates_states(&entry, &cut.edges),
                    "{} cut {:?}",
                    graph.key,
                    cut.edges
                );
                let Some(flag) = &marks.flag else { continue };
                let reached = initial_state(&entry, &cut.edges);
                let finals: Vec<_> = (nodes.iter().zip(&reached))
                    .filter(|&(_, &initial)| !initial)
                    .map(|(&node, _)| node)
                    .collect();
                let count = finals.len() as f64;
                let target = finals.iter().fold([0.0; 2], |sum, node| {
                    [sum[0] + node[0] / count, sum[1] + node[1] / count]
                });
                let [tip, base, fly]: [[f64; 2]; 3] =
                    flag.points().try_into().expect("a flag is a triangle");
                let pole = [(tip[0] + base[0]) / 2.0, (tip[1] + base[1]) / 2.0];
                let toward = (fly[0] - pole[0]) * (target[0] - pole[0])
                    + (fly[1] - pole[1]) * (target[1] - pole[1]);
                assert!(
                    toward > 0.0,
                    "{} cut {:?} flies away from the final state",
                    graph.key,
                    cut.edges
                );
            }
        }
    }
}

/// Every canonical cut passes through the middle of the gap it opens in each
/// propagator it crosses, where the page first draws it and wherever its
/// relaxation brings it.
#[test]
fn hero_graphs_cut_through_the_middle_of_their_gaps() {
    const TOLERANCE: f64 = 0.05;
    let mut cuts = 0;
    for graph in &GRAPHS {
        let entry = entry(graph);
        let anchors: Vec<_> = entry.edges.iter().map(|edge| edge.anchor).collect();
        for cut in &entry.cuts {
            cuts += 1;
            let mut playground = open(&cut_request(graph, &entry.nodes, &anchors, &cut.edges));
            let rest = playground.frame().unwrap();
            let mut relaxed = playground.frame().unwrap();
            for _ in 0..RELAX_FRAMES {
                relaxed = playground.step(RELAX_ITERATIONS).unwrap();
                if relaxed.done {
                    break;
                }
            }
            for (stage, frame) in [("at rest", &rest), ("relaxed", &relaxed)] {
                for (edge, miss) in gap_misses(frame, &cut.edges) {
                    assert!(
                        miss < TOLERANCE,
                        "{} cut {:?} {stage} passes {miss} from the gap of edge {edge}",
                        graph.key,
                        cut.edges
                    );
                }
            }
        }
    }
    assert_eq!(cuts, 26, "the pile has 26 canonical cuts");
}

/// The opening cut relaxes apart: its initial and final states drift apart.
#[test]
fn hero_graphs_open_relaxed_apart() {
    for &(key, index) in &OPENING_CUTS {
        let graph = GRAPHS
            .iter()
            .find(|graph| graph.key == key)
            .expect("an opening cut names a graph of the pile");
        let entry = entry(graph);
        let cut = &entry.cuts[index];
        let relaxed = cut.relaxed.as_ref().expect("opening cuts ship relaxed");
        let reached = initial_state(&entry, &cut.edges);
        let spread = |nodes: &[[f64; 2]]| {
            let side = |initial: bool| {
                let points: Vec<_> = (nodes.iter().zip(&reached))
                    .filter(|&(_, &on)| on == initial)
                    .map(|(&node, _)| node)
                    .collect();
                let count = points.len() as f64;
                points.iter().fold([0.0; 2], |sum, p| {
                    [sum[0] + p[0] / count, sum[1] + p[1] / count]
                })
            };
            let ([ax, ay], [bx, by]) = (side(true), side(false));
            (ax - bx).hypot(ay - by)
        };
        assert!(
            spread(&relaxed.nodes) > spread(&entry.nodes) * 1.05,
            "{key}: {} at rest, {} relaxed",
            spread(&entry.nodes),
            spread(&relaxed.nodes)
        );
    }
}

/// The pile draws a Higgs propagator, dashed on the page, inside a graph, and
/// a canonical cut of the crossed box crosses it.
#[test]
fn a_canonical_cut_crosses_an_internal_higgs() {
    let crossed = GRAPHS
        .iter()
        .find(|graph| graph.key == "crossedBox")
        .expect("the pile has the crossed box");
    let entry = entry(crossed);
    let higgs: Vec<_> = (0..entry.edges.len())
        .filter(|&edge| {
            let edge = &entry.edges[edge];
            edge.particle == "higgs" && edge.source.is_some() && edge.sink.is_some()
        })
        .collect();
    assert_eq!(higgs.len(), 1);
    assert!(entry.cuts[0].edges.contains(&higgs[0]));
    assert!(separates_states(&entry, &entry.cuts[0].edges));
    assert!(separates_states(&entry, &entry.cuts[1].edges));
}

#[test]
fn hero_graphs_flow_from_left_to_right() {
    for graph in &GRAPHS {
        let entry = entry(graph);
        let [cx, _, scale] = entry.frame;
        let mean = |incoming: bool| {
            let tips: Vec<f64> = (entry.edges.iter())
                .filter(|edge| edge.source.is_none() == incoming && edge.sink.is_none() != incoming)
                .map(|edge| {
                    // The free end is the one farther from the vertex.
                    let [x, y] = entry.nodes[edge.source.or(edge.sink).unwrap()];
                    let points = edge.stroke.path.points();
                    let ends = [points[0], points[points.len() - 1]];
                    let far = |[px, py]: [f64; 2]| (px - x).hypot(py - y);
                    let tip = if far(ends[0]) > far(ends[1]) {
                        ends[0]
                    } else {
                        ends[1]
                    };
                    (tip[0] - cx) * scale
                })
                .collect();
            tips.iter().sum::<f64>() / tips.len() as f64
        };
        assert!(
            mean(true) < mean(false),
            "{} flows from left to right",
            graph.key
        );
    }
}

/// The points of the asset's relative path data, as the page reads them.
fn absolute(relative: &str) -> Vec<[f64; 2]> {
    let mut tokens = Vec::new();
    let mut number = String::new();
    for character in relative.chars() {
        let starts = character.is_ascii_alphabetic()
            || character == ' '
            || character == '-'
            || character == '.' && number.contains('.');
        if starts && !number.is_empty() {
            tokens.push(std::mem::take(&mut number));
        }
        if character.is_ascii_alphabetic() {
            tokens.push(character.to_string());
        } else if character != ' ' {
            number.push(character);
        }
    }
    tokens.extend((!number.is_empty()).then_some(number));
    let mut points = Vec::new();
    let (mut current, mut start, mut letter) = ([0.0; 2], [0.0; 2], 'M');
    let mut numbers = Vec::new();
    for token in tokens {
        if let Some(command) = token.chars().next().filter(char::is_ascii_alphabetic) {
            letter = command;
            if letter == 'z' || letter == 'Z' {
                current = start;
            }
            continue;
        }
        numbers.push(token.parse::<f64>().unwrap());
        let arity = match letter.to_ascii_uppercase() {
            'C' => 6,
            'Q' => 4,
            _ => 2,
        };
        if numbers.len() < arity {
            continue;
        }
        let origin = if letter.is_ascii_lowercase() {
            current
        } else {
            [0.0; 2]
        };
        let segment: Vec<_> = (numbers.chunks(2))
            .map(|pair| [origin[0] + pair[0], origin[1] + pair[1]])
            .collect();
        current = segment[segment.len() - 1];
        if letter == 'M' {
            start = current;
        }
        points.extend(segment);
        numbers.clear();
    }
    points
}

/// The asset's relative path data adds up exactly to the rounded absolute
/// points, every control point relative to where its segment starts.
#[test]
fn hero_paths_are_stored_relative_to_their_segments() {
    let path = Path::new(
        "M1.004 -2L1.5 -2.25C1.6 -2.3 1.7 -2.3 1.8 -2.2M1.8 -2.2L3 0M0 0L-0.05 0.05L0 0.1Z",
    );
    assert_eq!(
        path.0,
        "M1 -2L1.5 -2.25C1.6 -2.3 1.7 -2.3 1.8 -2.2L3 0M0 0L-0.05 0.05L0 0.1Z"
    );
    assert_eq!(
        path.relative(),
        "M1-2l.5-.25c.1-.05 .2-.05 .3 .05l1.2 2.2M0 0l-.05 .05l.05 .05z"
    );
    for graph in GRAPHS.iter().take(3) {
        let entry = entry(graph);
        let paths = (entry.edges.iter()).flat_map(|edge| {
            let stroke = [&edge.stroke.path].into_iter().chain(&edge.stroke.d);
            stroke.chain(edge.split.iter().flatten())
        });
        for path in paths {
            let decoded = absolute(&path.relative());
            let expected = path.points();
            assert_eq!(decoded.len(), expected.len(), "{}", path.0);
            for (a, b) in decoded.iter().zip(&expected) {
                let off = (a[0] - b[0]).hypot(a[1] - b[1]);
                assert!(off < 1e-9, "{a:?} instead of {b:?} in {}", path.0);
            }
        }
    }
}
