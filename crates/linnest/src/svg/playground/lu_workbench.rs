//! The double-triangle supergraph of the About page's Local Unitarity
//! workbench, drawn by this kernel into `docs/assets/lu-workbench-graph.json`.
//! `docs/portal/components.typ` inlines the asset, so `lu-showcase.js` draws
//! the diagram without a fetch: every propagator whole and split open by the
//! bare cut gap, and every Cutkosky cut with its dashed curve and oriented flag.
//!
//! Regenerate the asset after changing the graph, the styles or the kernel with
//! `UPDATE_LU_WORKBENCH_GRAPH=1 just backend=cargo test linnest --features svg -E 'test(lu_workbench)'`;
//! the Cargo backend passes the variable through to the test.
use std::array;
use std::env;
use std::fs;

use serde::Serialize;
use serde_json::json;

use super::hero::path_points;
use super::{Frame, Playground};
use crate::overlays::DEFAULT_CUT_GAP;
use crate::svg::overlays::CutOverlay;
use crate::{TypstDotEdge, TypstDotEndpoint};

/// The supergraph as GammaLoop's test suite has it; only drawing attributes
/// are added here.
const DOT: &str = include_str!("../../../../../tests/resources/graphs/double_triangle.dot");

/// Half axes, in layout units, of the ellipse through the four vertices: the
/// quark loop is 80 px wide and 49 px high on each side of its centre.
const AXES: [f64; 2] = [80.0 / PX_PER_UNIT, 49.0 / PX_PER_UNIT];
/// How far each photon leg reaches from the centre, in layout units.
const LEG: f64 = 160.0 / PX_PER_UNIT;
/// How far each quark arc bows out of its chord, as a fraction of the chord.
const BOW: f64 = 0.18;
/// Page pixels per layout unit. Linnest draws 9 pt labels on a 13.5 pt unit;
/// the page sets its labels at 16 px, so one unit is 13.5 · 16 / 9 = 24 px and
/// labels, strokes, patterns and the cut gap keep Linnest's proportions.
const PX_PER_UNIT: f64 = 24.0;
/// Clearance around everything drawn, in pixels, for the widest active stroke.
const MARGIN: f64 = 4.0;
/// Distance from a flag's tip to the centre of its cut's tag, in layout units.
const TAG_GAP: f64 = 0.55;
/// Half extent of a cut tag's box, in layout units, for the drawing's bounds.
const TAG_HALF: f64 = 0.3;

/// The Cutkosky cuts in the order of the page's ledger, by the momentum index
/// `n` of each propagator `qn` they put on shell: Virtual L, Real 3, Real 3′
/// and Virtual R.
const CUTS: [&[usize]; 4] = [&[1, 4], &[1, 5, 3], &[2, 5, 4], &[2, 3]];

/// The diagram as the page reads it. Coordinates are page pixels with `y`
/// down, in the drawing's `viewBox`.
#[derive(Clone, Debug, PartialEq, Serialize)]
struct Graph {
    #[serde(rename = "viewBox")]
    view_box: [f64; 4],
    /// The vertices joined by the propagators.
    vertices: Vec<[f64; 2]>,
    /// The incoming and the outgoing photon.
    photons: [String; 2],
    /// `q₁` to `q₅`.
    propagators: Vec<Propagator>,
    cuts: Vec<Cut>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
struct Propagator {
    particle: String,
    /// The propagator, trimmed at its vertices.
    whole: String,
    /// Its flow arrow, centred on it.
    #[serde(skip_serializing_if = "Option::is_none")]
    head: Option<String>,
    /// The two halves a cut through its middle leaves, the bare cut gap apart.
    split: [String; 2],
    /// The flow arrow of the split propagator, centred on its first half.
    #[serde(rename = "splitHead", skip_serializing_if = "Option::is_none")]
    split_head: Option<String>,
    /// Centre of its label, clear of the cuts through its middle.
    label: [f64; 2],
}

#[derive(Clone, Debug, PartialEq, Serialize)]
struct Cut {
    /// Momentum indices of the propagators the cut puts on shell.
    edges: &'static [usize],
    /// The dashed curve through those propagators.
    curve: String,
    /// Dash and gap lengths of the curve, in pixels.
    dash: [f64; 2],
    /// The flag at the end of the curve, flying toward the final state.
    flag: String,
    /// Centre of the cut's tag, just past its flag.
    tag: [f64; 2],
}

fn round(value: f64) -> f64 {
    let rounded = (value * 100.0).round() / 100.0;
    // Avoid writing `-0`.
    if rounded == 0.0 {
        0.0
    } else {
        rounded
    }
}

/// A DOT position pinned at `point`.
fn pin([x, y]: [f64; 2]) -> String {
    format!("pos=\"{x},{y}!\"")
}

/// Where the arc of quark `n` bows out of its chord: on the chord's
/// perpendicular bisector, so that its middle, where a cut splits it, is the
/// edge position a cut curve passes through.
fn arc_anchor(n: usize) -> [f64; 2] {
    let [a, b] = AXES;
    let [sx, sy] = match n {
        1 => [-1.0, 1.0],
        2 => [1.0, 1.0],
        3 => [1.0, -1.0],
        4 => [-1.0, -1.0],
        _ => unreachable!("the quark loop has four arcs"),
    };
    // The chord from (sx a, 0) to (0, sy b) has the outward normal (sx b, sy a).
    [sx * (a / 2.0 + BOW * b), sy * (b / 2.0 + BOW * a)]
}

/// The test resource with particles, labels and fixed positions: the quark
/// loop on its ellipse, the gluon across its middle and the photon legs on
/// its axis.
fn dot() -> String {
    let [a, b] = AXES;
    let mut dot = DOT
        .replace("v1;", "v1 [style=invis];")
        .replace("v2;", "v2 [style=invis];");
    for (vertex, point) in [
        ("v3", [-a, 0.0]),
        ("v4", [0.0, b]),
        ("v5", [a, 0.0]),
        ("v6", [0.0, -b]),
    ] {
        dot = dot.replace(
            &format!("\n{vertex} ["),
            &format!("\n{vertex} [shape=point, {}, ", pin(point)),
        );
    }
    for (leg, tip) in [("p1", -LEG), ("p2", LEG)] {
        dot = dot.replace(
            &format!("name={leg}, mom={leg}"),
            &format!("particle=photon, name={leg}, {}", pin([tip, 0.0])),
        );
    }
    for n in 1..=5 {
        let (particle, anchor) = if n == 5 {
            ("gluon", [0.0, 0.0])
        } else {
            ("fermion", arc_anchor(n))
        };
        dot = dot.replace(
            &format!("name=q{n}"),
            &format!(
                "particle={particle}, name=q{n}, label=\"q_{n}\", {}",
                pin(anchor)
            ),
        );
    }
    dot
}

/// The laid edge called `name`.
fn record<'a>(playground: &'a Playground, name: &str) -> &'a TypstDotEdge {
    (playground.strip.edges.iter())
        .find(|edge| edge.statements.get("name").map(String::as_str) == Some(name))
        .unwrap_or_else(|| panic!("the double triangle has no edge {name}"))
}

/// The scene index of the edge called `name`.
fn edge(playground: &Playground, name: &str) -> usize {
    record(playground, name).edge
}

/// The drawing whole, and with every cut drawn and every propagator split.
fn frames() -> (Playground, Frame, Frame) {
    let request = json!({ "dot": dot(), "solver": "impred" });
    let mut playground = Playground::from_json(request.to_string().as_bytes()).unwrap();
    let whole = playground.frame().unwrap();
    let cuts = CUTS
        .iter()
        .map(|cut| CutOverlay {
            // The cuts run between the photons, which need no root puncture.
            show_puncture: false,
            ..CutOverlay::new(
                cut.iter()
                    .map(|n| edge(&playground, &format!("q{n}")))
                    .collect(),
            )
        })
        .collect();
    playground.scene.overlays.cuts = cuts;
    let split = playground.frame().unwrap();
    (playground, whole, split)
}

/// The coordinate pairs of each subpath of frame path data, which has only
/// absolute commands. A move to where the previous segment ended continues
/// its subpath.
fn subpaths(d: &str) -> Vec<Vec<(char, Vec<[f64; 2]>)>> {
    let mut commands: Vec<(char, Vec<f64>)> = Vec::new();
    let mut number = String::new();
    let flush = |number: &mut String, commands: &mut Vec<(char, Vec<f64>)>| {
        if !number.is_empty() {
            let value = number.parse().expect("frames write plain decimals");
            commands
                .last_mut()
                .expect("path data starts with a command")
                .1
                .push(value);
            number.clear();
        }
    };
    for character in d.chars() {
        if character.is_ascii_digit() || character == '.' || character == '-' && number.is_empty() {
            number.push(character);
        } else {
            flush(&mut number, &mut commands);
            if character.is_ascii_alphabetic() {
                commands.push((character, Vec::new()));
            }
        }
    }
    flush(&mut number, &mut commands);

    let mut paths: Vec<Vec<(char, Vec<[f64; 2]>)>> = Vec::new();
    let mut current = None;
    for (command, numbers) in commands {
        let points: Vec<[f64; 2]> = numbers.chunks(2).map(|pair| [pair[0], pair[1]]).collect();
        match command {
            'M' if current == points.first().copied() => continue,
            'M' => paths.push(Vec::new()),
            'Z' => current = None,
            _ => {}
        }
        if let Some(&last) = points.last() {
            current = Some(last);
        }
        paths
            .last_mut()
            .expect("subpaths start with a move")
            .push((command, points));
    }
    paths
}

/// Layout units with `y` up to page pixels with `y` down.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Page {
    left: f64,
    top: f64,
}

impl Page {
    fn point(&self, [x, y]: [f64; 2]) -> [f64; 2] {
        [
            round((x - self.left) * PX_PER_UNIT + MARGIN),
            round((self.top - y) * PX_PER_UNIT + MARGIN),
        ]
    }

    /// Each subpath of frame path data, in page pixels.
    fn paths(&self, d: &str) -> Vec<String> {
        subpaths(d)
            .into_iter()
            .map(|commands| {
                let mut out = String::new();
                for (command, points) in commands {
                    out.push(command);
                    for (index, point) in points.into_iter().enumerate() {
                        let [x, y] = self.point(point);
                        if index > 0 {
                            out.push(' ');
                        }
                        out.push_str(&format!("{x} {y}"));
                    }
                }
                out
            })
            .collect()
    }

    /// Frame path data with exactly one subpath, in page pixels.
    fn path(&self, d: &str) -> String {
        let [path]: [String; 1] = self.paths(d).try_into().expect("one subpath");
        path
    }
}

/// The three points of a flag: tip, base and fly, as `cut_flag_polygon` makes it.
fn flag_points(d: &str) -> [[f64; 2]; 3] {
    path_points(d).try_into().expect("a flag is a triangle")
}

fn unit([x, y]: [f64; 2]) -> [f64; 2] {
    let length = x.hypot(y);
    [x / length, y / length]
}

/// Where the tag of the cut whose flag is `flag` goes, in layout units.
fn tag_center(flag: &str) -> [f64; 2] {
    let [tip, base, _] = flag_points(flag);
    let [dx, dy] = unit([tip[0] - base[0], tip[1] - base[1]]);
    [tip[0] + TAG_GAP * dx, tip[1] + TAG_GAP * dy]
}

fn graph() -> Graph {
    let (playground, whole, split) = frames();
    let tags: Vec<_> = (split.over.chunks(2))
        .map(|shapes| tag_center(&shapes[1].d))
        .collect();
    let [mut left, mut bottom, mut right, mut top] = whole.bounds;
    for [l, b, r, t] in [split.bounds].into_iter().chain(
        tags.iter()
            .map(|&[x, y]| [x - TAG_HALF, y - TAG_HALF, x + TAG_HALF, y + TAG_HALF]),
    ) {
        (left, bottom, right, top) = (left.min(l), bottom.min(b), right.max(r), top.max(t));
    }
    let page = Page { left, top };
    let size = |extent: f64| round(extent * PX_PER_UNIT + 2.0 * MARGIN);

    let photons = ["p1", "p2"].map(|name| page.path(&whole.paths[edge(&playground, name)].d));
    let propagators = (1..=5)
        .map(|n| {
            let index = edge(&playground, &format!("q{n}"));
            let (whole, split) = (&whole.paths[index], &split.paths[index]);
            Propagator {
                particle: playground.strip.edges[index].statements["particle"].clone(),
                whole: page.path(&whole.d),
                head: whole.head.as_deref().map(|head| page.path(head)),
                split: page
                    .paths(&split.d)
                    .try_into()
                    .expect("a cut splits it in two"),
                split_head: split.head.as_deref().map(|head| page.path(head)),
                label: page.point(split.label.expect("every propagator is labelled")),
            }
        })
        .collect();
    let cuts = (CUTS.iter().zip(split.over.chunks(2)).zip(&tags))
        .map(|((&edges, shapes), &tag)| {
            let [curve, flag] = shapes else {
                panic!("a cut draws its curve and its flag")
            };
            let [on, off] = curve.dash.expect("cut curves are dashed");
            Cut {
                edges,
                curve: page.path(&curve.d),
                dash: [round(on * PX_PER_UNIT), round(off * PX_PER_UNIT)],
                flag: page.path(&flag.d),
                tag: page.point(tag),
            }
        })
        .collect();
    Graph {
        view_box: [0.0, 0.0, size(right - left), size(top - bottom)],
        vertices: whole.nodes.iter().map(|&node| page.point(node)).collect(),
        photons,
        propagators,
        cuts,
    }
}

/// The asset, as compact JSON.
fn bundle() -> String {
    let mut text = serde_json::to_string(&graph()).unwrap();
    text.push('\n');
    text
}

#[test]
fn lu_workbench_graph_asset_matches_the_kernel() {
    const ASSET: &str = include_str!("../../../../../docs/assets/lu-workbench-graph.json");
    let bundle = bundle();
    if env::var_os("UPDATE_LU_WORKBENCH_GRAPH").is_some() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../docs/assets/lu-workbench-graph.json"
        );
        fs::write(path, &bundle).unwrap();
        return;
    }
    assert!(
        bundle == ASSET,
        "docs/assets/lu-workbench-graph.json is stale; regenerate it with \
         `UPDATE_LU_WORKBENCH_GRAPH=1 just backend=cargo test linnest --features svg \
         -E 'test(lu_workbench)'`"
    );
    assert!(
        !ASSET.contains("</"),
        "the asset can sit in a script element"
    );
}

/// Whether removing the propagators `qn` of `cut` leaves no path from the
/// vertex of the incoming photon to that of the outgoing one.
fn separates_photons(playground: &Playground, cut: &[usize]) -> bool {
    let crossed: Vec<_> = (cut.iter())
        .map(|n| edge(playground, &format!("q{n}")))
        .collect();
    let node = |end: &Option<TypstDotEndpoint>| end.as_ref().map(|end| end.node);
    let links: Vec<_> = (playground.strip.edges.iter())
        .filter(|record| !crossed.contains(&record.edge))
        .filter_map(|record| Some([node(&record.source)?, node(&record.sink)?]))
        .collect();
    let start = node(&record(playground, "p1").sink).expect("the incoming photon enters a vertex");
    let goal = node(&record(playground, "p2").source).expect("the outgoing photon leaves a vertex");
    let (mut reached, mut frontier) = (vec![start], vec![start]);
    while let Some(node) = frontier.pop() {
        for &[a, b] in &links {
            for (from, to) in [(a, b), (b, a)] {
                if from == node && !reached.contains(&to) {
                    reached.push(to);
                    frontier.push(to);
                }
            }
        }
    }
    !reached.contains(&goal)
}

fn distance([ax, ay]: [f64; 2], [bx, by]: [f64; 2]) -> f64 {
    (ax - bx).hypot(ay - by)
}

fn midpoint(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    array::from_fn(|k| (a[k] + b[k]) / 2.0)
}

/// Points along page path data, with each cubic segment flattened.
fn polyline(d: &str) -> Vec<[f64; 2]> {
    let mut points: Vec<[f64; 2]> = Vec::new();
    for (command, args) in subpaths(d).into_iter().flatten() {
        if command != 'C' {
            points.extend(args);
            continue;
        }
        let start = *points.last().expect("a cubic follows a point");
        let [c1, c2, end]: [[f64; 2]; 3] = args.try_into().expect("a cubic has three points");
        points.extend((1..=32).map(|step| {
            let t = f64::from(step) / 32.0;
            let s = 1.0 - t;
            array::from_fn(|k| {
                s * s * s * start[k]
                    + 3.0 * s * s * t * c1[k]
                    + 3.0 * s * t * t * c2[k]
                    + t * t * t * end[k]
            })
        }));
    }
    points
}

/// How far `point` is from the polyline `points`.
fn miss(point: [f64; 2], points: &[[f64; 2]]) -> f64 {
    (points.windows(2))
        .map(|pair| {
            let ([ax, ay], [bx, by]) = (pair[0], pair[1]);
            let (dx, dy) = (bx - ax, by - ay);
            let along =
                ((point[0] - ax) * dx + (point[1] - ay) * dy) / (dx * dx + dy * dy).max(1e-12);
            let t = along.clamp(0.0, 1.0);
            distance(point, [ax + t * dx, ay + t * dy])
        })
        .fold(f64::INFINITY, f64::min)
}

/// The gap between the two halves of a split propagator: its width and middle.
fn gap(split: &[String; 2]) -> (f64, [f64; 2]) {
    let [first, second] = split.each_ref().map(|half| {
        let points = path_points(half);
        [points[0], points[points.len() - 1]]
    });
    (first.into_iter())
        .flat_map(|a| second.map(|b| (distance(a, b), midpoint(a, b))))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .expect("halves have ends")
}

#[test]
fn lu_workbench_cuts_are_the_cutkosky_cuts() {
    let (playground, _, _) = frames();
    for cut in CUTS {
        assert!(
            separates_photons(&playground, cut),
            "cut {cut:?} separates the photons"
        );
        for skip in 0..cut.len() {
            let rest: Vec<_> = (cut.iter().enumerate())
                .filter(|&(index, _)| index != skip)
                .map(|(_, &n)| n)
                .collect();
            assert!(
                !separates_photons(&playground, &rest),
                "cut {cut:?} is minimal"
            );
        }
    }
}

#[test]
fn lu_workbench_flags_fly_toward_the_final_state() {
    // The outgoing photon leaves on the right of the page.
    for cut in graph().cuts {
        let [tip, base, fly] = flag_points(&cut.flag);
        assert!(
            fly[0] > midpoint(tip, base)[0],
            "the flag of cut {:?} flies toward the final state",
            cut.edges
        );
    }
}

#[test]
fn lu_workbench_cuts_pass_through_bare_gaps() {
    let graph = graph();
    let bare = DEFAULT_CUT_GAP * PX_PER_UNIT;
    for cut in &graph.cuts {
        let curve = polyline(&cut.curve);
        for &n in cut.edges {
            let propagator = &graph.propagators[n - 1];
            let (width, middle) = gap(&propagator.split);
            assert!(
                (width - bare).abs() < 0.5,
                "q{n} opens the bare cut gap, not {width} px"
            );
            let off = miss(middle, &curve);
            assert!(
                off < 0.5,
                "cut {:?} passes {off} px from the gap of q{n}",
                cut.edges
            );
        }
    }
    for (n, propagator) in (1..).zip(&graph.propagators) {
        let (_, middle) = gap(&propagator.split);
        let Some(head) = &propagator.split_head else {
            assert_eq!(
                propagator.particle, "gluon",
                "every quark keeps its flow arrow"
            );
            continue;
        };
        let halves = propagator.split.each_ref().map(|half| polyline(half));
        for point in path_points(head) {
            assert!(
                distance(point, middle) > bare,
                "the arrow of q{n} is clear of its gap"
            );
            assert!(
                miss(point, &halves[0]) < miss(point, &halves[1]),
                "the arrow of q{n} is on its first half"
            );
        }
    }
}
