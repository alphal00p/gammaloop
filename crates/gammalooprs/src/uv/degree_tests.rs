//! The degree of divergence of vertex-disjoint loops and of connected
//! subgraphs whose leading power cancels, and what the classifier makes of it.
//!
//! A pair of disjoint loops is subtracted exactly when both loops are
//! divergent, and its degree is the sum of theirs. The input graphs have three
//! loops and are written by the generator from the Standard Model
//! (`tests/resources/uv_bmhv/disjoint_loops`; the model file holds the tree
//! level only). In each of them a ghost vertex writes the difference of two
//! momenta of one loop. The loop momentum cancels in it, and what is left is
//! the momentum of a line between the two loops.
//!
//! The degree may not depend on how the lines are numbered. The fifth graph is
//! the first with other line numbers, and [`numbered_pair`] is a small graph
//! of the same shape in every order of the lines that matter.
//!
//! The same cancellation inside one connected subgraph lowers its degree
//! ([`CONNECTED`]). Where both loop momenta of a two-loop subgraph flow
//! through the ghost vertex, the cancelling terms are sums, and they are zero
//! only once they are expanded.

use std::{path::Path, sync::Arc};

use eyre::{Result, eyre};
use feynkit_graph::FeynmanDiagram;
use itertools::Itertools;
use linnet::half_edge::subgraph::{InternalSubGraph, SuBitGraph, SubSetLike};
use spenso::network::tags::SPENSO_TAG;
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    function, symbol,
};

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_, load_generic_model},
    uv::{
        ApproximationType, BmhvSchemeSettings, CTRenormalizationRule, DivergentWithoutBasis,
        RenormalizationPrescriptionSettings, UVgenerationSettings, UltravioletGraph,
        UnionNotFactorized, UvLorentzScheme,
        bmhv_routing::rule_basis_of,
        evaluation::{ForestRequest, LaurentKeys, RecordLevel, evaluate_forest},
        lorentz::{BmhvDirectSettings, DirectOption, LorentzCtx},
        settings::VakintSettings,
        uv_graph::{DEGREE_OF_ZERO, SpinneyClass},
    },
};

const RESOURCES: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/resources/uv_bmhv/disjoint_loops"
);

/// A graph with its pair of disjoint loops: the lines and the degree of each.
struct Pair {
    graph: &'static str,
    parts: [(&'static [usize], i32); 2],
}

/// The degrees are counted by hand on the numerators of the DOT files: four
/// per loop, minus two per line, plus one per loop momentum that survives.
const PAIRS: [Pair; 8] = [
    Pair {
        graph: "gh_G_D_Dbar-601bb7f20b698e86",
        parts: [(&[3, 5, 6], 0), (&[8, 9], 3)],
    },
    Pair {
        graph: "gh_W_Q_Qbar-603dc7ad2926a5e4",
        parts: [(&[4, 5, 8, 10], -2), (&[6, 7], 3)],
    },
    Pair {
        graph: "W_W_gh_W-60486d09efb0ed86",
        parts: [(&[3, 4, 6, 7, 11], -2), (&[9, 10], 3)],
    },
    Pair {
        graph: "D_Dbar-6067573a809a3317",
        parts: [(&[2, 4, 6, 9], -2), (&[7, 8], 1)],
    },
    // the first graph with its lines 3, 4, 5, 6 numbered 6, 4, 5, 3
    Pair {
        graph: "gh_G_D_Dbar-601bb7f20b698e86_3456_6453",
        parts: [(&[3, 5, 6], 0), (&[8, 9], 3)],
    },
    // three graphs on which a degree read before the cancellation leaves the product of the two counterterms out
    Pair {
        graph: "G_gh_G-626eec7f15906552",
        parts: [(&[2, 3, 4], 0), (&[7, 8], 3)],
    },
    Pair {
        graph: "W_gh_W-628a68e632ad4db9",
        parts: [(&[2, 3, 4], 0), (&[7, 8], 3)],
    },
    Pair {
        graph: "W_W_W_gh_W-601cd3ec2c6ed732",
        parts: [(&[4, 5, 6], 0), (&[9, 10, 12, 13], 1)],
    },
];

/// Connected subgraphs, with their degree counted by hand as for [`PAIRS`]: in
/// each a ghost vertex with an external outgoing ghost keeps no loop momentum.
const CONNECTED: [(&str, &[usize], i32); 2] = [
    ("gh_W_gh_W_src_gh_W-4a24c83862ad9e4a", &[5, 6, 7, 9, 10], 1),
    (
        "gh_W_gh_W_src_gh_W-143eaba884f97bec",
        &[5, 6, 7, 8, 9, 10, 11],
        -2,
    ),
];

fn pole_part() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        },
        ..Default::default()
    }
}

/// The direct method, with the loop-momentum rule as asked.
fn direct(loop_momentum_rule: bool) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: DirectOption::A,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings {
                max_split_gammas: 1000,
                loop_momentum_rule,
                ..Default::default()
            },
        }),
        ..pole_part()
    }
}

/// A graph of the resources. The files name the model they were generated
/// with; the tree-level model has another fingerprint.
fn standard_model_graph(name: &str, model: &Model) -> Result<Graph> {
    let text = std::fs::read_to_string(format!("{RESOURCES}/{name}.dot"))?;
    let key = "model_fingerprint=\"";
    let start = text.find(key).ok_or_else(|| eyre!("no fingerprint"))? + key.len();
    let end = start + text[start..].find('"').ok_or_else(|| eyre!("open quote"))?;
    let text = format!("{}{}{}", &text[..start], model.fingerprint(), &text[end..]);
    let diagrams = FeynmanDiagram::from_dot_set(Arc::new(model.clone()), &text)?;
    assert_eq!(diagrams.len(), 1, "{name}: one graph");
    Ok(diagrams[0].to_gamma_loop_graph(None, true)?)
}

fn tree_level_model() -> Result<Model> {
    let path = format!("{RESOURCES}/sm_ng_tree.json.gz");
    let text = feynkit_renorm::order_loop::read_input_text(Path::new(&path), "model")
        .map_err(|error| eyre!("{error:?}"))?;
    Ok(Model::from_json(&text)?)
}

fn lines_of(graph: &Graph, subgraph: &SuBitGraph) -> Vec<usize> {
    let mut lines: Vec<usize> = graph
        .underlying
        .iter_edges_of(subgraph)
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, edge, _)| usize::from(edge))
        .collect();
    lines.sort_unstable();
    lines
}

/// The support with these lines. A divergent loop and every pair have to be in
/// the forest's own list (`listed`). The list leaves out a support whose local
/// bound of the degree is negative, so a convergent loop comes from the unions
/// of cycles.
fn support(graph: &Graph, lines: &[usize], listed: bool) -> Result<InternalSubGraph> {
    let mut lines = lines.to_vec();
    lines.sort_unstable();
    let root = graph.underlying.full_filter();
    let supports = if listed {
        graph.spinneys(&root)
    } else {
        graph.all_cycle_unions(&root)
    };
    supports
        .into_iter()
        .find(|spinney| lines_of(graph, &spinney.filter) == lines)
        .ok_or_else(|| eyre!("{}: no support {lines:?} (listed: {listed})", graph.name))
}

/// Degrees (conventional, and with the scheme's slots) and class of a support.
fn verdict(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    spinney: InternalSubGraph,
) -> Result<(i32, i32, SpinneyClass)> {
    let lorentz = LorentzCtx::new(settings, model)?;
    let conventional = graph.compute_dod(&spinney.filter);
    let scheme = graph.compute_dod_with(&spinney.filter, &|numerator| {
        lorentz.numerator_dimensions(numerator)
    });
    let class = graph.classify_spinney_in(
        spinney,
        &graph.underlying.full_filter(),
        model,
        settings,
        &graph.loop_momentum_basis,
    )?;
    Ok((conventional, scheme, class))
}

/// What is wrong with disjoint parts and all their unions, as text; nothing
/// when they are right. All cases are looked at before a test fails.
fn faults(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    parts: &[(&[usize], i32)],
) -> Result<Vec<String>> {
    let mut faults = Vec::new();
    for chosen in parts.iter().powerset().filter(|chosen| !chosen.is_empty()) {
        let lines: Vec<usize> = chosen
            .iter()
            .flat_map(|(lines, _)| *lines)
            .copied()
            .collect();
        let degree: i32 = chosen.iter().map(|(_, degree)| degree).sum();
        let divergent = chosen.iter().all(|(_, degree)| *degree >= 0);
        let listed = divergent || chosen.len() > 1;
        let spinney = support(graph, &lines, listed)?;
        let (conventional, scheme, class) = verdict(graph, model, settings, spinney)?;
        let (subtracted, written) = match &class {
            SpinneyClass::Subtracted(spinney) => (true, spinney.dod),
            SpinneyClass::Convergent => (false, scheme),
            other => return Err(eyre!("{}: {lines:?} is {other:?}", graph.name)),
        };
        if (conventional, scheme, written, subtracted) != (degree, degree, degree, divergent) {
            faults.push(format!(
                "{} [{}] {lines:?}: degree {conventional}, {scheme} and {written}, subtracted \
                 {subtracted}; expected {degree}, {divergent}",
                graph.name,
                settings.lorentz_scheme.name()
            ));
        }
    }
    Ok(faults)
}

fn assert_no_faults(faults: &[String]) {
    assert!(
        faults.is_empty(),
        "{} faults:\n{}",
        faults.len(),
        faults.join("\n")
    );
}

/// The degree of a pair is the sum of the degrees of its loops, and the pair is
/// subtracted exactly when both are divergent. The last graph is the case that
/// loses a counterterm when the degree of the pair is wrong.
#[test]
fn a_pair_of_disjoint_loops_has_the_degree_of_its_parts() -> Result<()> {
    test_initialise()?;
    let model = tree_level_model()?;
    let mut wrong = Vec::new();
    for pair in &PAIRS {
        let graph = standard_model_graph(pair.graph, &model)?;
        wrong.extend(faults(&graph, &model, &direct(false), &pair.parts)?);
    }
    assert_no_faults(&wrong);
    Ok(())
}

/// The internal lines of a graph that a test draws: source, target, numerator
/// (`#k` is the momentum of line `k` of the list).
type Lines<'a> = &'a [(&'a str, &'a str, &'a str)];

/// The graph with these vertices (name, numerator), lines and external legs
/// (vertex, incoming). Line `k` gets the number `numbers[k]` and the particle
/// `particles(k)`; the legs come first. The half-edges are numbered in the
/// order of the lines: the momentum bases depend on them, and without a number
/// the parser takes the order of the vertex names. `chords` are the lines of
/// the loop-momentum basis.
fn drawn_graph(
    vertices: &[(&str, &str)],
    lines: Lines<'_>,
    legs: &[(&str, bool)],
    chords: &[usize],
    numbers: &[usize],
    particles: &dyn Fn(usize) -> &'static str,
    model: &Model,
) -> Result<Graph> {
    // from the last line down, since `#1` begins `#10`
    let named = |numerator: &str| {
        (0..lines.len())
            .rev()
            .fold(numerator.to_owned(), |text, k| {
                text.replace(&format!("#{k}"), &numbers[k].to_string())
            })
    };
    let mut slots = std::collections::BTreeMap::<String, usize>::new();
    let mut slot = |vertex: &str| {
        let next = slots.entry(vertex.to_owned()).or_default();
        *next += 1;
        *next - 1
    };
    let mut text = String::from("digraph drawn {\n  num = \"1\";\n  projector = \"1\";\n");
    for (vertex, numerator) in vertices {
        text += &format!("  {vertex} [dod=\"0\" num=\"{}\"];\n", named(numerator));
    }
    for (leg, (vertex, incoming)) in legs.iter().enumerate() {
        let (ends, side) = if *incoming {
            (format!("ext{leg} -> {vertex}:{leg}"), "sink")
        } else {
            (format!("{vertex}:{leg} -> ext{leg}"), "source")
        };
        text += &format!(
            "  ext{leg} [style=invis];\n  {ends} [id={leg} dir=none {side}=\"{{ufo_order:{}}}\" dod=\"0\" num=\"1\" particle=\"scalar_1\"];\n",
            slot(vertex)
        );
    }
    let mut order: Vec<usize> = (0..lines.len()).collect();
    order.sort_unstable_by_key(|&k| numbers[k]);
    for k in order {
        let (source, target, numerator) = lines[k];
        let basis = chords
            .iter()
            .position(|&chord| chord == k)
            .map_or(String::new(), |index| format!(" lmb_id=\"{index}\""));
        let half_edge = 2 * numbers[k] - legs.len();
        text += &format!(
            "  {source}:{half_edge} -> {target}:{} [id={} dir=none source=\"{{ufo_order:{}}}\" sink=\"{{ufo_order:{}}}\" dod=\"0\" num=\"{}\" particle=\"{}\"{basis}];\n",
            half_edge + 1,
            numbers[k],
            slot(source),
            slot(target),
            named(numerator),
            particles(k)
        );
    }
    text.push('}');
    let mut graphs: Vec<Graph> = text.as_str().into_finalized_runtime_graph(model)?;
    assert_eq!(graphs.len(), 1);
    Ok(graphs.remove(0))
}

/// [`drawn_graph`] of one kind of particle, with the lines numbered in order
/// after the legs.
fn scalar_graph(
    name: &str,
    vertices: &[(&str, &str)],
    lines: Lines<'_>,
    legs: &[(&str, bool)],
    chords: &[usize],
) -> Result<Graph> {
    let numbers: Vec<usize> = (legs.len()..).take(lines.len()).collect();
    let model = load_generic_model("scalars");
    let mut graph = drawn_graph(
        vertices,
        lines,
        legs,
        chords,
        &numbers,
        &|_| "scalar_1",
        &model,
    )?;
    graph.name = name.to_owned();
    Ok(graph)
}

/// The internal lines of [`numbered_pair`] in the order of its argument
/// `numbers`.
///
/// Loop A is `x1 -> x0 -> x3 -> x1` (lines 0, 2, 3), loop B is `y2 <-> y4`
/// (lines 4, 5), and line 1 joins `x0` with `y2`.
const LINES: [(&str, &str, &str); 9] = [
    ("x1", "x0", "1"),
    ("x0", "y2", "1"),
    ("x0", "x3", "1"),
    ("x3", "x1", "1"),
    ("y4", "y2", "Q(#4,spenso::mink(UFO::d,degree_tests::b))"),
    ("y2", "y4", "Q(#5,spenso::mink(UFO::d,degree_tests::b))"),
    ("x1", "z6", "1"),
    ("y4", "z5", "1"),
    ("z6", "z5", "1"),
];

/// The vertex numerators: `x0` writes the difference of its two momenta of loop
/// A, which is the momentum of line 1.
const VERTICES: [(&str, &str); 7] = [
    (
        "x0",
        "Q(#0,spenso::mink(UFO::d,degree_tests::m))-Q(#2,spenso::mink(UFO::d,degree_tests::m))",
    ),
    (
        "x1",
        "Q(#3,spenso::mink(UFO::d,degree_tests::n))-Q(#6,spenso::mink(UFO::d,degree_tests::n))",
    ),
    ("y2", "1"),
    (
        "x3",
        "Q(0,spenso::mink(UFO::d,degree_tests::m))+Q(#2,spenso::mink(UFO::d,degree_tests::m))",
    ),
    ("y4", "1"),
    ("z5", "1"),
    ("z6", "Q(#8,spenso::mink(UFO::d,degree_tests::n))"),
];

/// Two disjoint loops of degree 0 and 2 in a three-loop graph; line `k` of
/// [`LINES`] gets the number `numbers[k]`, the external legs are 0, 1, 2. Loop
/// B is of another particle.
fn numbered_pair(numbers: &[usize; 9], model: &Model) -> Result<Graph> {
    let mut graph = drawn_graph(
        &VERTICES,
        &LINES,
        &[("x3", true), ("z6", true), ("z5", false)],
        // one line of each loop and line 6, which closes the large loop
        &[0, 4, 6],
        numbers,
        &|line| {
            if matches!(line, 4 | 5) {
                "scalar_2"
            } else {
                "scalar_1"
            }
        },
        model,
    )?;
    graph.name = format!("pair {numbers:?}");
    Ok(graph)
}

/// Every order of the numbers 3 to 6 on the triangle and the joining line, with
/// loop B numbered after them or before them.
fn numberings() -> Vec<[usize; 9]> {
    (0..4)
        .permutations(4)
        .flat_map(|order| {
            let numbers = |first: usize, bubble: usize| {
                let mut numbers = [0, 0, 0, 0, bubble, bubble + 1, 9, 10, 11];
                for (line, position) in order.iter().enumerate() {
                    numbers[line] = first + position;
                }
                numbers
            };
            [numbers(3, 7), numbers(5, 3)]
        })
        .collect()
}

#[test]
fn the_degree_of_a_pair_does_not_depend_on_the_line_numbers() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let (mut wrong, mut graphs) = (Vec::new(), 0);
    for numbers in numberings() {
        let graph = numbered_pair(&numbers, &model)?;
        let loop_a = [numbers[0], numbers[2], numbers[3]];
        let loop_b = [numbers[4], numbers[5]];
        wrong.extend(faults(
            &graph,
            &model,
            &pole_part(),
            &[(&loop_a[..], 0), (&loop_b[..], 2)],
        )?);
        graphs += 1;
    }
    assert_eq!(graphs, 48);
    assert_no_faults(&wrong);
    Ok(())
}

fn momentum(line: &str, index: &str) -> String {
    format!("Q({line},spenso::mink(UFO::d,degree_tests::{index}))")
}

/// Three disjoint loops on a ring: a triangle (lines 0, 1, 2) and two bubbles
/// (4, 5 and 7, 8). Lines 3 and 6 each join two of them. In every loop a
/// vertex writes two momenta whose sum or difference is that of such a line.
/// The bubbles have degree 2 and 1. With `divergent` the triangle has degree 0,
/// and all unions are subtracted; without it the degree is -2, and no union
/// with the triangle is subtracted, although all three have the sum 1.
#[test]
fn three_disjoint_loops_have_the_degree_of_their_parts() -> Result<()> {
    use self::momentum as q;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut wrong = Vec::new();
    for divergent in [true, false] {
        let triangle = |line: &str| {
            if divergent {
                q(line, "r")
            } else {
                "1".to_owned()
            }
        };
        let graph = scalar_graph(
            if divergent {
                "three divergent loops"
            } else {
                "a convergent triangle and two loops"
            },
            &[
                ("a1", &triangle("#2")),
                ("a2", &format!("{}-{}", q("#0", "m"), q("#1", "m"))),
                ("a3", &triangle("#1")),
                ("b1", &q("#5", "s")),
                (
                    "b2",
                    &format!("({}+{})*{}", q("#4", "n"), q("#5", "n"), q("#4", "s")),
                ),
                ("c1", &format!("{}+{}", q("#7", "k"), q("#8", "k"))),
                ("c2", &q("#8", "k")),
                ("d", &format!("{}*{}", q("#10", "m"), q("#10", "n"))),
            ],
            &[
                ("a1", "a2", "1"),
                ("a2", "a3", "1"),
                ("a3", "a1", "1"),
                ("a2", "b1", "1"),
                ("b1", "b2", "1"),
                ("b1", "b2", "1"),
                ("b2", "c1", "1"),
                ("c1", "c2", "1"),
                ("c1", "c2", "1"),
                ("c2", "d", "1"),
                ("d", "a1", "1"),
            ],
            &[("a3", true), ("d", false)],
            &[0, 4, 7, 3],
        )?;
        wrong.extend(faults(
            &graph,
            &model,
            &pole_part(),
            &[
                (&[2, 3, 4], if divergent { 0 } else { -2 }),
                (&[6, 7], 2),
                (&[9, 10], 1),
            ],
        )?);
    }
    assert_no_faults(&wrong);
    Ok(())
}

/// Two bubbles that touch in one vertex are one connected subgraph. The vertex
/// writes the sum of a momentum of each, so it counts once in the whole and
/// once in each bubble: the degree of the whole is not the sum of theirs.
#[test]
fn two_loops_that_touch_in_a_vertex_are_counted_as_one() -> Result<()> {
    use self::momentum as q;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph = scalar_graph(
        "touching loops",
        &[
            ("v", &format!("{}+{}", q("#0", "m"), q("#2", "m"))),
            ("p", "1"),
            ("q", &q("#3", "m")),
            ("z", "1"),
        ],
        &[
            ("v", "p", "1"),
            ("p", "v", "1"),
            ("v", "q", "1"),
            ("q", "v", "1"),
            ("p", "z", "1"),
            ("z", "q", "1"),
        ],
        &[("z", true), ("z", false)],
        &[0, 2, 4],
    )?;
    let settings = pole_part();
    let mut wrong = Vec::new();
    let subgraphs: [(&[usize], i32); 3] = [(&[2, 3], 1), (&[4, 5], 2), (&[2, 3, 4, 5], 2)];
    for (lines, degree) in subgraphs {
        wrong.extend(faults(&graph, &model, &settings, &[(lines, degree)])?);
    }
    assert_no_faults(&wrong);
    let whole = support(&graph, &[2, 3, 4, 5], true)?;
    match verdict(&graph, &model, &settings, whole)?.2 {
        SpinneyClass::Subtracted(whole) => assert_eq!(whole.n_components(), 1),
        other => return Err(eyre!("the touching loops are {other:?}")),
    }
    Ok(())
}

/// The degree of a connected subgraph whose leading power cancels in a ghost
/// vertex, on two generated graphs. The cancelling terms are sums of two loop
/// momenta.
#[test]
fn a_cancelled_power_lowers_the_degree_of_a_connected_subgraph() -> Result<()> {
    test_initialise()?;
    let model = tree_level_model()?;
    let mut wrong = Vec::new();
    for (name, lines, degree) in CONNECTED {
        let graph = standard_model_graph(name, &model)?;
        wrong.extend(faults(&graph, &model, &direct(false), &[(lines, degree)])?);
    }
    assert_no_faults(&wrong);
    Ok(())
}

/// A two-loop subgraph of degree -1 is not subtracted. It has three chains of
/// two lines, and the vertex in the middle of each writes the difference of its
/// two lines, which is the momentum of a leg. In every basis both loop momenta
/// flow through one of the chains.
#[test]
fn a_cancelled_power_makes_a_connected_subgraph_convergent() -> Result<()> {
    use self::momentum as q;
    test_initialise()?;
    let graph = scalar_graph(
        "three chains",
        &[
            ("u", &format!("{}*{}", q("#0", "r"), q("#2", "m"))),
            ("w", &q("#1", "r")),
            ("a", &format!("{}-{}", q("#1", "m"), q("#0", "m"))),
            ("b", &format!("{}-{}", q("#3", "n"), q("#2", "n"))),
            ("c", &format!("{}-{}", q("#5", "n"), q("#4", "n"))),
        ],
        &[
            ("u", "a", "1"),
            ("a", "w", "1"),
            ("u", "b", "1"),
            ("b", "w", "1"),
            ("u", "c", "1"),
            ("c", "w", "1"),
        ],
        &[("a", true), ("b", true), ("c", false)],
        &[0, 2],
    )?;
    let model = load_generic_model("scalars");
    assert_no_faults(&faults(
        &graph,
        &model,
        &pole_part(),
        &[(&[3, 4, 5, 6, 7, 8], -1)],
    )?);
    Ok(())
}

/// Degrees far below zero are exact, and a subgraph whose Feynman rules vanish
/// is convergent: a box with a vertex that writes the difference of its two
/// lines, which is the momentum of a leg, and the same without that leg.
#[test]
fn a_box_with_a_cancelled_power_has_its_exact_degree() -> Result<()> {
    use self::momentum as q;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let settings = pole_part();
    let difference = format!("{}-{}", q("#1", "m"), q("#0", "m"));
    let legs = [("a", true), ("c", false), ("d", false), ("b", true)];
    for (name, legs, degree) in [
        ("box", &legs[..], -4),
        ("vanishing box", &legs[..3], DEGREE_OF_ZERO),
    ] {
        let graph = scalar_graph(
            name,
            &[
                ("a", &q("0", "m")),
                ("b", &difference),
                ("c", "1"),
                ("d", "1"),
            ],
            &[
                ("a", "b", "1"),
                ("b", "c", "1"),
                ("c", "d", "1"),
                ("d", "a", "1"),
            ],
            legs,
            &[0],
        )?;
        let lines: Vec<usize> = (legs.len()..legs.len() + 4).collect();
        let whole = support(&graph, &lines, false)?;
        let (conventional, scheme, class) = verdict(&graph, &model, &settings, whole)?;
        assert_eq!(conventional, scheme, "{}", graph.name);
        assert_eq!(scheme, degree, "{}", graph.name);
        assert!(
            matches!(class, SpinneyClass::Convergent),
            "{}: {class:?}",
            graph.name
        );
    }
    Ok(())
}

/// A triangle, lines 3, 4, 5, with the numerators of its vertices `a` and `b`.
/// Lines 3 and 4 meet in `b`, so their momenta differ by that of the leg at `b`.
fn triangle(name: &str, a: &str, b: &str) -> Result<Graph> {
    scalar_graph(
        name,
        &[("a", a), ("b", b), ("c", "1")],
        &[("a", "b", "1"), ("b", "c", "1"), ("c", "a", "1")],
        &[("a", true), ("c", false), ("b", true)],
        &[0],
    )
}

/// `Q0.Q1 + 1`, `Q0^2 + 1` and `Q1^2 + 1` of the lines 0 and 1 of [`triangle`],
/// each summed over `index`.
fn sums(index: &str) -> [String; 3] {
    let (q0, q1) = (momentum("#0", index), momentum("#1", index));
    [
        format!("({q0}*{q1}+1)"),
        format!("({q0}^2+1)"),
        format!("({q1}^2+1)"),
    ]
}

/// The rule `(Q0.Q1 + 1)^2 - (Q0^2 + 1)(Q1^2 + 1)` with `Q1 = Q0 + p` is
/// `(Q0.p)^2 - Q0^2 p^2 - p^2`, so the triangle has the degree `4 + 2 - 6 = 0`.
/// With one name for all sums the text multiplies out to `-(Q0(x) - Q1(x))^2`,
/// which is `-p^2`: the degree would be -2, and the subtraction would be lost.
/// The count stops by name, and no caller goes on without the degree, also not
/// the loop-momentum rule, which keeps the basis of the graph after an error.
#[test]
fn one_name_for_two_sums_of_a_rule_is_refused_by_the_degree() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let settings = pole_part();
    let [both, first, second] = sums("x");
    let rule = format!("{both}^2-{first}*{second}");
    let graph = triangle("one name", "1", &rule)?;
    let root = graph.underlying.full_filter();
    let lmb = &graph.loop_momentum_basis;
    let lorentz = LorentzCtx::new(&settings, &model)?;
    let whole = support(&graph, &[3, 4, 5], true)?;
    let places: [(&str, &dyn Fn()); 6] = [
        ("degree", &|| {
            graph.compute_dod(&whole.filter);
        }),
        ("degree of the scheme", &|| {
            graph.compute_dod_with(&whole.filter, &|numerator| {
                lorentz.numerator_dimensions(numerator)
            });
        }),
        ("classifier", &|| {
            let _ = graph.classify_spinney_in(whole.clone(), &root, &model, &settings, lmb);
        }),
        ("wood", &|| {
            let _ = graph.classified_spinneys(&root, &model, &settings, lmb);
        }),
        ("loop-momentum rule", &|| {
            let _ = rule_basis_of(&graph, &model, &direct(true));
        }),
        ("forest", &|| {
            let request = ForestRequest::default();
            let _ = evaluate_forest(&mut graph.clone(), &model, &settings, &request);
        }),
    ];
    for (place, run) in places {
        let stop = std::panic::catch_unwind(std::panic::AssertUnwindSafe(run)).expect_err(place);
        let message = stop.downcast_ref::<String>().expect(place);
        assert!(
            message.starts_with(
                "REFUSED [OneNameForTwoSums] graph one name: the degree of the subgraph of the lines"
            ) && message.contains("degree of divergence")
                && message.contains("degree_tests::{}::x"),
            "{place}: {message}"
        );
    }
    Ok(())
}

/// What the count says of the triangle with that rule.
pub(super) fn degree_of_one_name_for_two_sums() -> Result<String> {
    let [both, first, second] = sums("x");
    let graph = triangle("one name", "1", &format!("{both}^2-{first}*{second}"))?;
    let whole = support(&graph, &[3, 4, 5], true)?;
    let run = || graph.compute_dod(&whole.filter);
    Ok(
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(run)) {
            Ok(degree) => format!("the degree {degree}"),
            Err(stop) => stop.downcast_ref::<String>().cloned().unwrap_or_default(),
        },
    )
}

/// What stands beside the refused rule and is right. The degree is
/// `4 - 6 + n`, with `n` the power of the loop momentum in the numerator.
/// - The same rule, times two, with a name for each sum and the last product
///   written in both orders: `2 (Q0.p)^2 - 2 Q0^2 p^2 - 2 p^2`, `n = 2`.
/// - With the last product in one order only, the count reads the names as they
///   are written. `Q0(x)p(x) Q0(y)^2 - Q0(x)^2 Q0(y)p(y)` vanishes only once `x`
///   and `y` are exchanged, so it counts: `n = 3`, one too high and never too low.
/// - One square, which is one sum: `n = 2`.
/// - One name in two rules, which are two factors: `n = 4`.
/// - Two equal rules, which the product writes as a square: `n = 4`.
/// A control: every row has its degree without the refusal too.
#[test]
fn sums_with_names_of_their_own_are_counted() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ([both_x, first_x, second_x], [both_y, first_y, second_y]) = (sums("x"), sums("y"));
    let in_both_orders = format!("2*{both_x}*{both_y}-{first_x}*{second_y}-{first_y}*{second_x}");
    let in_one_order = format!("{both_x}*{both_y}-{first_x}*{second_y}");
    let mut wrong = Vec::new();
    for (name, a, b, degree) in [
        ("both orders", "1", &in_both_orders, 0),
        ("one order", "1", &in_one_order, 1),
        ("one square", "1", &first_x, 0),
        ("two rules", second_x.as_str(), &first_x, 2),
        ("equal rules", both_x.as_str(), &both_x, 2),
    ] {
        let graph = triangle(name, a, b)?;
        wrong.extend(faults(
            &graph,
            &model,
            &pole_part(),
            &[(&[3, 4, 5], degree)],
        )?);
    }
    assert_no_faults(&wrong);
    Ok(())
}

/// The classifier gives the basis error of a divergent support, and it calls a
/// support convergent for one reason only: a part with a negative degree. Such
/// a support needs no basis. The error is forced by a basis without loops.
#[test]
fn the_classifier_gives_the_basis_error_of_a_divergent_support_only() -> Result<()> {
    test_initialise()?;
    let model = tree_level_model()?;
    let settings = direct(false);
    for pair in &PAIRS {
        let graph = standard_model_graph(pair.graph, &model)?;
        let mut broken = graph.loop_momentum_basis.clone();
        broken.loop_edges.clear();
        let [(a, degree_a), (b, degree_b)] = pair.parts;
        let mut union: Vec<usize> = a.iter().chain(b).copied().collect();
        union.sort_unstable();
        let both = degree_a >= 0 && degree_b >= 0;
        for (lines, degree, divergent, listed) in [
            (a.to_vec(), degree_a, degree_a >= 0, degree_a >= 0),
            (b.to_vec(), degree_b, degree_b >= 0, degree_b >= 0),
            (union, degree_a + degree_b, both, true),
        ] {
            let class = graph.classify_spinney_in(
                support(&graph, &lines, listed)?,
                &graph.underlying.full_filter(),
                &model,
                &settings,
                &broken,
            );
            match class {
                Err(DivergentWithoutBasis {
                    graph: name,
                    lines: mut named,
                    dod,
                    ..
                }) if divergent => {
                    named.sort_unstable();
                    assert_eq!((name, named, dod), (graph.name.clone(), lines, degree));
                }
                Ok(SpinneyClass::Convergent) if !divergent => {}
                other => return Err(eyre!("{}: {lines:?} gives {other:?}", graph.name)),
            }
        }
    }
    Ok(())
}

/// The value of a graph may not depend on how its lines are numbered. The
/// second graph is the first with other numbers. (Without the product of the
/// two counterterms the auxiliary mass would stay in the keys.)
#[test]
fn the_value_of_a_graph_does_not_depend_on_the_line_numbers() -> Result<()> {
    test_initialise()?;
    assert_eq!(complete_keys(&PAIRS[0])?, complete_keys(&PAIRS[4])?);
    Ok(())
}

/// The keys of a graph in the direct method, with the loop-momentum rule.
/// Asked: the product of the two counterterms is formed, and the auxiliary mass
/// is in no key.
fn complete_keys(pair: &Pair) -> Result<LaurentKeys> {
    let name = pair.graph;
    let model = tree_level_model()?;
    let mut graph = standard_model_graph(name, &model)?;
    let request = ForestRequest {
        records: RecordLevel::Elements,
    };
    let evaluation = evaluate_forest(&mut graph, &model, &direct(true), &request)?;
    let mut union: Vec<usize> = pair
        .parts
        .iter()
        .flat_map(|(lines, _)| *lines)
        .copied()
        .collect();
    union.sort_unstable();
    let product = evaluation
        .elements
        .iter()
        .find(|element| element.support == union)
        .ok_or_else(|| eyre!("{name}: no element {union:?}"))?;
    assert!(product.value.is_some(), "{name}: no product {product:?}");
    assert!(!evaluation.keys.is_empty(), "{name}: no keys");
    for (key, value) in &evaluation.keys {
        assert!(
            !value.contains_symbol(GS.m_uv_vacuum),
            "{name}: the auxiliary mass is left in {key:?}"
        );
    }
    Ok(evaluation.keys)
}

/// The values `Z` of an evaluation by key, with the momenta `Q(line)` of
/// `momenta` written in `l` and `p`, and the scalar products of these as the
/// symbols `ll`, `lp` and `pp`. The momentum of the first leg, line 0, is also
/// written `P(0)`. Zero values are left out.
fn in_scalar_products(keys: &LaurentKeys, momenta: &[(usize, [i64; 2])]) -> LaurentKeys {
    let named = |name: &str| symbol!(format!("degree_tests::{name}"));
    let vector = |name: &str| function!(named(name), W_.x_);
    keys.iter()
        .filter_map(|(key, value)| {
            let mut value = value.clone();
            for (line, [l, p]) in momenta {
                let momentum = vector("l") * Atom::num(*l) + vector("p") * Atom::num(*p);
                value = value
                    .replace(function!(GS.emr_mom, *line, W_.x_))
                    .with(momentum.clone());
                if *line == 0 {
                    value = value
                        .replace(function!(GS.external_mom, 0, W_.x_))
                        .with(momentum);
                }
            }
            value = value.expand();
            for (a, b) in [("l", "l"), ("l", "p"), ("p", "p")] {
                let product = Atom::var(named(&format!("{a}{b}")));
                value = value
                    .replace(function!(SPENSO_TAG.dot, vector(a), vector(b)))
                    .with(product.clone())
                    .replace(vector(a) * vector(b))
                    .with(product);
            }
            value = value.expand();
            (!value.is_zero()).then_some((*key, value))
        })
        .collect()
}

/// `number * product / pi^4`, where `product` is one of the symbols of
/// [`in_scalar_products`].
fn over_pi_to_the_fourth(number: Atom, product: &str) -> Atom {
    number * Atom::var(symbol!(format!("degree_tests::{product}"))) / Atom::var(Symbol::PI).pow(4)
}

/// The product of the two counterterms of a small pair has the value found by
/// hand, for two orders of the lines.
///
/// The triangle `e, j, r` and the bubble `c, d` have degree 0. Vertex `j` writes
/// the difference of its two momenta of the triangle, which is the momentum `l`
/// of the line to `c`; vertex `d` writes `p`, the momentum of the legs. The line
/// from `j` to `c` joins their two indices, as the line of a vector does. Every
/// line has the propagator `i/(k^2 - m^2)`. With `a = 1/(16 pi^2 eps)` the two
/// counterterms are `-a l` and `i a p`, and their product is
/// `-i l.p/(256 pi^4 eps^2)`.
///
/// With one name on both vertices the graph is refused: the values of two
/// disjoint loops hold no index in common.
///
/// Counted on one momentum basis for both loops, the first order of the lines
/// gives the pair the degree -2: the product was then left out, and the
/// auxiliary mass stayed in the value of the graph.
#[test]
fn a_small_pair_has_the_product_of_its_counterterms() -> Result<()> {
    use self::momentum as q;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let vertices = [
        ("e", q("#0", "m")),
        ("j", format!("{}-{}", q("#0", "n"), q("#1", "n"))),
        ("r", q("#2", "m")),
        ("c", "1".to_owned()),
        ("d", q("1", "k")),
    ];
    let mut vertices = vertices
        .each_ref()
        .map(|(name, numerator)| (*name, numerator.as_str()));
    let mut lines = [
        ("e", "j", "1𝑖"),
        ("j", "r", "1𝑖"),
        ("r", "e", "1𝑖"),
        ("c", "d", "1𝑖"),
        ("c", "d", "1𝑖"),
        (
            "j",
            "c",
            "1𝑖*spenso::g(spenso::mink(UFO::d,degree_tests::n),spenso::mink(UFO::d,degree_tests::k))",
        ),
        ("d", "r", "1𝑖"),
    ];
    let index = |name: &str| Atom::var(symbol!(format!("degree_tests::{name}")));
    let mut whole = Vec::new();
    for numbers in [[2, 4, 3, 5, 6, 7, 8], [2, 3, 4, 5, 6, 8, 7]] {
        let mut graph = drawn_graph(
            &vertices,
            &lines,
            &[("e", true), ("d", false)],
            &[0, 3, 5],
            &numbers,
            &|_| "scalar_1",
            &model,
        )?;
        let request = ForestRequest {
            records: RecordLevel::Elements,
        };
        let evaluation = evaluate_forest(&mut graph, &model, &pole_part(), &request)?;
        let pair = evaluation
            .elements
            .iter()
            .find(|element| element.support == [2, 3, 4, 5, 6])
            .ok_or_else(|| eyre!("{numbers:?}: no pair"))?;
        assert_eq!(pair.dod, 0, "{numbers:?}");
        let value: LaurentKeys = pair
            .value
            .as_ref()
            .ok_or_else(|| eyre!("{numbers:?}: the pair has no counterterm"))?
            // both indices are open here: contracted with the metric of the line between the loops
            .iter()
            .map(|(key, value)| (*key, value.replace(index("k")).with(index("n"))))
            .collect();
        let momenta = [
            (0, [0, 1]),
            (1, [0, 1]),
            (numbers[5], [1, 0]),
            (numbers[6], [1, -1]),
        ];
        let expected = over_pi_to_the_fourth(Atom::i() * Atom::num((-1, 256)), "lp");
        assert_eq!(
            in_scalar_products(&value, &momenta),
            LaurentKeys::from([((0, 2), expected)]),
            "{numbers:?}"
        );
        let keys = in_scalar_products(&evaluation.keys, &momenta);
        assert!(!keys.is_empty(), "{numbers:?}");
        for (key, value) in &keys {
            assert!(
                !value.contains_symbol(GS.m_uv_vacuum),
                "{numbers:?}: the auxiliary mass is left in {key:?}"
            );
        }
        whole.push(keys);
    }
    assert_eq!(whole[0], whole[1]);

    let one_name = q("1", "n");
    vertices[4].1 = &one_name;
    lines[5].2 = "1𝑖";
    let numbers = [2, 4, 3, 5, 6, 7, 8];
    let mut graph = drawn_graph(
        &vertices,
        &lines,
        &[("e", true), ("d", false)],
        &[0, 3, 5],
        &numbers,
        &|_| "scalar_1",
        &model,
    )?;
    let request = ForestRequest {
        records: RecordLevel::Elements,
    };
    let refused = evaluate_forest(&mut graph, &model, &pole_part(), &request)
        .map(drop)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("index name (siblings)"), "{refused}");
    Ok(())
}

/// The counterterm of a two-loop graph whose leading power cancels has the
/// value found by hand, for two orders of the lines. In the first both loop
/// momenta flow through the vertex `a`, which writes the difference of its two
/// lines, `-p`; the graph has degree 0, not 1. The lines are as in
/// [`a_small_pair_has_the_product_of_its_counterterms`], and the value is
/// `p^2/(256 pi^4) (1/(2 eps^2) - 1/(2 eps))`.
#[test]
fn a_two_loop_graph_with_a_cancelled_power_has_its_counterterm() -> Result<()> {
    use self::momentum as q;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let difference = format!("{}-{}", q("#0", "m"), q("#1", "m"));
    for numbers in [[4, 5, 2, 3], [2, 3, 4, 5]] {
        let mut graph = drawn_graph(
            &[("a", &difference), ("u", &q("1", "m")), ("w", "1")],
            &[
                ("u", "a", "1𝑖"),
                ("a", "w", "1𝑖"),
                ("w", "u", "1𝑖"),
                ("w", "u", "1𝑖"),
            ],
            &[("a", true), ("u", false)],
            &[1, 2],
            &numbers,
            &|_| "scalar_1",
            &model,
        )?;
        let whole = support(&graph, &[2, 3, 4, 5], true)?;
        assert_eq!(
            verdict(&graph, &model, &pole_part(), whole)?.0,
            0,
            "{numbers:?}"
        );
        let evaluation =
            evaluate_forest(&mut graph, &model, &pole_part(), &ForestRequest::default())?;
        let value = |number: i64| over_pi_to_the_fourth(Atom::num((number, 512)), "pp");
        assert_eq!(
            in_scalar_products(&evaluation.keys, &[(0, [0, 1]), (1, [0, 1])]),
            LaurentKeys::from([((0, 2), value(1)), ((0, 1), value(-1))]),
            "{numbers:?}"
        );
    }
    Ok(())
}

// The three graphs on which a degree read before the cancellation leaves the
// product out, one test each: their evaluations take the longest here.

#[test]
fn the_gluon_ghost_graph_has_its_product_of_counterterms() -> Result<()> {
    test_initialise()?;
    complete_keys(&PAIRS[5]).map(drop)
}

#[test]
fn the_w_ghost_graph_has_its_product_of_counterterms() -> Result<()> {
    test_initialise()?;
    complete_keys(&PAIRS[6]).map(drop)
}

#[test]
fn the_three_w_ghost_graph_has_its_product_of_counterterms() -> Result<()> {
    test_initialise()?;
    complete_keys(&PAIRS[7]).map(drop)
}

/// A divergent subgraph whose loop-momentum basis cannot be built is no
/// convergent one: the evaluation refuses the graph by name, with the
/// loop-momentum rule off and on. The error is forced by a basis of the graph
/// that lacks one of its three loops. The undamaged graph has to be evaluated.
#[test]
fn a_divergent_subgraph_without_a_basis_refuses_the_graph() -> Result<()> {
    test_initialise()?;
    let model = tree_level_model()?;
    let valid = standard_model_graph(PAIRS[0].graph, &model)?;
    let mut damaged = valid.clone();
    damaged.loop_momentum_basis.loop_edges.pop();
    assert_eq!(damaged.loop_momentum_basis.loop_edges.len(), 2);
    for rule in [false, true] {
        let evaluate = |graph: &Graph| {
            evaluate_forest(
                &mut graph.clone(),
                &model,
                &direct(rule),
                &ForestRequest::default(),
            )
        };
        evaluate(&valid)?;
        let error = match evaluate(&damaged) {
            Ok(_) => return Err(eyre!("rule {rule}: a value without counterterms")),
            Err(error) => error,
        };
        let refusal = error
            .downcast_ref::<DivergentWithoutBasis>()
            .ok_or_else(|| eyre!("rule {rule}: refused for another reason: {error:#}"))?;
        assert_eq!(refusal.graph, damaged.name);
    }
    Ok(())
}

/// A rule that leaves one loop of a pair unsubtracted, but not the pair, leaves
/// no product of counterterms for the pair: the evaluation refuses the graph by
/// name. Without the rule the graph has a value.
#[test]
fn a_union_with_an_unsubtracted_part_refuses_the_graph() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let numbers = [3, 4, 5, 6, 7, 8, 9, 10, 11];
    let graph = numbered_pair(&numbers, &model)?;
    let evaluate = |settings: &UVgenerationSettings| {
        evaluate_forest(
            &mut graph.clone(),
            &model,
            settings,
            &ForestRequest::default(),
        )
    };
    let mut settings = pole_part();
    evaluate(&settings)?;
    let bubble = support(&graph, &[7, 8], true)?;
    settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
        graph.ct_identifier(&bubble.filter, &model),
        ApproximationType::Unsubtracted,
    )];
    let classes: [(&[usize], bool); 2] = [(&[7, 8], false), (&[3, 5, 6, 7, 8], true)];
    for (lines, subtracted) in classes {
        let (_, _, class) = verdict(&graph, &model, &settings, support(&graph, lines, true)?)?;
        assert_eq!(class.subtracted().is_some(), subtracted, "{lines:?}");
    }
    let error = match evaluate(&settings) {
        Ok(_) => return Err(eyre!("a value with an unsubtracted part")),
        Err(error) => error,
    };
    let refusal = error
        .downcast_ref::<UnionNotFactorized>()
        .ok_or_else(|| eyre!("refused for another reason: {error:#}"))?;
    let mut lines = refusal.lines.clone();
    lines.sort_unstable();
    assert_eq!((&refusal.graph, lines), (&graph.name, vec![3, 5, 6, 7, 8]));
    Ok(())
}
