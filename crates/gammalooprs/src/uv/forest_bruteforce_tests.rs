//! The spinneys and forests of GammaLoop's hedge-poset forest against
//! exhaustive enumerations (a brute-force oracle first written for an earlier,
//! parked implementation of the forest elements, rewritten against the forest's own
//! queries).
//!
//! For each scalar topology (built here from an edge list) and each of three
//! degree rules (power counting of a scalar integrand in four and in six
//! dimensions, and "everything divergent"):
//! - the classified spinneys (GammaLoop's enumeration of unions of cycles,
//!   classified by the rule through [`Spinney::with_scheme_and_degree`])
//!   equal the brute force over all subsets of internal lines: bridgeless,
//!   at least one loop, every connected component (vertex-disjoint) with a
//!   non-negative degree and a non-negative total degree;
//! - the forests of the unfolded hedge poset (the labels of the operations of
//!   every node's trace) equal the brute force over all sets of connected
//!   elements whose pairs are nested or vertex-disjoint, one node per forest.
//!
//! Only edge lists, vertex sets and set inclusion are used by the oracle; the
//! forest under test is the production `Wood::from_spinneys` + `unfold`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use eyre::Result;
use linnet::half_edge::subgraph::{InternalSubGraph, SuBitGraph, SubSetLike};

use crate::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::load_generic_model,
    uv::{
        ApproximationType, Spinney, UltravioletGraph, approx::CutStructure,
        hedge_poset::Wood as HedgePosetWood, settings::VakintSettings,
    },
};

/// A scalar topology: internal lines between vertices and the vertices that
/// carry one external leg each.
struct Topology {
    name: &'static str,
    lines: &'static [(usize, usize)],
    externals: &'static [usize],
}

const SUNSET: Topology = Topology {
    name: "two-loop sunset",
    lines: &[(0, 1), (0, 1), (0, 1)],
    externals: &[0, 1],
};
const KITE: Topology = Topology {
    name: "two-loop kite (overlapping)",
    lines: &[(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)],
    externals: &[0, 3],
};
const RAINBOW: Topology = Topology {
    name: "two-loop rainbow (nested)",
    lines: &[(0, 1), (1, 2), (1, 2), (2, 3), (0, 3)],
    externals: &[0, 3],
};
const LADDER: Topology = Topology {
    name: "three-loop ladder",
    lines: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (4, 5),
        (5, 6),
        (6, 7),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ],
    externals: &[0, 3, 4, 7],
};
const NESTED_CHAIN: Topology = Topology {
    name: "three-loop nested bubble chain",
    lines: &[
        (0, 1),
        (0, 2),
        (3, 1),
        (2, 3),
        (2, 4),
        (5, 3),
        (4, 5),
        (4, 5),
    ],
    externals: &[0, 1],
};
const DISJOINT_BUBBLES: Topology = Topology {
    name: "three-loop two disjoint bubbles",
    lines: &[
        (0, 2),
        (3, 1),
        (2, 3),
        (2, 3),
        (0, 4),
        (5, 1),
        (4, 5),
        (4, 5),
    ],
    externals: &[0, 1],
};
const MERCEDES: Topology = Topology {
    name: "three-loop Mercedes",
    lines: &[
        (0, 4),
        (4, 1),
        (0, 2),
        (0, 3),
        (1, 2),
        (1, 3),
        (2, 5),
        (5, 3),
    ],
    externals: &[4, 5],
};
const NESTED_CHAIN_FOUR: Topology = Topology {
    name: "four-loop nested chain of depth three",
    lines: &[
        (0, 1),
        (0, 2),
        (3, 1),
        (2, 3),
        (2, 4),
        (5, 3),
        (4, 5),
        (4, 6),
        (7, 5),
        (6, 7),
        (6, 7),
    ],
    externals: &[0, 1],
};
const DISJOINT_IN_THIRD_FOUR: Topology = Topology {
    name: "four-loop two disjoint subdivergences inside a third",
    lines: &[
        (0, 1),
        (0, 2),
        (3, 1),
        (2, 4),
        (5, 3),
        (4, 5),
        (4, 5),
        (2, 6),
        (7, 3),
        (6, 7),
        (6, 7),
    ],
    externals: &[0, 1],
};

/// The DOT text of a topology: lines get the edge ids `0..lines.len()`,
/// external legs the following ones; the chords of a spanning tree of the
/// lines carry the loop momenta (`lmb_id`); every degree attribute is zero,
/// so the forest's own pre-filter (`local_dod >= 0`) keeps every union of
/// cycles and the rule under test alone classifies.
fn dot(topology: &Topology) -> String {
    let vertices = topology
        .lines
        .iter()
        .flat_map(|&(a, b)| [a, b])
        .chain(topology.externals.iter().copied())
        .collect::<BTreeSet<_>>();
    let mut legs: BTreeMap<usize, usize> = BTreeMap::new();
    let mut next = |vertex: usize| {
        let leg = legs.entry(vertex).or_insert(0);
        *leg += 1;
        *leg - 1
    };
    let mut text = String::from("digraph topology {\n  num = \"1\";\n  projector = \"1\";\n");
    for vertex in &vertices {
        writeln!(text, "  v{vertex} [dod=\"0\" num=\"1\"];").unwrap();
    }
    for (offset, vertex) in topology.externals.iter().enumerate() {
        let id = topology.lines.len() + offset;
        let leg = next(*vertex);
        writeln!(text, "  ext{offset} [style=invis];").unwrap();
        if offset % 2 == 0 {
            writeln!(
                text,
                "  ext{offset} -> v{vertex} [id={id} dir=none sink=\"{{ufo_order:{leg}}}\" dod=\"0\" num=\"1\" particle=\"scalar_1\"];"
            )
            .unwrap();
        } else {
            writeln!(
                text,
                "  v{vertex} -> ext{offset} [id={id} dir=none source=\"{{ufo_order:{leg}}}\" dod=\"0\" num=\"1\" particle=\"scalar_1\"];"
            )
            .unwrap();
        }
    }
    let mut tree: BTreeMap<usize, usize> = vertices.iter().map(|&v| (v, v)).collect();
    let mut chords = 0;
    for (id, &(source, target)) in topology.lines.iter().enumerate() {
        let (a, b) = (next(source), next(target));
        let (ra, rb) = (find(&mut tree, source), find(&mut tree, target));
        let lmb = if ra == rb {
            chords += 1;
            format!(" lmb_id=\"{}\"", chords - 1)
        } else {
            tree.insert(ra, rb);
            String::new()
        };
        writeln!(
            text,
            "  v{source} -> v{target} [id={id} dir=none source=\"{{ufo_order:{a}}}\" sink=\"{{ufo_order:{b}}}\" dod=\"0\" num=\"1\" particle=\"scalar_1\"{lmb}];"
        )
        .unwrap();
    }
    text.push('}');
    text
}

fn graph_of(topology: &Topology, model: &Model) -> Result<Graph> {
    let text = dot(topology);
    let mut graphs: Vec<Graph> = text.as_str().into_finalized_runtime_graph(model)?;
    assert_eq!(graphs.len(), 1, "{}", topology.name);
    Ok(graphs.remove(0))
}

/// An internal line: its id and its two end vertices (as indices of the graph).
type Line = (usize, usize, usize);

fn lines_of(graph: &Graph) -> Vec<Line> {
    graph
        .underlying
        .iter_edges()
        .filter_map(|(pair, edge, _)| match pair {
            linnet::half_edge::involution::HedgePair::Paired { source, sink } => Some((
                usize::from(edge),
                usize::from(graph.underlying.node_id(source)),
                usize::from(graph.underlying.node_id(sink)),
            )),
            _ => None,
        })
        .collect()
}

/// The line ids of a subgraph.
fn line_ids(graph: &Graph, subgraph: &SuBitGraph) -> BTreeSet<usize> {
    graph
        .underlying
        .iter_edges_of(subgraph)
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, edge, _)| usize::from(edge))
        .collect()
}

fn find(parent: &mut BTreeMap<usize, usize>, v: usize) -> usize {
    let p = parent[&v];
    if p == v {
        return v;
    }
    let root = find(parent, p);
    parent.insert(v, root);
    root
}

/// The connected components (as line sets) of a set of lines.
fn components(lines: &[Line]) -> Vec<Vec<Line>> {
    let mut parent: BTreeMap<usize, usize> = BTreeMap::new();
    for &(_, a, b) in lines {
        parent.insert(a, a);
        parent.insert(b, b);
    }
    for &(_, a, b) in lines {
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        if ra != rb {
            parent.insert(ra, rb);
        }
    }
    let mut groups: BTreeMap<usize, Vec<Line>> = BTreeMap::new();
    for &line in lines {
        let root = find(&mut parent, line.1);
        groups.entry(root).or_default().push(line);
    }
    groups.into_values().collect()
}

fn vertices(lines: &[Line]) -> BTreeSet<usize> {
    lines.iter().flat_map(|&(_, a, b)| [a, b]).collect()
}

fn loops(lines: &[Line]) -> usize {
    lines.len() + components(lines).len() - vertices(lines).len()
}

/// Every line lies on a cycle of the set.
fn bridgeless(lines: &[Line]) -> bool {
    (0..lines.len()).all(|removed| {
        let rest: Vec<Line> = lines
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != removed)
            .map(|(_, line)| *line)
            .collect();
        let (_, a, b) = lines[removed];
        if a == b {
            return true;
        }
        components(&rest)
            .iter()
            .any(|component| vertices(component).is_superset(&BTreeSet::from([a, b])))
    })
}

/// A degree rule: of a connected or disconnected set of lines.
type Rule = fn(&[Line]) -> i32;

fn rules() -> [(&'static str, Rule); 3] {
    [
        ("D=4", |lines| {
            4 * loops(lines) as i32 - 2 * lines.len() as i32
        }),
        ("D=6", |lines| {
            6 * loops(lines) as i32 - 2 * lines.len() as i32
        }),
        ("all", |_| 0),
    ]
}

/// The brute force: all bridgeless subsets with a loop whose components and
/// total pass the rule.
fn brute_force_spinneys(all: &[Line], rule: Rule) -> BTreeSet<BTreeSet<usize>> {
    assert!(all.len() < 24, "brute force over {} lines", all.len());
    let mut found = BTreeSet::new();
    for mask in 1_u32..(1 << all.len()) {
        let subset: Vec<Line> = (0..all.len())
            .filter(|bit| mask & (1 << bit) != 0)
            .map(|bit| all[bit])
            .collect();
        if loops(&subset) == 0 || !bridgeless(&subset) || rule(&subset) < 0 {
            continue;
        }
        let parts = components(&subset);
        if parts.len() > 1 && parts.iter().any(|part| rule(part) < 0) {
            continue;
        }
        found.insert(subset.iter().map(|&(id, _, _)| id).collect());
    }
    found
}

/// The brute force: every set of connected elements whose pairs are nested
/// (line inclusion) or vertex-disjoint, enumerated by deciding for each
/// element in turn whether it joins (only when it is compatible with every
/// element chosen before).
fn brute_force_forests(
    elements: &[BTreeSet<usize>],
    all: &[Line],
) -> BTreeSet<BTreeSet<BTreeSet<usize>>> {
    let vertices_of = |ids: &BTreeSet<usize>| {
        vertices(
            &all.iter()
                .filter(|(id, _, _)| ids.contains(id))
                .copied()
                .collect::<Vec<_>>(),
        )
    };
    let compatible: Vec<Vec<bool>> = elements
        .iter()
        .map(|a| {
            elements
                .iter()
                .map(|b| {
                    a.is_subset(b) || b.is_subset(a) || vertices_of(a).is_disjoint(&vertices_of(b))
                })
                .collect()
        })
        .collect();
    fn extend(
        next: usize,
        chosen: &mut Vec<usize>,
        compatible: &[Vec<bool>],
        elements: &[BTreeSet<usize>],
        forests: &mut BTreeSet<BTreeSet<BTreeSet<usize>>>,
    ) {
        if next == elements.len() {
            forests.insert(chosen.iter().map(|&i| elements[i].clone()).collect());
            return;
        }
        extend(next + 1, chosen, compatible, elements, forests);
        if chosen.iter().all(|&i| compatible[i][next]) {
            chosen.push(next);
            extend(next + 1, chosen, compatible, elements, forests);
            chosen.pop();
        }
    }
    let mut forests = BTreeSet::new();
    extend(0, &mut Vec::new(), &compatible, elements, &mut forests);
    forests
}

/// GammaLoop's classified spinneys of `graph` under `rule` (the forest's own
/// enumeration of unions of cycles and its spinney constructor).
fn classified(graph: &Graph, all: &[Line], rule: Rule) -> Vec<Spinney> {
    let root = graph.full_filter();
    let lines_in = |subgraph: &SuBitGraph| {
        let ids = line_ids(graph, subgraph);
        all.iter()
            .filter(|(id, _, _)| ids.contains(id))
            .copied()
            .collect::<Vec<_>>()
    };
    graph
        .spinneys(&root)
        .into_iter()
        .filter(|spinney| !spinney.filter.is_empty())
        .filter_map(|spinney: InternalSubGraph| {
            let degree = rule(&lines_in(&spinney.filter));
            Spinney::with_scheme_and_degree(
                spinney,
                graph,
                &graph.loop_momentum_basis,
                ApproximationType::PolePart,
                degree,
                &|component| rule(&lines_in(component)),
            )
            .unwrap()
        })
        .collect()
}

/// The forests of the unfolded hedge poset built from `spinneys`: for every
/// node, the line sets of the operations of its trace.
fn unfolded_forests(graph: &Graph, spinneys: Vec<Spinney>) -> Vec<BTreeSet<BTreeSet<usize>>> {
    let wood = HedgePosetWood::from_spinneys(
        spinneys,
        graph,
        CutStructure::empty(graph),
        &VakintSettings::default(),
    );
    let forests = wood.unfold();
    forests
        .graph
        .iter_nodes()
        .map(|(_, _, operation)| {
            let mut forest = BTreeSet::new();
            for level in operation.key.iter_levels_top_down() {
                for op in level.iter_leaf_ops() {
                    forest.insert(line_ids(graph, &op.order));
                }
            }
            forest
        })
        .collect()
}

/// Spinneys and forests of one graph under every rule against the brute
/// forces; returns `(rule, spinneys, forests)` counts.
fn check_graph(name: &str, graph: &Graph) -> Vec<(&'static str, usize, usize)> {
    let all = lines_of(graph);
    let mut counts = Vec::new();
    for (label, rule) in rules() {
        let context = format!("{name} with degree {label}");
        let spinneys = classified(graph, &all, rule);
        let found: BTreeSet<BTreeSet<usize>> = spinneys
            .iter()
            .map(|spinney| line_ids(graph, spinney.filter()))
            .collect();
        assert_eq!(
            found.len(),
            spinneys.len(),
            "{context}: no duplicate spinney"
        );
        let expected = brute_force_spinneys(&all, rule);
        assert_eq!(found, expected, "{context}: spinneys");

        let elements: Vec<BTreeSet<usize>> = expected
            .iter()
            .filter(|ids| {
                let lines: Vec<Line> = all
                    .iter()
                    .filter(|(id, _, _)| ids.contains(id))
                    .copied()
                    .collect();
                components(&lines).len() == 1
            })
            .cloned()
            .collect();
        let forests = unfolded_forests(graph, spinneys);
        let as_set: BTreeSet<BTreeSet<BTreeSet<usize>>> = forests.iter().cloned().collect();
        assert_eq!(
            as_set.len(),
            forests.len(),
            "{context}: one node per forest"
        );
        let expected_forests = brute_force_forests(&elements, &all);
        assert_eq!(as_set, expected_forests, "{context}: forests");
        counts.push((label, found.len(), forests.len()));
    }
    eprintln!("{name}: (degree, spinneys, forests) {counts:?}");
    counts
}

fn check_topologies(topologies: &[&Topology]) -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    for topology in topologies {
        let graph = graph_of(topology, &model)?;
        assert_eq!(
            lines_of(&graph).len(),
            topology.lines.len(),
            "{}",
            topology.name
        );
        let counts = check_graph(topology.name, &graph);
        assert!(
            counts.iter().any(|&(_, _, forests)| forests > 2),
            "{}: some rule has a non-trivial forest",
            topology.name
        );
    }
    Ok(())
}

#[test]
fn two_loop_topologies_match_the_brute_force() -> Result<()> {
    check_topologies(&[&SUNSET, &KITE, &RAINBOW])
}

#[test]
fn three_loop_topologies_match_the_brute_force() -> Result<()> {
    check_topologies(&[&LADDER, &NESTED_CHAIN, &DISJOINT_BUBBLES, &MERCEDES])
}

#[test]
fn four_loop_topologies_match_the_brute_force() -> Result<()> {
    check_topologies(&[&NESTED_CHAIN_FOUR, &DISJOINT_IN_THIRD_FOUR])
}

/// The generated two-loop two-point graphs of the scalar model (FeynKit, 497
/// graphs), every degree attribute set to zero so that the rule alone
/// classifies.
#[test]
#[ignore = "slow: brute force over the 497 generated two-loop scalar graphs (about 90 s)"]
fn generated_two_loop_scalar_graphs_match_the_brute_force() -> Result<()> {
    use feynkit_generator::{GenerationFilter, GenerationOptions, Process};
    use symbolica::atom::Atom;

    use crate::feyngen::feynkit::FeynmanDiagramGammaLoopExt;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let options = GenerationOptions::default()
        .with_loop_count(2, 2)?
        .projector(Atom::one())
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .allow_self_loops(false)
        .threads(1);
    let generated = Process::new(["scalar_1"], ["scalar_1"])
        .generate_diagrams(std::sync::Arc::new(model.clone()), &options)?;
    let mut checked = 0;
    for diagram in generated.diagrams {
        let mut graph = diagram.to_gamma_loop_graph(None, true)?;
        for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
            *vertex.dod = 0;
        }
        let edges: Vec<_> = graph
            .underlying
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .collect();
        for edge in edges {
            *graph.underlying[edge].dod = 0;
        }
        check_graph(&format!("generated {}", graph.name), &graph);
        checked += 1;
    }
    eprintln!("generated two-loop scalar graphs checked: {checked}");
    assert!(
        checked >= 2,
        "the scalar model generates two-loop two-point graphs"
    );
    Ok(())
}
