//! Tests for R* cut selection and root momentum routing under [`RStarDotPolicy`].
//!
//! * structure: the root dot key, the merged lines of a root (QED and QCD
//!   two-point graphs, a four-gluon external vertex, adjacent external
//!   vertices, self-loops, a cycle, no externals), the policy switches, and
//!   that every policy builds a plan on every generated graph without a panic
//!   (Automatic = Legacy at one to four loops, no choice on a proper support
//!   or with an explicit mark);
//! * invariance (BLIND: no value is printed, also not on failure): three- and
//!   four-loop QED photon self-energies (massless `d`, photon vertex only)
//!   whose cut and / or root route the
//!   dot-scored policy changes give the same counterterm under `Automatic`
//!   (the legacy choice at these loop counts) and `DotScored`; a perturbed
//!   copy does not compare equal (negative control);
//! * the plan and root route for the six-loop QED graph `Q_L6_03796`. The
//!   legacy cut is the photon line 14 with a four-line, four-dot root
//!   (`triangle:N1`); the default policy cuts a B chain (seven more R* terms)
//!   to a three-line, three-dot root (`triangle:N59`).

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use eyre::{Result, ensure, eyre};
use feynkit_generator::{
    FeynmanDiagramRulesExt, GenerationFilter, GenerationOptions, NumeratorGrouping, Process,
    VertexSelector,
};
use linnet::half_edge::{
    involution::{EdgeIndex, HedgePair},
    subgraph::{SuBitGraph, SubSetLike},
};
use symbolica::atom::{Atom, AtomCore, AtomView};
use vakint::Vakint;

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    finalized_runtime_dot,
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::{GS, load_generic_model},
    uv::{UVgenerationSettings, UltravioletGraph},
};

use super::{
    DEFAULT_DOT_BUDGET, DOT_POLICY_MIN_LOOPS, RStarDotPolicy, RStarPlan, RootDotKey,
    expression::RStarIntegrand,
    plan::{full_support, parse_dot_budget, parse_dot_policy, with_rstar_dot_policy},
    recursive_tests::{colour_factored, load},
    routing::{RootLines, root_route_edges},
    tests::{canonical_tensor, settings},
};

const AUTOMATIC: RStarDotPolicy = RStarDotPolicy::Automatic;
const DOT_SCORED: RStarDotPolicy = RStarDotPolicy::DotScored;
const LEGACY: RStarDotPolicy = RStarDotPolicy::Legacy;

fn with_policy<T>(policy: RStarDotPolicy, f: impl FnOnce() -> T) -> T {
    with_rstar_dot_policy(policy, DEFAULT_DOT_BUDGET, f)
}

/// The bare root's numerator, as the evaluation routes it (no closure).
fn root_numerator(graph: &Graph, support: &SuBitGraph) -> Result<Atom> {
    let empty: SuBitGraph = graph.empty_subgraph();
    Ok(graph
        .numerator(support, &empty)
        .to_d_dim(GS.dim)
        .get_single_atom()?)
}

/// The plan of `policy` and its root route `(interior lines, root path)`.
fn plan_and_route(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    policy: RStarDotPolicy,
) -> Result<(RStarPlan, Option<(usize, Vec<EdgeIndex>)>)> {
    with_policy(policy, || {
        let plan = RStarPlan::with_automatic_edge(graph, model, settings)?;
        let numerator = root_numerator(graph, &plan.support)?;
        let route = root_route_edges(
            graph,
            &plan.support,
            plan.marked_edge,
            Some(numerator.as_view()),
        )?;
        Ok((plan, route))
    })
}

/// External vertices of a graph (one per external leg).
fn external_nodes(graph: &Graph) -> Vec<usize> {
    graph
        .iter_edges()
        .filter_map(|(pair, _, _)| match pair {
            HedgePair::Unpaired { hedge, .. } => Some(graph.node_id(hedge).0),
            _ => None,
        })
        .collect()
}

fn generate(
    model: &Model,
    process: ([i64; 1], [i64; 1]),
    loops: usize,
    rules: &[&str],
) -> Result<Vec<Graph>> {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)?
        .max_vertices(2 * loops + 2)
        .allow_self_loops(false)
        .projector(Atom::one())
        .numerator_grouping(NumeratorGrouping::None)
        .with_graph_filter(GenerationFilter::VertexAllow(
            rules
                .iter()
                .map(|rule| VertexSelector::Name((*rule).into()))
                .collect(),
        ))
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .threads(1);
    let generated =
        Process::new(process.0, process.1).generate_diagrams(Arc::new(model.clone()), &options)?;
    generated
        .diagrams
        .into_iter()
        .map(|diagram| Ok(diagram.to_gamma_loop_graph(None, true)?))
        .collect()
}

// ------------------------------------------------------------------------------------------------
// structure
// ------------------------------------------------------------------------------------------------

#[test]
fn root_dot_key_follows_the_dot_model() {
    // (C, I) -> (dots, lgl, mdk, nds)
    for (c, i, dots, lgl, nds) in [
        (2, 2, 4, 4, 16),
        (1, 3, 3, 3, 14),
        (1, 2, 3, 3, 8),
        (1, 0, 2, 1, 2),
        (2, 0, 4, 2, 4),
        (0, 0, 0, 0, 1),
        (0, 3, 2, 2, 7),
    ] {
        let key = RootDotKey::new(c, i);
        assert_eq!(
            (key.dots, key.lgl, key.mdk, key.nds),
            (dots, lgl, lgl, nds),
            "C={c} I={i}"
        );
        assert_eq!((key.chains, key.interior), (c as u64, i as u64));
    }
    // a four-line group needs both chains, hence four dots: ordering by the dot
    // degree first never keeps a four-line group that the line order removes
    for c in 0..=3usize {
        for i in 0..=6usize {
            let key = RootDotKey::new(c, i);
            if key.lgl >= 4 && c <= 2 {
                assert_eq!(key.dots, 4);
            }
            assert!(key.dots <= key.lgl.max(2) + 2);
        }
    }
    // no overflow on absurd inputs
    let key = RootDotKey::new(80, usize::MAX / 2);
    assert_eq!(key.nds, u64::MAX);
    assert!(RootDotKey::new(1, 2) < RootDotKey::new(2, 0));
}

#[test]
fn dot_policy_parses_the_environment_syntax() {
    use std::env::VarError;
    assert_eq!(parse_dot_policy(Err(&VarError::NotPresent)), Ok(AUTOMATIC));
    assert_eq!(parse_dot_policy(Ok("auto")), Ok(AUTOMATIC));
    assert_eq!(parse_dot_policy(Ok("off")), Ok(LEGACY));
    assert_eq!(parse_dot_policy(Ok("on")), Ok(DOT_SCORED));
    assert!(parse_dot_policy(Ok("1")).is_err());
    assert!(parse_dot_policy(Ok("")).is_err());
    assert_eq!(
        parse_dot_budget(Err(&VarError::NotPresent)),
        Ok(DEFAULT_DOT_BUDGET)
    );
    assert_eq!(DEFAULT_DOT_BUDGET, 7);
    assert_eq!(DOT_POLICY_MIN_LOOPS, 5);
    assert_eq!(parse_dot_budget(Ok("0")), Ok(0));
    assert_eq!(parse_dot_budget(Ok(" 12 ")), Ok(12));
    assert!(parse_dot_budget(Ok("-1")).is_err());
    assert!(parse_dot_budget(Ok("seven")).is_err());
    // the process default needs no variable
    assert_eq!(super::rstar_dot_policy().ok(), Some(AUTOMATIC));
    assert_eq!(super::rstar_dot_budget().ok(), Some(DEFAULT_DOT_BUDGET));
    assert_eq!(
        with_rstar_dot_policy(DOT_SCORED, 3, || (
            super::rstar_dot_policy().ok(),
            super::rstar_dot_budget().ok()
        )),
        (Some(DOT_SCORED), Some(3))
    );
    assert_eq!(super::rstar_dot_policy().ok(), Some(AUTOMATIC));
}

/// `|C|` of every internal edge, by edge id.
fn chains_by_edge(graph: &Graph) -> BTreeMap<usize, usize> {
    let support = full_support(graph);
    let lines = RootLines::new(graph, &support, &graph.dummy_less_full_crown(&support));
    graph
        .iter_edges_of(&support)
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, edge, _)| (usize::from(edge), lines.chains_without(edge)))
        .collect()
}

#[test]
fn root_lines_cover_the_edge_cases() -> Result<()> {
    test_initialise()?;
    // Two-loop QED-like scalar self-energy: chains A-B-C (B external) and D-E-F
    // (E external), the cut 0 inside the first chain.
    let two_chains: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> B:0 [id=7 sink="{ufo_order:0}"];
            E:1 -> e [id=8 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:1}"];
            B -> C [id=1 source="{ufo_order:2}" sink="{ufo_order:0}"];
            C -> F [id=2 source="{ufo_order:1}" sink="{ufo_order:0}"];
            D -> E [id=3 source="{ufo_order:0}" sink="{ufo_order:1}"];
            E -> F [id=4 source="{ufo_order:2}" sink="{ufo_order:1}"];
            A -> D [id=5 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> C [id=6 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
            D -> F [id=9 lmb_id=2 source="{ufo_order:2}" sink="{ufo_order:2}"];
        }, "scalars"
    )?;
    let c = chains_by_edge(&two_chains);
    assert_eq!(c[&0], 1);
    assert_eq!(c[&1], 1);
    assert_eq!(c[&3], 1);
    assert_eq!(c[&4], 1);
    for edge in [2, 5, 6, 9] {
        assert_eq!(c[&edge], 2, "edge {edge}");
    }
    // Adjacent external vertices: one chain A-B-C-D through both.
    let adjacent: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> B:0 [id=5 sink="{ufo_order:0}"];
            C:1 -> e [id=6 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:1}"];
            B -> C [id=1 source="{ufo_order:2}" sink="{ufo_order:1}"];
            C -> D [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"];
            A -> D [id=3 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> D [id=4 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
        }, "scalars"
    )?;
    let c = chains_by_edge(&adjacent);
    assert_eq!((c[&0], c[&1], c[&2], c[&3], c[&4]), (0, 0, 0, 1, 1));
    // One-loop bubble: the whole cycle is one chain through both externals.
    let bubble: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=2 sink="{ufo_order:0}"];
            B:1 -> e [id=3 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            B -> A [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
        }, "scalars"
    )?;
    assert_eq!(
        chains_by_edge(&bubble).into_values().collect::<Vec<_>>(),
        [0, 0]
    );
    // Both legs at one vertex of three propagators, a self-loop elsewhere: no chain.
    let tadpole: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=4 sink="{ufo_order:0}"];
            A:1 -> e [id=5 source="{ufo_order:1}"];
            A -> B [id=0 source="{ufo_order:2}" sink="{ufo_order:0}"];
            B -> A [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:3}"];
            B -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:3}"];
            A -> B [id=3 lmb_id=2 source="{ufo_order:4}" sink="{ufo_order:4}"];
        }, "scalars"
    )?;
    assert!(chains_by_edge(&tadpole).values().all(|&c| c == 0));
    // No route without two boundary vertices: no panic, an empty route.
    let support = full_support(&tadpole);
    for policy in [AUTOMATIC, DOT_SCORED, LEGACY] {
        let route = with_policy(policy, || {
            root_route_edges(&tadpole, &support, EdgeIndex::from(0), None)
        })?;
        assert!(route.is_none_or(|(interior, _)| interior == 0));
    }
    Ok(())
}

/// QCD two-point graphs: a gluon at a four-gluon vertex has no chain; at a
/// three-gluon or ghost vertex it has one.
#[test]
fn qcd_external_vertex_chains() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let mut four_valent = 0;
    let mut chains_seen = BTreeSet::new();
    for graph in generate(&model, ([21], [21]), 2, &["V_36", "V_37", "V_35"])? {
        let support = full_support(&graph);
        let externals = graph.dummy_less_full_crown(&support);
        let lines = RootLines::new(&graph, &support, &externals);
        let degree = |node: usize| {
            graph
                .iter_edges_of(&support)
                .filter_map(|(pair, _, _)| match pair {
                    HedgePair::Paired { source, sink } => Some(
                        usize::from(graph.node_id(source).0 == node)
                            + usize::from(graph.node_id(sink).0 == node),
                    ),
                    _ => None,
                })
                .sum::<usize>()
        };
        let nodes = external_nodes(&graph);
        let expected = nodes
            .iter()
            .filter(|&&node| degree(node) == 2)
            .count()
            .min(2);
        four_valent += nodes.iter().filter(|&&node| degree(node) == 3).count();
        // an edge outside every chain sees all chains (adjacent externals share one)
        let most = graph
            .iter_edges_of(&support)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| lines.chains_without(edge))
            .max()
            .unwrap_or(0);
        assert!(most <= expected, "{}: {most} > {expected}", graph.name);
        chains_seen.insert(most);
    }
    assert!(
        four_valent > 0,
        "no gluon self-energy with a four-gluon external vertex"
    );
    assert!(chains_seen.contains(&0) || chains_seen.contains(&1));
    assert!(chains_seen.contains(&2));
    Ok(())
}

/// Every policy builds a plan for every generated two-point graph of one to
/// four loops without a panic; below six loops `Automatic` is the legacy
/// choice and route; no choice is made on a proper support or for an
/// explicit mark; the dot-scored choice stays within the budget.
#[test]
fn every_policy_plans_qed_and_qcd_two_point_graphs() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let settings = settings();
    let mut sets = Vec::new();
    for loops in 1..=3 {
        sets.push((
            "QED photon",
            generate(&model, ([22], [22]), loops, &["V_98"])?,
        ));
    }
    sets.push((
        "QED photon L4",
        generate(&model, ([22], [22]), 4, &["V_98"])?
            .into_iter()
            .take(12)
            .collect(),
    ));
    for loops in 1..=2 {
        sets.push((
            "QCD gluon",
            generate(&model, ([21], [21]), loops, &["V_36", "V_37", "V_35"])?,
        ));
        sets.push((
            "QCD ghost",
            generate(
                &model,
                ([9_000_005], [9_000_005]),
                loops,
                &["V_36", "V_37", "V_35"],
            )?,
        ));
    }
    let mut switched = 0;
    let mut graphs = 0;
    for (label, set) in &sets {
        for graph in set {
            graphs += 1;
            let (legacy, legacy_route) = plan_and_route(graph, &model, &settings, LEGACY)?;
            let (automatic, automatic_route) = plan_and_route(graph, &model, &settings, AUTOMATIC)?;
            let (dot, dot_route) = plan_and_route(graph, &model, &settings, DOT_SCORED)?;
            assert_eq!(
                automatic.marked_edge, legacy.marked_edge,
                "{label} {}",
                graph.name
            );
            assert_eq!(automatic_route, legacy_route, "{label} {}", graph.name);
            assert!(automatic.dot_choice.is_none() && legacy.dot_choice.is_none());
            let choice = dot
                .dot_choice
                .as_ref()
                .ok_or_else(|| eyre!("{label} {}: no dot choice", graph.name))?;
            assert_eq!(choice.legacy, legacy.marked_edge);
            let cost = |plan: &RStarPlan| plan.estimated_cost(graph);
            assert_eq!(
                cost(&dot).max_reduction_loops,
                cost(&legacy).max_reduction_loops
            );
            assert!(cost(&dot).terms() <= cost(&legacy).terms() + DEFAULT_DOT_BUDGET);
            let best = choice
                .candidates
                .iter()
                .find(|c| c.edge == dot.marked_edge)
                .unwrap();
            assert!(choice.candidates.iter().all(|c| c.key >= best.key));
            if let Some((interior, _)) = &dot_route {
                assert_eq!(
                    *interior as u64, best.key.interior,
                    "{label} {}",
                    graph.name
                );
            }
            switched +=
                usize::from(dot.marked_edge != legacy.marked_edge || dot_route != legacy_route);
            // explicit mark and proper support: never a choice
            let explicit = with_policy(DOT_SCORED, || {
                RStarPlan::new(graph, &model, dot.marked_edge, &settings)
            })?;
            assert!(explicit.dot_choice.is_none());
        }
    }
    assert!(
        graphs > 20 && switched > 0,
        "{graphs} graphs, {switched} switched"
    );
    // a proper support (a UV child root): the legacy choice under every policy
    let mut proper = 0;
    for graph in sets.iter().flat_map(|(_, set)| set) {
        let plan = with_policy(LEGACY, || {
            RStarPlan::with_automatic_edge(graph, &model, &settings)
        })?;
        for call in plan
            .counterterms
            .iter()
            .filter(|call| call.argument.loops > 0)
        {
            let support = &call.argument.support;
            if !graph.is_connected(support) || !graph.bridges_of(support).is_empty() {
                continue;
            }
            let legacy = with_policy(LEGACY, || {
                RStarPlan::for_support(graph, &model, support, &settings)
            })?;
            let dot = with_policy(DOT_SCORED, || {
                RStarPlan::for_support(graph, &model, support, &settings)
            })?;
            assert!(dot.dot_choice.is_none());
            assert_eq!(dot.marked_edge, legacy.marked_edge);
            proper += 1;
        }
        if proper >= 8 {
            break;
        }
    }
    assert!(proper > 0, "no proper support tested");
    Ok(())
}

// ------------------------------------------------------------------------------------------------
// invariance (blind)
// ------------------------------------------------------------------------------------------------

/// The counterterm on the physical kinematics Q(0) = Q(1), canonical tensor.
fn physical_counterterm(
    plan: &RStarPlan,
    graph: &Graph,
    model: &Model,
    vakint: &Vakint,
    settings: &UVgenerationSettings,
) -> Result<Atom> {
    let (_, routing) =
        RStarIntegrand::physical_external_routing(graph, &graph.external_filter::<SuBitGraph>())?;
    let value = plan.counterterm(graph, model, vakint, settings)?;
    canonical_tensor(&value.replace_multiple(&routing))
}

/// The first summand of `value` doubled (the negative control).
fn perturbed(value: &Atom) -> Atom {
    match value.as_view() {
        AtomView::Add(sum) => {
            let mut terms: Vec<Atom> = sum.iter().map(|t| t.to_owned()).collect();
            terms[0] = &terms[0] * Atom::num(2);
            Atom::add_many(terms.iter())
        }
        _ => value * Atom::num(2),
    }
}

/// Among the generated QED photon self-energies of `loops` loops, the one
/// whose dot-scored cut and route both differ from the legacy ones (else the
/// first whose cut or route differs) with the fewest R* terms. The fermion is
/// the massless `d` of `sm` coupled only through its photon vertex `V_71`
/// (R* needs a massless graph; the `sm` electron is massive): QED with one
/// massless flavour.
fn switching_photon_self_energy(
    model: &Model,
    settings: &UVgenerationSettings,
    loops: usize,
) -> Result<(Graph, bool, bool)> {
    let mut best: Option<((bool, usize), Graph, bool, bool)> = None;
    for graph in generate(model, ([22], [22]), loops, &["V_71"])? {
        let (legacy, legacy_route) = plan_and_route(&graph, model, settings, AUTOMATIC)?;
        let (dot, dot_route) = plan_and_route(&graph, model, settings, DOT_SCORED)?;
        let cut = dot.marked_edge != legacy.marked_edge;
        let route = dot_route.as_ref().map(|r| &r.1) != legacy_route.as_ref().map(|r| &r.1);
        if !(cut || route) {
            continue;
        }
        let rank = (
            !(cut && route),
            legacy.estimated_cost(&graph).terms() + dot.estimated_cost(&graph).terms(),
        );
        if best.as_ref().is_none_or(|(b, ..)| rank < *b) {
            best = Some((rank, graph, cut, route));
        }
    }
    best.map(|(_, graph, cut, route)| (graph, cut, route))
        .ok_or_else(|| eyre!("no {loops}-loop QED photon self-energy changes under the dot policy"))
}

fn assert_dot_policy_invariant(loops: usize) -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let settings = settings();
    let vakint = Vakint::new()?;
    let (graph, cut, route) = switching_photon_self_energy(&model, &settings, loops)?;
    assert!(cut || route);
    let automatic = with_policy(AUTOMATIC, || -> Result<Atom> {
        let plan = RStarPlan::with_automatic_edge(&graph, &model, &settings)?;
        ensure!(
            plan.dot_choice.is_none(),
            "Automatic made a dot choice at {loops} loops"
        );
        physical_counterterm(&plan, &graph, &model, &vakint, &settings)
    })?;
    let dot_scored = with_policy(DOT_SCORED, || -> Result<Atom> {
        let plan = RStarPlan::with_automatic_edge(&graph, &model, &settings)?;
        ensure!(plan.dot_choice.is_some(), "DotScored made no dot choice");
        physical_counterterm(&plan, &graph, &model, &vakint, &settings)
    })?;
    // blind: only booleans leave this function
    let nonzero = !automatic.is_zero();
    let equal = (&automatic - &dot_scored).expand().is_zero();
    let control = (&automatic - perturbed(&dot_scored)).expand().is_zero();
    assert!(nonzero, "the {loops}-loop counterterm is zero (no test)");
    assert!(
        equal,
        "Automatic and DotScored differ at {loops} loops (values withheld)"
    );
    assert!(
        !control,
        "the negative control compared equal at {loops} loops"
    );
    Ok(())
}

#[test]
fn three_loop_qed_photon_self_energy_is_dot_policy_invariant() -> Result<()> {
    assert_dot_policy_invariant(3)
}

#[test]
fn four_loop_qed_photon_self_energy_is_dot_policy_invariant() -> Result<()> {
    assert_dot_policy_invariant(4)
}

// ------------------------------------------------------------------------------------------------
// six loops, structure only (blind)
// ------------------------------------------------------------------------------------------------

/// Numerator-free graph. Strip the interfaces, apply the Feynman rules,
/// restore the interfaces and factor out the colour.
const QED_SIX_LOOP_FRAME: &str = include_str!("testdata/rstar_dot/q-l6-03796.frame.dot");

/// Each DOT attribute span gives the start, end after the closing quote,
/// value start and value end.
fn attr_spans(dot: &str, attr: &str) -> Result<Vec<(usize, usize, usize, usize)>> {
    let bytes = dot.as_bytes();
    let needle = format!("{attr}=\"");
    let mut out = vec![];
    let mut from = 0;
    while let Some(found) = dot[from..].find(&needle) {
        let at = from + found;
        let begins = (at >= 1 && bytes[at - 1] == b'[') || (at >= 2 && &bytes[at - 2..at] == b", ");
        let value = at + needle.len();
        let mut j = value;
        loop {
            ensure!(j < bytes.len(), "unterminated {attr} value");
            match bytes[j] {
                b'\\' => j += 2,
                b'"' => break,
                _ => j += 1,
            }
        }
        if begins {
            out.push((at, j + 1, value, j));
        }
        from = j + 1;
    }
    Ok(out)
}

fn strip_attr(dot: &str, attr: &str) -> Result<String> {
    let bytes = dot.as_bytes();
    let mut out = String::with_capacity(dot.len());
    let mut last = 0;
    for (start, end, _, _) in attr_spans(dot, attr)? {
        if bytes[start - 1] == b'[' || start < last + 2 {
            out.push_str(&dot[last..start]);
            last = if dot[end..].starts_with(", ") {
                end + 2
            } else {
                end
            };
        } else {
            out.push_str(&dot[last..start - 2]);
            last = end;
        }
    }
    out.push_str(&dot[last..]);
    Ok(out)
}

fn splice_attr(dot: &str, attr: &str, values: &[String]) -> Result<String> {
    let spans = attr_spans(dot, attr)?;
    ensure!(
        spans.len() == values.len(),
        "{} {attr} attributes, {} values",
        spans.len(),
        values.len()
    );
    let mut out = String::with_capacity(dot.len());
    let mut last = 0;
    for ((_, _, start, end), new) in spans.iter().zip(values) {
        out.push_str(&dot[last..*start]);
        out.push_str(new);
        last = *end;
    }
    out.push_str(&dot[last..]);
    Ok(out)
}

/// A numerator-free inventory frame as the beta loader rebuilds it, colour factored.
pub(super) fn graph_of_frame(frame: &str) -> Result<(Graph, Arc<Model>)> {
    let interfaces = attr_spans(frame, "num_interface")?
        .into_iter()
        .map(|(_, _, start, end)| frame[start..end].to_owned())
        .collect::<Vec<_>>();
    let topology = load(&strip_attr(frame, "num_interface")?)?;
    let rebuilt = topology
        .apply_feynman_rules()
        .map_err(|error| eyre!("apply_feynman_rules: {error}"))?
        .to_dot()
        .map_err(|error| eyre!("to_dot: {error}"))?;
    let diagram = colour_factored(&load(&splice_attr(
        &rebuilt,
        "num_interface",
        &interfaces,
    )?)?)?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    Ok((graph, diagram.model_arc()))
}

/// The cut core of the bare root: the merged lines (two-valent vertices
/// joined) without the line of `marked`; its ends are the external vertices
/// `s`, `t`. `(vertices, lines, s, t)` with vertices renumbered from 0.
pub(super) fn cut_core(
    graph: &Graph,
    marked: EdgeIndex,
) -> (usize, Vec<(usize, usize)>, usize, usize) {
    let support = full_support(graph);
    let edges: Vec<(EdgeIndex, usize, usize)> = graph
        .iter_edges_of(&support)
        .filter_map(|(pair, edge, _)| match pair {
            HedgePair::Paired { source, sink } => {
                Some((edge, graph.node_id(source).0, graph.node_id(sink).0))
            }
            _ => None,
        })
        .collect();
    let mut incident: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, &(_, u, v)) in edges.iter().enumerate() {
        incident.entry(u).or_default().push(i);
        incident.entry(v).or_default().push(i);
    }
    let two = |x: usize| incident[&x].len() == 2;
    let mut seen = vec![false; edges.len()];
    let mut lines = Vec::new();
    let mut marked_line = None;
    for start in 0..edges.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut members = vec![start];
        let mut ends = [edges[start].1, edges[start].2];
        for side in 0..2 {
            let mut last = start;
            while two(ends[side]) {
                let Some(&next) = incident[&ends[side]]
                    .iter()
                    .find(|&&j| j != last && !seen[j])
                else {
                    break;
                };
                seen[next] = true;
                members.push(next);
                let (_, a, b) = edges[next];
                ends[side] = if a == ends[side] { b } else { a };
                last = next;
            }
        }
        if members.iter().any(|&i| edges[i].0 == marked) {
            marked_line = Some(ends);
        } else {
            lines.push(ends);
        }
    }
    let [s, t] = marked_line.expect("the marked edge is a propagator of the support");
    let mut ids = BTreeMap::new();
    for &x in lines.iter().flatten().chain([&s, &t]) {
        let next = ids.len();
        ids.entry(x).or_insert(next);
    }
    (
        ids.len(),
        lines.iter().map(|[a, b]| (ids[a], ids[b])).collect(),
        ids[&s],
        ids[&t],
    )
}

/// Whether two p-integral graphs are isomorphic with their external vertex pair mapped to each other.
pub(super) fn same_p_topology(
    a: (usize, &[(usize, usize)], usize, usize),
    b: (usize, &[(usize, usize)], usize, usize),
) -> bool {
    let (n, la, sa, ta) = a;
    let (m, lb, sb, tb) = b;
    if n != m || la.len() != lb.len() {
        return false;
    }
    let matrix = |lines: &[(usize, usize)]| {
        let mut x = vec![vec![0usize; n]; n];
        for &(u, v) in lines {
            x[u][v] += 1;
            if u != v {
                x[v][u] += 1;
            }
        }
        x
    };
    let (ma, mb) = (matrix(la), matrix(lb));
    let degree = |x: &Vec<Vec<usize>>, v: usize| x[v].iter().sum::<usize>() + x[v][v];
    let external = |v: usize, s: usize, t: usize| v == s || v == t;
    fn extend(
        map: &mut Vec<Option<usize>>,
        used: &mut Vec<bool>,
        k: usize,
        ok: &dyn Fn(usize, usize, &[Option<usize>]) -> bool,
    ) -> bool {
        if k == map.len() {
            return true;
        }
        for target in 0..map.len() {
            if used[target] || !ok(k, target, map) {
                continue;
            }
            map[k] = Some(target);
            used[target] = true;
            if extend(map, used, k + 1, ok) {
                return true;
            }
            map[k] = None;
            used[target] = false;
        }
        false
    }
    let ok = |k: usize, target: usize, map: &[Option<usize>]| {
        external(k, sa, ta) == external(target, sb, tb)
            && degree(&ma, k) == degree(&mb, target)
            && ma[k][k] == mb[target][target]
            && (0..k).all(|j| ma[k][j] == mb[target][map[j].unwrap()])
    };
    extend(&mut vec![None; n], &mut vec![false; n], 0, &ok)
}

/// `triangle:N1` (pres 39) and `triangle:N59` (pres 36) of the five-loop package
/// (vk5l-s12349d-r3c1 p-library-1-5, `topology/p-topologies.json` sha256
/// f12e28fa…, nodes 1 and 59; names from the stage-2 top map, sha256 ed442bde…).
const TRIANGLE_N1: [(usize, usize); 14] = [
    (0, 1),
    (0, 7),
    (0, 9),
    (1, 6),
    (1, 9),
    (2, 3),
    (2, 5),
    (2, 8),
    (3, 4),
    (3, 8),
    (4, 6),
    (4, 7),
    (5, 6),
    (5, 7),
];
const TRIANGLE_N59: [(usize, usize); 14] = [
    (0, 7),
    (0, 8),
    (0, 9),
    (1, 5),
    (1, 6),
    (1, 9),
    (2, 5),
    (2, 6),
    (2, 8),
    (3, 4),
    (3, 6),
    (3, 7),
    (4, 5),
    (4, 7),
];

#[test]
fn six_loop_qed_root_drops_from_four_to_three_dotted_lines() -> Result<()> {
    test_initialise()?;
    let (graph, model) = graph_of_frame(QED_SIX_LOOP_FRAME)?;
    let uv = super::recursive_tests::settings();
    let support = full_support(&graph);
    assert_eq!(graph.n_loops(&support), 6);
    // legacy (GAMMALOOP_RSTAR_DOT_POLICY=off): the photon line 14, its q-path through it
    let (legacy, legacy_route) = plan_and_route(&graph, &model, &uv, LEGACY)?;
    assert_eq!(usize::from(legacy.marked_edge), 14);
    assert!(legacy.dot_choice.is_none());
    let legacy_cost = legacy.estimated_cost(&graph);
    assert_eq!(legacy_cost.max_reduction_loops, DOT_POLICY_MIN_LOOPS);
    let (_, legacy_path) = legacy_route
        .clone()
        .ok_or_else(|| eyre!("no legacy root route"))?;
    let mut legacy_path_ids: Vec<usize> = legacy_path.iter().map(|e| usize::from(*e)).collect();
    legacy_path_ids.sort();
    assert_eq!(
        legacy_path_ids,
        [2, 4, 14, 15, 17],
        "the legacy boundary-momentum path"
    );
    let lines = RootLines::new(&graph, &support, &graph.dummy_less_full_crown(&support));
    let interior = {
        let route = super::routing::DotRoute::new(&lines, legacy.marked_edge);
        route.interior_of(&legacy_path)
    };
    let legacy_key = RootDotKey::new(lines.chains_without(legacy.marked_edge), interior);
    assert_eq!(
        (
            legacy_key.dots,
            legacy_key.lgl,
            legacy_key.mdk,
            legacy_key.nds
        ),
        (4, 4, 4, 16)
    );
    let core = cut_core(&graph, legacy.marked_edge);
    assert!(
        same_p_topology((core.0, &core.1, core.2, core.3), (10, &TRIANGLE_N1, 8, 9)),
        "legacy core is not triangle:N1"
    );
    assert!(!same_p_topology(
        (core.0, &core.1, core.2, core.3),
        (10, &TRIANGLE_N59, 8, 9)
    ));

    // default (no variable): Automatic is active at six loops; L1 + L2 with k = 7
    let (default, default_route) = plan_and_route(&graph, &model, &uv, AUTOMATIC)?;
    let choice = default
        .dot_choice
        .as_ref()
        .ok_or_else(|| eyre!("no dot choice at six loops"))?;
    assert_eq!(choice.legacy, legacy.marked_edge);
    assert_eq!(choice.budget, DEFAULT_DOT_BUDGET);
    // a B-chain fermion line (chains {2, 3} at v0 and {4, 5} at v1)
    assert!(
        [2, 3, 4, 5].contains(&usize::from(default.marked_edge)),
        "cut {:?}",
        default.marked_edge
    );
    let best = choice
        .candidates
        .iter()
        .find(|c| c.edge == default.marked_edge)
        .unwrap();
    assert!(best.dot_route);
    assert_eq!((best.key.dots, best.key.lgl, best.key.mdk), (3, 3, 3));
    assert_eq!(best.key.chains, 1);
    let default_cost = default.estimated_cost(&graph);
    assert_eq!(
        default_cost.max_reduction_loops,
        legacy_cost.max_reduction_loops
    );
    assert_eq!(default_cost.terms(), legacy_cost.terms() + 7);
    let (route_interior, _) = default_route.ok_or_else(|| eyre!("no default root route"))?;
    assert_eq!(
        route_interior as u64, best.key.interior,
        "the evaluation's route is the scored one"
    );
    let core = cut_core(&graph, default.marked_edge);
    assert!(
        same_p_topology((core.0, &core.1, core.2, core.3), (10, &TRIANGLE_N59, 8, 9)),
        "default core is not triangle:N59"
    );
    // no in-budget candidate keeps four dotted lines
    assert!(choice.candidates.iter().all(|c| c.key >= best.key));
    Ok(())
}
