//! Beta skeleton mode B.4 (audit `runs/children/B4-audit.md`, finding 1): the
//! child crown routing of the closed Dirac self-energy (the two-point `σ` in
//! both orientations, the three-crown necklace child), the necklace strands,
//! the child kinds and routes, the strict fallback of a closable child that
//! its closure refuses, and the momentum-free check of the closed
//! self-energy coefficient.
//!
//! The necklace graph is `q_skeleton_L3_2` of the ladder inventory (`q_L1_0`
//! with one quark hole of order 2 on its quark line, `testdata/b4`), dressed
//! as the ladder dresses it (`necklace_terms`): colour factored, the hole
//! tensor `e_j = A slash(Q(near))` from `hole_tensor`, and the necklace of
//! `j` scalar bubbles on the hole (`hole_necklace`). At `j = 2` its first
//! bubble is the three-crown Dirac self-energy child of survey point 7.

use std::collections::{BTreeMap, BTreeSet};

use eyre::{Result, ensure, eyre};
use feynkit_graph::{FeynmanDiagram, NumeratorInterface, VertexId};
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::{
    involution::{EdgeIndex, HedgePair},
    subgraph::{ModifySubSet, SuBitGraph, SubSetLike},
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore},
    function, symbol,
};

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::Graph,
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_},
    uv::UltravioletGraph,
};

use super::super::{
    RStarPlan, UvChildClosure,
    evaluate::{
        SelfEnergyCrown, child_crown_routing, crown_description, momentum_free_coefficient,
        two_point_sigma,
    },
    plan::{ChildRoute, necklace_strands},
    recursive_tests::{colour_factored, load, settings},
    strict,
};
use super::{
    freshen_insertion_indices, open_slashes,
    skeleton::{HoleField, hole_tensor},
};

const Q_SKELETON_L3_2: &str = include_str!("../testdata/b4/q-skeleton-L3-2.dot");

/// The hole vertex of `q_skeleton_L3_2` (`v2`, `hole0`).
const HOLE: VertexId = VertexId(2);

/// `Q(edge, mink(d))`, the compact edge momentum.
fn momentum(edge: usize) -> Atom {
    function!(
        GS.emr_mom,
        edge,
        Minkowski {}.new_rep(GS.dim).to_symbolic([])
    )
}

fn dot(a: &Atom, b: &Atom) -> Atom {
    function!(SPENSO_TAG.dot, a, b)
}

/// `q_skeleton_L3_2` with the necklace of `length` bubbles on its hole and
/// the coefficient `transform(e_j)`.
fn necklace(length: usize, transform: impl Fn(Atom) -> Atom) -> Result<(Graph, FeynmanDiagram)> {
    let skeleton = colour_factored(&load(Q_SKELETON_L3_2)?)?;
    let tensor = hole_tensor(
        &skeleton,
        HOLE,
        HoleField::Quark,
        &[Atom::var(symbol!("gammalooprs::b4_test_a"))],
    )?;
    // `transform` acts on the coefficient as the surrogate receives it (after
    // the index freshening, whose `dummy(N)` spelling spenso does not parse).
    let tensor = transform(open_slashes(&freshen_insertion_indices(
        &tensor,
        &[
            NumeratorInterface::export(skeleton.numerator()).0,
            NumeratorInterface::export(skeleton.projector()).0,
            NumeratorInterface::export(skeleton.numerator_prefactor()).0,
        ],
    )?)?);
    let [near, _] = skeleton.hole_boundary(HOLE)?;
    let carrier = skeleton
        .edges()
        .find(|(id, _, _)| *id == near.edge)
        .ok_or_else(|| eyre!("missing hole edge"))?
        .2
        .particle;
    let diagram = skeleton
        .hole_necklace(HOLE, carrier, length)?
        .with_coefficient(&SymbolicTensor::infer(tensor)?)?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    Ok((graph, diagram))
}

/// The necklace read off the vertex names alone (independently of
/// [`necklace_strands`]): the edges of bubble `k` (between
/// `scalar_insertion_{k-1}` and `scalar_insertion_k`), the near boundary
/// edge `b0` (at `scalar_insertion_0`) and the far one `b1` (at
/// `scalar_insertion_{length}`).
struct Necklace {
    bubbles: Vec<BTreeSet<EdgeIndex>>,
    b0: EdgeIndex,
    b1: EdgeIndex,
}

fn read_necklace(graph: &Graph, length: usize) -> Result<Necklace> {
    let chain = |name: &str| name.strip_prefix("scalar_insertion_")?.parse::<usize>().ok();
    let mut bubbles = vec![BTreeSet::new(); length];
    let mut boundary = BTreeMap::<usize, EdgeIndex>::new();
    for (pair, edge, _) in graph.iter_edges() {
        let HedgePair::Paired { source, sink } = pair else {
            continue;
        };
        let ends = [source, sink].map(|hedge| chain(&graph[graph.node_id(hedge)].name.value));
        match ends {
            [Some(a), Some(b)] if a.abs_diff(b) == 1 => {
                bubbles[a.min(b)].insert(edge);
            }
            [Some(a), None] | [None, Some(a)] => {
                ensure!(boundary.insert(a, edge).is_none(), "two boundary edges at chain vertex {a}");
            }
            _ => {}
        }
    }
    ensure!(
        bubbles.iter().all(|bubble| bubble.len() == 2),
        "every bubble has two strands: {bubbles:?}"
    );
    let b0 = *boundary.get(&0).ok_or_else(|| eyre!("no near boundary edge"))?;
    let b1 = *boundary.get(&length).ok_or_else(|| eyre!("no far boundary edge"))?;
    Ok(Necklace { bubbles, b0, b1 })
}

fn support_of(graph: &Graph, edges: impl IntoIterator<Item = EdgeIndex>) -> SuBitGraph {
    let wanted = edges.into_iter().collect::<BTreeSet<_>>();
    let mut support: SuBitGraph = graph.underlying.empty_subgraph();
    for (pair, edge, _) in graph.underlying.iter_edges() {
        if wanted.contains(&edge) {
            support.add(pair);
        }
    }
    support
}

/// The sign `k` of a two-point `σ: Q(x1) -> k Q(x0)`.
fn sigma_sign(routing: &[symbolica::id::Replacement], x0: EdgeIndex, x1: EdgeIndex) -> Result<i64> {
    let image = momentum(usize::from(x1)).replace_multiple(routing);
    for k in [1, -1] {
        if (&image - Atom::num(k) * momentum(usize::from(x0))).expand().is_zero() {
            return Ok(k);
        }
    }
    Err(eyre!("σ maps Q({}) to {image}, not ±Q({})", usize::from(x1), usize::from(x0)))
}

/// The routing of an edge momentum in the graph's loop momentum basis.
fn signature(graph: &Graph, edge: EdgeIndex) -> Vec<i8> {
    let signature = &graph.loop_momentum_basis.edge_signatures[edge];
    (&signature.internal)
        .into_iter()
        .chain(&signature.external)
        .map(i8::from)
        .collect()
}

fn model_of(diagram: &FeynmanDiagram) -> &Model {
    diagram.model()
}

/// `σ` is momentum conservation through the child, `s0 Q(x0) + s1 Q(x1) = 0`
/// (`s = +1` flowing in), in all four orientations of the two crown edges.
#[test]
fn two_point_sigma_is_momentum_conservation_in_every_orientation() -> Result<()> {
    test_initialise()?;
    let (x0, x1) = (EdgeIndex::from(3), EdgeIndex::from(8));
    for (s0, s1) in [(1, -1), (-1, 1), (1, 1), (-1, -1)] {
        let routing = [two_point_sigma(x0, s0, x1, s1)];
        let conservation =
            Atom::num(s0) * momentum(usize::from(x0)) + Atom::num(s1) * momentum(usize::from(x1));
        ensure!(
            conservation.replace_multiple(&routing).expand().is_zero(),
            "σ({s0}, {s1}) does not map s0 Q(x0) + s1 Q(x1) to zero"
        );
        // Through-going momentum (in and out) keeps its sign; two inflows
        // (or two outflows) are opposite.
        ensure!(sigma_sign(&routing, x0, x1)? == -s0 * s1);
        // Any further argument of Q is kept (an index or a component).
        let indexed = function!(GS.emr_mom, usize::from(x1), Atom::var(symbol!("gammalooprs::b4_test_mu")));
        let expected = Atom::num(-s0 * s1)
            * function!(GS.emr_mom, usize::from(x0), Atom::var(symbol!("gammalooprs::b4_test_mu")));
        ensure!((indexed.replace_multiple(&routing) - &expected).expand().is_zero());
    }
    // σ leaves the other momenta alone.
    let other = momentum(5);
    ensure!(other.replace_multiple(&[two_point_sigma(x0, 1, x1, -1)]) == other);
    Ok(())
}

/// Every two-crown child of the background-field test diagrams (L2 to L4):
/// `σ` from the crown's flows agrees with the graph's own momentum routing,
/// `Q(x1) = k Q(x0)` with `k = -s0 s1`, for both signs of `k`.
#[test]
fn two_point_sigma_agrees_with_the_graph_routing() -> Result<()> {
    test_initialise()?;
    let settings = settings();
    let mut seen = BTreeMap::<i64, usize>::new();
    for (name, dot) in [
        ("L2/0", include_str!("../testdata/l2-d0.dot")),
        ("L2/6", include_str!("../testdata/l2-d6.dot")),
        ("L2/7", include_str!("../testdata/l2-d7.dot")),
        ("L2/8", include_str!("../testdata/l2-d8.dot")),
        ("L2/12", include_str!("../testdata/l2-d12.dot")),
        ("L3/166", include_str!("../testdata/l3-d166.dot")),
        ("L3/185", include_str!("../testdata/l3-d185.dot")),
        ("L3/241", include_str!("../testdata/l3-d241.dot")),
        ("L4/2774", include_str!("../testdata/l4-d2774.dot")),
        ("L4/4613", include_str!("../testdata/l4-d4613.dot")),
    ] {
        let diagram = colour_factored(&load(dot)?)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let model = model_of(&diagram);
        let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
        for call in &plan.counterterms {
            let child = RStarPlan::for_support(&graph, model, &call.argument.support, &settings)?;
            let Some((x0, routing, crown)) = child_crown_routing(&child, &graph)? else {
                continue;
            };
            if crown != SelfEnergyCrown::TwoPoint {
                continue;
            }
            ensure!(routing.len() == 1, "{name}: one σ for a two-point crown");
            let crown_edges = graph
                .iter_edges_of(&graph.dummy_less_full_crown(&call.argument.support))
                .map(|(_, edge, _)| edge)
                .collect::<BTreeSet<_>>();
            ensure!(crown_edges.len() == 2 && crown_edges.first() == Some(&x0));
            let x1 = *crown_edges.last().expect("two crown edges");
            let k = sigma_sign(&routing, x0, x1)?;
            let (s0, s1) = (signature(&graph, x0), signature(&graph, x1));
            ensure!(
                s1 == s0.iter().map(|v| v * k as i8).collect::<Vec<_>>(),
                "{name} child {}: σ gives Q({}) = {k} Q({}), the routing {s1:?} against {s0:?}",
                call.argument.support.string_label(),
                usize::from(x1),
                usize::from(x0)
            );
            *seen.entry(k).or_default() += 1;
        }
    }
    eprintln!("B4_TWO_POINT_SIGMA checked={seen:?}");
    ensure!(
        seen.get(&1).is_some_and(|n| *n > 0) && seen.get(&-1).is_some_and(|n| *n > 0),
        "both orientations of a two-point crown: {seen:?}"
    );
    Ok(())
}

/// The necklace strands are exactly the chain links (two parallel unit
/// strands per bubble); the hole's boundary edges, which touch one chain
/// vertex, are not strands.
#[test]
fn necklace_strands_are_the_chain_links() -> Result<()> {
    test_initialise()?;
    for length in [1, 2, 3] {
        let (graph, _) = necklace(length, |tensor| tensor)?;
        let read = read_necklace(&graph, length)?;
        let expected = read.bubbles.iter().flatten().copied().collect::<BTreeSet<_>>();
        let strands = necklace_strands(&graph);
        ensure!(strands == expected, "j={length}: strands {strands:?}, chain links {expected:?}");
        ensure!(!strands.contains(&read.b0) && !strands.contains(&read.b1));
    }
    Ok(())
}

/// The first bubble of the `j = 2` necklace: the three-crown Dirac
/// self-energy child `q+n2+h:m0s2:w1`. Its crown momentum is `Q(b0)` (the
/// near boundary edge, the momentum `e_j` carries) with no `σ`; it is the
/// Dirac self-energy route. Both bubbles together are the two-point `e_j[q]`
/// bubble `qq+h:m0s2:w1` with `σ: Q(b1) -> +Q(b0)` (the line goes through).
/// The second bubble alone is a scalar bubble chain (open); the whole
/// diagram holds the hole (`+d`).
#[test]
fn necklace_children_route_by_their_crown() -> Result<()> {
    test_initialise()?;
    let settings = settings();
    let (graph, diagram) = necklace(2, |tensor| tensor)?;
    let model = model_of(&diagram);
    let read = read_necklace(&graph, 2)?;
    let first = support_of(&graph, read.bubbles[0].iter().copied());
    let both = support_of(&graph, read.bubbles.iter().flatten().copied());
    let second = support_of(&graph, read.bubbles[1].iter().copied());
    let classify = |support: &SuBitGraph| -> Result<(RStarPlan, super::super::plan::ChildClass)> {
        let plan = RStarPlan::for_support(&graph, model, support, &settings)?;
        let class = strict::in_strict_scope(|| {
            RStarPlan::classify_child(&graph, support, model, plan.taylor_order, UvChildClosure::DEFAULT)
        })?;
        Ok((plan, class))
    };

    let (plan, class) = classify(&first)?;
    ensure!(class.kind.to_string() == "q+n2+h:m0s2:w1", "first bubble: {}", class.kind);
    ensure!(
        matches!(&class.route, ChildRoute::Dirac(_, boundary)
            if boundary.kind == super::super::expression::DiracKind::SelfEnergy),
        "first bubble: route {}",
        class.route.as_str()
    );
    let (x0, routing, crown) = child_crown_routing(&plan, &graph)?
        .ok_or_else(|| eyre!("the three-crown child has no crown routing ({})", crown_description(&plan, &graph)))?;
    ensure!(crown == SelfEnergyCrown::Necklace && x0 == read.b0 && routing.is_empty());
    let description = crown_description(&plan, &graph);
    ensure!(
        description.matches("+s").count() == 2
            && description.contains(&format!("{}:", usize::from(read.b0))),
        "crown {description}"
    );

    let (plan, class) = classify(&both)?;
    ensure!(class.kind.to_string() == "qq+h:m0s2:w1", "both bubbles: {}", class.kind);
    ensure!(class.route.as_str() == "dirac_self_energy");
    let (x0, routing, crown) = child_crown_routing(&plan, &graph)?
        .ok_or_else(|| eyre!("the two-point child has no crown routing"))?;
    ensure!(crown == SelfEnergyCrown::TwoPoint);
    let (x0, x1) = (x0, if x0 == read.b0 { read.b1 } else { read.b0 });
    ensure!(x0 == read.b0.min(read.b1));
    ensure!(sigma_sign(&routing, x0, x1)? == 1, "the quark line goes through the necklace");
    ensure!(signature(&graph, x0) == signature(&graph, x1));

    let (_, class) = classify(&second)?;
    ensure!(class.kind.to_string() == "q+n2:m0s0:w0", "second bubble: {}", class.kind);
    ensure!(matches!(class.route, ChildRoute::Open));

    // Every internal edge: the crown is the two external quark legs.
    let internal = graph
        .iter_edges()
        .filter(|(pair, _, _)| matches!(pair, HedgePair::Paired { .. }))
        .map(|(_, edge, _)| edge)
        .collect::<Vec<_>>();
    let root = support_of(&graph, internal);
    let (_, class) = classify(&root)?;
    ensure!(class.kind.legs == "qq+d", "the whole diagram: {}", class.kind);
    Ok(())
}

/// A child of a closable shape whose numerator the closure refuses is not a
/// classification: in the strict scope it is the hard error of the fallback
/// site `uv_child_closure_refused` with its reason; outside it is counted and
/// takes the open tensor. Here the first bubble's `e_j` carries a `gamma5`
/// (`A slash(Q(b0)) gamma5`, still two bispinor slots at degree 1: the Dirac
/// self-energy shape), which the Dirac closure refuses (`parity_odd`).
#[test]
fn a_refused_closable_child_is_a_strict_fallback() -> Result<()> {
    test_initialise()?;
    let settings = settings();
    // A contracted bispinor index between the slash and the gamma5: a symbol
    // index, as `open_slashes` and the Dirac closure use (not a half-edge
    // owner, which the surrogate's relabeling would transport).
    let k = idenso::representations::Bispinor {}.new_rep(4).to_symbolic([Atom::from(
        crate::numerator::aind::Aind::Symbol(symbol!("gammalooprs::b4_test_k")),
    )]);
    let (graph, diagram) = necklace(2, |tensor| {
        tensor
            .replace(function!(idenso::dirac::AGS.gamma, W_.x_, W_.y_, W_.z_).to_pattern())
            .with(
                (function!(idenso::dirac::AGS.gamma, W_.x_, &k, W_.z_)
                    * function!(idenso::dirac::AGS.gamma5, &k, W_.y_))
                .to_pattern(),
            )
    })?;
    let model = model_of(&diagram);
    let read = read_necklace(&graph, 2)?;
    let first = support_of(&graph, read.bubbles[0].iter().copied());
    let degree = RStarPlan::for_support(&graph, model, &first, &settings)?.taylor_order;
    ensure!(degree == 1, "the first bubble has degree {degree}");
    strict::take_census();
    let error = strict::in_strict_scope(|| {
        RStarPlan::classify_child(&graph, &first, model, degree, UvChildClosure::DEFAULT)
    })
    .err()
    .ok_or_else(|| eyre!("a refused closable child passed the strict scope"))?;
    let message = format!("{error:#}");
    ensure!(
        message.contains("uv_child_closure_refused") && message.contains("parity_odd"),
        "{message}"
    );
    let class = RStarPlan::classify_child(&graph, &first, model, degree, UvChildClosure::DEFAULT)?;
    ensure!(class.kind.to_string() == "q+n2+h:m0s2:w1", "{}", class.kind);
    ensure!(matches!(class.route, ChildRoute::Open));
    let census = strict::take_census();
    ensure!(
        census.get("fallback:uv_child_closure_refused") == Some(&2),
        "census {census:?}"
    );
    // Under the Dirac closure off the same child is an open kind: a
    // classification, no fallback.
    let class = strict::in_strict_scope(|| {
        RStarPlan::classify_child(&graph, &first, model, degree, UvChildClosure::Off)
    })?;
    ensure!(matches!(class.route, ChildRoute::Open));
    ensure!(strict::take_census().is_empty());
    Ok(())
}

/// Every child of the background-field test diagrams takes the route its
/// shape gives, with no refusal in the strict scope: isotropic for
/// `m4s0:w0`, Dirac for two bispinor slots at a degree-0 vertex or a degree-1
/// self-energy, open otherwise.
#[test]
fn every_test_child_takes_the_route_of_its_shape() -> Result<()> {
    test_initialise()?;
    let settings = settings();
    let mut routes = BTreeMap::<String, usize>::new();
    for (name, dot) in [
        ("L2/7", include_str!("../testdata/l2-d7.dot")),
        ("L3/166", include_str!("../testdata/l3-d166.dot")),
        ("L3/185", include_str!("../testdata/l3-d185.dot")),
        ("L3/241", include_str!("../testdata/l3-d241.dot")),
        ("L4/2774", include_str!("../testdata/l4-d2774.dot")),
        ("L4/4613", include_str!("../testdata/l4-d4613.dot")),
    ] {
        let diagram = colour_factored(&load(dot)?)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let model = model_of(&diagram);
        let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
        for call in &plan.counterterms {
            let support = &call.argument.support;
            // The degree production classifies with: the child plan's Taylor
            // order (`rstar_child_counterterm` ensures they agree).
            let degree = RStarPlan::for_support(&graph, model, support, &settings)?.taylor_order;
            let class = strict::in_strict_scope(|| {
                RStarPlan::classify_child(&graph, support, model, degree, UvChildClosure::DEFAULT)
            })?;
            let kind = &class.kind;
            let expected = match (kind.minkowski, kind.bispinor, kind.other, kind.degree) {
                (4, 0, 0, 0) => "isotropic",
                (1, 2, 0, 0) => "dirac_vertex",
                (0, 2, 0, 1) => "dirac_self_energy",
                _ => "open",
            };
            ensure!(
                class.route.as_str() == expected,
                "{name} child {} of kind {kind}: route {}, expected {expected}",
                support.string_label(),
                class.route.as_str()
            );
            *routes.entry(format!("{expected}:{kind}")).or_default() += 1;
        }
    }
    eprintln!("B4_ROUTES {routes:?}");
    ensure!(routes.keys().any(|key| key.starts_with("isotropic:")));
    ensure!(routes.keys().any(|key| key.starts_with("dirac_vertex:")));
    ensure!(routes.keys().any(|key| key.starts_with("dirac_self_energy:")));
    Ok(())
}

/// The closed self-energy coefficient `c = p.V / p^2` must be free of every
/// momentum. `V = c p` passes; a `V` with a component along another crown
/// momentum (`V = c p + v Q(s)`, the three-crown child with a wrongly chosen
/// `p`) and an uncancelled `p^2` are errors, never a value.
#[test]
fn momentum_free_coefficient_accepts_only_a_constant() -> Result<()> {
    test_initialise()?;
    let p = momentum(4);
    let s = momentum(9);
    let p_squared = dot(&p, &p);
    let c = Atom::var(symbol!("gammalooprs::b4_test_c"));
    let v = Atom::var(symbol!("gammalooprs::b4_test_v"));
    // p.V / p^2 with V = c p.
    let accepted = (&c * &p_squared) / &p_squared;
    ensure!(momentum_free_coefficient(&accepted, &p_squared)? == c);
    let sum = (&c * &p_squared + Atom::num(2) * &c * &p_squared) / (Atom::num(3) * &p_squared);
    ensure!(momentum_free_coefficient(&sum, &p_squared)? == c);
    // V = c p + v Q(s).
    let along = (&c * &p_squared + &v * dot(&p, &s)) / &p_squared;
    let error = momentum_free_coefficient(&along, &p_squared)
        .err()
        .ok_or_else(|| eyre!("a component along Q(s) passed"))?;
    ensure!(format!("{error:#}").contains("a momentum other than p^2"), "{error:#}");
    // p^2 that does not cancel.
    let error = momentum_free_coefficient(&(&c * &p_squared), &p_squared)
        .err()
        .ok_or_else(|| eyre!("an uncancelled p^2 passed"))?;
    ensure!(format!("{error:#}").contains("depends on p^2"), "{error:#}");
    Ok(())
}
