//! U7a delta, lane B (what a record's outcome is), and the scopes that
//! decide a record's kind (Astra U7a verdict findings 2 and 3; helper VH
//! round 2 R2-I3, R2-M4, R2-M5). Rule: every refusal of a record (ours or
//! vakint's) is `outcome=error` and fails the diagram naming the record;
//! there are no designed refusals and no other route (tag
//! `pre-removal/designed-declines`); the ledger reports the kind's
//! `error=<code>:n outcome=error`.
//!
//! * A nonzero residual of the Δ momentum-conservation step in a component
//!   the record must conserve is a routing error, never
//!   `insertion_mass_symbol`: the signed mutation at the full hook, with its
//!   controls (a genuine mass dependence: the error `insertion_mass_symbol`;
//!   independent crown legs: the record is conserved and evaluated).
//! * A panic caught inside the dressed scope (or the quotient scope) leaves
//!   no scope behind: the same thread's next root and child are classified
//!   and executed as root and child.
//! * The single-propagator shape (the closing line alone, a massive tadpole
//!   after the Taylor step) is a record (lane sites), the diagram equal to
//!   mode off's value.
//! * The record builder's impossible states (`sigma`, `root_crown_paired`,
//!   `root_normalisation_momentum`) are errors.
//! * A K2 / K3 crown mismatch is its own error `crown` (not `routing`); the
//!   second leg of a paired crown edge has the record id
//!   `PAIRED_LEG_OFFSET + id`, every edge id below the offset.

use std::{cell::RefCell, collections::BTreeMap, rc::Rc};

use eyre::{Result, ensure, eyre};
use linnet::half_edge::{involution::EdgeIndex, subgraph::SuBitGraph};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore},
    function, symbol,
};
use vakint::{
    Vakint,
    p_integral::factorized::{Endpoint, FactorizedEdge, FactorizedError, FactorizedKind, FactorizedNumerator},
};

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt, graph::Graph, initialisation::test_initialise,
    utils::GS, uv::approx::streamed::with_production_piece_limit,
};

use super::{
    REFERENCE_MASS_SQUARED, RStarPlan,
    boundary::{BoundaryMode, ClosedRootNormalization, with_boundary_mode},
    expression::RStarIntegrand,
    plan::{join_edge_ids, uv_child_edge_ids},
    recursive_tests::{colour_factored, load, settings},
    top_mass::TopMassTerms,
    uncontracted::{
        self, Captured, Decline, InsertionHook, Kind, Mode, Outcome, Site, Switch,
        split_root_factor, with_capture, with_insertion_hook, with_strict, with_switch,
    },
    uncontracted_ledger as ledger,
    uncontracted_oracle_tests::{atoms_equal, auxiliary_mass, metric_root, parse},
};

const ROOT_CHILD: [Kind; 2] = [Kind::Root, Kind::Child];

/// The `<key>=` value of a ledger line.
fn field<'l>(line: &'l str, key: &str) -> Option<&'l str> {
    line.split_whitespace()
        .find_map(|token| token.strip_prefix(key)?.strip_prefix('='))
}

/// The one `UNCONTRACTED_DISPOSITION` line of `kind` and the one
/// `UNCONTRACTED_SUMMARY` line among the ledger lines `lines` (lane A's
/// per-diagram ledger: a root evaluation outside a diagram job opens its own).
fn disposition_and_summary(lines: &[String], kind: Kind) -> Result<(String, String)> {
    let of = |head: &str| {
        lines
            .iter()
            .filter(|line| line.starts_with(head))
            .filter(|line| {
                head != "UNCONTRACTED_DISPOSITION " || field(line, "kind") == Some(kind.as_str())
            })
            .cloned()
            .collect::<Vec<_>>()
    };
    let (dispositions, summaries) = (of("UNCONTRACTED_DISPOSITION "), of("UNCONTRACTED_SUMMARY "));
    ensure!(
        dispositions.len() == 1 && summaries.len() == 1,
        "{} {} disposition and {} summary lines: {lines:#?}",
        dispositions.len(),
        kind.as_str(),
        summaries.len()
    );
    Ok((dispositions[0].clone(), summaries[0].clone()))
}

fn on() -> Switch {
    Switch::new(Mode::On, &ROOT_CHILD)
}

/// `rstar_mass_squared` (M_aux²), the mass symbol of the dumped L3 016 Δ.
fn auxiliary_symbol() -> symbolica::atom::Symbol {
    symbol!("rstar_mass_squared"; Scalar)
}

fn mink() -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([])
}

/// The signed incidence of a record edge at `node` (in +1, out -1, 0 when
/// not incident or a self-loop).
fn incidence(edge: &FactorizedEdge, node: usize) -> i64 {
    i64::from(edge.target == Endpoint::Vertex(node))
        - i64::from(edge.source == Endpoint::Vertex(node))
}

/// The momentum residual of the record edges at `node`.
fn residual(edges: &[FactorizedEdge], node: usize) -> Vec<i64> {
    let width = edges.first().map_or(0, |edge| edge.momentum.len());
    let mut out = vec![0i64; width];
    for edge in edges {
        let sign = incidence(edge, node);
        for (slot, c) in out.iter_mut().zip(&edge.momentum) {
            *slot += sign * c;
        }
    }
    out
}

/// Every attempt evaluated (or a zero insertion), except the attempts whose
/// outcome is in `declined`.
fn evaluated_except(what: &str, captured: &[Captured], declined: &[&str]) -> Result<()> {
    for attempt in captured {
        eprintln!(
            "U7AD_B {what} kind={} id={} loops={} outcome={} conserved={}",
            attempt.kind.as_str(),
            attempt.id,
            attempt.loops,
            attempt.outcome,
            attempt.conserved
        );
        if declined.contains(&attempt.outcome.as_str()) {
            continue;
        }
        ensure!(
            attempt.outcome == "uncontracted" || attempt.outcome == "zero",
            "{what}: {} id {} outcome {}",
            attempt.kind.as_str(),
            attempt.id,
            attempt.outcome
        );
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// U7a.2: a nonzero loop residual of the conservation step is a routing error
// ---------------------------------------------------------------------------

const L3_16_DOT: &str = include_str!("testdata/u7a/l3-d016.dot");
const L3_36_DOT: &str = include_str!("testdata/u7a/l3-d036.dot");
const L3_016_DELTA: &str = include_str!("testdata/u7a/l3-016-delta.txt");

/// L3 016 with the production Δ of its child {4,5,6,7,8} (`log(M_aux²)` and
/// `log(μᵣ²)` times `Q(1) - Q(2) - Q(3)`, a zero by momentum conservation at
/// the `ct:` node of the root remainder {2,3}), the other children as
/// computed (`conservation_on_l3_016`).
struct L3016 {
    diagram: feynkit_graph::FeynmanDiagram,
    graph: Graph,
    plan: RStarPlan,
    children: BTreeMap<SuBitGraph, Atom>,
    support: SuBitGraph,
    delta: Atom,
}

fn l3_016() -> Result<L3016> {
    let diagram = colour_factored(&load(L3_16_DOT)?)?;
    let settings = settings();
    let vakint = Vakint::new()?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
    let reference_mass = Atom::var(*REFERENCE_MASS_SQUARED).sqrt();
    let children = plan.evaluate_uv_children(&graph, model, &reference_mass, &vakint, &settings)?;
    let support = children
        .keys()
        .find(|support| uv_child_edge_ids(&graph, support) == [4, 5, 6, 7, 8])
        .cloned()
        .ok_or_else(|| eyre!("L3 016 has no child {{4,5,6,7,8}}"))?;
    let delta = parse(L3_016_DELTA.trim())?;
    ensure!(delta.contains_symbol(auxiliary_symbol()));
    Ok(L3016 {
        diagram,
        graph,
        plan,
        children,
        support,
        delta,
    })
}

/// L3 016's root under `switch` (strict) with `delta` as the Δ of
/// {4,5,6,7,8}: its value and every attempt.
fn l3_016_run(case: &L3016, delta: &Atom, switch: Switch) -> Result<(Result<Atom>, Vec<Captured>)> {
    let settings = settings();
    let vakint = Vakint::new()?;
    let model = case.diagram.model();
    let closed_root = metric_root(&case.graph);
    let callback = |tensor: &Atom| -> Result<Atom> {
        Ok(tensor.replace_multiple(&closed_root.external_routing) * &closed_root.factor)
    };
    let mut children = case.children.clone();
    children.insert(case.support.clone(), delta.clone());
    Ok(with_switch(switch, || {
        with_strict(true, || {
            with_boundary_mode(BoundaryMode::On, false, || {
                with_capture(|| {
                    case.plan
                        .projected_counterterm_closing_root_scalar_with_children(
                            &case.graph,
                            model,
                            &vakint,
                            &settings,
                            &callback,
                            &closed_root,
                            children,
                        )
                })
            })
        })
    }))
}

/// The step's classification of a residual: zero, a rewrite; nonzero in a
/// component the record must conserve (`conserved` leading components: the
/// loop ones, and the externals of a K1 record), the routing error; nonzero
/// only in an independent external component (K2 / K3 crown legs),
/// `Independent` (no relation, unchanged).
#[test]
fn conservation_classifies_the_residual() {
    test_initialise().unwrap();
    let q = |e: usize| function!(GS.emr_mom, e, mink());
    let delta = (function!(SPENSO_TAG.dot, q(3) - q(4), q(1))
        * function!(symbolica::atom::Symbol::LOG, Atom::var(auxiliary_symbol())))
    .expand();
    let edge = |id: usize, source: Endpoint, target: Endpoint, momentum: &[i64]| FactorizedEdge {
        id,
        source,
        target,
        source_hedge: None,
        target_hedge: None,
        particle: "g".into(),
        line: vakint::p_integral::factorized::LineKind::Vector,
        power: 1,
        mass_squared: Atom::Zero,
        momentum: momentum.to_vec(),
        factor: Atom::num(1),
    };
    let v = Endpoint::Vertex(5);
    // node 5: leg 1 in (p1), leg 2 in (p2), edge 3 in (k), edge 4 out
    let node = |out: &[i64]| {
        [
            edge(1, Endpoint::External, v, &[0, 1, 0]),
            edge(2, Endpoint::External, v, &[0, 0, 1]),
            edge(3, Endpoint::Vertex(0), v, &[1, 0, 0]),
            edge(4, v, Endpoint::Vertex(1), out),
        ]
    };
    let code = |result: std::result::Result<uncontracted::Conservation, Decline>| match result {
        Err(decline) => format!("error:{}", decline.code),
        Ok(uncontracted::Conservation::Rewritten(_)) => "rewritten".to_owned(),
        Ok(other) => format!("{other:?}"),
    };
    for (out, conserved, expected) in [
        // k + p1 + p2 out: conserves in every component
        (&[1, 1, 1][..], 3, "rewritten"),
        (&[1, 1, 1][..], 1, "rewritten"),
        // k + p1 out: p2 left over, an independent external (K2 / K3) ...
        (&[1, 1, 0][..], 1, "Independent"),
        // ... but a conserved one in a K1 record: misrouted
        (&[1, 1, 0][..], 3, "error:routing"),
        // -k + p1 + p2 out (the emitted loop sign reversed): residual 2k
        (&[-1, 1, 1][..], 1, "error:routing"),
        (&[-1, 1, 1][..], 3, "error:routing"),
    ] {
        let got = code(uncontracted::conserve(&delta, 5, &node(out), conserved));
        assert_eq!(got, expected, "edge 4 out {out:?}, {conserved} conserved");
    }
    // no momentum of the node in the Δ: unchanged
    let free = Atom::var(symbol!("u7ad_b_free"));
    assert_eq!(
        code(uncontracted::conserve(&free, 5, &node(&[1, 1, 1]), 3)),
        "Absent"
    );
}

/// The signed mutation (Astra U7a finding 2) at the FULL hook: on the
/// mass-bearing insertion of L3 016's root remainder {2,3} (its `ct:` node:
/// leg 1 out with p, edge 2 in with k, edge 3 in with p - k, so the two loop
/// momenta agree), reverse ONLY the emitted loop coefficient of the edge
/// that carries k out of the node (edge 3: -k -> +k), the contracted source
/// and today's path untouched. The loop residual is then 2k: a misrouted
/// record. Check mode and mode on must FAIL the diagram with
/// `outcome=error:routing`; before the fix the residual made the step
/// return "no rewrite" and the record was the designed
/// `insertion_mass_symbol` (a silent fallback to today's value).
#[test]
fn loop_residual_at_the_full_hook_is_a_routing_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let case = l3_016()?;
        let flips = Rc::new(RefCell::new(Vec::<Vec<i64>>::new()));
        let hook: InsertionHook = {
            let flips = flips.clone();
            Rc::new(
                move |kind: Kind, node: usize, delta: &mut Atom, edges: &mut [FactorizedEdge]| {
                    if kind != Kind::Root || !delta.contains_symbol(auxiliary_symbol()) {
                        return;
                    }
                    // the K1 record: one external p(1) after the loop components
                    let loops = edges[0].momentum.len() - 1;
                    let Some(out) = edges.iter().position(|edge| {
                        let sign = incidence(edge, node);
                        !edge.is_external() && edge.momentum[..loops].iter().any(|c| sign * c < 0)
                    }) else {
                        return;
                    };
                    for c in &mut edges[out].momentum[..loops] {
                        *c = -*c;
                    }
                    flips.borrow_mut().push(residual(edges, node));
                },
            )
        };
        for (mode, switch) in [("on", on())] {
            flips.borrow_mut().clear();
            let _ = ledger::take_lines();
            let (value, captured) =
                with_insertion_hook(hook.clone(), || l3_016_run(&case, &case.delta, switch))?;
            let lines = ledger::take_lines();
            let flipped = flips.borrow().clone();
            eprintln!("U7AD_B L3 016 {mode}: residuals after the flip {flipped:?}");
            ensure!(
                flipped.len() == 1 && flipped[0][0].abs() == 2,
                "L3 016 {mode}: the flip did not give a residual 2k: {flipped:?}"
            );
            let error = match value {
                Ok(_) => {
                    return Err(eyre!(
                        "L3 016 {mode}: the misrouted record did not fail the diagram; outcomes {:?}",
                        captured
                            .iter()
                            .map(|a| (a.kind.as_str(), a.id, a.outcome.clone()))
                            .collect::<Vec<_>>()
                    ));
                }
                Err(error) => format!("{error:#}"),
            };
            ensure!(
                error.contains("outcome=error:routing"),
                "L3 016 {mode}: not a routing error: {error}"
            );
            ensure!(
                captured
                    .iter()
                    .any(|a| a.kind == Kind::Root && a.outcome == "error:routing"),
                "L3 016 {mode}: no root attempt with outcome error:routing"
            );
            ensure!(
                !captured
                    .iter()
                    .any(|a| a.outcome == "error:insertion_mass_symbol"),
                "L3 016 {mode}: the misrouted record counted as a mass refusal"
            );
            // the merged ledger (lane A): the routing error is the root
            // kind's `error=routing:1 outcome=error`, never a decline, and the
            // diagram's summary is `outcome=error`
            let (root, summary) = disposition_and_summary(&lines, Kind::Root)?;
            eprintln!("U7AD_MERGE L3 016 {mode}: {root}\n{summary}");
            for line in [&root, &summary] {
                ensure!(
                    field(line, "outcome") == Some("error")
                        && field(line, "error") == Some("routing:1"),
                    "L3 016 {mode}: the ledger does not report the routing error: {line}"
                );
            }
        }
        Ok(())
    })
}

/// Control 1 of the mutation: a GENUINE mass dependence on a loop-conserving
/// record (the production Δ times `1 + log(M_aux²)`: the conservation step
/// removes the zero, a `log(M_aux²)` stays): the record is refused with
/// `insertion_mass_symbol`, an ERROR that fails the diagram naming the graph
/// and the record (no designed decline, no other route; tag
/// `pre-removal/designed-declines`).
#[test]
fn genuine_mass_dependence_at_the_full_hook_is_an_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let case = l3_016()?;
        let log = function!(symbolica::atom::Symbol::LOG, Atom::var(auxiliary_symbol()));
        let delta = (&case.delta * (Atom::num(1) + log)).expand();
        let _ = ledger::take_lines();
        let (value, captured) = l3_016_run(&case, &delta, on())?;
        let lines = ledger::take_lines();
        let error = match value {
            Ok(_) => return Err(eyre!("L3 016: the mass-bearing record did not fail the diagram")),
            Err(error) => format!("{error:#}"),
        };
        ensure!(
            error.contains("outcome=error:insertion_mass_symbol") && error.contains("graph="),
            "L3 016: not an insertion_mass_symbol error naming the record: {error}"
        );
        let refusals = captured
            .iter()
            .filter(|a| a.outcome == "error:insertion_mass_symbol")
            .collect::<Vec<_>>();
        ensure!(
            refusals.len() == 1 && refusals[0].kind == Kind::Root,
            "L3 016: the genuine mass dependence is one root error: {:?}",
            refusals.iter().map(|a| a.id).collect::<Vec<_>>()
        );
        let (root, summary) = disposition_and_summary(&lines, Kind::Root)?;
        ensure!(
            field(&root, "outcome") == Some("error")
                && field(&root, "error") == Some("insertion_mass_symbol:1"),
            "L3 016 genuine mass: {root}\n{summary}"
        );
        Ok(())
    })
}

/// The R* of one proper UV child (`support`, its edge ids) of a diagram as
/// the parent's plan computes an `rstar`-route child, under `switch`
/// (strict, a fresh Δ cache): its Δ and every attempt.
fn child_run(
    diagram: &feynkit_graph::FeynmanDiagram,
    support: &[usize],
    switch: Switch,
) -> Result<(Result<Atom>, Vec<Captured>)> {
    let settings = settings();
    let vakint = Vakint::new()?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
    let child = plan
        .counterterms
        .iter()
        .map(|call| &call.argument.support)
        .find(|child| uv_child_edge_ids(&graph, child) == support)
        .ok_or_else(|| eyre!("{}: no UV child {support:?}", graph.name))?;
    let cache = std::sync::Arc::new(super::CountertermCache::default());
    Ok(with_switch(switch, || {
        with_strict(true, || {
            with_boundary_mode(BoundaryMode::On, false, || {
                with_capture(|| {
                    RStarPlan::rstar_child_counterterm(
                        &cache,
                        &graph,
                        child,
                        model,
                        &vakint,
                        &settings,
                        plan.uv_children,
                        plan.uv_child_closure,
                    )
                })
            })
        })
    }))
}

/// Control 2 of the mutation: INDEPENDENT external crown momenta (a K2
/// record, `externals=independent`: only the loop components must
/// conserve). The open child {5,6,7,8} of L3 36, remainder {5,6} with
/// {7,8} contracted at the `ct:` node that also carries crown leg 3: its Δ
/// gets `log(M_aux²) x dot(Σ σ_e Q(e), Q(leg))`, a zero by momentum
/// conservation at that node. The step removes it (`conserved=1`), the record
/// is evaluated and equal to today's value; on == off. No routing error.
#[test]
fn independent_crown_at_the_full_hook_conserves() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let diagram = colour_factored(&load(L3_36_DOT)?)?;
        let seen = Rc::new(RefCell::new(Vec::<(usize, Vec<i64>, bool)>::new()));
        let hook: InsertionHook = {
            let seen = seen.clone();
            Rc::new(
                move |kind: Kind, node: usize, delta: &mut Atom, edges: &mut [FactorizedEdge]| {
                    if kind != Kind::Child {
                        return;
                    }
                    let legs = edges
                        .iter()
                        .filter(|edge| edge.is_external() && incidence(edge, node) != 0)
                        .map(|edge| edge.id)
                        .collect::<Vec<_>>();
                    let rest = residual(edges, node);
                    let added = !legs.is_empty() && rest.iter().all(|c| *c == 0);
                    seen.borrow_mut().push((node, rest, !legs.is_empty()));
                    if !added {
                        return;
                    }
                    let mut zero = Atom::Zero;
                    for edge in edges.iter() {
                        let sign = incidence(edge, node);
                        if sign != 0 {
                            zero += Atom::num(sign) * function!(GS.emr_mom, edge.id, mink());
                        }
                    }
                    let zero =
                        function!(SPENSO_TAG.dot, zero, function!(GS.emr_mom, legs[0], mink()));
                    let log =
                        function!(symbolica::atom::Symbol::LOG, Atom::var(auxiliary_symbol()));
                    *delta = (&*delta + &*delta * &log * &zero).expand();
                },
            )
        };
        let support = [5, 6, 7, 8];
        let (off, nothing) = child_run(&diagram, &support, Switch::OFF)?;
        let off = off?;
        ensure!(nothing.is_empty());
        for (mode, switch) in [("on", on())] {
            seen.borrow_mut().clear();
            let (value, captured) =
                with_insertion_hook(hook.clone(), || child_run(&diagram, &support, switch))?;
            eprintln!("U7AD_B L3 36 {mode}: ct: nodes seen {:?}", seen.borrow());
            let value = value?;
            evaluated_except(&format!("L3 36 child {mode}"), &captured, &[])?;
            ensure!(
                seen.borrow()
                    .iter()
                    .any(|(_, rest, leg)| *leg && rest.iter().all(|c| *c == 0)),
                "L3 36 {mode}: no ct: node with a crown leg conserves: {:?}",
                seen.borrow()
            );
            ensure!(
                captured.iter().any(|a| a.kind == Kind::Child
                    && a.conserved == 1
                    && a.outcome == "uncontracted"),
                "L3 36 {mode}: no conserved child record"
            );
            if mode == "check" {
                ensure!(value == off, "check returns today's Δ");
            } else {
                ensure!(atoms_equal(&value, &off), "L3 36: on differs from off");
            }
        }
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// U7a.3: the scopes restore on unwinding
// ---------------------------------------------------------------------------

const L2_22_DOT: &str = include_str!("testdata/u7a/l2-d22.dot");

/// The run of a diagram root (the beta's full-graph closing call) under
/// `switch`, strict, remainder boundary on: its value and every attempt.
fn root_run(
    diagram: &feynkit_graph::FeynmanDiagram,
    switch: Switch,
) -> Result<(Result<Atom>, Vec<Captured>)> {
    let settings = settings();
    let vakint = Vakint::new()?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let plan = RStarPlan::with_automatic_edge(&graph, model, &settings)?;
    let closed_root = metric_root(&graph);
    let callback = |tensor: &Atom| -> Result<Atom> {
        Ok(tensor.replace_multiple(&closed_root.external_routing) * &closed_root.factor)
    };
    Ok(with_switch(switch, || {
        with_strict(true, || {
            with_boundary_mode(BoundaryMode::On, false, || {
                with_capture(|| {
                    plan.projected_counterterm_closing_root_scalar(
                        &graph,
                        model,
                        &vakint,
                        &settings,
                        &callback,
                        &closed_root,
                    )
                })
            })
        })
    }))
}

/// Astra U7a finding 3: a panic inside an insertion surrogate's R* (the
/// dressed scope), caught on the same thread (beta catches a diagram's panic
/// and its worker goes on), must not leave the scope set: the next ordinary
/// root and child are classified root and child (not the inert surrogate),
/// and an ordinary diagram on that thread then emits and compares its root
/// and child records. The quotient scope likewise.
#[test]
fn a_caught_unwind_leaves_no_scope_behind() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let caught = std::panic::catch_unwind(|| {
            super::expression::in_dressed_scope(|| -> usize {
                panic!("U7a.3 control: a panic inside the dressed scope")
            })
        });
        ensure!(caught.is_err(), "the dressed scope's panic is caught");
        ensure!(
            uncontracted::classify(false) == Kind::Root
                && uncontracted::classify(true) == Kind::Child
                && uncontracted::classify_ir_hard() == Kind::IrHard,
            "after the unwind: root {:?}, child {:?}, ir-hard {:?}",
            uncontracted::classify(false),
            uncontracted::classify(true),
            uncontracted::classify_ir_hard()
        );
        let caught = with_switch(on(), || {
            std::panic::catch_unwind(|| {
                uncontracted::scoped(uncontracted::Scope::Quotient, || -> usize {
                    panic!("U7a.3 control: a panic inside the quotient scope")
                })
            })
        });
        ensure!(caught.is_err(), "the quotient scope's panic is caught");
        ensure!(
            uncontracted::classify(false) == Kind::Root
                && uncontracted::classify(true) == Kind::Child,
            "after the quotient unwind: root {:?}, child {:?}",
            uncontracted::classify(false),
            uncontracted::classify(true)
        );
        // executed as their kinds: an ordinary diagram on the same thread
        let diagram = colour_factored(&load(L2_22_DOT)?)?;
        let (value, captured) = root_run(&diagram, on())?;
        let _ = value?;
        evaluated_except("L2 22 after the unwinds", &captured, &[])?;
        for kind in ROOT_CHILD {
            ensure!(
                captured
                    .iter()
                    .any(|a| a.kind == kind && a.outcome == "uncontracted"),
                "L2 22 after the unwinds: no {} record emitted and taken",
                kind.as_str()
            );
        }
        ensure!(
            captured
                .iter()
                .all(|a| matches!(a.kind, Kind::Root | Kind::Child)),
            "L2 22 after the unwinds: a record of another kind"
        );
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// the single-propagator shape (formerly the designed `one_loop_tree_cut`)
// ---------------------------------------------------------------------------

const L2_25_DOT: &str = include_str!("testdata/u7a/l2-d25.dot");

/// Lane sites: a one-loop remainder whose only propagator is the closing line
/// (after the Taylor step a massive tadpole; L2 25 has one, as L4 49 id 8 has)
/// is a record like every other one-loop remainder — vakint's one-loop
/// tadpole closure (closure/tadpole.rs) — no longer the designed decline
/// `one_loop_tree_cut`. In mode on every root record of L2 25 and L2 22 is
/// evaluated, the diagram's value equals mode off's, and exactly the
/// expected number of evaluated records is the single-propagator shape.
#[test]
fn the_single_propagator_shape_is_a_record_equal_to_todays_value() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        for (what, dot, shapes) in [("L2/25", L2_25_DOT, 1), ("L2/22", L2_22_DOT, 0)] {
            let diagram = colour_factored(&load(dot)?)?;
            let _ = ledger::take_lines();
            let (value, captured) = root_run(&diagram, on())?;
            let lines = ledger::take_lines();
            let value = value?;
            evaluated_except(what, &captured, &[])?;
            let (root, summary) = disposition_and_summary(&lines, Kind::Root)?;
            eprintln!("SITES_TADPOLE {what} on: {root}\n{summary}");
            ensure!(
                field(&root, "outcome") == Some("ok")
                    && field(&root, "error") == Some("none")
                    && field(&summary, "outcome") == Some("ok"),
                "{what} on: {root}\n{summary}"
            );
            let (off, nothing) = root_run(&diagram, Switch::OFF)?;
            ensure!(nothing.is_empty(), "{what}: mode off reports nothing");
            ensure!(atoms_equal(&value, &off?), "{what}: on differs from off");
            let mut tadpoles = 0;
            for attempt in captured
                .iter()
                .filter(|a| a.loops == 1 && a.outcome == "uncontracted")
            {
                let text = attempt
                    .text
                    .as_ref()
                    .ok_or_else(|| eyre!("{what}: an evaluated record without text"))?;
                let record = FactorizedNumerator::from_text(text).map_err(|e| eyre!("{e}"))?;
                let FactorizedKind::Closure(spec) = &record.kind else {
                    return Err(eyre!("{what}: not a closure record\n{text}"));
                };
                if uncontracted::single_propagator(&record.edges, spec.edge) {
                    tadpoles += 1;
                }
            }
            // lane-taylor: a one-loop record whose top grade vanishes is an
            // exact zero of R*'s expansion (outcome zero, no text): the
            // tadpole shape at the fixed mass carries only M² power classes
            let zeros = captured
                .iter()
                .filter(|a| a.loops == 1 && a.outcome == "zero")
                .count();
            ensure!(
                tadpoles + zeros == shapes,
                "{what}: {tadpoles} evaluated single-propagator records + {zeros} exact zeros, expected {shapes}"
            );
        }
        Ok(())
    })
}

/// The shape itself, on record edges: the closing line alone (a self-loop
/// at a `ct:` node, the legs external) is the single-propagator shape; a
/// one-loop remainder with a second propagator is not, nor one whose only
/// internal edge is not the closing line.
#[test]
fn single_propagator_is_the_closing_line_alone() {
    let edge = |id: usize, source: Endpoint, target: Endpoint| FactorizedEdge {
        id,
        source,
        target,
        source_hedge: None,
        target_hedge: None,
        particle: "g".into(),
        line: vakint::p_integral::factorized::LineKind::Vector,
        power: 1,
        mass_squared: Atom::Zero,
        momentum: vec![1, 0],
        factor: Atom::num(1),
    };
    let (ct, v) = (Endpoint::Vertex(3), Endpoint::Vertex(0));
    let legs = [
        edge(0, Endpoint::External, ct),
        edge(1, ct, Endpoint::External),
    ];
    let tadpole = [legs[0].clone(), legs[1].clone(), edge(8, ct, ct)];
    assert!(uncontracted::single_propagator(&tadpole, 8));
    assert!(!uncontracted::single_propagator(&tadpole, 7));
    let bubble = [
        legs[0].clone(),
        legs[1].clone(),
        edge(7, ct, v),
        edge(8, v, ct),
    ];
    assert!(!uncontracted::single_propagator(&bubble, 8));
    assert!(!uncontracted::single_propagator(&legs, 8));
}

// ---------------------------------------------------------------------------
// R2-I3: the record builder's impossible states are errors
// ---------------------------------------------------------------------------

/// A K1 attempt on the bare root remainder of `dot` with the closed root
/// `closed_root` (default: the beta's metric root).
fn root_site_attempt(
    dot: &str,
    closed_root: impl FnOnce(&Graph) -> ClosedRootNormalization,
) -> Result<uncontracted::Attempt> {
    let diagram = colour_factored(&load(dot)?)?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let vakint = Vakint::new()?;
    let uv = settings();
    let vakint_settings = uv.vakint.true_settings();
    let plan = RStarPlan::with_automatic_edge(&graph, model, &uv)?;
    let term = plan
        .ordinary_uv
        .iter()
        .find(|term| term.remainder.insertions.is_empty() && term.remainder.loops > 0)
        .ok_or_else(|| eyre!("{}: no bare root remainder", graph.name))?;
    let closure = RStarIntegrand::root_closure(&graph, &plan.support)?;
    let closed_root = closed_root(&graph);
    let auxiliary = auxiliary_mass();
    let children = BTreeMap::new();
    let site = Site {
        graph: &graph,
        model,
        plan: &plan,
        term,
        children: &children,
        root_closure: Some(&closure),
        closed_root: Some(&closed_root),
        closure_data: None,
        root_projector: true,
        root_edges: &[],
        reference_mass_squared: *REFERENCE_MASS_SQUARED,
        auxiliary_mass_squared: &auxiliary,
        settings: &vakint_settings,
        vakint: &vakint,
        uv_settings: &uv,
        top_mass: Some(TopMassTerms::Keep),
        epsilon: GS.dim_epsilon,
        today: "site-test".into(),
        ir_hard: None,
    };
    uncontracted::attempt(&site, Kind::Root, 1, Mode::On, || {
        RStarIntegrand::new_with_closure(
            &graph,
            model,
            &term.remainder,
            &[],
            plan.marked_edge,
            Atom::var(*REFERENCE_MASS_SQUARED),
            Some(&closure),
        )
    })
}

fn error_code(attempt: &uncontracted::Attempt) -> Option<&str> {
    match &attempt.outcome {
        Outcome::Error(decline) => Some(decline.code.as_str()),
        _ => None,
    }
}

/// R2-I3: `sigma`, `root_crown_paired` and `root_normalisation_momentum`
/// are states of the record builder that never occur on a correct site: a
/// regression that produced them must be an error, not a designed fallback.
/// Driven: a σ that does not fold the second root leg onto ±p(1) (L2 22's
/// bare root remainder, the external routing dropped) and a closed-root
/// factor that is not a scalar times a power of p².
#[test]
fn record_builder_states_are_errors() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let attempt = root_site_attempt(L2_22_DOT, |graph| {
            let mut closed_root = metric_root(graph);
            closed_root.external_routing.clear();
            closed_root
        })?;
        ensure!(
            error_code(&attempt) == Some("sigma"),
            "a σ that does not fold the legs: outcome {:?}",
            attempt.outcome
        );
        let q = |e: usize| function!(GS.emr_mom, e, mink());
        let factor = function!(SPENSO_TAG.dot, q(0), q(1)) * Atom::var(symbol!("u7ad_b_c"));
        let decline = split_root_factor(&factor, 0)
            .err()
            .ok_or_else(|| eyre!("the factor {factor} split"))?;
        ensure!(
            decline.code == "root_normalisation_momentum",
            "a closed-root factor with a momentum: {decline:?}"
        );
        // the control: the beta's own metric root is evaluated
        let attempt = root_site_attempt(L2_22_DOT, metric_root)?;
        ensure!(
            matches!(attempt.outcome, Outcome::Value(_)),
            "the metric root: outcome {:?}",
            attempt.outcome
        );
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// helper VH round 2 minors: the crown code (R2-M5), the second leg id (R2-M4)
// ---------------------------------------------------------------------------

/// The K2 attempt on the remainder {5,6} (with {7,8} contracted) of L3 36's
/// open child {5,6,7,8}, colour factored, with the crown `root_edges`
/// (`None`: the child's own) and the nested Δ `delta`.
fn child_site_attempt(
    root_edges: Option<Vec<EdgeIndex>>,
    delta: Atom,
) -> Result<uncontracted::Attempt> {
    let diagram = colour_factored(&load(L3_36_DOT)?)?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model();
    let vakint = Vakint::new()?;
    let uv = settings();
    let vakint_settings = uv.vakint.true_settings();
    let root_plan = RStarPlan::with_automatic_edge(&graph, model, &uv)?;
    let support = root_plan
        .counterterms
        .iter()
        .map(|call| call.argument.support.clone())
        .find(|support| uv_child_edge_ids(&graph, support) == [5, 6, 7, 8])
        .ok_or_else(|| eyre!("L3 36 has no child {{5,6,7,8}}"))?;
    let plan = RStarPlan::for_support(&graph, model, &support, &uv)?;
    let term = plan
        .ordinary_uv
        .iter()
        .find(|term| {
            join_edge_ids(&uv_child_edge_ids(&graph, &term.remainder.remaining)) == "5,6"
                && term.remainder.insertions.len() == 1
        })
        .ok_or_else(|| eyre!("the child plan has no term {{5,6}} with {{7,8}} contracted"))?;
    let nested = term.remainder.insertions[0].support.clone();
    let children = BTreeMap::from([(nested, delta.clone())]);
    let boundary = plan
        .root_boundary
        .clone()
        .ok_or_else(|| eyre!("a child plan has a root boundary"))?;
    let crown = graph
        .iter_edges_of(&boundary)
        .map(|(_, edge, _)| edge)
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    let root_edges = root_edges.unwrap_or(crown);
    let auxiliary = auxiliary_mass();
    let site = Site {
        graph: &graph,
        model,
        plan: &plan,
        term,
        children: &children,
        root_closure: None,
        closed_root: None,
        closure_data: None,
        root_projector: false,
        root_edges: &root_edges,
        reference_mass_squared: *REFERENCE_MASS_SQUARED,
        auxiliary_mass_squared: &auxiliary,
        settings: &vakint_settings,
        vakint: &vakint,
        uv_settings: &uv,
        top_mass: None,
        epsilon: GS.dim_epsilon,
        today: "site-test".into(),
        ir_hard: None,
    };
    let insertions = vec![delta];
    uncontracted::attempt(&site, Kind::Child, 1, Mode::On, || {
        RStarIntegrand::new_with_closure(
            &graph,
            model,
            &term.remainder,
            &insertions,
            plan.marked_edge,
            Atom::var(*REFERENCE_MASS_SQUARED),
            None,
        )
    })
}

/// R2-M5: a K2 crown that is not the remainder's soft edges (here: one crown
/// edge dropped, then none) is its own error code `crown`, not the K1 code
/// `routing`.
#[test]
fn crown_mismatch_is_its_own_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        // the nested Δ of {7,8} as wh-fixtures/k2-child-ins states it
        let fixture =
            FactorizedNumerator::from_text(include_str!("testdata/u7a/k2-child-ins.input.txt"))
                .map_err(|e| eyre!("{e}"))?;
        let insertion = fixture
            .insertions
            .first()
            .ok_or_else(|| eyre!("k2-child-ins has no insertion"))?;
        let delta = &insertion.coefficient * &insertion.factor;
        let full = child_site_attempt(None, delta.clone())?;
        ensure!(
            matches!(full.outcome, Outcome::Value(_)),
            "the child's own crown: outcome {:?}",
            full.outcome
        );
        let diagram = colour_factored(&load(L3_36_DOT)?)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let crown = graph
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .filter(|edge| [3usize, 4].contains(&usize::from(*edge)))
            .collect::<Vec<_>>();
        ensure!(crown.len() == 2, "L3 36's crown edges 3 and 4");
        for root_edges in [vec![crown[0]], Vec::new()] {
            let attempt = child_site_attempt(Some(root_edges.clone()), delta.clone())?;
            ensure!(
                error_code(&attempt) == Some("crown"),
                "crown {root_edges:?}: outcome {:?}",
                attempt.outcome
            );
        }
        Ok(())
    })
}

/// R2-M4: the incoming leg of a crown edge with both ends in the scope has
/// the record id `PAIRED_LEG_OFFSET + id` (the VERIFIED k2-child states legs
/// 4 and 100004), valid only while every edge id of the graph stays below
/// the offset; a graph that reaches it is the `crown` error, not a silent
/// collision.
#[test]
fn paired_crown_leg_ids_stay_below_the_offset() {
    assert_eq!(uncontracted::PAIRED_LEG_OFFSET, 100_000);
    assert_eq!(uncontracted::paired_leg_id(4, 26), Ok(100_004));
    assert_eq!(uncontracted::paired_leg_id(4, 99_999), Ok(100_004));
    let decline = uncontracted::paired_leg_id(4, 100_000).unwrap_err();
    assert_eq!(decline.code, "crown");
}

// ---------------------------------------------------------------------------
// U7a alone finding: a paired crown edge's incoming leg on a `ct:` node
// ---------------------------------------------------------------------------

const L5_101213_DOT: &str = include_str!("testdata/u7a/l5-d045537.dot");

/// U7a-ALONE-FINDING: L5 101213 (regrouped 45537) run alone, the 4-loop
/// child {2,3,4,5,6,8,9,10,11,12,13}. Its crown edge 7 has both ends in the
/// child (legs 7 out of vertex 1, 100007 into vertex 7); remainder record
/// id 2 contracts {12,13} onto the `ct:` vertex 6, which carries leg 100007
/// (half-edge 13). The Δ of {12,13} that this graph fills itself is written
/// with `Q(7, ..)`, the GRAPH's momentum of that boundary edge, which is not
/// a momentum of a leg on vertex 6: vakint refused the record
/// (`error:vakint:UnsupportedTensor`, "not a boundary momentum of the
/// insertion") and the diagram failed in check and on. In a set the Δ came
/// from 059943's fill, written in `Q(9)` and `Q(11)`, and compared. The
/// emitter writes the incoming leg's own momentum `Q(100007)` (equal to
/// `Q(7)`): every record is evaluated, check is today's value, on agrees.
#[test]
fn paired_crown_incoming_leg_on_a_ct_node() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let diagram = colour_factored(&load(L5_101213_DOT)?)?;
        let support = [2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13];
        let (off, nothing) = child_run(&diagram, &support, Switch::OFF)?;
        let off = off?;
        ensure!(nothing.is_empty());
        for (mode, switch) in [("on", on())] {
            let (value, captured) = child_run(&diagram, &support, switch)?;
            let value = value.map_err(|error| eyre!("L5 101213 child {mode}: {error:#}"))?;
            evaluated_except(&format!("L5 101213 child {mode}"), &captured, &[])?;
            let crown = captured
                .iter()
                .filter(|a| a.kind == Kind::Child && a.outcome == "uncontracted")
                .filter_map(|a| a.text.as_deref())
                .find(|text| {
                    text.contains("contracted=12,13 ")
                        && text.contains("\nedge\t100007\tsource=ext\ttarget=6\t")
                        && text.contains("\ninsertion\t6\thedges=13,17,21\t")
                });
            let Some(text) = crown else {
                return Err(eyre!(
                    "L5 101213 child {mode}: no evaluated record with {{12,13}} contracted onto vertex 6 next to leg 100007"
                ));
            };
            let factor = text
                .lines()
                .find(|line| line.starts_with("insertion_factor\t6\t"))
                .unwrap_or_default();
            eprintln!("U7A_ALONE L5 101213 {mode}: {factor}");
            ensure!(
                !factor.contains("::Q(7,"),
                "L5 101213 child {mode}: the insertion at vertex 6 keeps Q(7): {factor}"
            );
            if mode == "check" {
                ensure!(value == off, "check returns today's Δ");
            } else {
                ensure!(atoms_equal(&value, &off), "L5 101213: on differs from off");
            }
        }
        Ok(())
    })
}

/// The rename itself: only an incoming leg on the node renames, an edge
/// with both legs (or only its outgoing one) on the node keeps its id.
#[test]
fn crown_legs_at_node_renames_only_an_incoming_leg() {
    test_initialise().unwrap();
    let q = |e: usize| function!(GS.emr_mom, e, mink());
    let crowns = [
        uncontracted::PairedCrown {
            edge: 7,
            source_hedge: 12,
            incoming: 100_007,
            sink_hedge: 13,
        },
        uncontracted::PairedCrown {
            edge: 3,
            source_hedge: 4,
            incoming: 100_003,
            sink_hedge: 5,
        },
    ];
    let delta = q(7) + q(3) + q(9);
    // node 6 carries 13 (7's incoming leg) and 17; node 1 carries 12 (7's
    // outgoing leg); node 2 carries both legs of 3
    let ends = [(6, 13), (6, 17), (1, 12), (2, 4), (2, 5)];
    assert_eq!(
        uncontracted::crown_legs_at_node(&delta, 6, &ends, &crowns),
        q(100_007) + q(3) + q(9)
    );
    assert_eq!(
        uncontracted::crown_legs_at_node(&delta, 1, &ends, &crowns),
        delta
    );
    assert_eq!(
        uncontracted::crown_legs_at_node(&delta, 2, &ends, &crowns),
        delta
    );
}

/// IRH (iii) on the gated G-D: a field outside the insertions that is not
/// provably regular at ε = 0 is the refusal (an error) `factor_eps_pole`
/// before the record is written. The pure test, every spelling: the
/// production fields (a vertex polynomial in tensors with `mink(d, ..)`, the
/// projector normalisations 1/(d-1), 1/d, 1/(d+2), a positive power of ε)
/// pass; ε^-1, a pole hidden in a sum, 1/(d-4), -2/(d-4), a tensor under a
/// negative power (Astra's tensor-hidden spelling) and Γ(ε) (an ε inside a
/// function argument) are refused.
#[test]
fn factor_eps_pole_reads_every_spelling() {
    let _ = test_initialise();
    let eps = Atom::var(GS.dim_epsilon);
    let d = Atom::var(GS.dim);
    let mu = Minkowski {}.new_rep(GS.dim).to_symbolic([Atom::var(symbol!("mu"))]);
    let nu = Minkowski {}.new_rep(GS.dim).to_symbolic([Atom::var(symbol!("nu"))]);
    let g = function!(symbol!("g_test"), mu.clone(), nu.clone());
    let q = function!(GS.emr_mom, 5, mu.clone());
    let vertex = (&q * Atom::var(symbol!("gs"))) + &g;
    let scalars = (&d - Atom::num(1)).pow(Atom::num(-1))
        * d.clone().pow(Atom::num(-1))
        * (&d + Atom::num(2)).pow(Atom::num(-1));
    for regular in [
        Atom::num(1),
        vertex.clone(),
        scalars.clone(),
        &scalars * &g,
        &vertex * eps.clone().pow(Atom::num(2)),
        &vertex * (Atom::num(1) + &eps),
    ] {
        assert_eq!(uncontracted::factor_eps_pole(&regular), None, "{regular}");
    }
    let pole = |atom: Atom, why: &str| {
        let found = uncontracted::factor_eps_pole(&atom);
        assert!(
            found.as_deref().is_some_and(|found| found.starts_with(why)),
            "{atom}: {found:?}"
        );
    };
    pole(&vertex * eps.clone().pow(Atom::num(-1)), "a pole of order 1");
    pole(&vertex + eps.clone().pow(Atom::num(-1)), "a pole of order 1");
    pole(&vertex * eps.clone().pow(Atom::num(-3)), "a pole of order 3");
    pole((&d - Atom::num(4)).pow(Atom::num(-1)), "a pole of order 1");
    pole(
        Atom::num(-2) * (&d - Atom::num(4)).pow(Atom::num(-1)) * &vertex,
        "a pole of order 1",
    );
    pole(
        Atom::num(-2) * (&g * &g - Atom::num(4)).pow(Atom::num(-1)),
        "a tensor under a negative power",
    );
    pole(
        function!(symbol!("Gamma"), eps.clone()) * &vertex,
        "an order in ε that is not provably",
    );
}

/// IRH (iii) end to end on a real K2 site (L3 36, child {5,6,7,8}, {7,8}
/// contracted): (1) the record as built has no such field; (2) the same
/// record with ε^-1 in a VERTEX factor (the `hidden` witness's shape) is
/// refused by vakint's gated validation with `NotScalar` "a pole in ε
/// outside an insertion" (`vakint:NotScalar`), and our pre-write check
/// names it; (3) the builder refuses such a record BEFORE it is written:
/// with ε^-1 on one edge factor and ε on another the attempt is the error
/// `error:factor_eps_pole`, no record text.
#[test]
fn a_pole_outside_the_insertions_is_refused_before_the_record() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let fixture =
            FactorizedNumerator::from_text(include_str!("testdata/u7a/k2-child-ins.input.txt"))
                .map_err(|e| eyre!("{e}"))?;
        let insertion = fixture
            .insertions
            .first()
            .ok_or_else(|| eyre!("k2-child-ins has no insertion"))?;
        let delta = &insertion.coefficient * &insertion.factor;
        let eps = Atom::var(GS.dim_epsilon);
        // (1) the record as built
        let full = child_site_attempt(None, delta.clone())?;
        ensure!(
            matches!(full.outcome, Outcome::Value(_)),
            "unmodified: outcome {:?}",
            full.outcome
        );
        let text = full
            .text
            .clone()
            .ok_or_else(|| eyre!("a built record has its text"))?;
        let record = FactorizedNumerator::from_text(&text).map_err(|e| eyre!("{e}"))?;
        ensure!(
            uncontracted::record_eps_pole(&record).is_none(),
            "the built record: {:?}",
            uncontracted::record_eps_pole(&record)
        );
        // (2) ε^-1 in a vertex factor: vakint refuses it, not designed
        let mut hidden = record.clone();
        let vertex = hidden
            .vertices
            .iter_mut()
            .find(|vertex| !vertex.rule.starts_with("ct:"))
            .ok_or_else(|| eyre!("the record has a model vertex"))?;
        let id = vertex.id;
        vertex.factor = &vertex.factor * eps.clone().pow(Atom::num(-1));
        let ours = uncontracted::record_eps_pole(&hidden);
        ensure!(
            ours.as_deref()
                .is_some_and(|ours| ours.starts_with(&format!("vertex {id} factor: a pole of order 1"))),
            "ours: {ours:?}"
        );
        let refusal = hidden
            .validate()
            .err()
            .ok_or_else(|| eyre!("vakint accepted a pole in a vertex factor"))?;
        ensure!(
            matches!(&refusal, FactorizedError::NotScalar { detail, .. }
                if detail.starts_with("a pole in ε outside an insertion")),
            "vakint: {refusal:?}"
        );
        let decline = Decline::vakint(&refusal);
        ensure!(decline.code == "vakint:NotScalar", "{decline:?}");
        // (3) the builder declines it before writing
        let hook: InsertionHook = Rc::new(
            move |kind: Kind, _node: usize, _delta: &mut Atom, edges: &mut [FactorizedEdge]| {
                if kind != Kind::Child || edges.len() < 2 {
                    return;
                }
                let eps = Atom::var(GS.dim_epsilon);
                edges[0].factor = &edges[0].factor * eps.clone().pow(Atom::num(-1));
                edges[1].factor = &edges[1].factor * eps;
            },
        );
        let attempt = with_insertion_hook(hook, || child_site_attempt(None, delta.clone()))?;
        match &attempt.outcome {
            Outcome::Error(decline) => {
                ensure!(decline.code == "factor_eps_pole", "{decline:?}");
                ensure!(
                    decline.detail.contains("factor: a pole of order 1"),
                    "{decline:?}"
                );
            }
            other => return Err(eyre!("expected error:factor_eps_pole, got {other:?}")),
        }
        ensure!(attempt.text.is_none(), "a refused record is never written");
        Ok(())
    })
}
// ---------------------------------------------------------------------------
// U8 (G-2): the uvind decline on every kind (helper VH 2's design; code
// `uvind_head`, helper `record_uvind_head`)
// ---------------------------------------------------------------------------

/// `gammalooprs::uvind` as a function head (as `restore_numerator` writes it).
fn uvind() -> Atom {
    function!(GS.uvaind, 1)
}

/// `record_uvind_head` names the first field carrying the head (helper VH 2's
/// helper: the field's name), in every field the writer serialises; a record
/// without it is `None`; the pole
/// check does NOT take such a record first (it has no ε), so it is counted
/// under `uvind_head`, not `factor_eps_pole`.
#[test]
fn uvind_record_fields_are_named() -> Result<()> {
    let fixture =
        FactorizedNumerator::from_text(include_str!("testdata/u7a/k2-child-ins.input.txt"))
            .map_err(|e| eyre!("{e}"))?;
    ensure!(
        uncontracted::record_uvind_head(&fixture).is_none(),
        "no_uvind_is_none: {:?}",
        uncontracted::record_uvind_head(&fixture)
    );
    let u = uvind();
    let mut cases: Vec<(String, FactorizedNumerator)> = Vec::new();
    let mut r = fixture.clone();
    r.insertions[0].factor = &r.insertions[0].factor * &u;
    let ins = format!("insertion {} ", fixture.insertions[0].vertex);
    cases.push((ins.clone() + "factor", r));
    let mut r = fixture.clone();
    r.insertions[0].coefficient = &r.insertions[0].coefficient * &u;
    cases.push((ins + "coefficient", r));
    let mut r = fixture.clone();
    let vertex = r
        .vertices
        .iter_mut()
        .find(|vertex| !vertex.rule.starts_with("ct:"))
        .ok_or_else(|| eyre!("a model vertex"))?;
    vertex.factor = &vertex.factor * &u;
    cases.push(("vertex ".into(), r));
    let mut r = fixture.clone();
    r.edges[0].factor = &r.edges[0].factor * &u;
    cases.push(("edge ".into(), r));
    let mut r = fixture.clone();
    r.prefactor.colour = &r.prefactor.colour * &u;
    cases.push(("prefactor colour".into(), r));
    let mut r = fixture.clone();
    r.prefactor.scalars = &r.prefactor.scalars * &u;
    cases.push(("prefactor scalars".into(), r));
    for (field, record) in cases {
        let found = uncontracted::record_uvind_head(&record);
        ensure!(
            found.as_deref().is_some_and(|found| found.starts_with(&field)),
            "{field}: {found:?}"
        );
        ensure!(
            uncontracted::record_eps_pole(&record).is_none(),
            "{field}: the pole check takes the record first: {:?}",
            uncontracted::record_eps_pole(&record)
        );
    }
    Ok(())
}

/// uvind_record_declines_as_uvind_head, K2 (child) end to end on L3 36's
/// child site: the Δ at the `ct:` node (an insertion's coefficient and
/// factor) carrying the head is declined BEFORE the record is written
/// (declined:uvind_head, no record text), so today's (contracted) path takes
/// it; before U8's G-2 only the surrogate kind had this check.
#[test]
fn uvind_record_is_refused_as_uvind_head_child() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let fixture =
            FactorizedNumerator::from_text(include_str!("testdata/u7a/k2-child-ins.input.txt"))
                .map_err(|e| eyre!("{e}"))?;
        let insertion = fixture
            .insertions
            .first()
            .ok_or_else(|| eyre!("k2-child-ins has no insertion"))?;
        let delta = &insertion.coefficient * &insertion.factor;
        // the Δ, and separately one edge factor, carrying the head
        let in_delta: InsertionHook = Rc::new(
            move |kind: Kind, _node: usize, delta: &mut Atom, _edges: &mut [FactorizedEdge]| {
                if kind == Kind::Child {
                    *delta = &*delta * uvind();
                }
            },
        );
        // (an edge factor is not used: a compensating 1/uvind on another
        // edge is a tensor under a negative power, refused first as
        // factor_eps_pole; the field scan itself is
        // uvind_record_fields_are_named)
        for (what, hook) in [("Δ", in_delta)] {
            let attempt = with_insertion_hook(hook, || child_site_attempt(None, delta.clone()))?;
            match &attempt.outcome {
                Outcome::Error(decline) => {
                    ensure!(decline.code == "uvind_head", "{what}: {decline:?}");
                    ensure!(
                        decline.detail.contains("carries gammalooprs::uvind"),
                        "{what}: {decline:?}"
                    );
                }
                other => {
                    return Err(eyre!(
                        "{what}: expected error:uvind_head, got {other:?}"
                    ));
                }
            }
            ensure!(
                attempt.text.is_none(),
                "{what}: a refused record is never written"
            );
        }
        // the control: the same site without the head is a value
        let control = child_site_attempt(None, delta)?;
        ensure!(
            matches!(control.outcome, Outcome::Value(_)),
            "control: {:?}",
            control.outcome
        );
        Ok(())
    })
}

/// uvind_record_declines_as_uvind_head, K1 (root) end to end on L2 22's
/// bare root remainder: the closed-root normalisation carrying the head
/// (it reaches the record's `prefactor scalars`) is declined before the
/// record is written.
#[test]
fn uvind_record_is_refused_as_uvind_head_root() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let attempt = root_site_attempt(L2_22_DOT, |graph| {
            let mut closed_root = metric_root(graph);
            closed_root.factor = &closed_root.factor * uvind();
            closed_root
        })?;
        match &attempt.outcome {
            Outcome::Error(decline) => {
                ensure!(decline.code == "uvind_head", "{decline:?}");
                ensure!(
                    decline.detail.starts_with("prefactor scalars carries gammalooprs::uvind"),
                    "{decline:?}"
                );
            }
            other => return Err(eyre!("expected error:uvind_head, got {other:?}")),
        }
        ensure!(attempt.text.is_none(), "a refused record is never written");
        Ok(())
    })
}
