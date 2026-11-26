//! IR outer integration through the remainder boundary (lane irb,
//! `lane-irb/DESIGN.md` §7 V0). The modes are set per test on this thread
//! (`with_boundary_mode`, `with_ir_outer_boundary`, `with_ir_hard`), never
//! through the environment.
//!
//! The fixtures are closed metric roots of production background diagrams
//! (colour factored) through `projected_counterterm_closing_root_scalar`, with
//! `GAMMALOOP_IR_HARD=closed` (the skeleton ladder's closed moments).

use std::collections::BTreeMap;

use eyre::{Result, ensure, eyre};
use linnet::half_edge::involution::HedgePair;
use symbolica::atom::{Atom, AtomCore};
use vakint::Vakint;

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt, graph::Graph, initialisation::test_initialise,
    utils::GS, uv::approx::streamed::with_production_piece_limit,
};

use super::{
    REFERENCE_MASS_SQUARED, RStarPlan,
    boundary::{
        BoundaryMode, ClosedRootNormalization, IrOuterBoundary, with_boundary_mode,
        with_ir_outer_boundary,
    },
    closed::with_ir_hard,
    evaluate::with_supplied_probe,
    expression::RStarIntegrand,
    recursive_tests::{colour_factored, load, settings},
};

const FIXTURES: [(&str, &str); 6] = [
    ("L2/0", include_str!("testdata/l2-d0.dot")),
    ("L2/8", include_str!("testdata/l2-d8.dot")),
    ("L3/6", include_str!("testdata/l3-d6.dot")),
    ("L3/166", include_str!("testdata/l3-d166.dot")),
    ("L3/185", include_str!("testdata/l3-d185.dot")),
    ("L3/241", include_str!("testdata/l3-d241.dot")),
];

/// A closed-root normalisation that is `factor · σ` by construction (as
/// `boundary_tests::test_normalization`): `σ` maps both external edges to the
/// first one.
fn normalization(graph: &Graph) -> ClosedRootNormalization {
    use spenso::network::tags::SPENSO_TAG;
    use symbolica::{function, id::Replacement, symbol};
    let external = graph
        .iter_edges()
        .filter_map(|(pair, edge, _)| match pair {
            HedgePair::Unpaired { flow, .. } => Some((edge, flow)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let (p, p_flow) = external[0];
    let external_routing = external
        .iter()
        .map(|(edge, flow)| {
            let sign = if *edge == p || *flow != p_flow { 1 } else { -1 };
            Replacement::new(
                function!(GS.emr_mom, usize::from(*edge), crate::utils::W_.x___).to_pattern(),
                (Atom::num(sign) * function!(GS.emr_mom, usize::from(p), crate::utils::W_.x___))
                    .to_pattern(),
            )
        })
        .collect::<Vec<_>>();
    use spenso::structure::representation::{Minkowski, RepName};
    let minkowski = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
    let q = function!(GS.emr_mom, usize::from(p), minkowski);
    let factor = Atom::var(symbol!("ir_outer_test_channel"))
        * graph
            .global_prefactor
            .num
            .replace_multiple(&external_routing)
        / (Atom::i() * function!(SPENSO_TAG.dot, &q, &q))
        / (Atom::var(GS.dim) - 1);
    ClosedRootNormalization {
        external: p,
        external_routing,
        factor,
    }
}

/// One closed-root counterterm of a fixture under the IR outer mode `mode`
/// (remainder boundary on, STRICT), with the route census of the run.
struct Fixture {
    name: &'static str,
    graph: Graph,
    diagram: feynkit_graph::FeynmanDiagram,
    plan: RStarPlan,
    closed_root: ClosedRootNormalization,
}

impl Fixture {
    fn new(name: &'static str, dot: &str) -> Result<Self> {
        let settings = settings();
        let diagram = colour_factored(&load(dot)?)?;
        let graph = diagram.to_gamma_loop_graph(None, true)?;
        let plan = RStarPlan::with_automatic_edge(&graph, diagram.model(), &settings)?;
        let closed_root = normalization(&graph);
        Ok(Self {
            name,
            graph,
            diagram,
            plan,
            closed_root,
        })
    }

    fn run(&self, vakint: &Vakint, mode: IrOuterBoundary) -> Result<Atom> {
        let settings = settings();
        let closed_root = &self.closed_root;
        let callback = |tensor: &Atom| -> Result<Atom> {
            Ok(tensor.replace_multiple(&closed_root.external_routing) * &closed_root.factor)
        };
        with_ir_hard("closed", || {
            with_boundary_mode(BoundaryMode::On, true, || {
                with_ir_outer_boundary(mode, || {
                    self.plan.projected_counterterm_closing_root_scalar(
                        &self.graph,
                        self.diagram.model(),
                        vakint,
                        &settings,
                        &callback,
                        closed_root,
                    )
                })
            })
        })
    }
}

/// The route counters of this thread since the last call.
fn census() -> BTreeMap<String, u64> {
    super::strict::take_census()
}

fn count(census: &BTreeMap<String, u64>, key: &str) -> u64 {
    census.get(key).copied().unwrap_or(0)
}

/// The counts of `route` in every scope (`route`, `route:{scope}`).
fn scopes(census: &BTreeMap<String, u64>, route: &str) -> u64 {
    let scoped = format!("{route}:");
    census
        .iter()
        .filter(|(key, _)| key.as_str() == route || key.starts_with(&scoped))
        .map(|(_, count)| count)
        .sum()
}

/// The boundary value of every IR outer integration whose hard remainder has
/// two loops equals the expanded (single-mass) value: the counterterm with
/// the boundary (on) equals the counterterm with the expanded path (off)
/// exactly, and check mode compares every such term and returns the same
/// value. One-loop hard remainders take the boundary too
/// (`route:ir_outer_boundary_l1`, the lifted one-loop gate) under the same
/// comparison; `route:ir_outer_integral` is the sum of the routes; the expanded
/// integrals fall by exactly the boundary count.
#[test]
fn ir_outer_boundary_equals_the_expanded_path() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let mut boundaries = 0;
        let mut one_loop = 0;
        for (name, dot) in FIXTURES {
            let fixture = Fixture::new(name, dot)?;
            let _ = census();
            let off = fixture.run(&vakint, IrOuterBoundary::Off)?;
            let off_census = census();
            let on = fixture.run(&vakint, IrOuterBoundary::On)?;
            let on_census = census();
            let check = fixture.run(&vakint, IrOuterBoundary::Check)?;
            let check_census = census();
            let total = count(&on_census, "route:ir_outer_integral");
            let boundary = scopes(&on_census, "route:ir_outer_boundary");
            let local = scopes(&on_census, "route:ir_outer_local");
            let loop1 = scopes(&on_census, "route:ir_outer_boundary_l1");
            let not_admitted = on_census
                .iter()
                .filter(|(key, _)| key.starts_with("route:ir_outer_not_admitted"))
                .map(|(_, count)| count)
                .sum::<u64>();
            eprintln!(
                "IR_OUTER_TEST {name} ir_outer_integral={total} boundary={boundary} one_loop={loop1} local={local} not_admitted={not_admitted} checks={} on==off:{}",
                count(&check_census, "route:ir_outer_boundary_check"),
                on == off
            );
            ensure!(
                total == boundary + local + loop1 + not_admitted,
                "{name}: the IR outer routes do not add up: {on_census:?}"
            );
            ensure!(
                count(&off_census, "route:ir_outer_integral") == total,
                "{name}: the IR outer integration count depends on the mode"
            );
            ensure!(
                count(&off_census, "fallback:ir_outer_boundary_off") == boundary + loop1,
                "{name}: mode off must count every admitted term as a fallback"
            );
            ensure!(
                scopes(&off_census, "route:expanded_integral")
                    == scopes(&on_census, "route:expanded_integral") + boundary + loop1,
                "{name}: the expanded integrals must fall by the boundary count"
            );
            ensure!(
                count(&check_census, "route:ir_outer_boundary_check") == boundary + loop1,
                "{name}: check mode must compare every boundary term"
            );
            ensure!(
                // GammaLoop-side fallbacks; vakint's own (`fallback:vakint_*`,
                // e.g. the finaliser's joint expansion, lane vsr-d) are merged
                // into the census since vakint's strict scope and are counted
                // by the ladder (GAMMALOOP_VAKINT_STRICT=count), not this lane's.
                !on_census
                    .keys()
                    .any(|key| key.starts_with("fallback:") && !key.starts_with("fallback:vakint_")),
                "{name}: fallbacks in mode on: {on_census:?}"
            );
            let difference = (&off - &on).expand();
            ensure!(
                on == off || difference.is_zero(),
                "{name}: the IR outer boundary changes the counterterm by {difference}"
            );
            ensure!(
                (&check - &on).expand().is_zero(),
                "{name}: check mode must return the boundary value"
            );
            boundaries += boundary;
            one_loop += loop1;
        }
        eprintln!("IR_OUTER_TEST boundaries={boundaries} one_loop={one_loop}");
        ensure!(boundaries >= 1, "no IR outer term took the boundary");
        ensure!(one_loop >= 1, "no one-loop IR outer term took the boundary");
        Ok(())
    })
}

/// The strict rule: inside the (GammaLoop) strict scope the boundary may not be
/// bypassed. Only idenso's scope is entered, as the ladder does with
/// `GAMMALOOP_VAKINT_STRICT=count`: vakint's own finaliser fallback
/// (`fallback:vakint_finalize_joint_expansion`, an ordinary remainder of
/// L3/6) is not this lane's rule. The boundary may not be
/// bypassed — mode off is a hard error at the first admitted IR outer
/// term (one or more loops), naming the graph, correction, term and forest; mode on runs.
#[test]
fn bypassing_the_ir_outer_boundary_is_a_strict_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let mut fired = 0;
        for (name, dot) in FIXTURES {
            let fixture = Fixture::new(name, dot)?;
            let _ = census();
            let on = idenso::strict::in_strict_scope(|| fixture.run(&vakint, IrOuterBoundary::On));
            let on_census = census();
            let boundary = scopes(&on_census, "route:ir_outer_boundary")
                + scopes(&on_census, "route:ir_outer_boundary_l1");
            let off = idenso::strict::in_strict_scope(|| fixture.run(&vakint, IrOuterBoundary::Off));
            let _ = census();
            match (boundary, off) {
                (0, off) => {
                    // No admitted term: off takes nothing off the boundary.
                    if let (Ok(on), Ok(off)) = (&on, &off) {
                        ensure!((on - off).expand().is_zero(), "{name}: on != off");
                    }
                }
                (_, Ok(_)) => return Err(eyre!("{name}: mode off ran inside the strict scope")),
                (_, Err(error)) => {
                    let text = format!("{error:#}");
                    ensure!(
                        idenso::strict::is_fallback(&error)
                            || text.contains("ir_outer_boundary_off"),
                        "{name}: not a strict fallback error: {text}"
                    );
                    ensure!(
                        text.contains("ir_outer_boundary_off")
                            && text.contains(&format!("graph {}", fixture.graph.name))
                            && text.contains("IR correction")
                            && text.contains("forest"),
                        "{name}: the strict error must name the site, graph, correction, term and forest: {text}"
                    );
                    let _ = on.map_err(|error| {
                        eyre!("{name}: mode on failed in the strict scope: {error:#}")
                    })?;
                    eprintln!("IR_OUTER_STRICT {name} fired: {text}");
                    fired += 1;
                }
            }
            let _ = fixture.name;
        }
        ensure!(fired >= 1, "the strict rule never fired");
        Ok(())
    })
}

/// `split_routed_groups`: an ordinary remainder is one group, exactly its
/// `split_routed`; the same product supplied as an IR outer integrand gives
/// the same single group; a sum with different denominator powers groups by
/// monomial with den-free coefficients; a missing or positive denominator is
/// a `den_split` decline. Every admitted ordinary remainder rebuilt through
/// the IR outer entry gives the identical boundary.
#[test]
fn supplied_integrands_group_by_denominator_monomial() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let mut checked = 0;
        for (name, dot) in FIXTURES {
            let fixture = Fixture::new(name, dot)?;
            let model = fixture.diagram.model();
            let root_edges = fixture
                .graph
                .iter_edges()
                .filter(|(pair, _, _)| !pair.is_paired())
                .map(|(_, edge, _)| edge)
                .collect::<Vec<_>>();
            for term in &fixture.plan.ordinary_uv {
                if !term.counterterms.is_empty()
                    || term.remainder.loops < 2
                    || term
                        .remainder
                        .is_scaleless(&fixture.graph, fixture.plan.marked_edge)
                {
                    continue;
                }
                let remainder = RStarIntegrand::new_with_closure(
                    &fixture.graph,
                    model,
                    &term.remainder,
                    &[],
                    fixture.plan.marked_edge,
                    Atom::var(*REFERENCE_MASS_SQUARED),
                    None,
                )?;
                let ordinary = remainder
                    .split_routed()
                    .map_err(|reason| eyre!("{reason}"))?;
                ensure!(
                    remainder
                        .split_routed_groups()
                        .map_err(|reason| eyre!("{reason}"))?
                        == vec![ordinary.clone()],
                    "{name}: an ordinary remainder is one group"
                );
                let routed = remainder.routed_expression().clone();
                let supplied = remainder.supplied(&routed, &root_edges)?;
                let groups = supplied
                    .split_routed_groups()
                    .map_err(|reason| eyre!("{reason}"))?;
                ensure!(groups.len() == 1, "{name}: one product is one group");
                ensure!(
                    groups[0].1 == ordinary.1 && (&groups[0].0 - &ordinary.0).expand().is_zero(),
                    "{name}: the supplied product splits as the ordinary one"
                );
                // A sum: N·D + 7·N·D·den(e)^-1 (den(e)^-2 in the second).
                let (numerator, dens) = ordinary;
                let product = Atom::mul_many(dens.iter());
                let extra = dens[0].clone();
                let sum = &numerator * &product + Atom::num(7) * &numerator * &product * &extra;
                let groups = remainder
                    .supplied(&sum, &root_edges)?
                    .split_routed_groups()
                    .map_err(|reason| eyre!("{reason}"))?;
                ensure!(groups.len() == 2, "{name}: two monomials are two groups");
                ensure!(
                    groups
                        .iter()
                        .all(|(n, d)| !n.contains_symbol(GS.den) && d.len() == dens.len()),
                    "{name}: den-free numerators, one den per paired edge"
                );
                let numerators = groups.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>();
                ensure!(
                    (Atom::add_many(numerators.iter()) - Atom::num(8) * &numerator)
                        .expand()
                        .is_zero(),
                    "{name}: the group numerators are N and 7N"
                );
                // A missing denominator, a denominator in the numerator.
                let missing = &numerator * Atom::mul_many(dens[1..].iter());
                let declined = remainder
                    .supplied(&missing, &root_edges)?
                    .split_routed_groups();
                ensure!(
                    declined
                        .as_ref()
                        .is_err_and(|reason| reason.starts_with("den_split")),
                    "{name}: a missing denominator must decline: {declined:?}"
                );
                let positive = &numerator * &product * extra.pow(-2);
                let declined = remainder
                    .supplied(&positive, &root_edges)?
                    .split_routed_groups();
                ensure!(
                    declined
                        .as_ref()
                        .is_err_and(|reason| reason.starts_with("den_split")),
                    "{name}: a positive denominator must decline: {declined:?}"
                );
                checked += 1;
            }
            // The equivalence: every admitted ordinary remainder of the
            // closed root built through the IR outer entry (V0.3).
            let (value, (compared, identical)) =
                with_supplied_probe(|| fixture.run(&vakint, IrOuterBoundary::On));
            let _ = value?;
            eprintln!("IR_OUTER_PROBE {name} compared={compared} identical={identical}");
            ensure!(
                compared == identical,
                "{name}: {} of {compared} remainders build another boundary through the IR outer entry",
                compared - identical
            );
            checked += compared;
        }
        ensure!(checked >= 1, "nothing was checked");
        Ok(())
    })
}
