//! Test the open soft quotient before forming its expensive hard moments.

use eyre::{Result, bail, ensure};
use linnet::half_edge::involution::{EdgeIndex, HedgePair};
use symbolica::atom::{Atom, AtomCore, AtomView};

use super::{CountertermCall, Evaluation, Graph, Instant, IrCorrection, Model, top_mass};

/// A primitive two-line quotient around a two-point vertex. Its nominal
/// degree is only a prefilter: q² + m² and q²/ε can both have a nonzero Δ.
fn primitive_pair<'a>(graph: &Graph, correction: &'a IrCorrection) -> Option<&'a CountertermCall> {
    let [forest] = correction.forest.as_slice() else {
        return None;
    };
    let [call] = forest.steps.as_slice() else {
        return None;
    };
    let [slot] = call.argument.insertions.as_slice() else {
        return None;
    };
    if correction.taylor_order != 0 || call.argument.loops != 1 || slot.support != correction.hard {
        return None;
    }
    let mut edges = graph.underlying.iter_edges_of(&call.argument.remaining);
    let [
        (HedgePair::Paired { source: a, sink: b }, _, first),
        (HedgePair::Paired { source: c, sink: d }, _, second),
    ] = [edges.next()?, edges.next()?]
    else {
        return None;
    };
    if edges.next().is_some()
        || first.data.is_dummy
        || second.data.is_dummy
        || [first.data, second.data]
            .iter()
            .any(|e| e.extra_data.vakint_edge_power.is_some_and(|p| p != 1))
    {
        return None;
    }
    let [a, b, c, d] = [a, b, c, d].map(|h| graph.underlying.node_id(h));
    if a == b || c == d {
        return None;
    }
    // Both external ends lie on the connected hard component. The middle
    // vertex has exactly two half-edges in the original graph, so no real
    // external momentum or third carrier enters there, in any loop basis.
    let on_hard = |v| {
        graph
            .underlying
            .iter_nodes_of(&correction.hard)
            .any(|(n, _, _)| n == v)
    };
    let soft_end = |u, v| match (on_hard(u), on_hard(v)) {
        (true, false) => Some(v),
        (false, true) => Some(u),
        _ => None,
    };
    let middle = soft_end(a, b)?;
    if soft_end(c, d)? != middle {
        return None;
    }
    let (_, half_edges, vertex) = graph
        .underlying
        .iter_nodes()
        .find(|(n, _, _)| *n == middle)?;
    (half_edges.count() == 2 && vertex.dod.value > 0).then_some(call)
}

/// The plan-level soft-line rule (notes/11 §6a): the correction's forest is
/// the single step G/H (one forest, one step, one insertion slot equal to
/// the hard part), its quotient is exactly one internal propagator with both
/// ends on H (a one-loop self-loop on the contracted vertex), and that line
/// is massless, not dummy, of power 1 and with a polynomial numerator, at a
/// Taylor order >= 0. Its soft block has no vertex of its own and q-degree
/// 4 - 2 + (numerator degree) + (moment degree) >= 2, so its massless vacuum
/// counterterm is a polynomial of positive degree in scales it does not
/// have: zero for every Taylor term and ε order. Returns the soft edge. The
/// implementation precondition is separate ([`soft_line_zero`]).
pub(in crate::uv::rstar) fn soft_line(
    graph: &Graph,
    model: &Model,
    correction: &IrCorrection,
) -> Option<EdgeIndex> {
    use crate::uv::uv_graph::UVE;
    let [forest] = correction.forest.as_slice() else {
        return None;
    };
    let [call] = forest.steps.as_slice() else {
        return None;
    };
    let [slot] = call.argument.insertions.as_slice() else {
        return None;
    };
    if correction.taylor_order < 0 || call.argument.loops != 1 || slot.support != correction.hard {
        return None;
    }
    let mut edges = graph.underlying.iter_edges_of(&call.argument.remaining);
    let (HedgePair::Paired { source, sink }, edge, data) = edges.next()? else {
        return None;
    };
    if edges.next().is_some()
        || data.data.is_dummy
        || data.data.extra_data.vakint_edge_power.is_some_and(|p| p != 1)
        || !data.data.mass_atom(model).is_zero()
        || !polynomial(data.data.num.value.as_view())
    {
        return None;
    }
    let on_hard = |v| {
        graph
            .underlying
            .iter_nodes_of(&correction.hard)
            .any(|(n, _, _)| n == v)
    };
    (on_hard(graph.underlying.node_id(source)) && on_hard(graph.underlying.node_id(sink)))
        .then_some(edge)
}

/// No negative or non-integer power, except of a pure number: the line's
/// numerator is a polynomial in its momentum (and in everything else).
fn polynomial(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Pow(power) => {
            matches!(power.get_base(), AtomView::Num(_))
                || (i64::try_from(power.get_exp()).is_ok_and(|n| n >= 0)
                    && polynomial(power.get_base()))
        }
        AtomView::Add(sum) => sum.iter().all(polynomial),
        AtomView::Mul(product) => product.iter().all(polynomial),
        AtomView::Fun(function) => function.iter().all(polynomial),
        _ => true,
    }
}

/// [`soft_line`] with the implementation precondition of the soft-pair skip,
/// [`regular_hard_attachments`]: the implemented Δ uses the IRR mass, and a
/// pole in a tensor attachment that enters K would leave m²/ε² terms
/// (notes/11 §3, verify F2).
pub(in crate::uv::rstar) fn soft_line_zero(
    graph: &Graph,
    model: &Model,
    correction: &IrCorrection,
) -> Option<EdgeIndex> {
    soft_line(graph, model, correction).filter(|_| regular_hard_attachments(graph, correction))
}

/// What one evaluation does with the corrections its plan's soft-line rule
/// marked ([`super::RStarPlan::ir_soft_line`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum SoftLine {
    /// Evaluated as every other correction: nothing is marked, the mode is
    /// `off`, or a gate of the soft-pair skip is closed for this evaluation
    /// (outside the dressed scope, `GAMMALOOP_IR_SOFT_PAIR=off`, ...).
    Inactive,
    /// `GAMMALOOP_IR_SOFT_LINE` on: skipped; on the counterterm route the UV
    /// children only they need are pruned as well.
    Drop,
    /// `GAMMALOOP_IR_SOFT_LINE=check`: evaluated, and each must give a
    /// literally zero forest expression at the outer-integration test.
    Check,
}

impl SoftLine {
    /// Decided once, when the evaluation starts, under every gate of
    /// [`Evaluation::zero_soft_pair`] but one: a top-level root (no root
    /// boundary), the dressed scope, `GAMMALOOP_IR_SOFT_PAIR` on, the R*
    /// quotient, no IR dry run, and no check mode of the IR Dirac, closed IR,
    /// child IR, massive-route or IR-outer routes (they compare two routes on
    /// every correction). The uncontracted check mode is not a gate: the rule
    /// forms no numerator and writes no record, and `on` must evaluate
    /// exactly the corrections `check` reads back (U7a R1a), so both modes
    /// drop the same corrections. In check mode a closed process-wide gate is
    /// an error rather than a silent pass with nothing checked. A mark that
    /// no longer matches its correction (`ir` changed after the plan was
    /// built) is an error, never a drop.
    pub(super) fn of(plan: &super::RStarPlan, graph: &Graph, model: &Model) -> Result<Self> {
        use crate::uv::rstar::{
            IrDiracMode, MassiveRoutes, closed, expression, ir_dirac,
            plan::{IrSoftLine, ir_soft_line},
            soft_pair_pruning_enabled,
        };
        if plan.ir_soft_line.is_empty() || plan.root_boundary.is_some() {
            return Ok(Self::Inactive);
        }
        let mode = ir_soft_line()?;
        if mode == IrSoftLine::Off {
            return Ok(Self::Inactive);
        }
        let closed_gate = if !soft_pair_pruning_enabled() {
            Some("GAMMALOOP_IR_SOFT_PAIR=off")
        } else if top_mass::ir_quotient()? != top_mass::IrQuotient::Rstar {
            Some("a GAMMALOOP_IR_QUOTIENT other than rstar")
        } else if super::ir_hard_dryrun() {
            Some("the IR hard dry run")
        } else if ir_dirac::ir_dirac_mode()? == IrDiracMode::Check {
            Some("GAMMALOOP_IR_DIRAC_CLOSURE=check")
        } else if closed::closed_mode() == closed::ClosedMode::Check {
            Some("the closed IR check mode")
        } else if closed::child_mode() == closed::ChildMode::Check {
            Some("GAMMALOOP_IR_HARD=child-check")
        } else if plan.massive_routes == MassiveRoutes::Check {
            Some("GAMMALOOP_MASSIVE_ROUTES=check")
        } else if top_mass::ir_outer()? == top_mass::IrOuter::Check {
            Some("GAMMALOOP_IR_OUTER=check")
        } else {
            None
        };
        if mode == IrSoftLine::Check {
            if let Some(gate) = closed_gate {
                bail!(
                    "GAMMALOOP_IR_SOFT_LINE=check with {gate}: the soft-line rule is withheld under it, so nothing would be checked"
                );
            }
            soft_line_check_reachable()?;
        }
        let state = match (mode, closed_gate.is_none() && expression::dressed_scope()) {
            (_, false) => Self::Inactive,
            (IrSoftLine::Check, true) => Self::Check,
            (_, true) => Self::Drop,
        };
        ensure!(
            state == Self::Inactive
                || plan.ir_soft_line.iter().all(|&index| {
                    plan.ir.get(index).is_some_and(|correction| {
                        soft_line_zero(graph, model, correction).is_some()
                    })
                }),
            "{}: the plan's soft-line marks {:?} do not match its {} IR corrections (`ir` changed after the plan was built?)",
            graph.name,
            plan.ir_soft_line,
            plan.ir.len()
        );
        Ok(state)
    }
}

/// `GAMMALOOP_IR_SOFT_LINE=check` tests the forest expression at the
/// outer-integration skip of today's IR term path. A correction taken whole
/// by the child route, or whose outer step is analytic, never reaches it, so
/// check mode refuses those routes instead of passing unchecked.
fn soft_line_check_reachable() -> Result<()> {
    use crate::uv::rstar::closed;
    ensure!(
        closed::child_mode() == closed::ChildMode::Off,
        "GAMMALOOP_IR_SOFT_LINE=check needs today's IR term path (GAMMALOOP_IR_HARD=closed or off): the child route never reaches the zero test"
    );
    ensure!(
        top_mass::ir_outer()? != top_mass::IrOuter::Analytic,
        "GAMMALOOP_IR_SOFT_LINE=check needs the generic IR outer step: GAMMALOOP_IR_OUTER=analytic never reaches the zero test"
    );
    Ok(())
}

/// Only a regular hard attachment may multiply the completed zero kernel.
/// Scalar Laurent coefficients remain outside K. A singular dimension in a
/// tensor slot or an opaque tensor operation can defeat that separation.
fn regular_hard_attachments(graph: &Graph, correction: &IrCorrection) -> bool {
    use crate::{
        utils::GS,
        uv::rstar::{
            moments::analytic_line_edge,
            regularity::{Factor, has_tensor_structure, normalise},
        },
    };
    use spenso::{
        network::tags::SPENSO_TAG,
        structure::representation::{Minkowski, RepName},
    };
    use symbolica::{atom::AtomView, function};
    fn regular(view: AtomView<'_>) -> bool {
        // Pure scalar spectators, including arbitrary Laurent coefficients,
        // belong to the hard coefficient and do not enter the quotient K.
        if !has_tensor_structure(&view.to_owned()) {
            return true;
        }
        match view {
            AtomView::Fun(_) => normalise(Factor::HardNumerator, &view.to_owned()).is_ok(),
            AtomView::Add(sum) => sum.iter().all(regular),
            AtomView::Mul(product) => product.iter().all(regular),
            AtomView::Pow(power) => {
                i64::try_from(power.get_exp()).is_ok_and(|n| n >= 0) && regular(power.get_base())
            }
            _ => true,
        }
    }
    let bare = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
    let vectors: Vec<_> = graph
        .underlying
        .iter_edges_of(&correction.hard)
        .map(|(_, edge, _)| function!(GS.emr_mom, usize::from(edge), &bare))
        .collect();
    let squares: Vec<_> = vectors
        .iter()
        .map(|q| -function!(SPENSO_TAG.dot, q, q) / Atom::var(GS.mu_r_sq))
        .collect();
    let factors = graph
        .underlying
        .iter_nodes_of(&correction.hard)
        .map(|(_, _, v)| &v.num.value)
        .chain(
            graph
                .underlying
                .iter_edges_of(&correction.hard)
                .map(|(_, _, e)| &e.data.num.value),
        );
    for factor in factors {
        // For this grammar check alone, omit the known scalar invariants of
        // hard lines. Their vector arguments must have the physical dimension
        // and no open slots; the analytic exponents must be -m epsilon.
        let attachments = factor.replace_map(|v, _, out| {
            let scalar = match v {
                AtomView::Fun(f) if f.get_symbol() == SPENSO_TAG.dot && f.get_nargs() == 2 => f
                    .iter()
                    .all(|q| vectors.iter().any(|hard| hard.as_view() == q)),
                AtomView::Pow(p) if squares.iter().any(|sq| sq.as_view() == p.get_base()) => {
                    analytic_line_edge(v).is_some()
                }
                _ => false,
            };
            if scalar {
                **out = Atom::one();
            }
        });
        if !regular(attachments.as_view()) {
            return false;
        }
    }
    true
}

impl<'a> Evaluation<'a> {
    /// Used only by pure counterterm entry points. A physical pole reconstruction
    /// also needs UV children of terms that become scaleless in the rearranged
    /// root and therefore keeps its original child plan.
    pub(super) fn new_counterterm(
        plan: &'a super::RStarPlan,
        graph: &'a Graph,
        model: &'a super::Model,
        vakint: &'a super::Vakint,
        settings: &'a super::UVgenerationSettings,
        projector: Option<&'a super::RootProjector<'a>>,
    ) -> Result<Self> {
        use super::ChildMass;
        use crate::uv::rstar::{expression::dressed_scope, soft_pair_pruning_enabled};
        use std::collections::BTreeSet;
        let pairs = soft_pair_pruning_enabled()
            && dressed_scope()
            && plan.root_boundary.is_none()
            && plan.ir.iter().any(|ir| primitive_pair(graph, ir).is_some());
        // Corrections dropped by the soft-line rule in this evaluation (the
        // same decision `new_with` stores): their hard parts' UV children are
        // needed by nothing on this route.
        let dropped = SoftLine::of(plan, graph, model)? == SoftLine::Drop;
        if !pairs && !dropped {
            return Self::new(
                plan,
                graph,
                model,
                vakint,
                settings,
                projector,
                None,
                ChildMass::Reference,
            );
        }
        let mut eval = Self::new_with(
            plan,
            graph,
            model,
            vakint,
            settings,
            projector,
            None,
            ChildMass::Reference,
            false,
        )?;
        ensure!(
            dropped == (eval.soft_line == SoftLine::Drop),
            "{}: the soft-line decision changed while the evaluation started",
            graph.name
        );
        let zeros = if pairs {
            plan.ir
                .iter()
                .map(|ir| {
                    if eval.rstar_terms.keeps(true) {
                        eval.zero_soft_pair(ir)
                    } else {
                        Ok(false)
                    }
                })
                .collect::<Result<Vec<_>>>()?
        } else {
            vec![false; plan.ir.len()]
        };
        // Skipped by the body loop: a zero soft pair or a dropped soft line.
        let skipped = zeros
            .iter()
            .enumerate()
            .map(|(index, zero)| *zero || (dropped && plan.ir_soft_line.contains(&index)))
            .collect::<Vec<_>>();
        let filtered = if skipped.contains(&true) {
            let needed: BTreeSet<_> = plan
                .ordinary_uv
                .iter()
                .filter(|term| !term.remainder.is_scaleless(graph, plan.marked_edge))
                .chain(
                    plan.ir
                        .iter()
                        .zip(&skipped)
                        .filter(|(_, skip)| !**skip)
                        .flat_map(|(ir, _)| &ir.preparation),
                )
                .flat_map(|term| term.counterterms.iter())
                .collect();
            (needed.len() < plan.counterterms.len()).then(|| {
                let mut subset = plan.clone();
                subset.counterterms.retain(|call| needed.contains(call));
                subset
            })
        } else {
            None
        };
        if let Some(filtered) = &filtered
            && crate::uv::rstar::plan::uv_children_log()
        {
            let line = match (zeros.contains(&true), dropped) {
                (true, false) => "IR_SOFT_PAIR_CHILDREN",
                (false, true) => "IR_SOFT_LINE_CHILDREN",
                _ => "IR_SOFT_PAIR_LINE_CHILDREN",
            };
            eprintln!(
                "{line} graph={} kept={} original={}",
                graph.name,
                filtered.counterterms.len(),
                plan.counterterms.len()
            );
        }
        let child_plan = filtered.as_ref().unwrap_or(plan);
        if !child_plan.counterterms.is_empty() {
            let start = Instant::now();
            eval.children = child_plan.evaluate_uv_children_for(
                graph,
                model,
                &Atom::var(eval.reference_mass_squared).sqrt(),
                vakint,
                settings,
                ChildMass::Reference,
            )?;
            eval.proper_uv_elapsed += start.elapsed();
        }
        // Without a primitive pair the body loop's own test gives the same
        // `false` for every correction (as on the `Self::new` path); the
        // dropped soft lines are skipped by `eval.soft_line`.
        eval.soft_pair_zeros = pairs.then_some(zeros);
        Ok(eval)
    }
}

impl Evaluation<'_> {
    /// The test kernel is evaluated only once per correction. Canonicalizing
    /// its decorated graph for Δ-cache lookup costs more than the one-loop
    /// reduction. There are no UV or IR subcalls in the admitted quotient.
    fn open_pair_is_zero(&self, call: &CountertermCall) -> Result<bool> {
        use crate::uv::rstar::{RStarPlan, expression, uncontracted};
        let graph = self
            .uv
            .decorated_graph_with_dod(&call.argument, &[Atom::one()], Some(&[0]))?;
        let support = &call.argument.remaining;
        if !RStarPlan::admits_support_root(&graph, support) {
            return Ok(false);
        }
        let plan = RStarPlan::for_support(&graph, self.model, support, self.uv_settings)?;
        if plan.taylor_order <= 0
            || !plan.counterterms.is_empty()
            || !plan.ir.is_empty()
            || plan.ordinary_uv.len() != 1
        {
            return Ok(false);
        }
        let value = uncontracted::scoped(uncontracted::Scope::Quotient, || {
            expression::in_uv_child_scope(plan.taylor_order, || {
                plan.counterterm(&graph, self.model, self.vakint, self.uv_settings)
            })
        });
        Ok(value?.is_zero())
    }

    /// At Taylor grade zero an insertion from the hard component is a
    /// momentum-independent attachment tensor. Its scalar Laurent coefficient
    /// stays *outside* the quotient K. Evaluate the full open Δ of the soft
    /// kernel, with its actual vertex and both attachment indices. If every
    /// channel is regular, contraction with any such attachment still has no
    /// poles. Testing K includes the ε dependence of the entire vertex.
    pub(super) fn zero_soft_pair(&self, correction: &IrCorrection) -> Result<bool> {
        if !crate::uv::rstar::soft_pair_pruning_enabled()
            || self.plan.root_boundary.is_some()
            || !crate::uv::rstar::expression::dressed_scope()
            || top_mass::ir_quotient()? != top_mass::IrQuotient::Rstar
            || super::ir_hard_dryrun()
            || crate::uv::rstar::uncontracted::switch().mode
                == crate::uv::rstar::uncontracted::Mode::Check
            || self.ir_dirac == crate::uv::rstar::IrDiracMode::Check
            || crate::uv::rstar::closed::closed_mode()
                == crate::uv::rstar::closed::ClosedMode::Check
            || crate::uv::rstar::closed::child_mode() == crate::uv::rstar::closed::ChildMode::Check
            || self.plan.massive_routes == crate::uv::rstar::MassiveRoutes::Check
            || top_mass::ir_outer()? == top_mass::IrOuter::Check
        {
            return Ok(false);
        }
        let Some(call) = primitive_pair(self.graph, correction) else {
            return Ok(false);
        };
        if !regular_hard_attachments(self.graph, correction) {
            return Ok(false);
        }
        let start = Instant::now();
        let zero = match self.open_pair_is_zero(call) {
            Ok(zero) => zero,
            Err(error)
                if crate::uv::rstar::ir_dirac::is_diagnostic_failure(&error)
                    || crate::uv::rstar::depth::is_alarm(&error) =>
            {
                return Err(error);
            }
            Err(error) => {
                // G9b of the skeleton-mode census: an error of the zero test
                // reads as "not zero" outside the strict scope; inside it is
                // a hard error.
                crate::uv::rstar::strict::fallback("ir_soft_pair_error", || {
                    format!(
                        "graph {} soft pair {}: {error:#}",
                        self.graph.name,
                        self.edges(&call.argument.remaining)
                    )
                })?;
                false
            }
        };
        if zero {
            crate::uv::rstar::strict::route("ir_soft_pair:zero");
        }
        if crate::uv::rstar::plan::uv_children_log() {
            eprintln!(
                "IR_SOFT_PAIR graph={} edges={} zero={zero} seconds={:.3}",
                self.graph.name,
                self.edges(&call.argument.remaining),
                start.elapsed().as_secs_f64()
            );
        }
        Ok(zero)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        graph::{Autogen, parse::IntoFinalizedRuntimeGraph},
        initialisation::test_initialise,
        utils::{GS, load_generic_model},
        uv::rstar::{ChildMass, RStarPlan, expression::in_dressed_scope, tests::settings},
    };
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::{
        network::tags::SPENSO_TAG,
        structure::representation::{Minkowski, RepName},
    };
    use std::collections::BTreeSet;
    use symbolica::{atom::AtomCore, function};
    use vakint::Vakint;

    #[test]
    fn primitive_soft_pair_tests_the_complete_laurent_weight_and_keeps_higher_taylor_orders()
    -> Result<()> {
        test_initialise()?;
        let model = load_generic_model("scalars");
        let mut graph: Graph = r#"digraph G {
            graph [projector=1]; node [num=1]; e [style=invis];
            edge [particle="scalar_1" num=1];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> C [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"];
            C -> B [id=3 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:2}"];
            e -> A [id=4 sink="{ufo_order:3}"]; B -> e [id=5 source="{ufo_order:3}"];
        }"#
        .into_finalized_runtime_graph(&model)?;
        let edges = graph
            .underlying
            .iter_edges()
            .map(|(_, e, _)| e)
            .collect::<Vec<_>>();
        for e in edges {
            let p = &mut graph.underlying[e].particle;
            *p = p.clone().override_mass(Some(Atom::Zero));
        }
        let c = graph
            .underlying
            .iter_nodes()
            .find(|(_, _, v)| v.name.value == "C")
            .unwrap()
            .0;
        graph.underlying[c].dod = Autogen::explicit(2);
        let q = function!(GS.emr_mom, 2, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let q2 = function!(SPENSO_TAG.dot, &q, &q);
        let eps = Atom::var(GS.dim_epsilon);
        let mass_sq = Atom::var(GS.mu_r_sq);
        let x = (-&q2 / &mass_sq).pow(-&eps);
        let settings = settings();
        let vakint = Vakint::new()?;
        for (rule, should_skip) in [
            (q2.clone(), true),
            (&q2 + &mass_sq, false),
            (&q2 / &eps, false),
            (&q2 * ((x - 1) / &eps).pow(5), true),
        ] {
            let quadratic = rule == q2;
            graph.underlying[c].num = Autogen::explicit(rule);
            let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
            let candidates = plan
                .ir
                .iter()
                .filter(|ir| primitive_pair(&graph, ir).is_some())
                .collect::<Vec<_>>();
            assert_eq!(candidates.len(), 1);
            let mut differentiated = (*candidates[0]).clone();
            differentiated.taylor_order = 1;
            assert!(primitive_pair(&graph, &differentiated).is_none());
            let mut nested = (*candidates[0]).clone();
            let extra = nested.forest[0].steps[0].clone();
            nested.forest[0].steps.push(extra);
            assert!(primitive_pair(&graph, &nested).is_none());
            let evaluator = Evaluation::new_with(
                &plan,
                &graph,
                &model,
                &vakint,
                &settings,
                None,
                None,
                ChildMass::Reference,
                false,
            )?;
            assert!(!evaluator.zero_soft_pair(candidates[0])?);
            assert_eq!(
                in_dressed_scope(|| evaluator.zero_soft_pair(candidates[0]))?,
                should_skip
            );
            if quadratic {
                let reference = plan.counterterm(&graph, &model, &vakint, &settings)?;
                let pruned =
                    in_dressed_scope(|| plan.counterterm(&graph, &model, &vakint, &settings))?;
                crate::uv::rstar::tests::assert_same_counterterm(&pruned, &reference)?;
                let mut isolated = plan.clone();
                isolated.ordinary_uv.clear();
                isolated
                    .ir
                    .retain(|ir| primitive_pair(&graph, ir).is_some());
                // `ir` edited: the soft-line marks no longer apply.
                isolated.ir_soft_line.clear();
                let mut eval = in_dressed_scope(|| {
                    Evaluation::new_counterterm(&isolated, &graph, &model, &vakint, &settings, None)
                })?;
                assert!(eval.children.is_empty());
                assert!(eval.counterterm()?.is_zero());
            }
        }
        // A hard tensor has a non-polynomial dimension in its attachment.
        // An open scalar soft kernel is zero, but the ordinary evaluator
        // rejects the malformed hard slot. Pruning must preserve that error.
        use crate::numerator::aind::Aind;
        use spenso::{
            network::library::symbolic::ETS,
            structure::{representation::Euclidean, slot::ParseableAind},
        };
        let hard_vertex = graph
            .underlying
            .iter_nodes()
            .find(|(_, _, v)| v.name.value == "A")
            .unwrap()
            .0;
        let index = |n| {
            Euclidean {}
                .new_rep(GS.dim)
                .to_symbolic([Aind::Hedge(n, 0).to_atom()])
        };
        graph.underlying[hard_vertex].num = Autogen::explicit(
            function!(ETS.metric, index(2), index(3))
                .replace(GS.dim)
                .with(Atom::one() / &eps),
        );
        graph.underlying[c].num = Autogen::explicit(q2);
        let mut plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        plan.ir.retain(|ir| primitive_pair(&graph, ir).is_some());
        plan.ordinary_uv.clear();
        assert_eq!(plan.ir.len(), 1);
        assert!(!regular_hard_attachments(&graph, &plan.ir[0]));
        let ordinary = plan
            .counterterm(&graph, &model, &vakint, &settings)
            .unwrap_err();
        let dressed =
            in_dressed_scope(|| plan.counterterm(&graph, &model, &vakint, &settings)).unwrap_err();
        assert_eq!(
            dressed.root_cause().to_string(),
            ordinary.root_cause().to_string()
        );
        Ok(())
    }

    /// A massless scalar sunset (edges 0, 1, 2 from A to B, all massless,
    /// unit numerators) with the marked edge 0: its IR corrections are the
    /// hard bubbles {0,1} and {0,2}, each with one soft line ({2}, {1}) whose
    /// ends are both on the hard part.
    fn sunset(model: &crate::model::Model) -> Result<Graph> {
        let mut graph: Graph = r#"digraph G {
            graph [projector=1]; node [num=1]; e [style=invis];
            edge [particle="scalar_1" num=1];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
            e -> A [id=3 sink="{ufo_order:3}"]; B -> e [id=4 source="{ufo_order:3}"];
        }"#
        .into_finalized_runtime_graph(model)?;
        let edges = graph
            .underlying
            .iter_edges()
            .map(|(_, e, _)| e)
            .collect::<Vec<_>>();
        for e in edges {
            let p = &mut graph.underlying[e].particle;
            *p = p.clone().override_mass(Some(Atom::Zero));
        }
        Ok(graph)
    }

    fn node(graph: &Graph, name: &str) -> linnet::half_edge::NodeIndex {
        graph
            .underlying
            .iter_nodes()
            .find(|(_, _, v)| v.name.value == name)
            .unwrap()
            .0
    }

    /// The soft-line predicate: positive on the sunset's one-line soft
    /// parts; negative for two soft edges, a power-2 (dotted) line, a dummy
    /// line, a massive line, a non-polynomial numerator, an end off the hard
    /// part, a negative Taylor order and a multi-step forest; the rule is
    /// withheld for an irregular hard attachment; `off` marks nothing.
    #[test]
    fn soft_line_rule_matches_exactly_one_massless_power_one_line_on_the_hard_part()
    -> Result<()> {
        use crate::uv::rstar::plan::{IrSoftLine, with_ir_soft_line};
        use linnet::half_edge::subgraph::ModifySubSet;
        test_initialise()?;
        let model = load_generic_model("scalars");
        let graph = sunset(&model)?;
        let settings = settings();
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        // Positive: both corrections are marked; the plan keeps them and the
        // UV children of their hard parts.
        assert_eq!(plan.ir.len(), 2);
        assert_eq!(plan.ir_soft_line, [0, 1].into_iter().collect());
        let mut soft = plan
            .ir
            .iter()
            .map(|ir| soft_line_zero(&graph, &model, ir).map(usize::from))
            .collect::<Option<Vec<_>>>()
            .unwrap();
        soft.sort();
        assert_eq!(soft, vec![1, 2]);
        assert_eq!(plan.counterterms.len(), 3);
        let correction = &plan.ir[0];
        let line = soft_line(&graph, &model, correction).unwrap();
        assert!(correction.taylor_order >= 0);
        // GAMMALOOP_IR_SOFT_LINE=off: nothing is marked.
        let off = with_ir_soft_line(IrSoftLine::Off, || {
            RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)
        })?;
        assert!(off.ir_soft_line.is_empty());
        assert_eq!(off.ir.len(), 2);

        // A dot: the soft line with power 2.
        let mut dotted = graph.clone();
        dotted.underlying[line].extra_data.vakint_edge_power = Some(2);
        assert!(soft_line(&dotted, &model, correction).is_none());
        // Power 1 spelled out is still the rule.
        dotted.underlying[line].extra_data.vakint_edge_power = Some(1);
        assert!(soft_line(&dotted, &model, correction).is_some());
        // A dummy line.
        let mut dummy = graph.clone();
        dummy.underlying[line].is_dummy = true;
        assert!(soft_line(&dummy, &model, correction).is_none());
        // A massive line.
        let mut massive = graph.clone();
        let p = &mut massive.underlying[line].particle;
        *p = p
            .clone()
            .override_mass(Some(Atom::var(symbolica::symbol!("soft_line_test_mass"))));
        assert!(soft_line(&massive, &model, correction).is_none());
        // A numerator with a denominator (a disguised dot).
        let mut inverse = graph.clone();
        let q = function!(
            GS.emr_mom,
            usize::from(line),
            Minkowski {}.new_rep(GS.dim).to_symbolic([])
        );
        inverse.underlying[line].num =
            Autogen::explicit(Atom::one() / function!(SPENSO_TAG.dot, &q, &q));
        assert!(soft_line(&inverse, &model, correction).is_none());
        // A polynomial numerator is admitted.
        inverse.underlying[line].num = Autogen::explicit(function!(SPENSO_TAG.dot, &q, &q));
        assert!(soft_line(&inverse, &model, correction).is_some());
        // A negative Taylor order.
        let mut negative = correction.clone();
        negative.taylor_order = -1;
        assert!(soft_line(&graph, &model, &negative).is_none());
        // A forest with two steps.
        let mut nested = correction.clone();
        let extra = nested.forest[0].steps[0].clone();
        nested.forest[0].steps.push(extra);
        assert!(soft_line(&graph, &model, &nested).is_none());
        // An end off the hard part: the hard part (and its slot) without
        // the half-edges at B.
        let b = node(&graph, "B");
        let mut off_hard = correction.clone();
        let mut hard = off_hard.hard.clone();
        for (pair, _, _) in graph.underlying.iter_edges_of(&correction.hard) {
            if let HedgePair::Paired { source, sink } = pair {
                for h in [source, sink] {
                    if graph.underlying.node_id(h) == b {
                        hard.sub(h);
                    }
                }
            }
        }
        assert!(
            graph
                .underlying
                .iter_nodes_of(&hard)
                .all(|(n, _, _)| n != b)
        );
        off_hard.hard = hard.clone();
        off_hard.forest[0].steps[0].argument.insertions[0].support = hard;
        assert!(soft_line(&graph, &model, &off_hard).is_none());

        // Two soft edges: the primitive pair A -> C -> B around the bubble
        // {0,1} (C of degree 0: a true dot, ω_q = 0) is never matched.
        let pair = pair_graph(&model)?;
        let pair_plan = RStarPlan::new(&pair, &model, EdgeIndex::from(0), &settings)?;
        assert!(pair_plan.ir_soft_line.is_empty());
        assert!(!pair_plan.ir.is_empty());
        assert!(
            pair_plan
                .ir
                .iter()
                .all(|ir| soft_line(&pair, &model, ir).is_none())
        );

        // An irregular hard attachment (a singular dimension in a tensor
        // slot of the hard vertex A): the predicate holds, the rule does
        // not, and the plan marks nothing.
        use crate::numerator::aind::Aind;
        use spenso::{
            network::library::symbolic::ETS,
            structure::{representation::Euclidean, slot::ParseableAind},
        };
        let mut irregular = graph.clone();
        let a = node(&irregular, "A");
        let index = |n| {
            Euclidean {}
                .new_rep(GS.dim)
                .to_symbolic([Aind::Hedge(n, 0).to_atom()])
        };
        irregular.underlying[a].num = Autogen::explicit(
            function!(ETS.metric, index(1), index(2))
                .replace(GS.dim)
                .with(Atom::one() / Atom::var(GS.dim_epsilon)),
        );
        let kept = RStarPlan::new(&irregular, &model, EdgeIndex::from(0), &settings)?;
        assert!(kept.ir_soft_line.is_empty());
        assert_eq!(kept.ir.len(), 2);
        assert!(
            kept.ir
                .iter()
                .all(|ir| soft_line(&irregular, &model, ir).is_some()
                    && soft_line_zero(&irregular, &model, ir).is_none())
        );
        Ok(())
    }

    /// The primitive pair A -> C -> B around the bubble {0,1} (massless).
    fn pair_graph(model: &crate::model::Model) -> Result<Graph> {
        let mut pair: Graph = r#"digraph G {
            graph [projector=1]; node [num=1]; e [style=invis];
            edge [particle="scalar_1" num=1];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> C [id=2 source="{ufo_order:2}" sink="{ufo_order:0}"];
            C -> B [id=3 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:2}"];
            e -> A [id=4 sink="{ufo_order:3}"]; B -> e [id=5 source="{ufo_order:3}"];
        }"#
        .into_finalized_runtime_graph(model)?;
        let edges = pair
            .underlying
            .iter_edges()
            .map(|(_, e, _)| e)
            .collect::<Vec<_>>();
        for e in edges {
            let p = &mut pair.underlying[e].particle;
            *p = p.clone().override_mass(Some(Atom::Zero));
        }
        Ok(pair)
    }

    /// The `route:` counts of this thread since the last call.
    fn routes() -> std::collections::BTreeMap<String, u64> {
        crate::uv::rstar::strict::take_census()
    }

    /// The rule acts per evaluation, under the gates of the soft-pair skip:
    /// inside the dressed scope the counterterm route drops the marked
    /// corrections and prunes the children only they need, with the value
    /// of today's counterterm; the physical route keeps every child; outside
    /// the dressed scope, with `off`, or with a closed gate nothing changes;
    /// check mode evaluates them, finds them literally zero, refuses a closed
    /// gate, and fails on a nonzero one.
    #[test]
    fn dropped_soft_lines_keep_the_counterterm_and_prune_children_only_on_the_counterterm_route()
    -> Result<()> {
        use crate::uv::rstar::{
            IrDiracMode, MassiveRoutes,
            closed::with_ir_hard,
            ir_dirac::with_ir_dirac_mode,
            plan::{IrSoftLine, with_ir_soft_line},
        };
        test_initialise()?;
        let model = load_generic_model("scalars");
        let graph = sunset(&model)?;
        let settings = settings();
        let vakint = Vakint::new()?;
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        assert_eq!(plan.ir_soft_line.len(), 2);
        let mut today = plan.clone();
        today.ir_soft_line.clear();
        let counterterm = |plan: &RStarPlan| plan.counterterm(&graph, &model, &vakint, &settings);
        fn route<'a>(
            plan: &'a RStarPlan,
            graph: &'a Graph,
            model: &'a Model,
            vakint: &'a Vakint,
            settings: &'a crate::uv::UVgenerationSettings,
        ) -> Result<Evaluation<'a>> {
            Evaluation::new_counterterm(plan, graph, model, vakint, settings, None)
        }
        let new_counterterm = |plan| route(plan, &graph, &model, &vakint, &settings);
        routes();
        let reference = in_dressed_scope(|| counterterm(&today))?;
        // Outside the dressed scope: a strict no-op.
        crate::uv::rstar::tests::assert_same_counterterm(&counterterm(&plan)?, &reference)?;
        assert!(!routes().contains_key("route:ir_soft_line_dropped"));
        let outside = new_counterterm(&plan)?;
        assert_eq!(outside.soft_line, SoftLine::Inactive);
        assert_eq!(outside.children.len(), 3);
        // Inside: dropped (once per evaluation and correction), same value.
        let dropped = in_dressed_scope(|| counterterm(&plan))?;
        crate::uv::rstar::tests::assert_same_counterterm(&dropped, &reference)?;
        assert_eq!(routes().get("route:ir_soft_line_dropped"), Some(&2));
        // Children: the counterterm route keeps only Δ({1,2}) (the one
        // non-scaleless ordinary term); the physical route keeps all three.
        let pruned = in_dressed_scope(|| new_counterterm(&plan))?;
        assert_eq!(pruned.soft_line, SoftLine::Drop);
        assert_eq!(pruned.children.len(), 1);
        let physical = in_dressed_scope(|| {
            Evaluation::new(
                &plan,
                &graph,
                &model,
                &vakint,
                &settings,
                None,
                None,
                ChildMass::Reference,
            )
        })?;
        assert_eq!(physical.soft_line, SoftLine::Drop);
        assert_eq!(physical.children.len(), 3);
        let unmarked = in_dressed_scope(|| new_counterterm(&today))?;
        assert_eq!(unmarked.children.len(), 3);
        // `off` at evaluation, and closed gates: nothing changes.
        let off = with_ir_soft_line(IrSoftLine::Off, || {
            in_dressed_scope(|| new_counterterm(&plan))
        })?;
        assert_eq!((off.soft_line, off.children.len()), (SoftLine::Inactive, 3));
        let mut massive_check = plan.clone();
        massive_check.massive_routes = MassiveRoutes::Check;
        let gated = in_dressed_scope(|| new_counterterm(&massive_check))?;
        assert_eq!(
            (gated.soft_line, gated.children.len()),
            (SoftLine::Inactive, 3)
        );
        let gated = with_ir_dirac_mode(IrDiracMode::Check, || {
            in_dressed_scope(|| new_counterterm(&plan))
        })?;
        assert_eq!(
            (gated.soft_line, gated.children.len()),
            (SoftLine::Inactive, 3)
        );
        // A plan whose `ir` was edited after it was built: an error, never
        // a drop of whatever now sits at a marked index.
        let mut edited = plan.clone();
        edited.ir.truncate(1);
        let error = in_dressed_scope(|| counterterm(&edited)).unwrap_err();
        assert!(format!("{error:?}").contains("do not match"), "{error:?}");
        // Check mode (on today's IR term path, GAMMALOOP_IR_HARD=closed):
        // kept, evaluated and literally zero; every term checked.
        let check = |f: &dyn Fn() -> Result<Atom>| {
            with_ir_soft_line(IrSoftLine::Check, || with_ir_hard("closed", f))
        };
        let closed_reference = with_ir_hard("closed", || in_dressed_scope(|| counterterm(&today)))?;
        crate::uv::rstar::tests::assert_same_counterterm(&closed_reference, &reference)?;
        routes();
        let checked = check(&|| in_dressed_scope(|| counterterm(&plan)))?;
        crate::uv::rstar::tests::assert_same_counterterm(&checked, &closed_reference)?;
        let census = routes();
        assert!(census.get("route:ir_soft_line_checked").is_some_and(|n| *n >= 2));
        assert!(!census.contains_key("route:ir_soft_line_dropped"));
        let checking = with_ir_soft_line(IrSoftLine::Check, || {
            with_ir_hard("closed", || in_dressed_scope(|| new_counterterm(&plan)))
        })?;
        assert_eq!((checking.soft_line, checking.children.len()), (SoftLine::Check, 3));
        // Check mode refuses a closed gate, and the child route (which never
        // reaches the zero test), instead of passing unchecked.
        for (error, text) in [
            (
                check(&|| in_dressed_scope(|| counterterm(&massive_check))).unwrap_err(),
                "nothing would be checked",
            ),
            (
                check(&|| {
                    with_ir_dirac_mode(IrDiracMode::Check, || in_dressed_scope(|| counterterm(&plan)))
                })
                .unwrap_err(),
                "nothing would be checked",
            ),
            (
                with_ir_soft_line(IrSoftLine::Check, || {
                    with_ir_hard("child", || in_dressed_scope(|| counterterm(&plan)))
                })
                .unwrap_err(),
                "the child route never reaches the zero test",
            ),
        ] {
            assert!(format!("{error:?}").contains(text), "{error:?}");
        }
        // Check mode on a correction that is not zero (the primitive pair
        // with the vertex q² + μ², whose μ² piece is a true dot): an error.
        let mut pair = pair_graph(&model)?;
        let c = node(&pair, "C");
        pair.underlying[c].dod = Autogen::explicit(2);
        let q = function!(GS.emr_mom, 2, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let q2 = function!(SPENSO_TAG.dot, &q, &q);
        pair.underlying[c].num = Autogen::explicit(&q2 + Atom::var(GS.mu_r_sq));
        // The rule never marks it, and a plan marked by hand is refused (the
        // marks are re-tested), so the evaluation is set to check mode
        // directly: the zero test itself must fail.
        let mut wrong = RStarPlan::new(&pair, &model, EdgeIndex::from(0), &settings)?;
        let index = wrong
            .ir
            .iter()
            .position(|ir| primitive_pair(&pair, ir).is_some())
            .unwrap();
        wrong.ir_soft_line = [index].into_iter().collect();
        let refused = check(&|| {
            in_dressed_scope(|| wrong.counterterm(&pair, &model, &vakint, &settings))
        })
        .unwrap_err();
        assert!(format!("{refused:?}").contains("do not match"), "{refused:?}");
        let error = with_ir_hard("closed", || -> Result<Atom> {
            let mut eval = Evaluation::new(
                &wrong,
                &pair,
                &model,
                &vakint,
                &settings,
                None,
                None,
                ChildMass::Reference,
            )?;
            assert_eq!(eval.soft_line, SoftLine::Inactive);
            eval.soft_line = SoftLine::Check;
            eval.counterterm()
        })
        .unwrap_err();
        assert!(
            format!("{error:?}").contains("GAMMALOOP_IR_SOFT_LINE=check"),
            "{error:?}"
        );
        Ok(())
    }

    /// Taylor order >= 1 (audit finding 5): a numerator of degree 1 or 2 on
    /// the hard vertex A of the sunset (with its explicit degree) raises both
    /// hard parts' degree, so both one-line corrections have `taylor_order`
    /// >= 1 and moments of positive degree. Check mode finds every term
    /// literally zero, and the counterterm with the drop equals today's.
    #[test]
    fn soft_lines_of_positive_taylor_order_are_literally_zero_in_check_mode() -> Result<()> {
        use crate::uv::rstar::{
            closed::with_ir_hard,
            plan::{IrSoftLine, with_ir_soft_line},
        };
        test_initialise()?;
        let model = load_generic_model("scalars");
        let settings = settings();
        let vakint = Vakint::new()?;
        let vector = |edge: usize| {
            function!(GS.emr_mom, edge, Minkowski {}.new_rep(GS.dim).to_symbolic([]))
        };
        let mut orders = BTreeSet::new();
        for (numerator, degree) in [
            (function!(SPENSO_TAG.dot, vector(0), vector(0)), 2),
            (function!(SPENSO_TAG.dot, vector(0), vector(3)), 1),
        ] {
            let mut graph = sunset(&model)?;
            let a = node(&graph, "A");
            graph.underlying[a].num = Autogen::explicit(numerator.clone());
            graph.underlying[a].dod = Autogen::explicit(degree);
            let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
            // Every correction is a one-line soft part; it is marked exactly
            // when its hard attachments are regular.
            for (index, correction) in plan.ir.iter().enumerate() {
                let regular = regular_hard_attachments(&graph, correction);
                eprintln!(
                    "SOFT_LINE_ORDER_TEST numerator={numerator} corr={index} order={} soft_line={:?} regular={regular}",
                    correction.taylor_order,
                    soft_line(&graph, &model, correction)
                );
                assert!(soft_line(&graph, &model, correction).is_some());
                assert_eq!(plan.ir_soft_line.contains(&index), regular, "{numerator}");
            }
            if degree == 2 {
                assert_eq!(plan.ir_soft_line.len(), 2, "{numerator}");
            }
            if plan.ir_soft_line.is_empty() {
                continue;
            }
            for &index in &plan.ir_soft_line {
                let order = plan.ir[index].taylor_order;
                assert!(order >= 1, "{numerator}: correction {index} order {order}");
                orders.insert(order);
            }
            let mut today = plan.clone();
            today.ir_soft_line.clear();
            let reference = with_ir_hard("closed", || {
                in_dressed_scope(|| today.counterterm(&graph, &model, &vakint, &settings))
            })?;
            crate::uv::rstar::tests::assert_same_counterterm(
                &plan.counterterm(&graph, &model, &vakint, &settings)?,
                &reference,
            )?;
            routes();
            let checked = with_ir_soft_line(IrSoftLine::Check, || {
                with_ir_hard("closed", || {
                    in_dressed_scope(|| plan.counterterm(&graph, &model, &vakint, &settings))
                })
            })?;
            crate::uv::rstar::tests::assert_same_counterterm(&checked, &reference)?;
            let census = routes();
            assert!(
                census.get("route:ir_soft_line_checked").is_some_and(|n| *n >= 2),
                "{numerator}: {census:?}"
            );
            let dropped =
                in_dressed_scope(|| plan.counterterm(&graph, &model, &vakint, &settings))?;
            crate::uv::rstar::tests::assert_same_counterterm(&dropped, &reference)?;
            eprintln!(
                "SOFT_LINE_ORDER_TEST numerator={numerator} orders={:?} checked={:?}",
                plan.ir_soft_line
                    .iter()
                    .map(|&i| plan.ir[i].taylor_order)
                    .collect::<Vec<_>>(),
                census.get("route:ir_soft_line_checked")
            );
        }
        assert!(orders.iter().any(|order| *order >= 1));
        Ok(())
    }

    /// The physical pole reconstruction (`Evaluation::new`: the root
    /// counterterm with its IR corrections, plus the physical UV
    /// preparation, which needs the children of scaleless terms) is the same
    /// with the soft lines dropped as with every correction kept.
    #[test]
    fn physical_pole_part_is_unchanged_by_dropped_soft_lines() -> Result<()> {
        test_initialise()?;
        let model = load_generic_model("scalars");
        let graph = sunset(&model)?;
        let settings = settings();
        let vakint = Vakint::new()?;
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        assert_eq!(plan.ir_soft_line.len(), 2);
        let mut today = plan.clone();
        today.ir_soft_line.clear();
        let reference = in_dressed_scope(|| today.pole_part(&graph, &model, &vakint, &settings))?;
        crate::uv::rstar::tests::assert_same_counterterm(
            &in_dressed_scope(|| plan.pole_part(&graph, &model, &vakint, &settings))?,
            &reference,
        )?;
        crate::uv::rstar::tests::assert_same_counterterm(
            &plan.pole_part(&graph, &model, &vakint, &settings)?,
            &reference,
        )
    }

    /// The rule runs after the plan is built: the automatic marked edge,
    /// `ir`, the hard parts, `counterterms` and the cost are those of the
    /// same graph built with the rule off, and a plan for a proper support
    /// (a UV child or a decorated quotient, `for_support`) marks nothing.
    #[test]
    fn soft_line_rule_keeps_the_mark_and_counterterms_and_leaves_child_plans_untouched()
    -> Result<()> {
        use crate::uv::rstar::plan::{IrSoftLine, with_ir_soft_line};
        test_initialise()?;
        let model = load_generic_model("scalars");
        let graph = sunset(&model)?;
        let settings = settings();
        let root = RStarPlan::with_automatic_edge(&graph, &model, &settings)?;
        let off = with_ir_soft_line(IrSoftLine::Off, || {
            RStarPlan::with_automatic_edge(&graph, &model, &settings)
        })?;
        let child = RStarPlan::for_support(&graph, &model, &root.support, &settings)?;
        assert_eq!(root.ir_soft_line.len(), 2);
        assert!(off.ir_soft_line.is_empty() && child.ir_soft_line.is_empty());
        for other in [&off, &child] {
            assert!(root.marked_edge == other.marked_edge);
            assert!(root.counterterms == other.counterterms);
            assert_eq!(root.ir.len(), other.ir.len());
            assert!(
                root.ir
                    .iter()
                    .zip(&other.ir)
                    .all(|(ours, theirs)| ours.hard == theirs.hard
                        && ours.taylor_order == theirs.taylor_order)
            );
        }
        assert_eq!(root.estimated_cost(&graph), off.estimated_cost(&graph));
        Ok(())
    }
}
