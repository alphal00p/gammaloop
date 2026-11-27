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
    // A tagged skeleton vertex (its rule carries the line weight
    // (−q²/μ²)^(−mε)) is not the polynomial vertex this shortcut tests: its
    // quotient's record would leave the attachment slots open at the
    // decorated vertex. Such a correction takes the ordinary evaluation
    // (lane-onegraph F13; the value is unchanged, only the early zero test is
    // not applied).
    let tagged = {
        let value = &vertex.num.value;
        let mut found = false;
        value.visitor(&mut |part| {
            found |= matches!(part, AtomView::Pow(p) if p.get_exp().contains_symbol(crate::utils::GS.dim_epsilon)
                && !matches!(p.get_exp(), AtomView::Num(_)));
            !found
        });
        found
    };
    (half_edges.count() == 2 && vertex.dod.value > 0 && !tagged).then_some(call)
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

/// Whether a line's numerator is a POLYNOMIAL in every momentum, decided on
/// the mathematical object by a positive grammar (review 12 finding 11a: the
/// former test descended through any function and admitted a number raised
/// to a momentum-dependent power, so `2^(-log(q²)/log 2)` = `1/q²` passed
/// while `1/q²` itself did not). Admitted, and nothing else:
/// - numbers and symbols; sums and products of admitted factors;
/// - a power with a non-negative integer exponent of an admitted base;
/// - a power of a pure number whose exponent is momentum-free (a constant);
/// - a builtin function of a momentum-free, structure-free constant;
/// - a non-builtin function (a tensor head: multilinear in its vector slots)
///   whose every argument is a structure-free constant, an index slot or a
///   bare momentum `Q/K/P(id, rep)`, e.g. `g(mink(D,i), mink(D,j))`,
///   `dot(Q(e,·),Q(e,·))`, `Q(e, mink(D,i))`.
///
/// Refused: anything else that mentions a momentum — a negative or
/// non-integer power of it, a builtin (`log`, `exp`, `sqrt`, ...) of it, a
/// number to a momentum-dependent power, a function of a composite momentum
/// expression. A refusal only keeps the correction (it is evaluated), never
/// drops one.
///
/// REGULAR IN THE REGULATOR (review 13 finding 3): the line numerator stays
/// inside K, so a momentum-free factor must also be regular at ε = 0 — a
/// constant that hides a pole would turn the scaleless block's finite part
/// into a pole (`I₁ + M²I₂ = ε I₁`). Admitted: ε and d themselves and their
/// non-negative integer powers (polynomials); refused: a number to an
/// ε-dependent power (`2^(-log(ε)/log 2)` = 1/ε), and any function (builtin
/// or an unknown head) whose arguments carry ε or d outside an index
/// representation — its regularity is not proved. (Factors taken OUTSIDE K
/// are not read by this predicate.)
///
/// A TENSOR STRUCTURE IS NOT A CONSTANT (review 16 finding 5): a closed
/// trace is a function of the dimension (`g(i,j) g(i,j)` = D, also with
/// `mink(4, ·)` slots), so `t = (4 − g(i,j) g(i,j))/2` is ε in disguise and
/// `2^(−log(t)/log 2)` = 1/ε. A product, sum or non-negative integer power
/// of tensors stays a polynomial in D after contraction (regular), but under
/// a nonlinear operation its regularity is not proved by this syntactic
/// check. So a tensor structure (a spenso tensor, representation or index
/// symbol anywhere: [`has_tensor_structure`]) is refused, as UNPROVED, in a
/// non-integer or negative exponent and in any argument of a builtin
/// function; a non-builtin head (a tensor head) admits as arguments only
/// structure-free scalars, index slots ([`index_slot`]: `mink(D, i)`,
/// `cof(3, a)`, `dind(cof(3, a))`, no tensor inside) and bare momenta whose
/// own arguments are such — a tensor or a tensor expression as the argument
/// of a function is refused. Colour structures are refused alike (no
/// dimension, but nothing here proves it). The correction is then kept.
///
/// [`has_tensor_structure`]: crate::uv::rstar::regularity::has_tensor_structure
fn polynomial(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Num(_) | AtomView::Var(_) => true,
        AtomView::Add(sum) => sum.iter().all(polynomial),
        AtomView::Mul(product) => product.iter().all(polynomial),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if i64::try_from(exponent).is_ok_and(|n| n >= 0) {
                return polynomial(base);
            }
            matches!(base, AtomView::Num(_))
                && momentum_free(exponent)
                && regulator_free(exponent)
                && structure_free(exponent)
        }
        AtomView::Fun(function) => {
            regulator_free(view)
                && if function.get_symbol().is_builtin() {
                    momentum_free(view) && structure_free(view)
                } else {
                    function.iter().all(|argument| {
                        momentum_leaf(argument)
                            || (momentum_free(argument)
                                && (structure_free(argument) || index_slot(argument)))
                    })
                }
        }
    }
}

/// No tensor structure anywhere in `view` (no spenso tensor, representation
/// or index symbol): a scalar whose value cannot depend on the dimension
/// through a contraction.
fn structure_free(view: AtomView<'_>) -> bool {
    !crate::uv::rstar::regularity::has_tensor_structure(&view.to_owned())
}

/// An index slot: a representation or index head that is not a tensor
/// (`mink(D, i)`, `bis(D, i)`, `cof(3, a)`, `dind(cof(3, a))`), whose every
/// argument is again an index slot or a structure-free admitted scalar
/// ([`polynomial`]: the representation's dimension is where a trace's value
/// comes from, so `bis(1/ε, i)` is refused — [`regulator_free`] does not
/// look inside a slot; the verifier of review 16 finding 5). It names an
/// index and holds no tensor, so it cannot hold a trace.
fn index_slot(view: AtomView<'_>) -> bool {
    use spenso::network::tags::SPENSO_TAG;
    let AtomView::Fun(function) = view else {
        return false;
    };
    let symbol = function.get_symbol();
    let tags = &SPENSO_TAG;
    (symbol.has_tag(&tags.representation)
        || symbol.has_tag(&tags.index)
        || symbol.has_tag(&tags.upper)
        || symbol.has_tag(&tags.lower))
        && !symbol.has_tag(&tags.tensor)
        && function
            .iter()
            .all(|argument| index_slot(argument) || (structure_free(argument) && polynomial(argument)))
}

/// No regulator in `view`: neither ε nor the dimension `d` outside an index
/// representation (`mink(dim, ·)`, `bis(dim, ·)`, `euc(dim, ·)` are notation).
fn regulator_free(view: AtomView<'_>) -> bool {
    use crate::utils::GS;
    let mut free = true;
    view.visitor(&mut |part| {
        match part {
            AtomView::Fun(f) => {
                let symbol = f.get_symbol();
                let name = symbol.get_name();
                if name.ends_with("::mink") || name.ends_with("::bis") || name.ends_with("::euc") {
                    return false;
                }
            }
            AtomView::Var(v) if v.get_symbol() == GS.dim_epsilon || v.get_symbol() == GS.dim => free = false,
            _ => {}
        }
        free
    });
    free
}

/// A momentum head: an edge, loop or external momentum `Q/K/P(id, rep)`.
fn momentum_head(symbol: symbolica::atom::Symbol) -> bool {
    use crate::utils::GS;
    symbol == GS.emr_mom || symbol == GS.loop_mom || symbol == GS.external_mom
}

/// A bare momentum: a momentum head whose arguments are momentum-free and
/// either index slots or structure-free admitted scalars (its id;
/// `Q(e, mink(D, i))`, review 16 finding 5: no tensor expression inside).
fn momentum_leaf(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f) if momentum_head(f.get_symbol())
        && f.iter().all(|argument| momentum_free(argument)
            && (index_slot(argument) || (structure_free(argument) && polynomial(argument)))))
}

/// No momentum head anywhere in `view`.
fn momentum_free(view: AtomView<'_>) -> bool {
    let mut free = true;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && momentum_head(f.get_symbol())
        {
            free = false;
        }
        free
    });
    free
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
    /// `GAMMALOOP_IR_SOFT_LINE=check`: each marked correction is evaluated
    /// on the retained route and must be exactly zero (review 14 finding 8;
    /// census `route:ir_soft_line_check:attempted` / `:zero`).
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
            IrDiracMode, MassiveRoutes, expression, ir_dirac,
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

#[cfg(test)]
thread_local! {
    /// Tests only (review 14 finding 8, the negative control): a value added
    /// to every soft-line-checked correction, so that `check` must fail.
    static TEST_CHECK_OFFSET: std::cell::RefCell<Option<Atom>> = const { std::cell::RefCell::new(None) };
}

/// Tests only: the offset of [`with_check_offset`] (zero when none is set).
#[cfg(test)]
pub(super) fn test_check_offset() -> Atom {
    TEST_CHECK_OFFSET.with(|slot| slot.borrow().clone()).unwrap_or_else(Atom::new)
}

/// Tests only: run `f` with `offset` added to every checked correction.
#[cfg(test)]
pub(crate) fn with_check_offset<T>(offset: Atom, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<Atom>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0.take();
            TEST_CHECK_OFFSET.with(|slot| *slot.borrow_mut() = previous);
        }
    }
    let _restore = Restore(TEST_CHECK_OFFSET.with(|slot| slot.replace(Some(offset))));
    f()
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
            || self.ir_dirac == crate::uv::rstar::IrDiracMode::Check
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
        // A tagged skeleton vertex (its rule carries the line weight x) is not
        // a primitive pair: its correction takes the ordinary evaluation
        // (lane-onegraph F13; the shortcut is for polynomial vertices).
        graph.underlying[c].num = Autogen::explicit(&q2 * ((x - 1) / &eps).pow(5));
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        assert!(plan.ir.iter().all(|ir| primitive_pair(&graph, ir).is_none()));
        for (rule, should_skip) in [
            (q2.clone(), true),
            (&q2 + &mass_sq, false),
            (&q2 / &eps, false),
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

    /// Review 14 finding 8: `GAMMALOOP_IR_SOFT_LINE=check` evaluates every
    /// marked correction and requires zero. Positive: the sunset's two marked
    /// corrections are attempted and zero, and the pole part equals the
    /// dropping one. NEGATIVE (sensitive) control: with a nonzero value
    /// added to each checked correction (test hook), `check` fails and names
    /// the graph and the correction.
    #[test]
    fn soft_line_check_evaluates_marked_corrections_and_fails_on_a_nonzero_one() -> Result<()> {
        use crate::uv::rstar::plan::{IrSoftLine, with_ir_soft_line};
        test_initialise()?;
        let model = load_generic_model("scalars");
        let graph = sunset(&model)?;
        let settings = settings();
        let vakint = Vakint::new()?;
        let plan = RStarPlan::new(&graph, &model, EdgeIndex::from(0), &settings)?;
        assert_eq!(plan.ir_soft_line.len(), 2);
        let dropped = in_dressed_scope(|| plan.pole_part(&graph, &model, &vakint, &settings))?;
        let _ = routes();
        let checked = with_ir_soft_line(IrSoftLine::Check, || {
            in_dressed_scope(|| plan.pole_part(&graph, &model, &vakint, &settings))
        })?;
        let census = routes();
        assert_eq!(census.get("route:ir_soft_line_check:attempted"), Some(&2), "{census:?}");
        assert_eq!(census.get("route:ir_soft_line_check:zero"), Some(&2), "{census:?}");
        crate::uv::rstar::tests::assert_same_counterterm(&checked, &dropped)?;
        let offset = Atom::var(symbolica::symbol!("gammalooprs::soft_check_negative_control"));
        let failed = with_check_offset(offset, || {
            with_ir_soft_line(IrSoftLine::Check, || {
                in_dressed_scope(|| plan.pole_part(&graph, &model, &vakint, &settings))
            })
        });
        let message = format!("{:#}", failed.expect_err("a nonzero marked correction must fail the check"));
        assert!(message.contains("NONZERO") && message.contains("correction"), "{message}");
        assert!(message.contains(&graph.name), "{message}");
        Ok(())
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

    /// Review 12 finding 11a: the soft-line predicate decides on the
    /// mathematical object. With `q = Q(e, mink(D))`: polynomials in the
    /// momentum pass; every non-polynomial spelling of a momentum (also the
    /// reviewer's `2^(-log(q²)/log 2)` = `1/q²`, a builtin or a foreign
    /// function of a momentum expression, a number to a momentum power)
    /// is refused; constants of any form pass.
    #[test]
    fn soft_line_predicate_decides_on_the_object_not_the_spelling() -> Result<()> {
        test_initialise()?;
        let q = function!(GS.emr_mom, 1, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let k = function!(GS.emr_mom, 2, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let q2 = function!(SPENSO_TAG.dot, &q, &q);
        let qk = function!(SPENSO_TAG.dot, &q, &k);
        let with = |text: &str| {
            symbolica::parse!(text)
                .replace(symbolica::parse!("x"))
                .with(q2.clone())
                .replace(symbolica::parse!("y"))
                .with(qk.clone())
        };
        for text in ["1", "x", "x^2 + 3*y", "x*y - 2", "-x", "2^(1/2)*x", "log(2)*x", "f(3, 4)*x", "2^a"] {
            assert!(polynomial(with(text).as_view()), "{text}: a polynomial in the momentum must pass");
        }
        assert!(polynomial(q.as_view()), "a bare momentum");
        for text in [
            "1/x",
            "2^(-log(x)/log(2))",
            "x^(1/2)",
            "x^(-1)*y",
            "log(x)",
            "exp(y)",
            "BesselK(1, x)",
            "f(x + 1)",
            "2^(-x)",
            "2^x",
            "(x + y)^(-2)",
            // conservative, as before: a negative power of anything but a number
            "a^(-1)*x",
        ] {
            assert!(!polynomial(with(text).as_view()), "{text}: not a polynomial in the momentum, must be refused");
        }
        // Review 13 finding 3: regular in the regulator (the numerator stays
        // inside K). ε and d polynomials pass; a hidden pole or an unproved
        // function of the regulator is refused, whatever its spelling.
        let e = GS.dim_epsilon.get_name().to_owned();
        let d = GS.dim.get_name().to_owned();
        for text in [format!("{e}*x"), format!("({e}^2 + {d})*x"), format!("(1 - 2*{e})^3")] {
            assert!(polynomial(with(&text).as_view()), "{text}: a regular polynomial must pass");
        }
        for text in [
            format!("1/{e}"),
            format!("2^(-log({e})/log(2))"),
            format!("log({e})*x"),
            format!("f({e})*x"),
            format!("gamma({e})"),
            format!("2^{e}*x"),
            format!("1/({d} - 4)"),
        ] {
            assert!(!polynomial(with(&text).as_view()), "{text}: not proved regular at ε = 0, must be refused");
        }
        // an index representation's dimension is notation
        assert!(polynomial(function!(SPENSO_TAG.dot, &q, &k).as_view()));
        // Review 16 finding 5: a closed trace is a function of D, so
        // t = (4 − g(i,j) g(i,j))/2 = ε in either index spelling (mink(4, ·)
        // or mink(d, ·)). The reviewer's 2^(−log(t)/log 2) = 1/ε and every
        // other nonlinear use of a tensor structure is UNPROVED and refused,
        // exactly as its scalar spellings ε and (4 − d)/2 are; the
        // polynomial uses of the same tensors (t itself, a metric times a
        // momentum square, a slashed momentum, a colour generator) pass.
        let traces = [
            "spenso::g(spenso::mink(4,1),spenso::mink(4,2))".to_owned(),
            format!("spenso::g(spenso::mink({d},1),spenso::mink({d},2))"),
        ];
        let scalars = [e.clone(), format!("(4-{d})/2")];
        for metric in &traces {
            let t = format!("(4-({metric})^2)/2");
            // (a self-traced single metric is folded by spenso when it is
            // built, to the slots' dimension: a number or d, judged as such;
            // a product of two metrics is not folded)
            let square = format!("({metric})*({metric})");
            let self_trace = symbolica::parse!(&metric.replace(",2)", ",1)"));
            assert!(structure_free(self_trace.as_view()), "{self_trace}: folded when built");
            for text in [t.clone(), format!("{metric}*x"), format!("({t})^3*x")] {
                assert!(polynomial(with(&text).as_view()), "{text}: a polynomial in tensors must pass");
            }
            for text in [
                format!("2^(-log({t})/log(2))"),
                format!("2^({t})"),
                format!("2^(-{t})*x"),
                format!("log({t})"),
                format!("exp({t})*x"),
                format!("f({t})*x"),
                format!("f({metric})"),
                format!("f({square})"),
                format!("log({square})"),
                format!("spenso::g(spenso::mink(4,{t}),spenso::mink(4,2))"),
                format!("{}({t},spenso::mink(4,2))", GS.emr_mom.get_name()),
            ] {
                assert!(
                    !polynomial(with(&text).as_view()),
                    "{text}: a tensor structure under a nonlinear head or in an exponent is unproved, must be refused"
                );
            }
        }
        for t in &scalars {
            for text in [format!("2^(-log({t})/log(2))"), format!("log({t})"), format!("f({t})*x")] {
                assert!(!polynomial(with(&text).as_view()), "{text}: the scalar spelling, refused as before");
            }
            assert!(polynomial(with(t).as_view()), "{t}: regular, passes as before");
        }
        let gamma = format!(
            "spenso::gamma(spenso::bis({d},1),spenso::bis({d},2),spenso::mink({d},3))*{}(1,spenso::mink({d},3))",
            GS.emr_mom.get_name()
        );
        let colour = "spenso::t(spenso::coad(8,1),spenso::cof(3,2),spenso::dind(spenso::cof(3,3)))";
        // (the slots are the registered representations, so the index-slot
        // path is what admits them)
        for slot in [
            format!("spenso::mink({d},3)"),
            format!("spenso::bis({d},1)"),
            "spenso::cof(3,2)".to_owned(),
            "spenso::dind(spenso::cof(3,3))".to_owned(),
        ] {
            let slot = symbolica::parse!(&slot);
            assert!(index_slot(slot.as_view()) && !structure_free(slot.as_view()), "{slot}: an index slot");
        }
        for text in [gamma.as_str(), colour] {
            assert!(polynomial(symbolica::parse!(text).as_view()), "{text}: an index structure must pass");
        }
        // the verifier's route: a regulator in a representation's dimension
        // (a trace over it is its dimension); a regular dimension passes
        for dimension in [format!("1/{e}"), format!("log({e})"), format!("2^(-log({e})/log(2))")] {
            let text = format!(
                "spenso::gamma(spenso::bis({dimension},1),spenso::bis({dimension},2),spenso::mink(4,3))*{}(1,spenso::mink(4,3))",
                GS.emr_mom.get_name()
            );
            assert!(!polynomial(symbolica::parse!(&text).as_view()), "{text}: a singular slot dimension, must be refused");
        }
        for dimension in [format!("4-2*{e}"), d.clone(), "4".to_owned()] {
            let text = format!("spenso::g(spenso::mink({dimension},1),spenso::mink({dimension},2))*x");
            assert!(polynomial(with(&text).as_view()), "{text}: a regular slot dimension passes");
        }
        Ok(())
    }

    /// Review 12 finding 11a, the reviewer's public plan replay: the sunset's
    /// dotted line with numerator `1`, `1/q²` and `2^(-log(q²)/log 2)` (the
    /// latter two the same function). Only the polynomial numerator may mark
    /// a correction for the soft-line drop; the two spellings of `1/q²` give
    /// the same (empty) marks.
    #[test]
    fn soft_line_marks_do_not_depend_on_the_spelling_of_the_line_numerator() -> Result<()> {
        test_initialise()?;
        let model = load_generic_model("scalars");
        let mut graph: Graph = r#"digraph G {
            graph [projector=1]; node [num=1]; e [style=invis]; edge [particle="scalar_1" num=1];
            A -> B [id=0 source="{ufo_order:0}" sink="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
            e -> A [id=3 sink="{ufo_order:3}"]; B -> e [id=4 source="{ufo_order:3}"];
        }"#
        .into_finalized_runtime_graph(&model)?;
        let edges = graph.underlying.iter_edges().map(|(_, e, _)| e).collect::<Vec<_>>();
        for e in &edges {
            let p = &mut graph.underlying[*e].particle;
            *p = p.clone().override_mass(Some(Atom::Zero));
        }
        let (line, marked) = (edges[1], edges[0]);
        let q = function!(GS.emr_mom, usize::from(line), Minkowski {}.new_rep(GS.dim).to_symbolic([]));
        let square = function!(SPENSO_TAG.dot, &q, &q);
        let mut marks = Vec::new();
        for text in ["1", "1/x", "2^(-log(x)/log(2))"] {
            graph.underlying[line].num =
                Autogen::explicit(symbolica::parse!(text).replace(symbolica::parse!("x")).with(square.clone()));
            let plan = RStarPlan::new(&graph, &model, marked, &Default::default())?;
            marks.push(plan.ir_soft_line.iter().copied().collect::<Vec<_>>());
        }
        assert!(!marks[0].is_empty(), "the polynomial numerator marks its soft line (control): {marks:?}");
        assert!(marks[1].is_empty(), "1/q² is not polynomial: no mark ({marks:?})");
        assert_eq!(marks[1], marks[2], "the two spellings of 1/q² must give the same marks");
        // Review 13 finding 3, the reviewer's replay: a soft factor 1/ε and
        // its spelling 2^(-log(ε)/log 2) keep the correction alike (neither
        // is proved regular at ε = 0); ε itself (regular) may mark it.
        let e = GS.dim_epsilon.get_name().to_owned();
        let mut regulator = Vec::new();
        for text in [format!("1/{e}"), format!("2^(-log({e})/log(2))"), e.clone()] {
            graph.underlying[line].num = Autogen::explicit(symbolica::parse!(&text));
            let plan = RStarPlan::new(&graph, &model, marked, &Default::default())?;
            regulator.push(plan.ir_soft_line.iter().copied().collect::<Vec<_>>());
        }
        // (the sunset's other soft line, numerator 1, stays marked)
        assert!(
            regulator[0].len() + 1 == marks[0].len() && regulator[0].iter().all(|c| marks[0].contains(c)),
            "1/ε hides a pole: its line's correction loses its mark ({regulator:?} against {marks:?})"
        );
        assert_eq!(regulator[0], regulator[1], "the two spellings of 1/ε must give the same marks");
        assert_eq!(regulator[2], marks[0], "ε is a regular polynomial: marked like 1 ({regulator:?})");
        // Review 16 finding 5, the reviewer's plan replay: ε hidden in a
        // closed metric trace, t = (4 − g(i,j) g(i,j))/2, with mink(4, ·) and
        // with mink(d, ·) slots. 2^(−log(t)/log 2) = 1/ε keeps its correction
        // exactly like its scalar spellings 2^(−log(ε)/log 2) and
        // 2^(−log((4 − d)/2)/log 2); t itself (= ε, regular) marks like 1.
        let d = GS.dim.get_name().to_owned();
        let pole = |t: &str| format!("2^(-log({t})/log(2))");
        let mut hidden = Vec::new();
        for rep in ["4".to_owned(), d.clone()] {
            let t = format!("(4-spenso::g(spenso::mink({rep},1),spenso::mink({rep},2))^2)/2");
            for text in [pole(&t), t] {
                graph.underlying[line].num = Autogen::explicit(symbolica::parse!(&text));
                let plan = RStarPlan::new(&graph, &model, marked, &Default::default())?;
                hidden.push((text, plan.ir_soft_line.iter().copied().collect::<Vec<_>>()));
            }
        }
        let mut scalar = Vec::new();
        for t in [e.clone(), format!("(4-{d})/2")] {
            graph.underlying[line].num = Autogen::explicit(symbolica::parse!(&pole(&t)));
            let plan = RStarPlan::new(&graph, &model, marked, &Default::default())?;
            scalar.push(plan.ir_soft_line.iter().copied().collect::<Vec<_>>());
        }
        for marks_of_scalar in &scalar {
            assert_eq!(marks_of_scalar, &regulator[0], "a scalar spelling of 1/ε keeps its correction ({scalar:?})");
        }
        // the correction whose soft line is the tested line
        let tested: Vec<_> = marks[0].iter().filter(|c| !regulator[0].contains(c)).copied().collect();
        assert_eq!(tested.len(), 1, "one correction has the tested soft line ({marks:?}, {regulator:?})");
        for (index, (text, got)) in hidden.iter().enumerate() {
            if index % 2 == 0 {
                // kept, as its scalar spellings (the other correction, whose
                // HARD part now holds the tensor pole, may lose its mark too:
                // the hard-attachment test refuses an unproved tensor power)
                assert!(
                    !got.contains(&tested[0]) && got.iter().all(|c| regulator[0].contains(c)),
                    "{text}: its correction must be kept like 1/ε ({got:?} against {regulator:?})"
                );
            } else {
                assert_eq!(got, &marks[0], "{text}: t = ε is regular, marked like 1 ({got:?})");
            }
        }
        Ok(())
    }
}
