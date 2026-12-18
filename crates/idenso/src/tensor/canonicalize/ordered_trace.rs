//! Ordered-trace preservation during tensor-network canonicalization.
//!
//! Tensor-network canonicalization unfolds traces into explicit contracted
//! loops, whose graph automorphism group includes cyclic shifts. For
//! non-cyclic ordered traces (`spenso::trace(rep, spenso::ordered(...))`), we
//! insert a directed temporary cut tensor at the reading point before graph
//! canonicalization and fold the chain back into `spenso::ordered(...)`
//! afterward.

use super::super::composition::ExplicitIndexOccurrences;
use super::super::{SymbolicNetParse, SymbolicTensor};
use crate::{CanonicalizationError, NetworkToolingError};
use spenso::network::parsing::ParseSettings;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing;
use spenso::shadowing::ORDERED;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{LibraryRep, Representation};
use spenso::structure::slot::{
    AbsInd, DualSlotTo, DummyAind, IsAbstractSlot, ParseableAind, Slot, SlotMatcher,
};
use std::collections::BTreeMap;
use std::iter;
use std::sync::LazyLock;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::id::Replacement;
use symbolica::symbol;

static ORDERED_TRACE_CUT: LazyLock<Symbol> =
    LazyLock::new(|| SPENSO_TAG.tensor_symbol("idenso::ordered_trace_cut"));

struct OrderedTraceStep {
    factor_idx: usize,
    input: Slot<LibraryRep, AbstractIndex>,
    output: Slot<LibraryRep, AbstractIndex>,
}

/// Whether `expression` contains an ordered trace.
pub(crate) fn contains_ordered_trace(expression: AtomView<'_>) -> bool {
    expression.contains_symbol(*ORDERED)
}

fn is_closed_ordered_power_base(base: AtomView<'_>) -> bool {
    base.contains_symbol(*ORDERED)
        && ExplicitIndexOccurrences::from_atom(base, &mut SlotMatcher::default())
            .entries()
            .all(|(_, count)| count != 1)
}

/// Canonicalize an expression containing `spenso::ordered` traces while
/// preserving every ordered trace and its reading cut.
pub(crate) fn canonize_atom<Aind: AbsInd + ParseableAind + DummyAind>(
    expression: AtomView<'_>,
    settings: &ParseSettings,
    new_dummy: &mut dyn FnMut(usize) -> Aind,
) -> Result<Atom, CanonicalizationError> {
    let mut aliases = BTreeMap::new();
    let mut used = expression.get_all_symbols(true);
    let mut serial = 0;
    let mut alias_error = None;
    let aliased = expression.replace_map(|atom, _, out| {
        if alias_error.is_some() {
            return;
        }
        let AtomView::Pow(power) = atom else {
            return;
        };
        let (base, exponent) = power.get_base_exp();
        if !is_closed_ordered_power_base(base) {
            return;
        }
        match canonize_atom(base, settings, new_dummy) {
            Ok(canonical_base) => {
                let canonical_power = canonical_base.pow(exponent);
                let alias = aliases
                    .entry(canonical_power)
                    .or_insert_with(|| {
                        loop {
                            let name = symbol!(&format!("idenso::ordered_trace_power_{serial}"));
                            serial += 1;
                            if used.insert(name) {
                                break Atom::var(name);
                            }
                        }
                    })
                    .clone();
                **out = alias;
            }
            Err(error) => alias_error = Some(error),
        }
    });
    if let Some(error) = alias_error {
        return Err(error);
    }

    let restored = if aliased.contains_symbol(*ORDERED) {
        let cut = insert_cuts(aliased.as_view());
        let network = cut
            .as_view()
            .parse_to_symbolic_net::<Aind>(settings)
            .map_err(|error| NetworkToolingError::Parse {
                reason: error.to_string(),
            })?;
        let (canonical_cut, _) =
            SymbolicTensor::<PartialStructure>::canonize_parsed(network, new_dummy, None)?;
        restore_cuts(canonical_cut.as_view())?
    } else {
        let network = aliased
            .as_view()
            .parse_to_symbolic_net::<Aind>(settings)
            .map_err(|error| NetworkToolingError::Parse {
                reason: error.to_string(),
            })?;
        SymbolicTensor::<PartialStructure>::canonize_parsed(network, new_dummy, None)?.0
    };

    if aliases.is_empty() {
        return Ok(restored);
    }
    let replacements: Vec<_> = aliases
        .into_iter()
        .map(|(canonical_power, alias)| Replacement::new(alias.to_pattern(), canonical_power))
        .collect();
    Ok(restored.replace_multiple(&replacements))
}

fn insert_cuts(value: AtomView<'_>) -> Atom {
    if !value.contains_symbol(*ORDERED) {
        return value.to_owned();
    }
    match value {
        AtomView::Add(add) => Atom::sum(add.iter().map(insert_cuts)),
        AtomView::Mul(mul) => Atom::product(mul.iter().map(insert_cuts)),
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            insert_cuts(base).pow(insert_cuts(exp))
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                return value.to_owned();
            }
            if shadowing::is_ordered_trace(fun)
                && let Some((rep, factors)) = shadowing::trace_parts(fun)
            {
                let cut = FunctionBuilder::new(*ORDERED_TRACE_CUT)
                    .add_arg(Atom::var(SPENSO_TAG.chain_in))
                    .add_arg(Atom::var(SPENSO_TAG.chain_out))
                    .finish();
                let mut cyclic_factors = Vec::with_capacity(factors.len() + 1);
                cyclic_factors.push(cut);
                cyclic_factors.extend(factors.into_iter().map(insert_cuts));
                return shadowing::trace(rep.to_owned(), cyclic_factors);
            }
            let mut rebuilt = FunctionBuilder::new(head);
            for arg in fun.iter() {
                rebuilt = rebuilt.add_arg(insert_cuts(arg));
            }
            rebuilt.finish()
        }
        _ => value.to_owned(),
    }
}

fn collect_rep_slots(
    value: AtomView<'_>,
    rep: &Representation<LibraryRep>,
    dual: &Representation<LibraryRep>,
    slots: &mut Vec<Slot<LibraryRep, AbstractIndex>>,
) {
    if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(value) {
        if (slot.rep() == *rep || slot.rep() == *dual) && !slots.contains(&slot) {
            slots.push(slot);
        }
        return;
    }
    match value {
        AtomView::Add(add) => {
            for term in add.iter() {
                collect_rep_slots(term, rep, dual, slots);
            }
        }
        AtomView::Mul(mul) => {
            for factor in mul.iter() {
                collect_rep_slots(factor, rep, dual, slots);
            }
        }
        AtomView::Pow(pow) => {
            let (base, _) = pow.get_base_exp();
            collect_rep_slots(base, rep, dual, slots);
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head)
                || head == SPENSO_TAG.chain
                || head == SPENSO_TAG.trace
                || head == SPENSO_TAG.dot
            {
                return;
            }
            for arg in fun.iter() {
                collect_rep_slots(arg, rep, dual, slots);
            }
        }
        _ => {}
    }
}

fn replace_chain_slots(value: AtomView<'_>, in_atom: AtomView<'_>, out_atom: AtomView<'_>) -> Atom {
    if value == in_atom {
        return Atom::var(SPENSO_TAG.chain_in);
    }
    if value == out_atom {
        return Atom::var(SPENSO_TAG.chain_out);
    }
    match value {
        AtomView::Add(add) => Atom::sum(
            add.iter()
                .map(|term| replace_chain_slots(term, in_atom, out_atom)),
        ),
        AtomView::Mul(mul) => Atom::product(
            mul.iter()
                .map(|factor| replace_chain_slots(factor, in_atom, out_atom)),
        ),
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            replace_chain_slots(base, in_atom, out_atom).pow(exp.to_owned())
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head)
                || head == SPENSO_TAG.chain
                || head == SPENSO_TAG.trace
                || head == SPENSO_TAG.dot
            {
                return value.to_owned();
            }
            let mut rebuilt = FunctionBuilder::new(head);
            for arg in fun.iter() {
                rebuilt = rebuilt.add_arg(replace_chain_slots(arg, in_atom, out_atom));
            }
            rebuilt.finish()
        }
        _ => value.to_owned(),
    }
}

fn find_ordered_trace_path(
    current: Slot<LibraryRep, AbstractIndex>,
    stop: Slot<LibraryRep, AbstractIndex>,
    factor_slots: &[Vec<Slot<LibraryRep, AbstractIndex>>],
    used: &mut [bool],
    path: &mut Vec<OrderedTraceStep>,
) -> bool {
    for (factor_idx, slots) in factor_slots.iter().enumerate() {
        if used[factor_idx] || !slots.contains(&current) {
            continue;
        }
        used[factor_idx] = true;
        for &output in slots {
            if output.rep() != stop.rep() || output == current {
                continue;
            }
            path.push(OrderedTraceStep {
                factor_idx,
                input: current,
                output,
            });
            if output == stop
                || find_ordered_trace_path(output.dual(), stop, factor_slots, used, path)
            {
                return true;
            }
            path.pop();
        }
        used[factor_idx] = false;
    }
    false
}

fn restore_cuts(value: AtomView<'_>) -> Result<Atom, CanonicalizationError> {
    if !value.contains_symbol(*ORDERED_TRACE_CUT) {
        return Ok(value.to_owned());
    }
    match value {
        AtomView::Add(add) => {
            let mut terms = Vec::with_capacity(add.get_nargs());
            for term in add.iter() {
                terms.push(restore_cuts(term)?);
            }
            Ok(Atom::sum(terms))
        }
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            Ok(restore_cuts(base)?.pow(restore_cuts(exp)?))
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                return Ok(value.to_owned());
            }
            if head == *ORDERED_TRACE_CUT {
                let args: Vec<_> = fun.iter().collect();
                if let [cut_in, cut_out] = args.as_slice()
                    && let (Ok(in_slot), Ok(out_slot)) = (
                        Slot::<LibraryRep, AbstractIndex>::try_from(*cut_in),
                        Slot::<LibraryRep, AbstractIndex>::try_from(*cut_out),
                    )
                    && in_slot == out_slot.dual()
                {
                    return Ok(shadowing::trace_ordered(
                        in_slot.rep().to_symbolic([]),
                        iter::empty::<Atom>(),
                    ));
                }
                return Err(CanonicalizationError::Prepare {
                    reason: "dangling ordered trace cut marker after canonicalization".into(),
                });
            }
            let mut rebuilt = FunctionBuilder::new(head);
            for arg in fun.iter() {
                rebuilt = rebuilt.add_arg(restore_cuts(arg)?);
            }
            Ok(rebuilt.finish())
        }
        AtomView::Mul(mul) => {
            let mut factors = Vec::with_capacity(mul.get_nargs());
            for factor in mul.iter() {
                if matches!(
                    factor,
                    AtomView::Fun(fun) if fun.get_symbol() == *ORDERED_TRACE_CUT
                ) {
                    factors.push(factor.to_owned());
                    continue;
                }
                let restored = restore_cuts(factor)?;
                if let AtomView::Mul(inner) = restored.as_view() {
                    factors.extend(inner.iter().map(|atom| atom.to_owned()));
                } else {
                    factors.push(restored);
                }
            }
            while let Some(cut_idx) = factors.iter().position(|factor| {
                matches!(
                    factor.as_view(),
                    AtomView::Fun(fun) if fun.get_symbol() == *ORDERED_TRACE_CUT
                )
            }) {
                let cut = factors.remove(cut_idx);
                let AtomView::Fun(fun) = cut.as_view() else {
                    return Err(CanonicalizationError::Prepare {
                        reason: "expected function for ordered trace cut marker".into(),
                    });
                };
                let args: Vec<_> = fun.iter().collect();
                let [cut_in, cut_out] = args.as_slice() else {
                    return Err(CanonicalizationError::Prepare {
                        reason: "malformed ordered trace cut marker".into(),
                    });
                };
                let in_slot =
                    Slot::<LibraryRep, AbstractIndex>::try_from(*cut_in).map_err(|error| {
                        CanonicalizationError::Prepare {
                            reason: format!("invalid ordered trace cut slot `{cut_in}`: {error}"),
                        }
                    })?;
                let out_slot =
                    Slot::<LibraryRep, AbstractIndex>::try_from(*cut_out).map_err(|error| {
                        CanonicalizationError::Prepare {
                            reason: format!("invalid ordered trace cut slot `{cut_out}`: {error}"),
                        }
                    })?;
                let rep = in_slot.rep();
                let dual = rep.dual();
                let start = out_slot.dual();
                let stop = in_slot.dual();
                if start == stop {
                    factors.push(shadowing::trace_ordered(
                        rep.to_symbolic([]),
                        iter::empty::<Atom>(),
                    ));
                    continue;
                }
                let factor_slots: Vec<Vec<_>> = factors
                    .iter()
                    .map(|factor| {
                        let mut slots = Vec::new();
                        collect_rep_slots(factor.as_view(), &rep, &dual, &mut slots);
                        slots
                    })
                    .collect();
                let mut used = vec![false; factors.len()];
                let mut path = Vec::new();
                if !find_ordered_trace_path(start, stop, &factor_slots, &mut used, &mut path) {
                    return Err(CanonicalizationError::Prepare {
                        reason:
                            "could not reconstruct ordered trace factors after canonicalization"
                                .into(),
                    });
                }
                let mut chain_factors = Vec::with_capacity(path.len());
                for step in &path {
                    let in_atom = step.input.to_atom();
                    let out_atom = step.output.to_atom();
                    chain_factors.push(replace_chain_slots(
                        factors[step.factor_idx].as_view(),
                        in_atom.as_view(),
                        out_atom.as_view(),
                    ));
                }
                let mut remaining = Vec::with_capacity(factors.len() - path.len() + 1);
                for (idx, factor) in factors.into_iter().enumerate() {
                    if !used[idx] {
                        remaining.push(factor);
                    }
                }
                remaining.push(shadowing::trace_ordered(rep.to_symbolic([]), chain_factors));
                factors = remaining;
            }
            Ok(Atom::product(factors))
        }
        _ => Ok(value.to_owned()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::color::CS;
    use crate::dirac::AGS;
    use crate::representations::{Bispinor, ColorAdjoint, ColorFundamental};
    use crate::tensor::SymbolicTensor;
    use crate::test_support;
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{function, symbol};

    #[test]
    fn ordered_trace_canonize_preserves_sums_powers_products_and_dual_reps() {
        test_support::test_initialize();
        let bis = LibraryRep::from(Bispinor {}).new_rep(4);
        let mink = Minkowski {}.new_rep(4);
        let m = Atom::var(symbol!("ordered_canon_tests::m"));
        let p_vec = SPENSO_TAG.rank_one_tensor_symbol("ordered_canon_tests::p_vec");
        let p_slash_arg = function!(p_vec, mink.to_symbolic([]));
        let q = mink.to_symbolic([Atom::var(symbol!("ordered_canon_tests::q"))]);
        let a = mink.to_symbolic([Atom::var(symbol!("ordered_canon_tests::a"))]);
        let b = mink.to_symbolic([Atom::var(symbol!("ordered_canon_tests::b"))]);
        let chain_in = Atom::var(SPENSO_TAG.chain_in);
        let chain_out = Atom::var(SPENSO_TAG.chain_out);

        let g5 = function!(AGS.gamma5, &chain_in, &chain_out);
        let p_slash = function!(AGS.gamma, &chain_in, &chain_out, &p_slash_arg);
        let gq = function!(AGS.gamma, &chain_in, &chain_out, &q);
        let ga = function!(AGS.gamma, &chain_in, &chain_out, &a);
        let gb = function!(AGS.gamma, &chain_in, &chain_out, &b);
        let id = function!(ETS.metric, &chain_in, &chain_out);

        // 1. Sum inside an ordered trace factor (p_slash + m * id) keeps its reading point distinct.
        let sum_first = SymbolicTensor::infer(shadowing::trace_ordered(
            bis.to_symbolic([]),
            [g5.clone(), &p_slash + &m * &id, gq.clone()],
        ))
        .unwrap();
        let sum_rot = SymbolicTensor::infer(shadowing::trace_ordered(
            bis.to_symbolic([]),
            [&p_slash + &m * &id, gq.clone(), g5.clone()],
        ))
        .unwrap();
        let sum_first_c = sum_first.canonize().unwrap();
        let sum_rot_c = sum_rot.canonize().unwrap();
        assert!(sum_first_c.expression().contains_symbol(*ORDERED));
        assert_ne!(sum_first_c, sum_rot_c);
        assert_eq!(sum_first_c.canonize().unwrap(), sum_first_c);

        // 2. Closed scalar powers (both negative and positive, with explicit internal
        //    dummies or compact slashed momenta) canonicalize internal dummies and
        //    preserve the ordered wrapper.
        let closed_a =
            shadowing::trace_ordered(bis.to_symbolic([]), [g5.clone(), ga.clone(), ga.clone()]);
        let closed_b =
            shadowing::trace_ordered(bis.to_symbolic([]), [g5.clone(), gb.clone(), gb.clone()]);
        let closed_rot =
            shadowing::trace_ordered(bis.to_symbolic([]), [ga.clone(), g5.clone(), ga.clone()]);
        for exponent in [-1, 2] {
            let pow_a = SymbolicTensor::infer(closed_a.clone().pow(Atom::num(exponent))).unwrap();
            let pow_b = SymbolicTensor::infer(closed_b.clone().pow(Atom::num(exponent))).unwrap();
            let pow_rot =
                SymbolicTensor::infer(closed_rot.clone().pow(Atom::num(exponent))).unwrap();
            assert_eq!(pow_a.canonize().unwrap(), pow_b.canonize().unwrap());
            assert_ne!(pow_a.canonize().unwrap(), pow_rot.canonize().unwrap());
            assert!(
                pow_a
                    .canonize()
                    .unwrap()
                    .expression()
                    .contains_symbol(*ORDERED)
            );
        }

        // 3. Multiple ordered traces in a single product both survive canonicalization.
        let closed_rot_b =
            shadowing::trace_ordered(bis.to_symbolic([]), [gb.clone(), g5.clone(), gb]);
        let prod_a = SymbolicTensor::infer(&closed_a * &closed_rot_b).unwrap();
        let prod_a_c = prod_a.canonize().unwrap();
        assert!(prod_a_c.expression().contains_symbol(*ORDERED));
        assert_eq!(prod_a_c.canonize().unwrap(), prod_a_c);

        // 4. Non-self-dual representation (SU(3) fundamental) preserves cut order.
        let cof = LibraryRep::from(ColorFundamental {}).new_rep(3);
        let coad = ColorAdjoint {}.new_rep(8);
        let c1 = coad.to_symbolic([Atom::var(symbol!("ordered_canon_tests::c1"))]);
        let c2 = coad.to_symbolic([Atom::var(symbol!("ordered_canon_tests::c2"))]);
        let c3 = coad.to_symbolic([Atom::var(symbol!("ordered_canon_tests::c3"))]);
        let t1 = function!(CS.t, &c1, &chain_in, &chain_out);
        let t2 = function!(CS.t, &c2, &chain_in, &chain_out);
        let t3 = function!(CS.t, &c3, &chain_in, &chain_out);
        let col_0 = SymbolicTensor::infer(shadowing::trace_ordered(
            cof.to_symbolic([]),
            [t1.clone(), t2.clone(), t3.clone()],
        ))
        .unwrap();
        let col_1 =
            SymbolicTensor::infer(shadowing::trace_ordered(cof.to_symbolic([]), [t2, t3, t1]))
                .unwrap();
        let col_0_c = col_0.canonize().unwrap();
        let col_1_c = col_1.canonize().unwrap();
        assert!(col_0_c.expression().contains_symbol(*ORDERED));
        assert_ne!(col_0_c, col_1_c);
        assert_eq!(col_0_c.canonize().unwrap(), col_0_c);
    }
}
