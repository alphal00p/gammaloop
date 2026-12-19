//! Normalization of composed payloads: dead bindings, reopened scopes and
//! closed-power expansion.

use super::SPELLING_WALKS;
use super::normalization::REOPENED_SCOPE_INSPECTIONS;
use super::{MatrixChannel, PortPair, TensorCompositionError};
use crate::representations::ColorFundamental;
use crate::tensor::SymbolicTensor;
use crate::tensor::composition;
use crate::tensor::inference::TensorInferenceError;
use crate::test_support;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::TensorStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::{LibraryRep, Minkowski, RepName, Representation};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, OnceLock};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::{function, symbol};

type Value = SymbolicTensor<PartialStructure>;

/// Port grammar: `i`..`l` are colour triplets (`~` marks the dual), and `m:`
/// or any other name a Lorentz index.
fn representation(spec: &str) -> (Representation<LibraryRep>, &str) {
    let colour: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).to_lib();
    if let Some(name) = spec.strip_prefix("m:") {
        (Minkowski {}.new_rep(4).to_lib(), name)
    } else if let Some(name) = spec.strip_prefix('~') {
        (colour.dual(), name)
    } else if spec.starts_with(['i', 'j', 'k', 'l']) {
        (colour, spec)
    } else {
        (Minkowski {}.new_rep(4).to_lib(), spec)
    }
}

fn slot(spec: &str) -> Slot<LibraryRep, AbstractIndex> {
    let (rep, name) = representation(spec);
    rep.slot(AbstractIndex::Symbol(symbol!(name).into()))
}

fn port(spec: &str) -> PartialSlot {
    let slot = slot(spec);
    slot.rep().slot(PartialIndex::Explicit(slot.aind()))
}

/// The canonical logical order of `specs` as ports of one result.
fn ports(specs: &[&str]) -> Vec<PartialSlot> {
    PartialStructure::from_logical_slots(specs.iter().map(|spec| port(spec)))
        .canonical()
        .external_structure()
}

fn leaf(name: &str, ports: &[&str]) -> Atom {
    ports
        .iter()
        .fold(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}"))),
            |builder, spec| builder.add_arg(slot(spec).to_atom()),
        )
        .finish()
}

/// Scalar metadata whose index-shaped argument is not a binding.
fn metadata(spec: &str) -> Atom {
    function!(
        symbol!("normalization_tests::weight"; Scalar),
        slot(spec).to_atom()
    )
}

fn admit(atom: Atom) -> Value {
    Value::infer(atom).unwrap()
}

fn number(value: i64) -> Value {
    admit(Atom::num(value))
}

/// A contracted pair; a self-dual Lorentz index `m:` pairs with itself.
fn pair(left: &str, right: &str, index: &str) -> Atom {
    let partner = if index.starts_with("m:") {
        index.to_owned()
    } else {
        format!("~{index}")
    };
    leaf(left, &[index]) * leaf(right, &[&partner])
}

/// The closed scalar `S = P_i Q^i` and its powers `S^2` and `S^-1`.
fn closed_powers() -> (Value, Value, Value) {
    let closed = admit(pair("P", "Q", "i"));
    let square = closed.pow(&number(2)).unwrap();
    let inverse = closed.pow(&number(-1)).unwrap();
    (closed, square, inverse)
}

/// Assert that `value` is a zero carrying exactly the nominal ports `specs`.
fn assert_ranked_zero(value: &Value, specs: &[&str]) {
    assert!(value.is_zero(), "{}", value.expression);
    assert_eq!(value.structure.logical_slots(), ports(specs));
    for spec in specs {
        assert_eq!(
            value
                .explicit_index_occurrences()
                .unwrap()
                .count(slot(spec)),
            1,
            "{spec}"
        );
    }
}

/// Assert that `value` is an admissible payload with the interface it
/// publishes: no pair captured a port or another pair of the same name.
fn assert_readmitted(value: &Value) {
    let admitted = Value::infer(value.expression.clone())
        .unwrap_or_else(|error| panic!("{} is not admissible: {error}", value.expression));
    assert_eq!(
        admitted.structure.logical_slots(),
        value.structure.logical_slots(),
        "{}",
        value.expression
    );
}

/// The `bracket(payload)` of a closed scope.
fn bracket(payload: Atom) -> Atom {
    function!(SPENSO_TAG.bracket, payload)
}

#[test]
fn cancelled_scalar_leaves_no_binding_for_a_later_port() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let v_i = admit(leaf("V", &["i"]));
    let cancelled = closed.try_sub(&closed).unwrap();
    assert!(cancelled.is_zero());
    assert!(cancelled.is_scalar());
    assert_eq!(
        cancelled
            .explicit_index_occurrences()
            .unwrap()
            .count(slot("i")),
        0
    );
    for product in [
        cancelled.multiply(&v_i).unwrap(),
        Value::multiply_many([&cancelled, &v_i]).unwrap(),
        cancelled.outer(&v_i).unwrap(),
    ] {
        assert_ranked_zero(&product, &["i"]);
    }
}

#[test]
fn ranked_zero_keeps_nominal_ports_and_their_ambiguity() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let [v_a, w_a, w_i] =
        [("V", "a"), ("W", "a"), ("W", "i")].map(|(name, spec)| admit(leaf(name, &[spec])));
    let zero = closed.try_sub(&closed).unwrap().multiply(&v_a).unwrap();
    assert_ranked_zero(&zero, &["a"]);
    // The dead pair `i` is free for a new port beside the nominal port `a`.
    assert_ranked_zero(&zero.multiply(&w_i).unwrap(), &["a", "i"]);
    // The nominal port `a` still contracts once.
    let closed_zero = zero.multiply(&w_a).unwrap();
    assert!(closed_zero.is_zero());
    assert!(closed_zero.is_scalar());
    // Three public partners of `a` remain ambiguous, as for a nonzero tensor.
    assert!(matches!(
        Value::multiply_many([&zero, &v_a, &w_a]),
        Err(TensorCompositionError::Ambiguous(_))
    ));
}

#[test]
fn multiplicative_zero_retires_the_pairs_it_erased() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let zero = number(0);
    let v_i = admit(leaf("V", &["i"]));
    let erased = closed.multiply(&zero).unwrap();
    assert!(erased.is_scalar());
    assert_eq!(
        erased
            .explicit_index_occurrences()
            .unwrap()
            .count(slot("i")),
        0
    );
    for product in [
        erased.multiply(&v_i).unwrap(),
        Value::multiply_many([&closed, &zero, &v_i]).unwrap(),
        Value::multiply_many([&v_i, &closed, &zero]).unwrap(),
    ] {
        assert_ranked_zero(&product, &["i"]);
    }
}

#[test]
fn partial_cancellation_frees_only_the_cancelled_pair() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let survivor = admit(pair("R", "S", "j"));
    let partial = closed.try_add(&survivor).unwrap().try_sub(&closed).unwrap();
    assert_eq!(partial.expression, survivor.expression);
    let occurrences = partial.explicit_index_occurrences().unwrap();
    assert_eq!(occurrences.count(slot("i")), 0);
    assert_eq!(occurrences.count(slot("j")), 2);
    let u_i = admit(leaf("U", &["i"]));
    let product = partial.multiply(&u_i).unwrap();
    assert_eq!(product.expression, &survivor.expression * &u_i.expression);
    assert_eq!(product.structure.logical_slots(), ports(&["i"]));
    // The surviving pair `j` is still live and is renamed apart from a port.
    let u_j = admit(leaf("U", &["j"]));
    test_support::assert_port_kept_beside_renamed_pair(&partial.multiply(&u_j).unwrap(), slot("j"));
}

#[test]
fn checked_constant_results_leave_no_obstructing_history() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let v_i = admit(leaf("V", &["i"]));
    for constant in [Atom::Zero, Atom::num(1)] {
        let checked = closed.with_checked_expression(constant.clone()).unwrap();
        assert_eq!(checked.expression, constant);
        assert_eq!(
            checked
                .explicit_index_occurrences()
                .unwrap()
                .entries()
                .count(),
            0
        );
        let product = checked.multiply(&v_i).unwrap();
        assert_eq!(product.expression, &constant * &v_i.expression);
        assert_eq!(product.structure.logical_slots(), ports(&["i"]));
    }
}

#[test]
fn reopened_scope_is_freshened_in_every_composition_order() {
    test_support::test_initialize();
    let (_, square, inverse) = closed_powers();
    let v_i = admit(leaf("V", &["i"]));
    let reopened = square.multiply(&inverse).unwrap();
    assert_eq!(reopened.expression, bracket(pair("P", "Q", "i")));
    let results = [
        reopened.multiply(&v_i).unwrap(),
        reopened.outer(&v_i).unwrap(),
        square.multiply(&v_i).unwrap().multiply(&inverse).unwrap(),
        v_i.multiply(&square).unwrap().multiply(&inverse).unwrap(),
        inverse.multiply(&square.multiply(&v_i).unwrap()).unwrap(),
        square.multiply(&v_i).unwrap().outer(&inverse).unwrap(),
        Value::multiply_many([&square, &v_i, &inverse]).unwrap(),
        Value::multiply_many([&inverse, &v_i, &square]).unwrap(),
    ];
    for result in &results {
        test_support::assert_port_kept_beside_renamed_pair(result, slot("i"));
        assert_readmitted(result);
        assert_eq!(result.structure.logical_slots(), ports(&["i"]));
    }
}

#[test]
fn inverse_of_an_inverse_reopens_a_freshened_scope() {
    test_support::test_initialize();
    let (_, _, inverse) = closed_powers();
    let v_i = admit(leaf("V", &["i"]));
    let restored = inverse.pow(&number(-1)).unwrap();
    assert_eq!(restored.expression, bracket(pair("P", "Q", "i")));
    let product = restored.multiply(&v_i).unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
    assert_readmitted(&product);
}

#[test]
fn reopened_scope_freshens_every_colliding_pair() {
    test_support::test_initialize();
    let closed = admit(leaf("P", &["i", "j"]) * leaf("Q", &["~i", "~j"]));
    let square = closed.pow(&number(2)).unwrap();
    let inverse = closed.pow(&number(-1)).unwrap();
    let vectors = admit(leaf("V", &["i"]) * leaf("W", &["j"]));
    for result in [
        square
            .multiply(&vectors)
            .unwrap()
            .multiply(&inverse)
            .unwrap(),
        Value::multiply_many([&square, &vectors, &inverse]).unwrap(),
    ] {
        for spec in ["i", "j"] {
            test_support::assert_port_kept_beside_renamed_pair(&result, slot(spec));
        }
        assert_readmitted(&result);
    }
}

#[test]
fn reopened_scope_keeps_pairs_of_another_representation() {
    test_support::test_initialize();
    let (_, square, inverse) = closed_powers();
    // A Lorentz `i` does not meet the colour pair `i`, which keeps its name.
    let lorentz = admit(leaf("V", &["m:i"]));
    let result = square
        .multiply(&lorentz)
        .unwrap()
        .multiply(&inverse)
        .unwrap();
    assert_eq!(
        result.expression,
        bracket(pair("P", "Q", "i")) * leaf("V", &["m:i"])
    );
    assert_readmitted(&result);
}

#[test]
fn colliding_reopened_scopes_are_freshened_apart() {
    test_support::test_initialize();
    let (_, s_square, s_inverse) = closed_powers();
    let r = admit(pair("A", "B", "i"));
    let r_square = r.pow(&number(2)).unwrap();
    let r_inverse = r.pow(&number(-1)).unwrap();
    let squares = s_square.multiply(&r_square).unwrap();
    let inverses = s_inverse.multiply(&r_inverse).unwrap();
    for result in [
        squares.multiply(&inverses).unwrap(),
        Value::multiply_many([&s_square, &r_square, &s_inverse, &r_inverse]).unwrap(),
    ] {
        assert!(result.is_scalar());
        // One of the two reopened pairs keeps `i` and the other is renamed.
        assert_eq!(test_support::written_uses(&result, slot("i")), 2);
        assert_readmitted(&result);
        let v_i = admit(leaf("V", &["i"]));
        let product = result.multiply(&v_i).unwrap();
        test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
        assert_readmitted(&product);
    }
}

#[test]
fn remaining_powers_stay_compact() {
    test_support::test_initialize();
    let (closed, square, inverse) = closed_powers();
    let cube = closed.pow(&number(3)).unwrap();
    let reduced = cube.multiply(&inverse).unwrap();
    assert_eq!(reduced.expression, square.expression);
    assert!(reduced.same_collision_history(&square).unwrap());

    let other = admit(pair("A", "B", "j"));
    let other_square = other.pow(&number(2)).unwrap();
    let v_i = admit(leaf("V", &["i"]));
    let result = Value::multiply_many([&square, &other_square, &v_i])
        .unwrap()
        .multiply(&inverse)
        .unwrap();
    assert!(
        result
            .expression
            .contains(other_square.expression.as_view())
    );
    test_support::assert_port_kept_beside_renamed_pair(&result, slot("i"));
    assert_readmitted(&result);
}

#[test]
fn reopening_leaves_scalar_metadata_untouched() {
    test_support::test_initialize();
    let (_, square, inverse) = closed_powers();
    let weight = admit(metadata("i"));
    let result = square
        .multiply(&weight)
        .unwrap()
        .multiply(&inverse)
        .unwrap();
    assert!(result.expression.contains(metadata("i").as_view()));
    assert_readmitted(&result);
}

#[test]
fn products_without_exposed_brackets_skip_reopening() {
    test_support::test_initialize();
    let (_, square, inverse) = closed_powers();
    let v_i = admit(leaf("V", &["i"]));
    let w_i = admit(leaf("W", &["~i"]));
    let v_a = admit(leaf("V", &["a"]));
    REOPENED_SCOPE_INSPECTIONS.with(|count| count.set(0));
    v_i.multiply(&w_i).unwrap();
    Value::multiply_many([&v_i, &v_a, &w_i]).unwrap();
    v_i.outer(&v_a).unwrap();
    // A closed power keeps its bracket under its exponent.
    square.multiply(&v_a).unwrap();
    assert_eq!(REOPENED_SCOPE_INSPECTIONS.with(|count| count.get()), 0);
    square.multiply(&inverse).unwrap();
    assert_eq!(REOPENED_SCOPE_INSPECTIONS.with(|count| count.get()), 1);
}

#[test]
fn expansion_writes_closed_powers_as_freshened_copies() {
    test_support::test_initialize();
    let (closed, square, _) = closed_powers();
    let product = closed.multiply(&closed).unwrap();
    let difference = square.try_sub(&product).unwrap();
    // The compact power and the product of copies differ before expansion.
    assert!(!difference.is_zero());
    for via_poly in [false, true] {
        let expanded = square.expanded(None, via_poly).unwrap();
        assert!(!expanded.expression.contains_symbol(SPENSO_TAG.bracket));
        assert!(expanded.is_scalar());
        assert_readmitted(&expanded);
        assert!(
            difference
                .expanded(None, via_poly)
                .unwrap()
                .canonize()
                .unwrap()
                .is_zero()
        );
    }
}

#[test]
fn expansion_keeps_inverse_symbolic_and_metadata_atomic() {
    test_support::test_initialize();
    let (closed, _, inverse) = closed_powers();
    let symbolic = closed
        .pow(&admit(Atom::var(symbol!("normalization_tests::n"))))
        .unwrap();
    for atomic in [&inverse, &symbolic] {
        let expanded = atomic.expanded(None, false).unwrap();
        assert_eq!(expanded.expression, atomic.expression);
    }
    let weight = admit(metadata("i") * metadata("i"));
    let expanded = weight.expanded(None, false).unwrap();
    assert_eq!(expanded.expression, weight.expression);
    // An open tensor has no closed power to lower.
    let v_i = admit(leaf("V", &["i"]));
    assert!(v_i.pow(&number(2)).is_err());
}

/// The summands of `value`, one for a non-sum.
fn summands(value: &Value) -> usize {
    match value.expression.as_view() {
        AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    }
}

/// The logical position of the explicit port `spec` of `value`.
fn position(value: &Value, spec: &str) -> usize {
    value
        .structure
        .logical_slots()
        .iter()
        .position(|slot| *slot == port(spec))
        .expect("an explicit port")
}

/// The logical position of the unresolved port of `value`.
fn open_position(value: &Value) -> usize {
    value
        .structure
        .logical_slots()
        .iter()
        .position(|slot| matches!(slot.aind, PartialIndex::Open(_)))
        .expect("an unresolved port")
}

#[test]
fn checked_bracket_removal_records_the_exposed_contraction() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    // Observation scopes `i` in each summand; finishing drops the bracket
    // and merges the summands into one flat product binding `i`.
    let doubled = closed
        .with_checked_expression(&closed.expression + bracket(closed.expression.clone()))
        .unwrap();
    assert_eq!(doubled.expression, Atom::num(2) * &closed.expression);
    assert_eq!(
        doubled
            .explicit_index_occurrences()
            .unwrap()
            .count(slot("i")),
        2
    );
    let v_i = admit(leaf("V", &["i"]));
    for product in [
        doubled.multiply(&v_i).unwrap(),
        v_i.multiply(&doubled).unwrap(),
    ] {
        test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
        assert_readmitted(&product);
    }
}

#[test]
fn squared_ranked_zero_retires_its_contracted_port() {
    test_support::test_initialize();
    let v_a = admit(leaf("V", &["m:a"]));
    let zero = v_a.try_sub(&v_a).unwrap();
    assert_ranked_zero(&zero, &["m:a"]);
    let square = zero.pow(&number(2)).unwrap();
    assert!(square.is_zero() && square.is_scalar());
    assert_eq!(
        square
            .explicit_index_occurrences()
            .unwrap()
            .entries()
            .count(),
        0
    );
    assert_ranked_zero(&square.multiply(&v_a).unwrap(), &["m:a"]);
}

#[test]
fn traced_zero_keeps_only_its_remaining_ports() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let zero = Value::from_declared_parts(
        Atom::Zero,
        PartialStructure::from_logical_slots([
            port("m:a"),
            lorentz.slot(PartialIndex::open(0)),
            port("m:b"),
        ]),
    )
    .unwrap();
    let channel = MatrixChannel {
        input: position(&zero, "m:a"),
        output: open_position(&zero),
    };
    let traced = zero.trace_ports(channel).unwrap();
    assert_ranked_zero(&traced, &["m:b"]);
    assert_eq!(
        traced
            .explicit_index_occurrences()
            .unwrap()
            .count(slot("m:a")),
        0
    );
    let v_a = admit(leaf("V", &["m:a"]));
    assert_ranked_zero(&traced.multiply(&v_a).unwrap(), &["m:a", "m:b"]);
}

#[test]
fn indexed_zero_contraction_retires_the_dead_pair() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let zero = Value::from_declared_parts(
        Atom::Zero,
        PartialStructure::from_logical_slots([port("m:a"), lorentz.slot(PartialIndex::open(0))]),
    )
    .unwrap();
    let contracted = zero
        .indexed(&HashMap::from([(open_position(&zero), slot("m:a").aind())]))
        .unwrap();
    assert!(contracted.is_zero() && contracted.is_scalar());
    assert_eq!(
        contracted
            .explicit_index_occurrences()
            .unwrap()
            .count(slot("m:a")),
        0
    );
    let v_a = admit(leaf("V", &["m:a"]));
    assert_ranked_zero(&contracted.multiply(&v_a).unwrap(), &["m:a"]);
}

#[test]
fn mapped_zero_drops_private_owners() {
    test_support::test_initialize();
    let claimed = admit(pair("P", "Q", "i") * leaf("V", &["m:a"]))
        .claim_private_indices(symbol!("normalization_tests::owner"))
        .unwrap();
    assert!(claimed.proofs.private_owners.is_some());
    let zero = claimed
        .with_materialized_parts("zero", Atom::Zero, claimed.structure.clone(), |slot| slot)
        .unwrap();
    assert_ranked_zero(&zero, &["m:a"]);
    assert!(zero.proofs.private_owners.is_none());
}

/// `S = mink(4, i) P_j Q^j`, whose bare reservation `i` cannot be renamed.
fn reserved_closed_powers() -> (Value, Value, Value) {
    let closed = admit(slot("m:i").to_atom() * pair("P", "Q", "j"));
    let square = closed.pow(&number(2)).unwrap();
    let inverse = closed.pow(&number(-1)).unwrap();
    (closed, square, inverse)
}

#[test]
fn reopened_bare_reservation_moves_an_outside_pair() {
    test_support::test_initialize();
    let (closed, square, inverse) = reserved_closed_powers();
    let outside = admit(pair("R", "T", "m:i"));
    for result in [
        square
            .multiply(&outside)
            .unwrap()
            .multiply(&inverse)
            .unwrap(),
        Value::multiply_many([&square, &outside, &inverse]).unwrap(),
        Value::multiply_many([&outside, &square, &inverse]).unwrap(),
    ] {
        assert!(result.is_scalar());
        // The bare reservation stays, and the outside pair moved apart.
        assert!(
            result
                .expression
                .contains(bracket(closed.expression.clone()).as_view()),
            "{}",
            result.expression
        );
        assert_eq!(test_support::written_uses(&result, slot("m:i")), 1);
        let bindings = result.index_bindings().unwrap();
        assert_eq!(bindings.flat_private().len(), 2, "{}", result.expression);
        result
            .explicit_index_occurrences()
            .unwrap()
            .validate()
            .unwrap();
    }
}

#[test]
fn reopening_keeps_unrelated_history_and_selected_pairs() {
    test_support::test_initialize();
    let mut hidden = admit(pair("P", "Q", "i"))
        .with_algebra_result(Atom::var(symbol!("normalization_tests::x")))
        .unwrap();
    let mut history = hidden.explicit_index_occurrences().unwrap().clone();
    assert_eq!(history.count(slot("i")), 2);
    history.selected_pair = true;
    hidden.proofs.occurrences = OnceLock::from(Arc::new(history));
    hidden.work = Default::default();
    let closed = admit(pair("A", "B", "j"));
    let square = closed.pow(&number(2)).unwrap();
    let inverse = closed.pow(&number(-1)).unwrap();
    let reopened = square.multiply(&inverse).unwrap();
    let direct = Value::multiply_many([&hidden, &reopened]).unwrap();
    for result in [
        Value::multiply_many([&hidden, &square, &inverse]).unwrap(),
        hidden
            .multiply(&square)
            .unwrap()
            .multiply(&inverse)
            .unwrap(),
    ] {
        // The reopened `bracket(A_j B^j)` is no normalized spelling, so the
        // direct product finishes it as an operand while these products keep
        // the bracket their own normalization reopened.
        assert_eq!(
            Value::normalize_products(result.expression.as_view()).as_view(),
            direct.expression.as_view()
        );
        let history = result.explicit_index_occurrences().unwrap();
        assert_eq!(history.count(slot("i")), 2);
        assert_eq!(history.count(slot("j")), 2);
        assert!(history.selected_pair);
        assert!(result.same_collision_history(&direct).unwrap());
    }
}

#[test]
fn expanded_closed_sum_power_keeps_the_multinomial_size() {
    test_support::test_initialize();
    let sum = pair("A", "B", "i") + pair("C", "D", "j");
    let source = admit(bracket(sum).pow(Atom::num(12)));
    for via_poly in [false, true] {
        let expanded = source.expanded(None, via_poly).unwrap();
        assert!(!expanded.expression.contains_symbol(SPENSO_TAG.bracket));
        assert!(expanded.is_scalar());
        // Freshening twelve copies of the sum before distributing would emit
        // 2^12 = 4096 terms which only canonization merges again.
        assert_eq!(summands(&expanded), 13);
        assert_eq!(summands(&expanded.canonize().unwrap()), 13);
    }
}

#[test]
fn expansion_keeps_closed_powers_beyond_the_backend_range_atomic() {
    test_support::test_initialize();
    let (closed, _, _) = closed_powers();
    for exponent in [4_294_967_296_i64, -4_294_967_296_i64] {
        let source = admit(bracket(closed.expression.clone()).pow(Atom::num(exponent)));
        for via_poly in [false, true] {
            let expanded = source.expanded(None, via_poly).unwrap();
            assert_eq!(expanded.expression, source.expression);
        }
    }
}

#[test]
fn expansion_keeps_closed_powers_inside_atomic_powers() {
    test_support::test_initialize();
    let (_, square, _) = closed_powers();
    let x = admit(Atom::var(symbol!("normalization_tests::x")));
    let base = x.try_add(&square).unwrap();
    let symbolic = base
        .pow(&admit(Atom::var(symbol!("normalization_tests::n"))))
        .unwrap();
    let reciprocal = base.pow(&number(-2)).unwrap();
    for via_poly in [false, true] {
        // Closed-power lowering leaves the symbolic power atomic: the
        // enclosing `(x + bracket(S)^2)^n` is unchanged.
        let expanded = symbolic.expanded(None, via_poly).unwrap();
        assert_eq!(expanded.expression, symbolic.expression);
        // Distribution still expands the denominator of the reciprocal, but
        // its inner square stays compact instead of becoming freshened copies.
        let expanded = reciprocal.expanded(None, via_poly).unwrap();
        assert!(
            expanded.expression.contains(square.expression.as_view()),
            "{}",
            expanded.expression
        );
        let mut slots = SlotMatcher::default();
        let mut fresh = 0;
        expanded.expression.as_view().visitor(&mut |node| {
            let Ok(written) = slots.parse::<LibraryRep, AbstractIndex>(node) else {
                return true;
            };
            fresh += usize::from(written.aind() != slot("i").aind());
            false
        });
        assert_eq!(fresh, 0, "{}", expanded.expression);
    }
}

#[test]
fn admitted_bracket_removal_records_the_exposed_contraction() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let source = &closed.expression + bracket(closed.expression.clone());
    // Raw admission and finishing a declared carrier both observe `i` scoped
    // in each summand, then drop the bracket and merge them into `2 P_i Q^i`.
    for doubled in [
        admit(source.clone()),
        Value::from_declared_parts(source, PartialStructure::from_logical_slots([]))
            .unwrap()
            .finish_parts()
            .unwrap(),
    ] {
        assert_eq!(doubled.expression, Atom::num(2) * &closed.expression);
        assert_eq!(
            doubled
                .explicit_index_occurrences()
                .unwrap()
                .count(slot("i")),
            2
        );
        let v_i = admit(leaf("V", &["i"]));
        for product in [
            doubled.multiply(&v_i).unwrap(),
            v_i.multiply(&doubled).unwrap(),
        ] {
            test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
            assert_readmitted(&product);
        }
    }
}

#[test]
fn positional_product_reopens_a_scope_before_finishing() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let open = lorentz.slot(PartialIndex::open(0));
    let positional = Value::from_produced_parts(
        FunctionBuilder::new(SPENSO_TAG.tensor_symbol("normalization_tests::O"))
            .add_arg(composition::port_atom(open))
            .finish()
            * pair("R", "T", "i"),
        PartialStructure::from_logical_slots([open]),
    )
    .unwrap();
    let (_, square, inverse) = closed_powers();
    for result in [
        positional
            .multiply(&square)
            .unwrap()
            .multiply(&inverse)
            .unwrap(),
        Value::multiply_many([&positional, &square, &inverse]).unwrap(),
        Value::multiply_many([&square, &positional, &inverse]).unwrap(),
        // The named prefix reopens `P_i Q^i` before it meets `R_i T^i`.
        Value::multiply_many([&square, &inverse, &positional]).unwrap(),
        positional.outer(&square).unwrap().outer(&inverse).unwrap(),
        inverse
            .multiply(&positional.multiply(&square).unwrap())
            .unwrap(),
    ] {
        assert!(result.structure.has_unresolved_ports());
        // The reopened `P_i Q^i` and the internal `R_i T^i` take distinct
        // dummies: one pair keeps `i` and the other is renamed apart.
        assert_eq!(test_support::written_uses(&result, slot("i")), 2);
        assert_eq!(
            result.index_bindings().unwrap().flat_private().len(),
            2,
            "{}",
            result.expression
        );
        let history = result.explicit_index_occurrences().unwrap();
        history.validate().unwrap();
        assert_eq!(history.count(slot("i")), 2);
        Value::from_declared_parts(result.expression.clone(), result.structure.clone())
            .unwrap_or_else(|error| panic!("{} is not admissible: {error}", result.expression));
    }
}

#[test]
fn reopened_bare_reservation_and_private_pair_collide_together() {
    test_support::test_initialize();
    let (closed, square, inverse) = reserved_closed_powers();
    // `R_i T_i` meets the bare `mink(4, i)` and the port `V_j` meets the
    // reopened pair `P_j Q^j` in the same reconciliation.
    let outside = admit(pair("R", "T", "m:i") * leaf("V", &["j"]));
    for result in [
        square
            .multiply(&outside)
            .unwrap()
            .multiply(&inverse)
            .unwrap(),
        Value::multiply_many([&square, &outside, &inverse]).unwrap(),
    ] {
        assert_eq!(result.structure.logical_slots(), ports(&["j"]));
        // The bare reservation and the port stay; both pairs moved apart.
        assert!(result.expression.contains(slot("m:i").to_atom().as_view()));
        assert!(
            !result
                .expression
                .contains(bracket(closed.expression.clone()).as_view()),
            "{}",
            result.expression
        );
        assert_eq!(test_support::written_uses(&result, slot("m:i")), 1);
        test_support::assert_port_kept_beside_renamed_pair(&result, slot("j"));
        let bindings = result.index_bindings().unwrap();
        assert_eq!(bindings.flat_private().len(), 2, "{}", result.expression);
        result
            .explicit_index_occurrences()
            .unwrap()
            .validate()
            .unwrap();
    }
}

#[test]
fn checked_zero_created_by_finishing_retires_its_history() {
    test_support::test_initialize();
    let claimed = admit(pair("P", "Q", "i"))
        .claim_private_indices(symbol!("normalization_tests::owner"))
        .unwrap();
    assert!(claimed.proofs.private_owners.is_some());
    let other = pair("A", "B", "j");
    // Finishing drops the bracket, so `T - bracket(T)` cancels only then.
    let zero = claimed
        .with_checked_expression(&claimed.expression * (&other - bracket(other.clone())))
        .unwrap();
    assert!(zero.is_zero(), "{}", zero.expression);
    assert_eq!(
        zero.explicit_index_occurrences().unwrap().entries().count(),
        0
    );
    assert!(zero.proofs.private_owners.is_none());
    let v_i = admit(leaf("V", &["i"]));
    assert_ranked_zero(&zero.multiply(&v_i).unwrap(), &["i"]);
}

/// The base key of the explicit `spec`.
fn key(spec: &str) -> Slot<LibraryRep, AbstractIndex> {
    let slot = slot(spec);
    slot.rep().base().slot(slot.aind())
}

#[test]
fn distribution_keeps_the_owners_of_separated_dummies() {
    test_support::test_initialize();
    let [a, b] = ["a", "b"].map(|name| symbol!(&format!("normalization_tests::{name}")));
    let sum = bracket(pair("A", "B", "i") + pair("C", "D", "i")).pow(Atom::num(2));
    let left = admit(sum).claim_private_indices(a).unwrap();
    let right = admit(pair("E", "F", "j")).claim_private_indices(b).unwrap();
    let product = left.multiply(&right).unwrap();
    let owners = product.proofs.private_owners.clone().unwrap();
    assert!(!owners.slots.is_empty());
    let expanded = product.expanded(None, false).unwrap();
    let owners = expanded.proofs.private_owners.clone().unwrap();
    let producers =
        [("A", a), ("B", a), ("C", a), ("D", a), ("E", b), ("F", b)].map(|(name, owner)| {
            (
                SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}")),
                owner,
            )
        });
    let mut separated = HashSet::new();
    let mut slots = SlotMatcher::default();
    expanded.expression.as_view().visitor(&mut |node| {
        let AtomView::Fun(leaf) = node else {
            return true;
        };
        let Some(&(_, owner)) = producers
            .iter()
            .find(|(symbol, _)| *symbol == leaf.get_symbol())
        else {
            return true;
        };
        for argument in leaf.iter() {
            let written = slots.parse::<LibraryRep, AbstractIndex>(argument).unwrap();
            let key = written.rep().base().slot(written.aind());
            assert_eq!(owners.owner_of(key), Some(owner), "{key} of {node}");
            if owner == a {
                separated.insert(key);
            }
        }
        false
    });
    // The cross term separates the pairs of its two summands.
    assert!(separated.len() >= 2, "{}", expanded.expression);
}

#[test]
fn scalar_power_keeps_the_owners_of_both_operands() {
    test_support::test_initialize();
    let [a, b] = ["a", "b"].map(|name| symbol!(&format!("normalization_tests::{name}")));
    let base = admit(pair("P", "Q", "i")).claim_private_indices(a).unwrap();
    let exponent = admit(pair("R", "T", "j")).claim_private_indices(b).unwrap();
    let power = base.pow(&exponent).unwrap();
    let owners = power.proofs.private_owners.clone().unwrap();
    assert_eq!(owners.owner_of(key("i")), Some(a));
    assert_eq!(owners.owner_of(key("j")), Some(b));
}

/// The admitted but unfinished `(S + bracket(S)) extra` of `S = P_i Q^i`,
/// with the ports `specs`. Finishing merges the sum into `2 S`, whose pair
/// is flat although observation scoped it in each summand.
fn unfinished_double(extra: Atom, specs: &[&str]) -> Value {
    let closed = pair("P", "Q", "i");
    Value::from_declared_parts(
        (&closed + bracket(closed.clone())) * extra,
        PartialStructure::from_logical_slots(specs.iter().map(|spec| port(spec))),
    )
    .unwrap()
}

#[test]
fn unfinished_operand_spelling_is_finished_before_collision_planning() {
    test_support::test_initialize();
    let scalar = unfinished_double(Atom::num(1), &[]);
    let v_i = admit(leaf("V", &["i"]));
    for result in [
        scalar.multiply(&v_i).unwrap(),
        v_i.multiply(&scalar).unwrap(),
        scalar.outer(&v_i).unwrap(),
        v_i.outer(&scalar).unwrap(),
        scalar.contract_ports(&v_i, &[]).unwrap(),
        Value::multiply_many([&scalar, &v_i]).unwrap(),
        Value::multiply_many([&v_i, &scalar]).unwrap(),
    ] {
        test_support::assert_port_kept_beside_renamed_pair(&result, slot("i"));
        assert_readmitted(&result);
    }
    // A selected contraction, dot notation and matrix composition finish
    // the operand alike.
    let vector = unfinished_double(leaf("W", &["a"]), &["a"]);
    let partner = admit(leaf("X", &["a"]) * leaf("V", &["i"]));
    let contracted = vector
        .contract_ports(
            &partner,
            &[PortPair {
                left: 0,
                right: position(&partner, "a"),
            }],
        )
        .unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&contracted, slot("i"));
    assert_readmitted(&contracted);
    let other = admit(leaf("X", &["a"]) * pair("R", "T", "i"));
    for result in [
        vector.dot(&other).unwrap(),
        vector.multiply(&other).unwrap(),
    ] {
        assert!(result.is_scalar());
        // One of the two pairs keeps `i` and the other is renamed apart.
        assert_eq!(test_support::written_uses(&result, slot("i")), 2);
        assert_readmitted(&result);
    }
    let matrix = unfinished_double(leaf("M", &["a", "b"]), &["a", "b"]);
    let right = admit(leaf("N", &["b", "c"]) * leaf("V", &["i"]));
    let composed = matrix
        .compose(
            &right,
            MatrixChannel {
                input: position(&matrix, "a"),
                output: position(&matrix, "b"),
            },
            MatrixChannel {
                input: position(&right, "b"),
                output: position(&right, "c"),
            },
        )
        .unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&composed, slot("i"));
    assert_readmitted(&composed);
}

/// The producer owners `a`, `b` and `c` of the power tests.
fn power_owners() -> [Symbol; 3] {
    ["a", "b", "c"].map(|name| symbol!(&format!("normalization_tests::{name}")))
}

/// Assert that `value` assigns the explicit `spec` to `owner` before and
/// after scaling by a non-unit number, and that a later claimed pair of the
/// same name takes a scope apart from it.
fn assert_power_owner_survives_composition(value: &Value, spec: &str, owner: Symbol) {
    let owner_of = |value: &Value| {
        value
            .proofs
            .private_owners
            .as_ref()
            .and_then(|owners| owners.owner_of(key(spec)))
    };
    assert_eq!(owner_of(value), Some(owner), "{}", value.expression);
    let scaled = value.multiply(&number(3)).unwrap();
    assert_eq!(owner_of(&scaled), Some(owner), "{}", scaled.expression);
    let [_, _, other] = power_owners();
    let colliding = admit(pair("X", "Y", spec))
        .claim_private_indices(other)
        .unwrap();
    let product = scaled.multiply(&colliding).unwrap();
    assert_readmitted(&product);
    // The two pairs of `spec` meet in one product, so each takes its own
    // producer scope instead of both keeping the bare spelling.
    let scoped = |owner: Symbol| {
        let written = slot(spec);
        written.rep().slot(written.aind().scoped(owner))
    };
    assert_eq!(
        test_support::written_uses(&product, slot(spec)),
        0,
        "{}",
        product.expression
    );
    for owner in [owner, other] {
        assert!(
            test_support::written_uses(&product, scoped(owner)) >= 2,
            "{}",
            product.expression
        );
    }
}

#[test]
fn scalar_power_owners_survive_later_composition() {
    test_support::test_initialize();
    let [a, b, _] = power_owners();
    let base = admit(pair("P", "Q", "i")).claim_private_indices(a).unwrap();
    let exponent = admit(pair("R", "T", "j")).claim_private_indices(b).unwrap();
    let power = base.pow(&exponent).unwrap();
    assert_power_owner_survives_composition(&power, "i", a);
    assert_power_owner_survives_composition(&power, "j", b);
    // A nested exponent keeps its owner as well.
    let nested = base.pow(&exponent.pow(&exponent).unwrap()).unwrap();
    assert_power_owner_survives_composition(&nested, "i", a);
    assert_power_owner_survives_composition(&nested, "j", b);
}

#[test]
fn scalar_power_separates_a_dummy_claimed_by_two_owners() {
    test_support::test_initialize();
    let [a, b, _] = power_owners();
    let base = admit(pair("P", "Q", "i")).claim_private_indices(a).unwrap();
    let exponent = admit(pair("R", "T", "i")).claim_private_indices(b).unwrap();
    let power = base.pow(&exponent).unwrap();
    assert_readmitted(&power);
    let owners = power.proofs.private_owners.clone().unwrap();
    // The base keeps `i` for `a`; the exponent's pair moved apart with `b`.
    assert_eq!(owners.owner_of(key("i")), Some(a));
    let bindings = power.index_bindings().unwrap();
    let renamed = bindings
        .private()
        .filter(|&binding| binding != key("i"))
        .collect::<Vec<_>>();
    assert_eq!(renamed.len(), 1, "{}", power.expression);
    assert_eq!(owners.owner_of(renamed[0]), Some(b));
    assert_power_owner_survives_composition(&power, "i", a);
}

/// `source` mapped through `x -> 0`.
fn mapped_to_zero(source: &Value) -> Value {
    let x = Atom::var(symbol!("normalization_tests::x"));
    source
        .map_produced_expression(&HashMap::new(), |node| {
            Ok::<_, TensorInferenceError>((node == x.as_view()).then_some(Atom::Zero))
        })
        .unwrap()
}

#[test]
fn mapped_cancellation_retires_dead_history_and_owners() {
    test_support::test_initialize();
    let x = Atom::var(symbol!("normalization_tests::x"));
    let v_i = admit(leaf("V", &["i"]));
    for specs in [&[][..], &["m:a"][..]] {
        let ports = specs
            .iter()
            .map(|spec| leaf("W", &[spec]))
            .product::<Atom>();
        let unclaimed = admit(&x * pair("P", "Q", "i") * ports);
        let claimed = unclaimed
            .claim_private_indices(symbol!("normalization_tests::owner"))
            .unwrap();
        assert!(claimed.proofs.private_owners.is_some());
        for source in [unclaimed, claimed] {
            let zero = mapped_to_zero(&source);
            assert_ranked_zero(&zero, specs);
            assert_eq!(
                zero.explicit_index_occurrences().unwrap().count(slot("i")),
                0
            );
            assert!(zero.proofs.private_owners.is_none());
            let mut ranked = specs.to_vec();
            ranked.push("i");
            assert_ranked_zero(&zero.multiply(&v_i).unwrap(), &ranked);
        }
    }
}

/// The admitted rank-one positional Lorentz vector `name(·)`.
fn positional_vector(name: &str) -> Value {
    let open = Minkowski {}.new_rep(4).to_lib().slot(PartialIndex::open(0));
    Value::from_produced_parts(
        FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}")))
            .add_arg(composition::port_atom(open))
            .finish(),
        PartialStructure::from_logical_slots([open]),
    )
    .unwrap()
}

#[test]
fn named_run_after_a_positional_contraction_freshens_a_reopened_pair() {
    test_support::test_initialize();
    let (_, square, inverse) = closed_powers();
    let [o, w, x, y] = ["O", "W", "X", "Y"].map(positional_vector);
    let v_i = admit(leaf("V", &["i"]));
    let u_a = admit(leaf("U", &["a"]));
    // The first named run reopens `P_i Q^i`; the positional pair contracts
    // the running product back to a named scalar before `V_i` meets it.
    for (factors, specs) in [
        (vec![&square, &inverse, &o, &w, &v_i], &["i"][..]),
        // A second positional run after the colliding named run.
        (vec![&square, &inverse, &o, &w, &v_i, &x, &y], &["i"]),
        // A trailing named factor beside the colliding one.
        (vec![&square, &inverse, &o, &w, &v_i, &u_a], &["a", "i"]),
        // A positional prefix reopens the scope through binary products.
        (vec![&o, &square, &inverse, &w, &v_i], &["i"]),
        // A later named run reopens another copy before meeting `V_i`.
        (
            vec![&square, &inverse, &o, &w, &square, &inverse, &v_i],
            &["i"],
        ),
    ] {
        let result = Value::multiply_many(factors).unwrap();
        assert!(!result.structure.has_unresolved_ports());
        assert_eq!(result.structure.logical_slots(), ports(specs));
        test_support::assert_port_kept_beside_renamed_pair(&result, slot("i"));
        result
            .explicit_index_occurrences()
            .unwrap()
            .validate()
            .unwrap();
        Value::from_declared_parts(result.expression.clone(), result.structure.clone())
            .unwrap_or_else(|error| panic!("{} is not admissible: {error}", result.expression));
    }
}

#[test]
fn reopened_operand_of_a_typed_sum_is_finished_before_collision_planning() {
    test_support::test_initialize();
    let (closed, square, inverse) = closed_powers();
    let reopened = square.multiply(&inverse).unwrap();
    assert_eq!(reopened.expression, bracket(pair("P", "Q", "i")));
    // `S + bracket(S)` is unfinished: normalizing it merges both into `2 S`.
    let doubled = closed.try_add(&reopened).unwrap();
    let v_i = admit(leaf("V", &["i"]));
    for operand in [&reopened, &doubled] {
        for result in [
            operand.outer(&v_i).unwrap(),
            v_i.outer(operand).unwrap(),
            operand.multiply(&v_i).unwrap(),
            v_i.multiply(operand).unwrap(),
            operand.contract_ports(&v_i, &[]).unwrap(),
            Value::multiply_many([operand, &v_i]).unwrap(),
            Value::multiply_many([&v_i, operand]).unwrap(),
        ] {
            test_support::assert_port_kept_beside_renamed_pair(&result, slot("i"));
            assert_readmitted(&result);
        }
    }
}

/// Assert that `value` writes the private pair `i` of the producer `owner`
/// under its producer scope `uses` times.
fn assert_scoped_uses(value: &Value, owner: Symbol, uses: usize) {
    let written = slot("i");
    let scoped = written.rep().slot(written.aind().scoped(owner));
    assert_eq!(
        test_support::written_uses(value, scoped),
        uses,
        "{owner} in {}",
        value.expression
    );
}

#[test]
fn sums_keep_the_producer_of_every_surviving_summand() {
    test_support::test_initialize();
    let [a, b, c] = power_owners();
    let claimed = |left: &str, right: &str, owner| {
        admit(pair(left, right, "i"))
            .claim_private_indices(owner)
            .unwrap()
    };
    let (a_i, b_i, c_i) = (
        claimed("P", "Q", a),
        claimed("R", "T", b),
        claimed("X", "Y", c),
    );
    // Identical summands of distinct producers still combine and cancel.
    let a_as_b = claimed("P", "Q", b);
    assert!(a_i.try_sub(&a_as_b).unwrap().is_zero());
    assert_eq!(
        a_i.try_add(&a_as_b).unwrap().expression,
        Atom::num(2) * pair("P", "Q", "i")
    );
    let x = admit(Atom::var(symbol!("normalization_tests::x")));
    let shifted = a_i.try_add(&x).unwrap();
    assert_eq!(shifted.try_sub(&a_as_b).unwrap().expression, x.expression);
    let sum = a_i.try_add(&b_i).unwrap();
    // Each surviving summand meets `C` under its own producer scope.
    for (survivor, cancelled, kept, dropped) in [
        (sum.try_sub(&a_i).unwrap(), &a_i, b, a),
        (sum.try_sub(&b_i).unwrap(), &b_i, a, b),
    ] {
        assert_eq!(summands(&survivor), 1, "{}", survivor.expression);
        assert!(
            survivor
                .try_sub(&sum.try_sub(cancelled).unwrap())
                .unwrap()
                .is_zero()
        );
        for product in [
            survivor.multiply(&c_i).unwrap(),
            Value::multiply_many([&survivor, &c_i]).unwrap(),
        ] {
            assert_readmitted(&product);
            assert_scoped_uses(&product, kept, 2);
            assert_scoped_uses(&product, dropped, 0);
        }
    }
    // Both survivors meet `C` apart, each under its own producer.
    let product = sum.multiply(&c_i).unwrap();
    assert_readmitted(&product);
    assert_scoped_uses(&product, a, 2);
    assert_scoped_uses(&product, b, 2);
    // A single producer-scoped spelling, as of an eagerly scoped aggregate,
    // stays a distinct name beside the raw claimed pair.
    let eager = admit(pair("P", "Q", "i")).wrap_indices(a, true).unwrap();
    assert_eq!(summands(&a_i.try_sub(&eager).unwrap()), 2);
    // A third producer's identical summand still cancels its copy.
    let cancelled = sum.try_sub(&claimed("P", "Q", c)).unwrap();
    assert_eq!(summands(&cancelled), 1, "{}", cancelled.expression);
    assert_scoped_uses(&cancelled.multiply(&c_i).unwrap(), b, 2);
}

/// Assert that `value` certifies a normalized product spelling only when
/// normalizing it changes nothing, and that finishing it normalizes it.
fn assert_honest_normalization_certificate(value: &Value) {
    let normalized = Value::normalize_products(value.expression.as_view()).into_owned();
    if value.proofs.normalized_product.get() == Some(&true) {
        assert_eq!(normalized, value.expression, "falsely certified");
    }
    assert_eq!(value.clone().finish_parts().unwrap().expression, normalized);
}

#[test]
fn ranked_power_reconciles_a_reopened_bracket() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let root = closed.pow(&admit(Atom::num(1) / Atom::num(2))).unwrap();
    let v_a = admit(leaf("V", &["a"]));
    let w_i = admit(leaf("W", &["i"]));
    for ranked in [v_a.multiply(&root).unwrap(), root.multiply(&v_a).unwrap()] {
        // Squaring distributes over the factors and reopens `bracket(S)`.
        let square = ranked.pow(&number(2)).unwrap();
        assert_honest_normalization_certificate(&square);
        // The reopened pair is recorded where a later port can see it.
        assert_eq!(
            square
                .explicit_index_occurrences()
                .unwrap()
                .count(slot("i")),
            2,
            "{}",
            square.expression
        );
        for product in [
            square.multiply(&w_i).unwrap(),
            w_i.multiply(&square).unwrap(),
            Value::multiply_many([&square, &w_i]).unwrap(),
            square.outer(&w_i).unwrap(),
        ] {
            test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
            assert_readmitted(&product);
        }
    }
}

/// The rank-one Lorentz leaf `name(spec)`, consumed whole by `spenso::dot`.
fn rank_one(name: &str, spec: Option<&str>) -> Atom {
    let head = SPENSO_TAG.rank_one_tensor_symbol(&format!("normalization_tests::rank_one_{name}"));
    let port = spec.map_or_else(
        || Minkowski {}.new_rep(4).to_lib().to_symbolic([]),
        |spec| slot(spec).to_atom(),
    );
    function!(head, port)
}

/// `dot(left, right)` of two rank-one leaves.
fn dot(left: Atom, right: Atom) -> Atom {
    function!(SPENSO_TAG.dot, left, right)
}

/// The producer owners `a`..`d` of the summand-owner tests.
fn summand_owners() -> [Symbol; 4] {
    ["a", "b", "c", "d"].map(|name| symbol!(&format!("normalization_tests::{name}")))
}

/// `atom` admitted and claimed by `owner`.
fn claimed_by(atom: Atom, owner: Symbol) -> Value {
    admit(atom).claim_private_indices(owner).unwrap()
}

/// Assert that `value` writes `spec` under the producer scope of `owner`
/// `uses` times.
fn assert_scoped_spec_uses(value: &Value, spec: &str, owner: Symbol, uses: usize) {
    let written = slot(spec);
    let scoped = written.rep().slot(written.aind().scoped(owner));
    assert_eq!(
        test_support::written_uses(value, scoped),
        uses,
        "{spec} under {owner} in {}",
        value.expression
    );
}

#[test]
fn summand_scoping_keeps_ports_beside_shadowed_dot_bindings() {
    test_support::test_initialize();
    let [a, b, ..] = summand_owners();
    // Each summand exports the port `i` beside a private `i` consumed by `dot`.
    let left = claimed_by(
        leaf("S", &["m:i"]) * dot(rank_one("Q", Some("m:i")), rank_one("P", None)),
        a,
    );
    let right = claimed_by(
        leaf("T", &["m:i"]) * dot(rank_one("R", Some("m:i")), rank_one("U", None)),
        b,
    );
    let sum = left.try_add(&right).unwrap();
    assert_eq!(sum.structure.logical_slots(), ports(&["m:i"]));
    assert_eq!(test_support::written_uses(&sum, slot("m:i")), 2);
    assert_scoped_spec_uses(&sum, "m:i", a, 1);
    assert_scoped_spec_uses(&sum, "m:i", b, 1);
    assert_readmitted(&sum);
    let v_i = admit(leaf("V", &["m:i"]));
    let product = sum.multiply(&v_i).unwrap();
    assert!(product.is_scalar(), "{}", product.expression);
    assert_readmitted(&product);
}

#[test]
fn summand_scoping_keeps_opaque_function_arguments() {
    test_support::test_initialize();
    let [a, b, ..] = summand_owners();
    // An ordinary function keeps an index-shaped argument as opaque data.
    let x = Atom::var(symbol!("normalization_tests::x"));
    let opaque = function!(symbol!("normalization_tests::f"), x + slot("m:i").to_atom());
    let left = claimed_by(&opaque * pair("P", "Q", "m:i"), a);
    let right = claimed_by(pair("R", "T", "m:i"), b);
    let sum = left.try_add(&right).unwrap();
    assert!(
        sum.expression.contains(opaque.as_view()),
        "{}",
        sum.expression
    );
    assert_scoped_spec_uses(&sum, "m:i", a, 2);
    assert_scoped_spec_uses(&sum, "m:i", b, 2);
}

#[test]
fn summand_scoping_scopes_explicit_dot_contractions() {
    test_support::test_initialize();
    let [a, b, c, _] = summand_owners();
    let left = claimed_by(
        dot(rank_one("P", Some("m:i")), rank_one("Q", Some("m:i"))),
        a,
    );
    let right = claimed_by(
        dot(rank_one("R", Some("m:i")), rank_one("T", Some("m:i"))),
        b,
    );
    let sum = left.try_add(&right).unwrap();
    assert_scoped_spec_uses(&sum, "m:i", a, 2);
    assert_scoped_spec_uses(&sum, "m:i", b, 2);
    assert_eq!(test_support::written_uses(&sum, slot("m:i")), 0);
    let v_i = admit(leaf("V", &["m:i"]));
    let product = sum.multiply(&v_i).unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&product, slot("m:i"));
    assert_scoped_spec_uses(&product, "m:i", a, 2);
    assert_scoped_spec_uses(&product, "m:i", b, 2);
    assert_readmitted(&product);
    // A third producer's pair meets both scoped summands apart.
    let other = claimed_by(pair("X", "Y", "m:i"), c);
    let product = sum.multiply(&other).unwrap();
    assert_scoped_spec_uses(&product, "m:i", a, 2);
    assert_scoped_spec_uses(&product, "m:i", b, 2);
    assert_readmitted(&product);
}

#[test]
fn multi_owner_summands_cancel_after_scoping() {
    test_support::test_initialize();
    let [a, b, c, d] = summand_owners();
    let first = claimed_by(pair("P", "Q", "i"), a)
        .multiply(&claimed_by(pair("R", "T", "j"), b))
        .unwrap();
    let second = claimed_by(pair("X", "Y", "i"), c)
        .multiply(&claimed_by(pair("U", "W", "j"), d))
        .unwrap();
    let sum = first.try_add(&second).unwrap();
    assert_eq!(summands(&sum), 2, "{}", sum.expression);
    for owner in [a, c] {
        assert_scoped_spec_uses(&sum, "i", owner, 2);
    }
    for owner in [b, d] {
        assert_scoped_spec_uses(&sum, "j", owner, 2);
    }
    for (cancelled, kept, dropped) in [(&first, [c, d], [a, b]), (&second, [a, b], [c, d])] {
        let survivor = sum.try_sub(cancelled).unwrap();
        assert_eq!(summands(&survivor), 1, "{}", survivor.expression);
        assert_scoped_spec_uses(&survivor, "i", kept[0], 2);
        assert_scoped_spec_uses(&survivor, "j", kept[1], 2);
        assert_scoped_spec_uses(&survivor, "i", dropped[0], 0);
        assert_scoped_spec_uses(&survivor, "j", dropped[1], 0);
        assert!(
            survivor
                .try_sub(&sum.try_sub(cancelled).unwrap())
                .unwrap()
                .is_zero()
        );
    }
}

#[test]
fn deferred_scoping_keeps_bare_literals_of_a_scoped_key() {
    test_support::test_initialize();
    let [a, ..] = summand_owners();
    let x = Atom::var(symbol!("normalization_tests::x"));
    let bare = slot("m:i").to_atom();
    let v_i = admit(leaf("V", &["m:i"]));
    let single_use = dot(rank_one("Q", Some("m:i")), rank_one("P", None));
    // A bare factor beside a single-use binding, which admission keeps within
    // two uses of `i`, and a bare exponent beside a closed pair.
    for (literal, binding, scoped_uses) in [
        (bare.clone(), single_use.clone(), 1),
        (x.pow(&bare), single_use, 1),
        (x.pow(&bare), pair("P", "Q", "m:i"), 2),
    ] {
        let source = claimed_by(&literal * binding, a);
        for product in [
            source.multiply(&v_i).unwrap(),
            v_i.multiply(&source).unwrap(),
            Value::multiply_many([&source, &v_i]).unwrap(),
        ] {
            // Only the pair moves into the producer scope; the literal binds
            // nothing and keeps its spelling beside the port.
            assert!(
                product.expression.contains(literal.as_view()),
                "{}",
                product.expression
            );
            assert_scoped_spec_uses(&product, "m:i", a, scoped_uses);
            assert_eq!(
                test_support::written_uses(&product, slot("m:i")),
                2,
                "{}",
                product.expression
            );
            assert_eq!(product.structure.logical_slots(), ports(&["m:i"]));
            // The history accounts for the kept literal as admission does.
            assert_readmitted(&product);
            assert_eq!(
                product
                    .explicit_index_occurrences()
                    .unwrap()
                    .count(slot("m:i")),
                admit(product.expression.clone())
                    .explicit_index_occurrences()
                    .unwrap()
                    .count(slot("m:i")),
                "{}",
                product.expression
            );
        }
    }
}

#[test]
fn summand_scoping_keeps_the_admitted_interface_of_a_typed_square() {
    test_support::test_initialize();
    let [a, b, ..] = summand_owners();
    // The typed square `F_k F_k` of a non-self-dual port normalizes to the
    // rank-two `F_k^2`, which only its producer, not raw admission, accepts.
    let f_k = admit(leaf("F", &["k"]));
    let square = f_k.multiply(&f_k).unwrap();
    assert!(
        matches!(square.expression.as_view(), AtomView::Pow(_)),
        "{}",
        square.expression
    );
    assert!(Value::infer(square.expression.clone()).is_err());
    let square_ports = square.structure.logical_slots();
    let left = square
        .multiply(&claimed_by(pair("P", "Q", "i"), a))
        .unwrap();
    let right = square
        .multiply(&claimed_by(pair("R", "T", "i"), b))
        .unwrap();
    let sum = left.try_add(&right).unwrap();
    assert_eq!(summands(&sum), 2, "{}", sum.expression);
    assert_eq!(sum.structure.logical_slots(), square_ports);
    assert_scoped_spec_uses(&sum, "i", a, 2);
    assert_scoped_spec_uses(&sum, "i", b, 2);
    // The surviving summand keeps its producer and the square's interface.
    let survivor = sum.try_sub(&left).unwrap();
    assert_eq!(summands(&survivor), 1, "{}", survivor.expression);
    assert_eq!(survivor.structure.logical_slots(), square_ports);
    assert_scoped_spec_uses(&survivor, "i", b, 2);
    assert_scoped_spec_uses(&survivor, "i", a, 0);
    let product = survivor.multiply(&admit(leaf("W", &["i"]))).unwrap();
    assert_scoped_spec_uses(&product, "i", b, 2);
    assert_scoped_spec_uses(&product, "i", a, 0);
    test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
    assert_eq!(product.structure.logical_slots().len(), 3);
    // A sum operand scopes each of its summands and is rebuilt around them.
    let left_pair = square
        .multiply(&claimed_by(pair("U", "V", "i"), a))
        .unwrap();
    let left_sum = left.try_add(&left_pair).unwrap();
    assert_eq!(summands(&left_sum), 2, "{}", left_sum.expression);
    let sum = left_sum.try_add(&right).unwrap();
    assert_eq!(summands(&sum), 3, "{}", sum.expression);
    assert_eq!(sum.structure.logical_slots(), square_ports);
    assert_scoped_spec_uses(&sum, "i", a, 4);
    assert_scoped_spec_uses(&sum, "i", b, 2);
    let survivor = sum
        .try_sub(&left)
        .and_then(|survivor| survivor.try_sub(&left_pair))
        .unwrap();
    assert_eq!(summands(&survivor), 1, "{}", survivor.expression);
    assert_eq!(survivor.structure.logical_slots(), square_ports);
    assert_scoped_spec_uses(&survivor, "i", b, 2);
    assert_scoped_spec_uses(&survivor, "i", a, 0);
}

#[test]
fn summand_scoping_aligns_pairs_beside_bare_literals() {
    test_support::test_initialize();
    let [a, b, ..] = summand_owners();
    let bare = slot("m:i").to_atom();
    let [x_i, y_i] = ["x", "y"]
        .map(|name| Atom::var(symbol!(&format!("normalization_tests::{name}"))).pow(&bare));
    let left = claimed_by(&x_i * pair("P", "Q", "m:i"), a);
    let right = claimed_by(&y_i * pair("R", "T", "m:i"), b);
    let sum = left.try_add(&right).unwrap();
    assert_eq!(summands(&sum), 2, "{}", sum.expression);
    assert_scoped_spec_uses(&sum, "m:i", a, 2);
    assert_scoped_spec_uses(&sum, "m:i", b, 2);
    let survivor = sum.try_sub(&left).unwrap();
    assert_eq!(summands(&survivor), 1, "{}", survivor.expression);
    let product = survivor.multiply(&admit(leaf("V", &["m:i"]))).unwrap();
    // Both literals stay opaque, and the surviving pair keeps its producer.
    for (value, kept_x) in [(&sum, true), (&survivor, false), (&product, false)] {
        assert_eq!(
            value.expression.contains(x_i.as_view()),
            kept_x,
            "{}",
            value.expression
        );
        assert!(
            value.expression.contains(y_i.as_view()),
            "{}",
            value.expression
        );
    }
    assert_scoped_spec_uses(&product, "m:i", b, 2);
    assert_scoped_spec_uses(&product, "m:i", a, 0);
    assert_readmitted(&product);
}

#[test]
fn summand_alignment_skips_candidates_which_collide_with_a_summand() {
    test_support::test_initialize();
    let [a, b, c, _] = summand_owners();
    let written = slot("m:i");
    let scoped = written
        .rep()
        .slot::<AbstractIndex, _>(written.aind().scoped(a))
        .to_atom();
    let scoped_leaf = |name: &str| {
        function!(
            SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}")),
            &scoped
        )
    };
    // `L_c` binds both the raw `i` and the already scoped `i@a`.
    let lone = claimed_by(
        pair("P", "Q", "m:i") * scoped_leaf("U") * scoped_leaf("V"),
        c,
    );
    let scoped_sum = claimed_by(pair("R", "T", "m:i"), a)
        .try_add(&claimed_by(pair("X", "Y", "m:i"), b))
        .unwrap();
    assert_scoped_spec_uses(&scoped_sum, "m:i", a, 2);
    assert_scoped_spec_uses(&scoped_sum, "m:i", b, 2);
    for sum in [
        lone.try_add(&scoped_sum).unwrap(),
        scoped_sum.try_add(&lone).unwrap(),
    ] {
        assert_eq!(summands(&sum), 3, "{}", sum.expression);
        assert_scoped_spec_uses(&sum, "m:i", a, 4);
        assert_scoped_spec_uses(&sum, "m:i", b, 2);
        assert_readmitted(&sum);
    }
}

#[test]
fn summand_alignment_keeps_valid_target_beside_occupied_scope() {
    test_support::test_initialize();
    let [a, b, c, _] = summand_owners();
    let written = slot("m:i");
    let scoped = written
        .rep()
        .slot::<AbstractIndex, _>(written.aind().scoped(a))
        .to_atom();
    let scoped_leaf = |name: &str| {
        function!(
            SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}")),
            &scoped
        )
    };
    let lone = claimed_by(
        pair("P", "Q", "m:i") * scoped_leaf("U") * scoped_leaf("V"),
        c,
    );
    let other = claimed_by(pair("R", "T", "m:i"), b);
    let sum = lone.try_add(&other).unwrap();
    assert_scoped_spec_uses(&sum, "m:i", c, 2);
    assert_scoped_spec_uses(&sum, "m:i", a, 2);
    assert_scoped_spec_uses(&sum, "m:i", b, 2);

    // Subtracting `lone` must align `i -> i@c` even though `lone` already
    // writes `i@a`, so `lone` cancels and only `other` survives under `b`.
    let remaining = sum.try_sub(&lone).unwrap();
    assert_eq!(summands(&remaining), 1, "{}", remaining.expression);
    assert_scoped_spec_uses(&remaining, "m:i", b, 2);
    assert_scoped_spec_uses(&remaining, "m:i", c, 0);
    assert_scoped_spec_uses(&remaining, "m:i", a, 0);
    assert_readmitted(&remaining);
}

#[test]
fn summand_conflict_freshens_instead_of_capturing_existing_owner_scope() {
    test_support::test_initialize();
    let [a, b, _, _] = summand_owners();
    let written = slot("m:i");
    let scoped_a = written
        .rep()
        .slot::<AbstractIndex, _>(written.aind().scoped(a))
        .to_atom();
    let scoped_b = written
        .rep()
        .slot::<AbstractIndex, _>(written.aind().scoped(b))
        .to_atom();
    let scoped_leaf = |name: &str, index: &Atom| {
        function!(
            SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}")),
            index
        )
    };
    // `lone_a` claims raw `i` under `a` while already binding `i@a`.
    let lone_a = claimed_by(
        pair("P", "Q", "m:i") * scoped_leaf("U", &scoped_a) * scoped_leaf("V", &scoped_a),
        a,
    );
    let other_b = claimed_by(pair("R", "T", "m:i"), b);
    let v_i = admit(leaf("V", &["m:i"]));

    for sum in [
        lone_a.try_add(&other_b).unwrap(),
        other_b.try_add(&lone_a).unwrap(),
    ] {
        assert_eq!(summands(&sum), 2, "{}", sum.expression);
        assert_scoped_spec_uses(&sum, "m:i", a, 2);
        assert_scoped_spec_uses(&sum, "m:i", b, 2);
        assert_readmitted(&sum);
        let product = sum.multiply(&v_i).unwrap();
        assert_eq!(product.structure, v_i.structure);
        assert_readmitted(&product);
    }

    // Both operands already bind their own owner scope: neither may capture it,
    // and neither may drop ownership into the other's scope.
    let lone_b = claimed_by(
        pair("R", "T", "m:i") * scoped_leaf("X", &scoped_b) * scoped_leaf("Y", &scoped_b),
        b,
    );
    let both = lone_a.try_add(&lone_b).unwrap();
    assert_eq!(summands(&both), 2, "{}", both.expression);
    assert_scoped_spec_uses(&both, "m:i", a, 2);
    assert_scoped_spec_uses(&both, "m:i", b, 2);
    assert_readmitted(&both);
    let product = both.multiply(&v_i).unwrap();
    assert_eq!(product.structure, v_i.structure);
    assert_readmitted(&product);

    // Direct product of `lone_a` with `V_i` also freshens without capturing `i@a`.
    let direct = lone_a.multiply(&v_i).unwrap();
    assert_eq!(direct.structure, v_i.structure);
    assert_scoped_spec_uses(&direct, "m:i", a, 2);
    assert_readmitted(&direct);
}

/// Admits an expression with a given interface.
type Constructor = fn(Atom, PartialStructure) -> Result<Value, TensorInferenceError>;

#[test]
fn repeated_products_walk_an_uncertified_spelling_once() {
    test_support::test_initialize();
    let open = Minkowski {}.new_rep(4).to_lib().slot(PartialIndex::open(0));
    let sum = ["O", "U"]
        .map(|name| {
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("normalization_tests::{name}")))
                .add_arg(composition::port_atom(open))
                .finish()
        })
        .iter()
        .fold(Atom::Zero, |sum, term| sum + term);
    let interface = PartialStructure::from_logical_slots([open]);
    // A colour partner shares no representation with the open Lorentz port.
    let partner = admit(leaf("W", &["i"]));
    let constructors: [Constructor; 2] = [Value::from_produced_parts, Value::from_declared_parts];
    for construct in constructors {
        SPELLING_WALKS.with(|walks| walks.set(0));
        let operand = construct(sum.clone(), interface.clone()).unwrap();
        // Unresolved ports never certify a normalized product.
        assert_ne!(operand.proofs.normalized_product.get(), Some(&true));
        for _ in 0..3 {
            assert_eq!(operand.multiply(&partner).unwrap().rank(), 2);
            assert_eq!(partner.multiply(&operand).unwrap().rank(), 2);
        }
        assert!(SPELLING_WALKS.with(Cell::get) <= 1);
        assert_eq!(operand.work.finished_spelling.get(), Some(&true));
    }
}

#[test]
fn repeated_owned_additions_do_not_rescan_the_growing_sum() {
    use crate::tensor::composition::WRITTEN_SLOT_VISITS;

    test_support::test_initialize();
    let a = symbol!("normalization_tests::linear_sum_a");
    let b = symbol!("normalization_tests::linear_sum_b");
    let build_terms = |count: usize| -> Vec<Value> {
        (0..count)
            .map(|idx| {
                let left = format!("LS{idx}");
                let right = format!("RS{idx}");
                claimed_by(pair(&left, &right, "m:i"), a)
            })
            .collect()
    };
    let fold_and_count = |terms: &[Value]| -> (Value, usize) {
        WRITTEN_SLOT_VISITS.with(|count| count.set(0));
        let mut iter = terms.iter();
        let first = iter.next().unwrap().clone();
        let sum = iter.try_fold(first, |acc, term| acc.try_add(term)).unwrap();
        (sum, WRITTEN_SLOT_VISITS.with(Cell::get))
    };

    let small_terms = build_terms(10);
    let large_terms = build_terms(40);
    let (_, small_visits) = fold_and_count(&small_terms);
    let (large_sum, large_visits) = fold_and_count(&large_terms);
    // Linear growth (4x terms => <= ~4x visits); rescanning the growing sum
    // would scale quadratically (~16x visits).
    assert!(
        large_visits <= small_visits * 5,
        "expected linear written-slot visits across repeated owned sums: 10 terms={small_visits}, 40 terms={large_visits}"
    );
    assert_eq!(summands(&large_sum), 40);

    // Adding a conflicting producer still scopes both operands apart cleanly,
    // and subtracting an aligned summand still cancels.
    let other_b = claimed_by(pair("OtherL", "OtherR", "m:i"), b);
    let mixed = large_sum.try_add(&other_b).unwrap();
    assert_eq!(summands(&mixed), 41);
    assert_scoped_spec_uses(&mixed, "m:i", a, 80);
    assert_scoped_spec_uses(&mixed, "m:i", b, 2);
    let cancelled = mixed.try_sub(&other_b).unwrap();
    assert_eq!(summands(&cancelled), 40);
    assert_readmitted(&cancelled);
}
