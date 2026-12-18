//! Live index bindings: public ports versus flat and scoped private bindings,
//! and exact slot-keyed freshening of private bindings.

use super::{
    IndexBindings, MatrixChannel, PortPair, ProductPlan, ScopeRenaming, TensorCompositionError,
    compare_slot_key,
};
use crate::representations::ColorFundamental;
use crate::tensor::SymbolicTensor;
use crate::tensor::composition;
use crate::tensor::inference::TensorInferenceError;
use crate::test_support;
use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::ParseState;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::IndexedStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, Minkowski, RepName, Representation};
use spenso::structure::slot::{IsAbstractSlot, Slot};
use std::borrow::Cow;
use std::collections::HashMap;
use std::slice;
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore, FunctionBuilder};
use symbolica::{function, symbol};

type Value = SymbolicTensor<PartialStructure>;
type SlotKey = Slot<LibraryRep, AbstractIndex>;

/// Port grammar: `i`..`l` are colour triplets (`~` marks the dual), `n:` a
/// colour of symbolic dimension `N`, and `m:` or any other name a Lorentz index.
fn representation(spec: &str) -> (Representation<LibraryRep>, &str) {
    let colour: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).to_lib();
    if let Some(name) = spec.strip_prefix("m:") {
        (Minkowski {}.new_rep(4).to_lib(), name)
    } else if let Some(name) = spec.strip_prefix("n:") {
        let dim = Dimension::Symbolic(symbol!("binding_tests::N").into());
        (
            Representation {
                rep: colour.rep,
                dim,
            },
            name,
        )
    } else if let Some(name) = spec.strip_prefix('~') {
        (colour.dual(), name)
    } else if spec.starts_with(['i', 'j', 'k', 'l']) {
        (colour, spec)
    } else {
        (Minkowski {}.new_rep(4).to_lib(), spec)
    }
}

fn index(name: &str) -> AbstractIndex {
    AbstractIndex::Symbol(symbol!(name).into())
}

fn slot(spec: &str) -> SlotKey {
    let (rep, name) = representation(spec);
    rep.slot(index(name))
}

/// The base-oriented binding key of a port.
fn key(spec: &str) -> SlotKey {
    let slot = slot(spec);
    slot.rep().base().slot(slot.aind())
}

/// `spec` with its index replaced by `fresh`, in the same orientation.
fn renamed(spec: &str, fresh: AbstractIndex) -> Atom {
    slot(spec).rep().slot::<AbstractIndex, _>(fresh).to_atom()
}

fn head(name: &str) -> FunctionBuilder {
    FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("binding_tests::{name}")))
}

fn leaf_of(name: &str, ports: impl IntoIterator<Item = Atom>) -> Atom {
    ports
        .into_iter()
        .fold(head(name), |builder, port| builder.add_arg(port))
        .finish()
}

fn leaf(name: &str, ports: &[&str]) -> Atom {
    leaf_of(name, ports.iter().map(|spec| slot(spec).to_atom()))
}

fn admit(atom: Atom) -> Value {
    Value::infer(atom).unwrap()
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

/// The key of `spec` with its index replaced by a fresh dummy.
fn fresh_key(spec: &str, fresh: AbstractIndex) -> SlotKey {
    key(spec).rep().slot(fresh)
}

fn sorted(mut keys: Vec<SlotKey>) -> Vec<SlotKey> {
    keys.sort_unstable_by(compare_slot_key);
    keys
}

fn keys(specs: &[&str]) -> Vec<SlotKey> {
    sorted(specs.iter().map(|spec| key(spec)).collect())
}

fn assert_keys(value: &Value, ports: Vec<SlotKey>, flat: Vec<SlotKey>, scoped: Vec<SlotKey>) {
    let bindings = value.index_bindings().unwrap();
    assert_eq!(bindings.ports(), ports, "ports of {}", value.expression);
    assert_eq!(
        bindings.flat_private(),
        flat,
        "flat of {}",
        value.expression
    );
    assert_eq!(
        bindings.scoped_private(),
        scoped,
        "scoped of {}",
        value.expression
    );
}

fn assert_bindings(value: &Value, ports: &[&str], flat: &[&str], scoped: &[&str]) {
    assert_keys(value, keys(ports), keys(flat), keys(scoped));
}

/// Bindings classified from scratch, bypassing any cached or seeded value.
fn recomputed(value: &Value) -> Arc<IndexBindings> {
    let mut uncached = value.clone();
    uncached.work = Default::default();
    uncached.index_bindings().unwrap()
}

fn freshen_all(value: &Value) -> (Cow<'_, Value>, ParseState<AbstractIndex>) {
    let fresh = Value::reserved_dummies([value]);
    (
        value.freshened_private_bindings(|_| true, &fresh).unwrap(),
        fresh,
    )
}

/// The dummy which replaced private `old` of `before` in `after`.
fn fresh_index(before: &Value, after: &Value, old: &str) -> AbstractIndex {
    let old = key(old);
    let previous = before.index_bindings().unwrap();
    let bindings = after.index_bindings().unwrap();
    assert!(
        !bindings.private().any(|key| key == old),
        "{old} was not renamed"
    );
    let mut candidates = bindings
        .private()
        .filter(|key| key.rep() == old.rep() && !previous.private().any(|other| other == *key));
    let fresh = candidates
        .next()
        .expect("a fresh dummy replaces the binding");
    assert!(candidates.next().is_none());
    fresh.aind()
}

fn assert_same_meaning(left: &Value, right: &Value) {
    assert_eq!(left.structure, right.structure);
    assert!(
        left.canonize()
            .unwrap()
            .same_value(&right.canonize().unwrap()),
        "{} differs from {}",
        left.expression,
        right.expression
    );
    assert!(left.try_sub(right).unwrap().canonize().unwrap().is_zero());
}

#[test]
fn flat_pairs_differ_from_repeated_free_ports() {
    test_support::test_initialize();
    let contracted = admit(pair("P", "Q", "i") * leaf("V", &["a"]));
    assert_bindings(&contracted, &["a"], &["i"], &[]);
    assert!(contracted.index_bindings().unwrap().exposes(slot("~i")));
    // Two same-variance colour ports of one name stay public.
    for repeated in [
        admit(leaf("V", &["i"]) * leaf("W", &["i"])),
        admit(leaf("T", &["i", "i"])),
        admit(leaf("V", &["i"]))
            .try_mul(&admit(leaf("W", &["i"])))
            .unwrap(),
    ] {
        assert_eq!(repeated.structure.logical_slots().len(), 2);
        assert_bindings(&repeated, &["i"], &[], &[]);
        let (freshened, _) = freshen_all(&repeated);
        assert!(matches!(freshened, Cow::Borrowed(_)));
    }
    // A self-dual Lorentz index written twice is a contraction.
    assert_bindings(&admit(leaf("T", &["a", "a"])), &[], &["a"], &[]);
    // The classification is cached on the tensor's work.
    assert!(Arc::ptr_eq(
        &contracted.index_bindings().unwrap(),
        &contracted.index_bindings().unwrap()
    ));
}

#[test]
fn raw_einstein_admission_remains_strict() {
    test_support::test_initialize();
    let triple = leaf("A", &["i"]) * leaf("B", &["~i"]) * leaf("C", &["i"]);
    assert!(Value::infer(triple).is_err());
}

#[test]
fn freshening_is_exact_per_representation_and_dimension() {
    test_support::test_initialize();
    // A private colour `i` beside a free Lorentz `i`.
    let mixed = admit(leaf("M", &["m:i", "i"]) * leaf("N", &["~i"]));
    assert_bindings(&mixed, &["m:i"], &["i"], &[]);
    let (freshened, _) = freshen_all(&mixed);
    let fresh = fresh_index(&mixed, &freshened, "i");
    assert_eq!(freshened.structure, mixed.structure);
    assert_keys(
        &freshened,
        keys(&["m:i"]),
        vec![fresh_key("i", fresh)],
        vec![],
    );
    assert_eq!(
        *recomputed(&freshened),
        *freshened.index_bindings().unwrap()
    );
    let reference = leaf_of("M", [slot("m:i").to_atom(), renamed("i", fresh)])
        * leaf_of("N", [renamed("~i", fresh)]);
    assert_eq!(freshened.expression, reference);
    assert_same_meaning(&freshened, &mixed);
    // The renamed pair no longer captures a colour `i` of another operand,
    // and composition performs the same renaming itself.
    let other = admit(leaf("X", &["i"]));
    let product = freshened.try_mul(&other).unwrap();
    let bindings = product.index_bindings().unwrap();
    assert_eq!(bindings.ports(), keys(&["m:i", "i"]));
    assert_eq!(bindings.flat_private(), [fresh_key("i", fresh)]);
    assert_same_meaning(&mixed.try_mul(&other).unwrap(), &product);

    // Equal spellings of other dimensions or representations stay put when
    // they are not selected, private or public.
    let dimensions = admit(
        pair("A", "B", "i") * leaf("C", &["n:i"]) * (leaf("D", &["m:i"]) * leaf("E", &["m:i"])),
    );
    assert_bindings(&dimensions, &["n:i"], &["i", "m:i"], &[]);
    let fresh_names = Value::reserved_dummies([&dimensions]);
    let colour = key("i");
    let selected = dimensions
        .freshened_private_bindings(|key| key == colour, &fresh_names)
        .unwrap();
    let fresh = fresh_index(&dimensions, &selected, "i");
    let reference = leaf_of("A", [renamed("i", fresh)])
        * leaf_of("B", [renamed("~i", fresh)])
        * leaf("C", &["n:i"])
        * (leaf("D", &["m:i"]) * leaf("E", &["m:i"]));
    assert_eq!(selected.expression, reference);
    assert_keys(
        &selected,
        keys(&["n:i"]),
        sorted(vec![fresh_key("i", fresh), key("m:i")]),
        vec![],
    );
    assert_same_meaning(&selected, &dimensions);
}

#[test]
fn dead_bindings_are_not_live() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let vector = admit(leaf("V", &["a"]));
    let cancelled = closed.try_sub(&closed).unwrap();
    assert!(cancelled.is_zero());
    let ranked = vector.try_sub(&vector).unwrap();
    let scaled = cancelled.try_mul(&vector).unwrap();
    for (value, ports) in [
        (&cancelled, &[][..]),
        (&ranked, &["a"][..]),
        (&scaled, &["a"][..]),
    ] {
        assert!(value.is_zero());
        assert_bindings(value, ports, &[], &[]);
        let (freshened, _) = freshen_all(value);
        assert!(matches!(freshened, Cow::Borrowed(_)));
    }
}

#[test]
fn nested_scopes_keep_their_bindings_private() {
    test_support::test_initialize();
    let closed = admit(pair("P", "Q", "i"));
    let sum = admit(pair("P", "Q", "i") + pair("R", "S", "j"));
    assert_bindings(&sum, &[], &[], &["i", "j"]);
    let square = closed.try_pow(&admit(Atom::num(2))).unwrap();
    let inverse = closed.try_pow(&admit(Atom::num(-1))).unwrap();
    assert_bindings(&square, &[], &[], &["i"]);
    assert_bindings(&inverse, &[], &[], &["i"]);
    for (power, exponent) in [(&square, 2), (&inverse, -1)] {
        let (freshened, _) = freshen_all(power);
        let k = fresh_index(power, &freshened, "i");
        assert_keys(&freshened, vec![], vec![], vec![fresh_key("i", k)]);
        // Canonicalization rejects an inverse colour bracket, so compare with
        // the power of the explicitly renamed pair.
        let reference = admit(leaf_of("P", [renamed("i", k)]) * leaf_of("Q", [renamed("~i", k)]))
            .try_pow(&admit(Atom::num(exponent)))
            .unwrap();
        assert!(freshened.same_value(&reference));
        // The power keeps its own scope beside a flat pair of the same name.
        let product = freshened.try_mul(&closed).unwrap();
        assert_keys(&product, vec![], keys(&["i"]), vec![fresh_key("i", k)]);
    }
    // Reopening `bracket(s)^2 * bracket(s)^-1` exposes the pair again, even
    // though the retained history never recorded it.
    let reopened = square.try_mul(&inverse).unwrap();
    assert!(reopened.expression.contains_symbol(SPENSO_TAG.bracket));
    assert_bindings(&reopened, &[], &["i"], &[]);
    // A free port shadows an equally named pair bound inside a summand.
    let shadowed = admit(
        leaf("V", &["a"]) * (leaf("P", &["a"]) * leaf("Q", &["a"]) + Atom::var(symbol!("x"))),
    );
    assert_bindings(&shadowed, &["a"], &[], &[]);
    assert!(matches!(freshen_all(&shadowed).0, Cow::Borrowed(_)));

    // A flat pair whose end is the boundary of a sum, beside an independent
    // summand scope, renames every occurrence of the flat key only.
    let open_sum = leaf("Q", &["~i"]) + leaf("T", &["~i"]);
    let summand = leaf("R", &["m:b"]) * leaf("S", &["m:b"]) + Atom::var(symbol!("x"));
    let nested = admit(leaf("P", &["i", "m:a"]) * open_sum * summand.clone());
    assert_bindings(&nested, &["m:a"], &["i"], &["m:b"]);
    let fresh = Value::reserved_dummies([&nested]);
    let flat = key("i");
    let freshened = nested
        .freshened_private_bindings(|key| key == flat, &fresh)
        .unwrap();
    let k = fresh_index(&nested, &freshened, "i");
    let reference = leaf_of("P", [renamed("i", k), slot("m:a").to_atom()])
        * (leaf_of("Q", [renamed("~i", k)]) + leaf_of("T", [renamed("~i", k)]))
        * summand;
    assert_eq!(freshened.expression, reference);
    assert_keys(
        &freshened,
        keys(&["m:a"]),
        vec![fresh_key("i", k)],
        keys(&["m:b"]),
    );
    assert_eq!(
        *recomputed(&freshened),
        *freshened.index_bindings().unwrap()
    );
    assert_same_meaning(&freshened, &nested);
    // Scoped bindings can be freshened as well, consistently in their scope.
    let (all, _) = freshen_all(&nested);
    let b = fresh_index(&nested, &all, "m:b");
    assert!(!all.expression.to_string().contains("mink(4,b)"));
    assert!(
        all.expression
            .to_string()
            .contains(&renamed("m:b", b).to_string())
    );
    assert_same_meaning(&all, &nested);
}

#[test]
fn chains_traces_and_positional_ports() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let matrix = |name: &str, extra: &[&str]| {
        admit(leaf_of(
            name,
            [lorentz.to_symbolic([]), lorentz.to_symbolic([])]
                .into_iter()
                .chain(extra.iter().map(|spec| slot(spec).to_atom())),
        ))
    };
    let weighted = matrix("A", &["m:mu"])
        .try_mul(&admit(leaf("P", &["m:mu"])))
        .unwrap();
    let factors = [weighted, matrix("B", &[])];
    let start = slot("m:s");
    let end = slot("m:e");
    let chain = Value::chain(start, end, &factors).unwrap();
    assert_bindings(&chain, &["m:s", "m:e"], &["m:mu"], &[]);
    let trace = Value::trace(lorentz, &factors).unwrap();
    assert_bindings(&trace, &[], &["m:mu"], &[]);
    for value in [&chain, &trace] {
        let (freshened, _) = freshen_all(value);
        let mu = fresh_index(value, &freshened, "m:mu");
        assert_eq!(freshened.structure, value.structure);
        assert!(
            freshened
                .expression
                .to_string()
                .contains(&renamed("m:mu", mu).to_string())
        );
        assert_same_meaning(&freshened, value);
    }

    // An unresolved positional port is neither public identity nor binding.
    let open = lorentz.slot(PartialIndex::open(0));
    let positional = Value::from_produced_parts(
        head("O").add_arg(composition::port_atom(open)).finish() * pair("P", "Q", "i"),
        PartialStructure::from_logical_slots([open]),
    )
    .unwrap();
    assert_bindings(&positional, &[], &["i"], &[]);
    let (freshened, _) = freshen_all(&positional);
    let i = fresh_index(&positional, &freshened, "i");
    assert_eq!(freshened.structure, positional.structure);
    assert_eq!(
        freshened.expression,
        head("O").add_arg(composition::port_atom(open)).finish()
            * leaf_of("P", [renamed("i", i)])
            * leaf_of("Q", [renamed("~i", i)])
    );
}

#[test]
fn scalar_metadata_is_opaque() {
    test_support::test_initialize();
    let metadata = FunctionBuilder::new(symbol!("binding_tests::meta"; Scalar))
        .add_arg(slot("i").to_atom())
        .add_arg(slot("~i").to_atom())
        .finish();
    let tagged = admit(&metadata * leaf("V", &["a"]));
    assert_bindings(&tagged, &["a"], &[], &[]);
    assert!(matches!(freshen_all(&tagged).0, Cow::Borrowed(_)));
    let beside = admit(&metadata * pair("P", "Q", "i"));
    assert_bindings(&beside, &[], &["i"], &[]);
    let (freshened, _) = freshen_all(&beside);
    let i = fresh_index(&beside, &freshened, "i");
    assert_eq!(
        freshened.expression,
        metadata * leaf_of("P", [renamed("i", i)]) * leaf_of("Q", [renamed("~i", i)])
    );
}

#[test]
fn freshening_keeps_metadata_consistent() {
    test_support::test_initialize();
    // A self-loop leaf owns its pair through a retained raw-port fact.
    let looped = admit(leaf("L", &["i", "~i", "m:a"]));
    let source = looped
        .try_mul(&admit(leaf("P", &["m:b"]) * leaf("Q", &["m:b"])))
        .unwrap()
        .claim_private_indices(symbol!("binding_tests::owner"))
        .unwrap();
    assert_bindings(&source, &["m:a"], &["i", "m:b"], &[]);
    let owners = source.proofs.private_owners.clone();
    assert!(owners.is_some());
    let (freshened, fresh) = freshen_all(&source);
    let i = fresh_index(&source, &freshened, "i");
    let b = fresh_index(&source, &freshened, "m:b");
    // Public interface, admitted root facts and owners are transported.
    assert_eq!(freshened.structure, source.structure);
    assert!(
        freshened
            .proofs
            .owns_published_interface(freshened.expression.as_view(), &freshened.structure)
    );
    let mapped = freshened.proofs.private_owners.as_deref().unwrap();
    let original = owners.as_deref().unwrap();
    assert_eq!(mapped.default_owner, original.default_owner);
    assert_eq!(mapped.slots.len(), original.slots.len());
    assert!(!mapped.slots.contains_key(&key("i")) && !mapped.slots.contains_key(&key("m:b")));
    // History follows the renaming and no longer reserves the old keys.
    let history = freshened.live_index_counts().unwrap();
    for (old, new) in [("i", i), ("m:b", b)] {
        assert_eq!(history.count(key(old)), 0);
        assert_eq!(history.count(fresh_key(old, new)), 2);
    }
    assert_eq!(
        *recomputed(&freshened),
        *freshened.index_bindings().unwrap()
    );
    assert_same_meaning(&freshened, &source);

    // The result composes: the old names are now free for another operand,
    // and the freshened tensor adds to its source.
    let reuse = admit(leaf("X", &["i"]) * leaf("Y", &["m:b"]));
    let product = freshened.try_mul(&reuse).unwrap();
    let bindings = product.index_bindings().unwrap();
    assert_eq!(bindings.ports(), keys(&["m:a", "i", "m:b"]));
    let renamed_keys = sorted(vec![fresh_key("i", i), fresh_key("m:b", b)]);
    assert_eq!(bindings.flat_private(), renamed_keys);
    let doubled = freshened.try_add(&source).unwrap();
    assert_same_meaning(&doubled, &source.try_add(&source).unwrap());
    // Freshening again from the same source never reuses a dummy.
    let again = source.freshened_private_bindings(|_| true, &fresh).unwrap();
    assert_ne!(fresh_index(&source, &again, "i"), i);
}

/// A Lorentz slot of the named index `h(7)`, or its equivalent spelling
/// `h(7,0)` when `local` is given.
fn named_slot(local: Option<i64>) -> Atom {
    let head = symbol!("binding_tests::h", tags = [SPENSO_TAG.index.clone()]);
    let index = FunctionBuilder::new(head).add_arg(7);
    let index = match local {
        Some(local) => index.add_arg(local),
        None => index,
    };
    Minkowski {}
        .new_rep(4)
        .to_lib()
        .to_symbolic([index.finish()])
}

#[test]
fn freshening_reclassifies_merged_named_spellings() {
    test_support::test_initialize();
    let head = symbol!("binding_tests::h", tags = [SPENSO_TAG.index.clone()]);
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let named = lorentz.slot(AbstractIndex::Named(head.into(), 7, 0));
    let pair = |local| leaf_of("P", [named_slot(local)]) * leaf_of("Q", [named_slot(local)]);
    // Two spellings of one index keep opposite-signed terms apart until the
    // freshened payload is rebuilt on a single spelling.
    let cancelling = admit(pair(None) - pair(Some(0)));
    assert_keys(&cancelling, vec![], vec![], vec![named]);
    let (freshened, _) = freshen_all(&cancelling);
    assert!(freshened.is_zero());
    assert_keys(&freshened, vec![], vec![], vec![]);
    assert_eq!(
        *recomputed(&freshened),
        *freshened.index_bindings().unwrap()
    );
    // Complete cancellation exposes no product, so the transported history
    // keeps only the reserved, uncontracted names.
    let history = freshened.live_index_counts().unwrap();
    assert!(history.validate().is_ok());
    let third = admit(leaf_of("V", [named_slot(None)]));
    assert!(freshened.try_mul(&third).is_ok());
    // Partial cancellation leaves a single product: the scoped pair is flat.
    let partial = admit(Atom::num(2) * pair(None) - pair(Some(0)));
    assert_keys(&partial, vec![], vec![], vec![named]);
    let (freshened, _) = freshen_all(&partial);
    let bindings = freshened.index_bindings().unwrap();
    let [renamed] = bindings.flat_private() else {
        panic!("one flat pair remains in {}", freshened.expression);
    };
    assert_ne!(*renamed, named);
    assert!(bindings.scoped_private().is_empty());
    assert_eq!(*recomputed(&freshened), *bindings);
    // The exposed pair is a live outer pair, so a third occurrence of
    // the fresh index stays free while the pair is renamed apart.
    assert_eq!(freshened.live_index_counts().unwrap().count(*renamed), 2);
    let third = admit(leaf_of("V", [renamed.to_atom()]));
    test_support::assert_port_kept_beside_renamed_pair(
        &freshened.try_mul(&third).unwrap(),
        *renamed,
    );

    // Power cancellation across alternate spellings `h(7)` and `h(7,0)` reopens
    // a closed bracket with zero summed terms; history must still record the pair.
    let left_square = admit(pair(None)).try_pow(&admit(Atom::num(2))).unwrap();
    let right_inverse = admit(pair(Some(0))).try_pow(&admit(Atom::num(-1))).unwrap();
    let power_product = left_square.try_mul(&right_inverse).unwrap();
    assert_keys(&power_product, vec![], vec![], vec![named]);
    let (reopened, _) = freshen_all(&power_product);
    let reopened_bindings = reopened.index_bindings().unwrap();
    let [reopened_key] = reopened_bindings.flat_private() else {
        panic!("one reopened flat pair remains in {}", reopened.expression);
    };
    assert_ne!(*reopened_key, named);
    assert!(reopened_bindings.scoped_private().is_empty());
    assert_eq!(
        reopened.live_index_counts().unwrap().count(*reopened_key),
        2
    );
    let third_reopened = admit(leaf_of("V", [reopened_key.to_atom()]));
    test_support::assert_port_kept_beside_renamed_pair(
        &reopened.try_mul(&third_reopened).unwrap(),
        *reopened_key,
    );
    // Merging the spellings reopened `bracket(S)`, so the mapped payload is
    // no longer certified as a normalized product.
    let normalized = Value::normalize_products(reopened.expression.as_view()).into_owned();
    if reopened.proofs.normalized_product.get() == Some(&true) {
        assert_eq!(normalized, reopened.expression, "falsely certified");
    }
    assert_eq!(
        reopened
            .clone()
            .into_owned()
            .finish_parts()
            .unwrap()
            .expression,
        normalized
    );
    // A typed sum with the unbracketed pair finishes as one flat pair, which a
    // later port of the fresh name still meets apart.
    let unbracketed =
        admit(leaf_of("P", [reopened_key.to_atom()]) * leaf_of("Q", [reopened_key.to_atom()]));
    let sum = reopened.try_add(&unbracketed).unwrap();
    assert_eq!(
        sum.clone().finish_parts().unwrap().expression,
        Atom::num(2) * &unbracketed.expression
    );
    for product in [
        sum.outer(&third_reopened).unwrap(),
        sum.try_mul(&third_reopened).unwrap(),
        reopened.outer(&third_reopened).unwrap(),
    ] {
        test_support::assert_port_kept_beside_renamed_pair(&product, *reopened_key);
    }
}

#[test]
fn materialized_open_markers_are_not_bindings() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let compact = admit(head("O").add_arg(lorentz.to_symbolic([])).finish());
    let assignments = compact.graph_port_indices(&HashMap::new()).unwrap();
    let open = assignments[&0];
    assert!(matches!(open, AbstractIndex::Open { .. }));
    let marked = compact.reindex_interface_ports(&assignments).unwrap();
    assert_eq!(
        marked.structure.logical_slots(),
        [lorentz.slot(PartialIndex::Explicit(open))]
    );
    let value = marked.try_mul(&admit(pair("P", "Q", "m:b"))).unwrap();
    assert_keys(&value, vec![], keys(&["m:b"]), vec![]);
    // Freshening an unrelated pair keeps the open marker as it is.
    let (freshened, _) = freshen_all(&value);
    let b = fresh_index(&value, &freshened, "m:b");
    assert_eq!(freshened.structure, value.structure);
    assert_eq!(
        freshened.expression,
        head("O")
            .add_arg(lorentz.slot::<AbstractIndex, _>(open).to_atom())
            .finish()
            * leaf_of("P", [renamed("m:b", b)])
            * leaf_of("Q", [renamed("m:b", b)])
    );
    // A renaming may still not introduce an unresolved target.
    let owner = AbstractIndex::fresh_open_owner();
    let unresolved = AbstractIndex::Open { owner, axis: 0 };
    for target in [
        unresolved,
        unresolved.scoped(symbol!("binding_tests::scope")),
    ] {
        let renaming = ScopeRenaming::from([(key("m:b"), target)]);
        let error = value.renamed_slot_keys(&renaming).unwrap_err();
        assert!(error.to_string().contains("unresolved"), "{error}");
    }
    // Neither a direct nor a scoped open marker is a named port.
    let scoped = open.scoped(symbol!("binding_tests::scope"));
    let interface = PartialStructure::from_logical_slots(
        [open, scoped].map(|index| lorentz.slot(PartialIndex::Explicit(index))),
    );
    assert!(IndexBindings::port_keys(&interface).is_empty());
}

#[test]
fn tagged_scalar_metadata_is_opaque() {
    test_support::test_initialize();
    let tensor_tagged = symbol!("binding_tests::tensor_metadata"; Scalar; tags = [
        SPENSO_TAG.tensor.clone(), SPENSO_TAG.rank1.clone()
    ]);
    let broadcast_tagged = symbol!("binding_tests::broadcast_metadata"; Scalar; tags = [
        SPENSO_TAG.broadcast.clone()
    ]);
    for metadata_head in [tensor_tagged, broadcast_tagged] {
        assert!(SPENSO_TAG.is_scalar_metadata(metadata_head));
        let metadata = FunctionBuilder::new(metadata_head)
            .add_arg(slot("m:i").to_atom())
            .add_arg(slot("m:i").to_atom())
            .finish();
        for value in [
            admit(metadata.clone()),
            admit(&metadata * leaf("V", &["m:a"])),
        ] {
            let ports = if value.is_scalar() { &[][..] } else { &["m:a"] };
            assert_bindings(&value, ports, &[], &[]);
            assert!(matches!(freshen_all(&value).0, Cow::Borrowed(_)));
        }
        // Beside a real pair of the same key only the pair is renamed.
        let beside = admit(&metadata * pair("P", "Q", "m:i"));
        assert_bindings(&beside, &[], &["m:i"], &[]);
        let (freshened, _) = freshen_all(&beside);
        let i = fresh_index(&beside, &freshened, "m:i");
        assert_eq!(
            freshened.expression,
            &metadata * leaf_of("P", [renamed("m:i", i)]) * leaf_of("Q", [renamed("m:i", i)])
        );
    }
}

#[test]
fn renaming_rejects_identities_hidden_in_closed_scopes() {
    test_support::test_initialize();
    let closed = |index: &str| admit(pair("P", "Q", index));
    let square = closed("i").try_pow(&admit(Atom::num(2))).unwrap();
    let inverse = closed("j").try_pow(&admit(Atom::num(-1))).unwrap();
    let value = square.try_mul(&inverse).unwrap();
    let history = value.live_index_counts().unwrap();
    assert_eq!(history.count(key("i")), 0);
    assert_eq!(history.count(key("j")), 0);
    // `i -> j` would merge the two bases and reopen `bracket(s_j)`.
    let merging = ScopeRenaming::from([(key("i"), index("j"))]);
    assert!(value.renamed_slot_keys(&merging).is_err());
    let names = HashMap::from([(index("i"), index("j"))]);
    assert!(value.renamed_indices(&names).is_err());
    // A fresh target is accepted.
    let fresh = Value::reserved_dummies([&value]).fresh_index();
    let renamed_value = value
        .renamed_slot_keys(&ScopeRenaming::from([(key("i"), fresh)]))
        .unwrap();
    let reference =
        admit(leaf_of("P", [renamed("i", fresh)]) * leaf_of("Q", [renamed("~i", fresh)]))
            .try_pow(&admit(Atom::num(2)))
            .unwrap()
            .try_mul(&inverse)
            .unwrap();
    assert!(renamed_value.same_value(&reference));
}

#[test]
fn bare_scalar_slots_are_not_bindings() {
    test_support::test_initialize();
    let bare = slot("m:i").to_atom();
    let x = Atom::var(symbol!("binding_tests::x"));
    // Tensor-free input is an opaque scalar.
    let scalar = admit(bare.clone());
    assert!(scalar.live_index_counts().unwrap().is_empty());
    assert_bindings(&scalar, &[], &[], &[]);
    assert!(matches!(freshen_all(&scalar).0, Cow::Borrowed(_)));
    let broadcast = symbol!(
        "binding_tests::broadcast",
        tags = [SPENSO_TAG.broadcast.clone()]
    );
    let tensor_free = FunctionBuilder::new(broadcast)
        .add_arg(bare.clone())
        .add_arg(bare.clone())
        .finish();
    assert_bindings(&admit(tensor_free), &[], &[], &[]);
    // Bare slots are scalar factors beside tensors, also in nested scopes.
    let vector = leaf("V", &["m:a"]);
    for factor in [bare.clone(), bare.pow(Atom::num(2)), &bare + &x] {
        let value = admit(factor * &vector);
        assert_bindings(&value, &["m:a"], &[], &[]);
        assert!(matches!(freshen_all(&value).0, Cow::Borrowed(_)));
    }
    // A real pair beside a bare spelling of its key stays classified: flat
    // when the outer product contracts it, and scoped when it is nested. Only
    // an outer bare spelling, which history retains, shadows the nested pair.
    // Admission rejects an outer bare spelling beside a flat pair.
    let contracted = pair("P", "Q", "m:i");
    let summand = &contracted + &x;
    assert!(Value::infer(&bare * &contracted).is_err());
    let shadowed = admit(&bare * &summand);
    assert_bindings(&shadowed, &[], &[], &[]);
    assert!(matches!(freshen_all(&shadowed).0, Cow::Borrowed(_)));
    assert_bindings(&admit(&x * &summand), &[], &[], &["m:i"]);
    // Freshening renames the pair but never the bare scalar literal.
    let fresh_pair =
        |index| leaf_of("P", [renamed("m:i", index)]) * leaf_of("Q", [renamed("m:i", index)]);
    let flat = admit((&bare + &x) * &contracted);
    assert_bindings(&flat, &[], &["m:i"], &[]);
    let (freshened, _) = freshen_all(&flat);
    let i = fresh_index(&flat, &freshened, "m:i");
    assert_eq!(freshened.expression, (&bare + &x) * fresh_pair(i));
    assert_keys(&freshened, vec![], vec![fresh_key("m:i", i)], vec![]);
    assert_eq!(
        *recomputed(&freshened),
        *freshened.index_bindings().unwrap()
    );
    let history = freshened.live_index_counts().unwrap();
    assert_eq!(history.count(fresh_key("m:i", i)), 2);
    assert_eq!(history.count(key("m:i")), 0);
    let nested = admit((&bare + &x) * &summand);
    assert_bindings(&nested, &[], &[], &["m:i"]);
    let (freshened, _) = freshen_all(&nested);
    let i = fresh_index(&nested, &freshened, "m:i");
    assert_eq!(freshened.expression, (&bare + &x) * (fresh_pair(i) + &x));
    assert_keys(&freshened, vec![], vec![], vec![fresh_key("m:i", i)]);

    // Compact and explicit inner products.
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let p = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::p");
    let q = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::q");
    let dot = |left: Atom, right: Atom| {
        FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(FunctionBuilder::new(p).add_arg(left).finish())
            .add_arg(FunctionBuilder::new(q).add_arg(right).finish())
            .finish()
    };
    let compact = dot(lorentz.to_symbolic([]), lorentz.to_symbolic([]));
    assert_bindings(&admit(compact.clone()), &[], &[], &[]);
    assert_bindings(&admit(&compact * &vector), &["m:a"], &[], &[]);
    let explicit = admit(dot(bare.clone(), bare.clone()) * &vector);
    assert_bindings(&explicit, &["m:a"], &["m:i"], &[]);
    let (freshened, _) = freshen_all(&explicit);
    let i = fresh_index(&explicit, &freshened, "m:i");
    // Network parsing reads only compact `dot` operands, so compare spellings.
    assert_eq!(
        freshened.expression,
        dot(renamed("m:i", i), renamed("m:i", i)) * &vector
    );
}

#[test]
fn freshening_maps_slot_owners_and_live_counts() {
    test_support::test_initialize();
    // Independently claimed factors keep one owner per private slot.
    let left_owner = symbol!("binding_tests::left_owner");
    let right_owner = symbol!("binding_tests::right_owner");
    let left = admit(pair("P", "Q", "i") * leaf("V", &["m:a"]))
        .claim_private_indices(left_owner)
        .unwrap();
    let right = admit(pair("R", "S", "m:b"))
        .claim_private_indices(right_owner)
        .unwrap();
    let source = left.try_mul(&right).unwrap();
    assert_bindings(&source, &["m:a"], &["i", "m:b"], &[]);
    let owners = source.proofs.private_owners.as_deref().unwrap();
    assert_eq!(owners.owner_of(key("i")), Some(left_owner));
    assert_eq!(owners.owner_of(key("m:b")), Some(right_owner));
    assert!(!owners.slots.is_empty());

    let (freshened, _) = freshen_all(&source);
    let i = fresh_index(&source, &freshened, "i");
    let b = fresh_index(&source, &freshened, "m:b");
    let mapped = freshened.proofs.private_owners.as_deref().unwrap();
    assert_eq!(mapped.default_owner, owners.default_owner);
    assert_eq!(mapped.slots.len(), owners.slots.len());
    assert_eq!(mapped.owner_of(fresh_key("i", i)), Some(left_owner));
    assert_eq!(mapped.owner_of(fresh_key("m:b", b)), Some(right_owner));
    assert!(!mapped.slots.contains_key(&key("i")) && !mapped.slots.contains_key(&key("m:b")));
    let live = freshened.live_index_counts().unwrap();
    for old in ["i", "m:b"] {
        assert_eq!(live.count(key(old)), 0);
    }
    let source_live = source.live_index_counts().unwrap();
    assert_eq!(live.count(fresh_key("i", i)), source_live.count(key("i")));
    assert_eq!(
        live.count(fresh_key("m:b", b)),
        source_live.count(key("m:b"))
    );
    assert_same_meaning(&freshened, &source);
}

#[test]
fn lowered_closed_power_keeps_producer_owners() {
    test_support::test_initialize();
    let left_owner = symbol!("binding_tests::left_owner");
    let right_owner = symbol!("binding_tests::right_owner");
    let left = admit(pair("P", "Q", "i"))
        .claim_private_indices(left_owner)
        .unwrap();
    let right = admit(pair("R", "S", "m:b"))
        .claim_private_indices(right_owner)
        .unwrap();
    let source = left.try_mul(&right).unwrap();
    assert!(source.is_scalar());
    let square = source.try_pow(&admit(Atom::num(2))).unwrap();
    for via_poly in [false, true] {
        let expanded = square.expanded(None, via_poly).unwrap();
        assert!(!expanded.expression.contains_symbol(SPENSO_TAG.bracket));
        let owners = expanded.proofs.private_owners.as_deref().unwrap();
        let private = expanded
            .index_bindings()
            .unwrap()
            .private()
            .collect::<Vec<_>>();
        // Each copy freshens both pairs.
        assert_eq!(private.len(), 4, "{}", expanded.expression);
        for binding in private {
            let owner = if binding.rep() == key("i").rep() {
                left_owner
            } else {
                right_owner
            };
            assert_eq!(owners.owner_of(binding), Some(owner), "{binding}");
        }
    }
}

#[test]
fn broadcast_slots_are_scalar_literals_beside_tensor_operands() {
    test_support::test_initialize();
    let broadcast = symbol!(
        "binding_tests::broadcast",
        tags = [SPENSO_TAG.broadcast.clone()]
    );
    let wrap = |argument: Atom| FunctionBuilder::new(broadcast).add_arg(argument).finish();
    let vector = leaf("V", &["m:a"]);
    // A direct slot of a broadcast is a bare scalar literal, not a port.
    let literal = admit(wrap(slot("m:i").to_atom()) * &vector);
    assert_bindings(&literal, &["m:a"], &[], &[]);
    assert!(matches!(freshen_all(&literal).0, Cow::Borrowed(_)));
    // Tensors inside a broadcast still write ports, which it contracts.
    let contracted = admit(wrap(pair("P", "Q", "m:i")) * &vector);
    let bindings = contracted.index_bindings().unwrap();
    assert_eq!(bindings.ports(), keys(&["m:a"]));
    assert!(bindings.private().any(|private| private == key("m:i")));
    let (freshened, _) = freshen_all(&contracted);
    let i = fresh_index(&contracted, &freshened, "m:i");
    assert_eq!(
        freshened.expression,
        wrap(leaf_of("P", [renamed("m:i", i)]) * leaf_of("Q", [renamed("m:i", i)])) * &vector
    );
    assert_eq!(
        *recomputed(&freshened),
        *freshened.index_bindings().unwrap()
    );
    assert_same_meaning(&freshened, &contracted);
}

// Hygienic composition: products rename colliding live private bindings.

/// Private keys of `product` which none of `sources` binds or exposes.
fn fresh_private(product: &Value, sources: &[&Value]) -> Vec<SlotKey> {
    let sources = sources
        .iter()
        .map(|source| source.index_bindings().unwrap())
        .collect::<Vec<_>>();
    product
        .index_bindings()
        .unwrap()
        .private()
        .filter(|&key| {
            sources
                .iter()
                .all(|source| !source.private().any(|other| other == key) && !source.exposes(key))
        })
        .collect()
}

/// Two colour dummies of the reference, distinct from every written name.
fn reference_dummies() -> [AbstractIndex; 2] {
    [index("binding_tests::u"), index("binding_tests::v")]
}

/// A Lorentz pair `P_i Q_i` written with `name`.
fn closed(left: &str, right: &str, name: AbstractIndex) -> Atom {
    leaf_of(left, [renamed("m:i", name)]) * leaf_of(right, [renamed("m:i", name)])
}

#[test]
fn higher_rank_products_contract_only_shared_ports() {
    test_support::test_initialize();
    let x = admit(leaf("A", &["m:a", "i", "j"]) * leaf("B", &["~i", "~j", "~k"]));
    let y = admit(leaf("C", &["k", "i", "j"]) * leaf("D", &["~i", "~j", "m:c"]));
    assert_bindings(&x, &["m:a", "~k"], &["i", "j"], &[]);
    assert_bindings(&y, &["k", "m:c"], &["i", "j"], &[]);
    let [u, v] = reference_dummies();
    let reference = admit(
        &x.expression
            * leaf_of("C", [slot("k").to_atom(), renamed("i", u), renamed("j", v)])
            * leaf_of(
                "D",
                [renamed("~i", u), renamed("~j", v), slot("m:c").to_atom()],
            ),
    );
    let products = [
        x.try_mul(&y).unwrap(),
        (&x * &y).unwrap(),
        Value::try_mul_many([&x, &y]).unwrap(),
    ];
    for product in &products {
        assert_same_meaning(product, &reference);
        assert_eq!(product.structure.logical_slots().len(), 2);
        // The left operand keeps its spelling; the right pairs move apart.
        let bindings = product.index_bindings().unwrap();
        assert_eq!(bindings.ports(), keys(&["m:a", "m:c"]));
        assert!(bindings.flat_private().contains(&key("i")));
        assert!(bindings.flat_private().contains(&key("j")));
        let fresh = fresh_private(product, &[&x, &y]);
        assert_eq!(fresh.len(), 2, "{}", product.expression);
        assert!(fresh.iter().all(|key| key.rep() == slot("i").rep()));
        assert_eq!(test_support::written_uses(product, slot("i")), 2);
        assert_eq!(test_support::written_uses(product, slot("k")), 2);
    }
}

#[test]
fn parenthesization_scopes_a_reused_name() {
    test_support::test_initialize();
    let [a, b, c] = ["A", "B", "C"].map(|name| leaf(name, &["m:i"]));
    // Raw admission and batched public ports stay strict.
    assert!(Value::infer(&a * &b * &c).is_err());
    let [a, b, c] = [a, b, c].map(admit);
    assert!(matches!(
        Value::try_mul_many([&a, &b, &c]),
        Err(TensorInferenceError::Composition(
            TensorCompositionError::Ambiguous(_)
        ))
    ));
    let [u, _] = reference_dummies();
    let port = slot("m:i");
    // `(A_i B_i) C_i` closes the first pair and leaves `C_i` free.
    let left = a.try_mul(&b).unwrap().try_mul(&c).unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&left, port);
    assert_same_meaning(&left, &admit(closed("A", "B", u) * leaf("C", &["m:i"])));
    // `A_i (B_i C_i)` closes the second pair and leaves `A_i` free.
    let right = a.try_mul(&b.try_mul(&c).unwrap()).unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&right, port);
    assert_same_meaning(&right, &admit(leaf("A", &["m:i"]) * closed("B", "C", u)));
    // Equal batched scopes agree with their binary association.
    let grouped = Value::try_mul_many([&a.try_mul(&b).unwrap(), &c]).unwrap();
    assert_same_meaning(&grouped, &left);
    assert_eq!(left.structure, right.structure);
    assert!(
        !left
            .canonize()
            .unwrap()
            .same_value(&right.canonize().unwrap())
    );
}

#[test]
fn batched_products_rename_later_private_occurrences() {
    test_support::test_initialize();
    let s = admit(pair("P", "Q", "m:i"));
    let [v, w] = ["V", "W"].map(|name| admit(leaf(name, &["m:i"])));
    let [u, t] = reference_dummies();
    let port = slot("m:i");

    // Only private occurrences meet: the leftmost keeps its spelling and the
    // others take distinct dummies.
    let cube = Value::try_mul_many([&s, &s, &s]).unwrap();
    assert!(cube.is_scalar());
    assert_eq!(test_support::written_uses(&cube, port), 2);
    assert_eq!(fresh_private(&cube, &[&s]).len(), 2);
    let w_dummy = index("binding_tests::w");
    assert_same_meaning(
        &cube,
        &admit(pair("P", "Q", "m:i") * closed("P", "Q", u) * closed("P", "Q", w_dummy)),
    );
    assert_same_meaning(&cube, &s.try_mul(&s).unwrap().try_mul(&s).unwrap());

    // A free port keeps its name, so both private pairs move.
    let ported = Value::try_mul_many([&s, &s, &v]).unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&ported, port);
    assert_eq!(fresh_private(&ported, &[&s, &v]).len(), 2);
    assert_same_meaning(
        &ported,
        &admit(closed("P", "Q", u) * closed("P", "Q", t) * leaf("V", &["m:i"])),
    );

    // Public ports around a private pair still contract with each other.
    let joined = Value::try_mul_many([&v, &s, &w]).unwrap();
    assert!(joined.is_scalar());
    assert_eq!(test_support::written_uses(&joined, port), 2);
    assert_same_meaning(
        &joined,
        &admit(leaf("V", &["m:i"]) * leaf("W", &["m:i"]) * closed("P", "Q", u)),
    );
}

/// Link `step` of a chain from Lorentz port `b{step}` to `b{step + 1}`
/// through two private colour edges named `i` and `j`.
fn chain_link(step: usize, [i, j]: [&str; 2]) -> Atom {
    let (from, to) = (format!("b{step}"), format!("b{}", step + 1));
    leaf("ChainL", &[&from, i, &format!("~{j}")]) * leaf("ChainR", &[&format!("~{i}"), j, &to])
}

#[test]
fn chains_reusing_private_labels_collect_alike_per_step_or_once() {
    test_support::test_initialize();
    let links = 6;
    let chain = (0..links)
        .map(|step| admit(chain_link(step, ["i", "j"])))
        .collect::<Vec<_>>();
    let labels = (0..links)
        .map(|step| [format!("i{step}"), format!("j{step}")])
        .collect::<Vec<_>>();
    let reference = admit(
        labels
            .iter()
            .enumerate()
            .map(|(step, [i, j])| chain_link(step, [i, j]))
            .fold(Atom::num(1), |product, link| product * link),
    );
    let mut deferred = chain[0].clone();
    let mut collected = chain[0].clone();
    for (step, link) in chain.iter().enumerate().skip(1) {
        let product = deferred.try_mul(link).unwrap();
        // Every link meets the reused labels and renames exactly its two edges.
        assert_eq!(fresh_private(&product, &[&deferred, link]).len(), 2);
        deferred = product;
        collected = collected.try_mul(link).unwrap().canonize().unwrap();
        let joined = step + 1;
        for value in [&deferred, &collected] {
            let bindings = value.index_bindings().unwrap();
            assert_eq!(
                bindings.ports(),
                keys(&["b0", &format!("b{joined}")]),
                "{}",
                value.expression
            );
            // Two private edges per link and one joint between links.
            assert_eq!(bindings.private().count(), 3 * joined - 1);
        }
    }
    // Collecting after each step or once at the end, in either association or
    // as one batch, reaches the freshened, separately written chain.
    let right = chain[..links - 1]
        .iter()
        .rev()
        .try_fold(chain[links - 1].clone(), |product, link| {
            link.try_mul(&product)
        })
        .unwrap();
    let batched = Value::try_mul_many(&chain).unwrap();
    for value in [&deferred, &collected, &right, &batched] {
        assert_same_meaning(value, &reference);
    }
    assert!(
        collected
            .canonize()
            .unwrap()
            .same_value(&deferred.canonize().unwrap())
    );
}

#[test]
fn renaming_respects_representation_and_variance() {
    test_support::test_initialize();
    // A private colour `i` moves while the free Lorentz `i` contracts.
    let x = admit(leaf("M", &["m:i", "i"]) * leaf("N", &["~i"]));
    let y = admit(leaf("R", &["m:i", "i"]));
    for product in [
        x.try_mul(&y).unwrap(),
        Value::try_mul_many([&x, &y]).unwrap(),
    ] {
        let bindings = product.index_bindings().unwrap();
        assert_eq!(bindings.ports(), keys(&["i"]));
        assert!(bindings.flat_private().contains(&key("m:i")));
        let fresh = fresh_private(&product, &[&x, &y]);
        assert_eq!(fresh.len(), 1);
        assert_eq!(fresh[0].rep(), key("i").rep());
        let [u, _] = reference_dummies();
        assert_same_meaning(
            &product,
            &admit(
                leaf_of("M", [slot("m:i").to_atom(), renamed("i", u)])
                    * leaf_of("N", [renamed("~i", u)])
                    * leaf("R", &["m:i", "i"]),
            ),
        );
    }
    // Repeated same-variance free ports are public and never renamed.
    let repeated = admit(leaf("T", &["i", "i"]));
    let dual = admit(leaf("V", &["~i"]));
    for product in [
        repeated.try_mul(&dual),
        dual.try_mul(&repeated),
        Value::try_mul_many([&repeated, &dual]),
    ] {
        assert!(matches!(
            product,
            Err(TensorInferenceError::Composition(
                TensorCompositionError::Ambiguous(_)
            ))
        ));
    }
    // The same pair beside repeated ports is still renamed apart from them.
    let private = admit(pair("P", "Q", "i"));
    let product = private.try_mul(&repeated).unwrap();
    assert_eq!(product.index_bindings().unwrap().ports(), keys(&["i"]));
    assert_eq!(product.structure.logical_slots().len(), 2);
    assert_eq!(test_support::written_uses(&product, slot("i")), 2);
}

#[test]
fn renaming_keeps_bare_scalar_slots() {
    test_support::test_initialize();
    let bare = slot("m:i").to_atom();
    let x = Atom::var(symbol!("binding_tests::x"));
    let literal = &bare + &x;
    let flat = admit(&literal * pair("P", "Q", "m:i"));
    assert_bindings(&flat, &[], &["m:i"], &[]);
    let vector = admit(leaf("V", &["m:i"]));
    for product in [
        flat.try_mul(&vector).unwrap(),
        Value::try_mul_many([&flat, &vector]).unwrap(),
    ] {
        let [renamed_key] = fresh_private(&product, &[&flat, &vector])[..] else {
            panic!("one renamed pair in {}", product.expression);
        };
        assert_eq!(
            product.expression,
            &literal * closed("P", "Q", renamed_key.aind()) * leaf("V", &["m:i"])
        );
        assert_eq!(product.index_bindings().unwrap().ports(), keys(&["m:i"]));
        // The bare literal and the free port keep the original name.
        assert_eq!(test_support::written_uses(&product, slot("m:i")), 2);
    }
}

#[test]
fn indexed_products_are_hygienic() {
    test_support::test_initialize();
    let x = leaf("A", &["m:a", "i"]) * leaf("B", &["~i", "~k"]);
    let y = leaf("C", &["k", "i"]) * leaf("D", &["~i", "m:c"]);
    let indexed = |atom: &Atom| SymbolicTensor::<IndexedStructure>::infer_indexed(atom.clone());
    let partial = admit(x.clone()).try_mul(&admit(y.clone())).unwrap();
    let ix = indexed(&x).unwrap();
    let iy = indexed(&y).unwrap();
    let binary = ix.try_mul(&iy).unwrap().into_partial_engine();
    let batched = SymbolicTensor::try_mul_many([&ix, &iy])
        .unwrap()
        .into_partial_engine();
    for product in [&binary, &batched] {
        assert_same_meaning(product, &partial);
        assert_eq!(
            product.index_bindings().unwrap().ports(),
            keys(&["m:a", "m:c"])
        );
        assert_eq!(test_support::written_uses(product, slot("i")), 2);
    }
}

#[test]
fn producer_scopes_apply_before_fresh_dummies() {
    test_support::test_initialize();
    let owner = symbol!("binding_tests::producer");
    let source = admit(pair("P", "Q", "m:i"));
    let claimed = source.claim_private_indices(owner).unwrap();
    let lorentz_i = slot("m:i");
    let scoped = lorentz_i.rep().slot(lorentz_i.aind().scoped(owner));
    let vector = admit(leaf("V", &["m:i"]));
    // A claimed pair takes its producer scope instead of a fresh dummy.
    for product in [
        claimed.try_mul(&vector).unwrap(),
        Value::try_mul_many([&claimed, &vector]).unwrap(),
        claimed.try_mul(&source).unwrap(),
        ProductPlan::Scalar.apply(&claimed, &vector).unwrap(),
        claimed.contract_ports(&vector, &[]).unwrap(),
    ] {
        let bindings = product.index_bindings().unwrap();
        assert!(
            bindings.flat_private().contains(&scoped),
            "{}",
            product.expression
        );
        assert!(
            bindings
                .private()
                .all(|key| key == scoped || key == self::key("m:i")),
            "{}",
            product.expression
        );
    }
    // An unclaimed operand meeting the producer scope takes a fresh dummy.
    let scoped_vector = admit(leaf_of("W", [scoped.to_atom()]));
    let product = claimed
        .try_mul(&vector)
        .unwrap()
        .try_mul(&scoped_vector)
        .unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&product, scoped);
}

#[test]
fn positional_ports_beside_renamed_pairs() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let open = lorentz.slot(PartialIndex::open(0));
    let positional = Value::from_produced_parts(
        head("O").add_arg(composition::port_atom(open)).finish() * pair("P", "Q", "i"),
        PartialStructure::from_logical_slots([open]),
    )
    .unwrap();
    let vector = admit(leaf("V", &["i"]));
    for product in [
        positional.try_mul(&vector).unwrap(),
        vector.try_mul(&positional).unwrap(),
        Value::try_mul_many([&positional, &vector]).unwrap(),
        Value::try_mul_many([&vector, &positional]).unwrap(),
    ] {
        test_support::assert_port_kept_beside_renamed_pair(&product, slot("i"));
        assert!(product.structure.has_unresolved_ports());
        assert_eq!(product.structure.logical_slots().len(), 2);
        assert_eq!(fresh_private(&product, &[&positional, &vector]).len(), 1);
    }
}

#[test]
fn disjoint_products_classify_no_bindings() {
    test_support::test_initialize();
    let fresh = || {
        [
            admit(pair("P", "Q", "i") * leaf("V", &["m:a"])),
            admit(pair("R", "S", "j") * leaf("W", &["m:a"])),
            admit(leaf("X", &["m:b"])),
        ]
    };
    let [x, y, z] = fresh();
    let product = x.try_mul(&y).unwrap();
    assert!(product.is_scalar());
    let [batch_x, batch_y, batch_z] = fresh();
    Value::try_mul_many([&batch_x, &batch_y, &batch_z]).unwrap();
    for value in [&x, &y, &batch_x, &batch_y, &batch_z] {
        assert!(value.work.index_bindings.get().is_none());
    }
    // A collision classifies only the factors retaining its key as a pair.
    let s = admit(pair("T", "U", "m:b"));
    Value::try_mul_many([&s, &x, &z]).unwrap();
    assert!(s.work.index_bindings.get().is_some());
    assert!(x.work.index_bindings.get().is_none());
    assert!(z.work.index_bindings.get().is_none());
}

#[test]
fn positional_batches_keep_public_ports_ambiguous() {
    test_support::test_initialize();
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let open = lorentz.slot(PartialIndex::open(0));
    let port = slot("m:i");
    // `C_{i,·}` beside `A_i B_i`: the named run would close `A_i B_i` into a
    // private pair before the positional factor sees it.
    let positional = Value::from_produced_parts(
        head("C")
            .add_arg(port.to_atom())
            .add_arg(composition::port_atom(open))
            .finish(),
        PartialStructure::from_logical_slots([
            port.rep().slot(PartialIndex::Explicit(port.aind())),
            open,
        ]),
    )
    .unwrap();
    let [a, b, c] = ["A", "B", "C"].map(|name| admit(leaf(name, &["m:i"])));
    let witness = |batch: [&Value; 3]| {
        let Err(TensorInferenceError::Composition(TensorCompositionError::Ambiguous(pairs))) =
            Value::try_mul_many(batch)
        else {
            panic!("three public uses of one name are ambiguous");
        };
        pairs
    };
    let named = witness([&a, &b, &c]);
    assert_eq!(witness([&a, &b, &positional]), named);
    // Witnesses flatten logical ports in factor order, including the
    // unresolved port of `C`.
    assert_eq!(
        witness([&positional, &a, &b]),
        [
            PortPair { left: 0, right: 2 },
            PortPair { left: 0, right: 3 }
        ]
    );
}

/// The rank-one leaves `Q_index` and compact `P` contracted inside `dot`, or
/// a compound metric `g`, which binds `index` privately with a single
/// written use.
fn single_use_bindings(index: SlotKey) -> [Atom; 2] {
    let compact = Minkowski {}.new_rep(4).to_lib().to_symbolic([]);
    let q = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::Q1");
    let p = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::P1");
    [SPENSO_TAG.dot, ETS.metric]
        .map(|head| function!(head, function!(q, index.to_atom()), function!(p, &compact)))
}

/// The single renamed binding of `product` and its `kind` of
/// [`single_use_bindings`] written with that dummy.
fn renamed_single_use(product: &Value, sources: &[&Value], kind: usize) -> Atom {
    let [fresh] = fresh_private(product, sources)[..] else {
        panic!("one renamed binding in {}", product.expression);
    };
    single_use_bindings(fresh)[kind].clone()
}

#[test]
fn single_use_private_bindings_are_renamed() {
    test_support::test_initialize();
    let port = slot("m:i");
    for (kind, d) in single_use_bindings(port).into_iter().enumerate() {
        let d = admit(d);
        assert_bindings(&d, &[], &["m:i"], &[]);
        assert_eq!(d.live_index_counts().unwrap().count(port), 1);
        let [v, w] = ["V", "W"].map(|name| admit(leaf(name, &["m:i"])));
        let products = [d.try_mul(&v).unwrap(), v.try_mul(&d).unwrap()];
        // A holder exposing the key as a port is never classified.
        assert!(v.work.index_bindings.get().is_none());
        for product in &products {
            test_support::assert_port_kept_beside_renamed_pair(product, port);
            let renamed = renamed_single_use(product, &[&d, &v], kind);
            assert_eq!(product.expression, renamed * &v.expression);
        }
        // Equal private bindings meet: the right operand's dummy moves.
        let square = d.try_mul(&d).unwrap();
        assert!(square.is_scalar());
        let renamed = renamed_single_use(&square, &[&d], kind);
        assert_eq!(square.expression, &d.expression * renamed);
        // A batch contracts the ports around the renamed binding.
        for product in [
            Value::try_mul_many([&d, &v, &w]).unwrap(),
            d.try_mul(&v).unwrap().try_mul(&w).unwrap(),
        ] {
            assert!(product.is_scalar());
            assert_eq!(test_support::written_uses(&product, port), 2);
            let renamed = renamed_single_use(&product, &[&d, &v, &w], kind);
            assert_eq!(product.expression, renamed * &v.expression * &w.expression);
        }
    }
}

/// [`single_use_bindings`] and the explicit two-use inner product
/// `dot(P_index, Q_index)`, each a closed scalar which powers leave
/// unbracketed.
fn unbracketed_closed_scalars(index: SlotKey) -> [Atom; 3] {
    let p = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::P2");
    let q = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::Q2");
    let [compact, metric] = single_use_bindings(index);
    let explicit = function!(
        SPENSO_TAG.dot,
        function!(p, index.to_atom()),
        function!(q, index.to_atom())
    );
    [compact, metric, explicit]
}

#[test]
fn reopened_unbracketed_scalars_are_freshened() {
    test_support::test_initialize();
    let port = slot("m:i");
    let [two, minus_one] = [2, -1].map(|n| admit(Atom::num(n)));
    let v = admit(leaf("V", &["m:i"]));
    let outside = admit(pair("R", "S", "m:i"));
    for d in unbracketed_closed_scalars(port) {
        let d = admit(d);
        let uses = d.live_index_counts().unwrap().count(port);
        let square = d.try_pow(&two).unwrap();
        let inverse = d.try_pow(&minus_one).unwrap();
        let reopened = [
            square.try_mul(&inverse).unwrap(),
            inverse.try_pow(&minus_one).unwrap(),
        ];
        for value in &reopened {
            assert_eq!(value.expression, d.expression);
            let history = value.live_index_counts().unwrap();
            assert_eq!(history.count(port), uses, "{}", value.expression);
            let product = value.try_mul(&v).unwrap();
            test_support::assert_port_kept_beside_renamed_pair(&product, port);
        }
        for product in [
            square.try_mul(&v).unwrap().try_mul(&inverse).unwrap(),
            Value::try_mul_many([&square, &v, &inverse]).unwrap(),
            Value::try_mul_many([&inverse, &v, &square]).unwrap(),
        ] {
            test_support::assert_port_kept_beside_renamed_pair(&product, port);
        }
        for product in [
            square.try_mul(&outside).unwrap().try_mul(&inverse).unwrap(),
            Value::try_mul_many([&square, &outside, &inverse]).unwrap(),
        ] {
            assert!(product.is_scalar());
            // One binding keeps `i` and the other moved apart.
            assert_eq!(
                test_support::written_uses(&product, port),
                2,
                "{}",
                product.expression
            );
            let closed = product.try_mul(&v).unwrap();
            test_support::assert_port_kept_beside_renamed_pair(&closed, port);
        }
    }
}

#[test]
fn renaming_reaches_bindings_exposed_by_merged_spellings() {
    test_support::test_initialize();
    let head = symbol!("binding_tests::h", tags = [SPENSO_TAG.index.clone()]);
    let h = Minkowski {}
        .new_rep(4)
        .to_lib()
        .slot(AbstractIndex::Named(head.into(), 7, 0));
    let j = slot("m:j");
    let summand = |local| {
        leaf_of("A", [named_slot(local)])
            * leaf_of("R", [j.to_atom()])
            * leaf_of("S", [j.to_atom()])
    };
    // `j` is scoped in each summand and absent from the history until
    // renaming `h` merges the summands of `h(7)` and `h(7,0)`.
    let x = admit(leaf_of("B", [named_slot(None)]) * (summand(None) + summand(Some(0))));
    assert_keys(&x, vec![], vec![h], vec![key("m:j")]);
    assert_eq!(x.live_index_counts().unwrap().count(j), 0);
    let v = admit(leaf_of("V", [named_slot(None), j.to_atom()]));
    // Reopening `x` from its powers freshens `h` inside the reopened scope,
    // which exposes `j` beside the port `j` of `v` in turn.
    let square = x.try_pow(&admit(Atom::num(2))).unwrap();
    let inverse = x.try_pow(&admit(Atom::num(-1))).unwrap();
    for product in [
        x.try_mul(&v).unwrap(),
        v.try_mul(&x).unwrap(),
        Value::try_mul_many([&x, &v]).unwrap(),
        Value::try_mul_many([&v, &x]).unwrap(),
        Value::try_mul_many([&square, &inverse, &v]).unwrap(),
        square.try_mul(&v).unwrap().try_mul(&inverse).unwrap(),
    ] {
        assert_eq!(product.structure.logical_slots().len(), 2);
        for port in [h, j] {
            test_support::assert_port_kept_beside_renamed_pair(&product, port);
        }
        let bindings = product.index_bindings().unwrap();
        assert_eq!(bindings.flat_private().len(), 2, "{}", product.expression);
        assert_eq!(fresh_private(&product, &[&x, &v]).len(), 2);
    }
}

/// A Lorentz matrix with unresolved ports and the private pair `P_i Q_i`.
fn matrix_with_pair(name: &str) -> Value {
    let lorentz = Minkowski {}.new_rep(4).to_lib();
    let [input, output] = [0, 1].map(|axis| lorentz.slot(PartialIndex::open(axis)));
    Value::from_produced_parts(
        head(name)
            .add_arg(composition::port_atom(input))
            .add_arg(composition::port_atom(output))
            .finish()
            * pair("P", "Q", "m:i"),
        PartialStructure::from_logical_slots([input, output]),
    )
    .unwrap()
}

/// The logical position of the explicit port `spec` of `value`.
fn position(value: &Value, spec: &str) -> usize {
    let port = slot(spec);
    value
        .structure
        .logical_slots()
        .iter()
        .position(|slot| *slot == port.rep().slot(PartialIndex::Explicit(port.aind())))
        .expect("an explicit port")
}

#[test]
fn explicit_compositions_rename_private_dummies() {
    test_support::test_initialize();
    let port = slot("m:i");
    let pair_with_port = admit(leaf("A", &["m:a"]) * pair("P", "Q", "m:i"));
    let spectator = admit(leaf("B", &["m:a", "m:i"]));
    let a = [&pair_with_port, &spectator].map(|value| position(value, "m:a"));
    let contracted = [
        pair_with_port
            .contract_ports(
                &spectator,
                &[PortPair {
                    left: a[0],
                    right: a[1],
                }],
            )
            .unwrap(),
        spectator
            .contract_ports(
                &pair_with_port,
                &[PortPair {
                    left: a[1],
                    right: a[0],
                }],
            )
            .unwrap(),
        ProductPlan::Contract(vec![PortPair {
            left: a[0],
            right: a[1],
        }])
        .apply(&pair_with_port, &spectator)
        .unwrap(),
        ProductPlan::Scalar
            .apply(&admit(pair("P", "Q", "m:i")), &admit(leaf("V", &["m:i"])))
            .unwrap(),
    ];
    for product in &contracted {
        test_support::assert_port_kept_beside_renamed_pair(product, port);
        assert_eq!(fresh_private(product, &[&pair_with_port]).len(), 1);
    }
    // Selected wiring stays strict: unequal explicit ports never contract.
    assert!(matches!(
        pair_with_port.contract_ports(
            &spectator,
            &[PortPair {
                left: a[0],
                right: position(&spectator, "m:i")
            }]
        ),
        Err(TensorCompositionError::UnequalExplicitIndices { .. })
    ));

    // Both operands bind `i` privately: the right operand's dummy moves.
    let dotted = admit(leaf("C", &["m:a"]) * pair("R", "S", "m:i"));
    let scalar = pair_with_port.dot(&dotted).unwrap();
    let [left, right] = [&pair_with_port, &dotted].map(|value| value.structure.logical_slots());
    assert_eq!((left.len(), right.len()), (1, 1));
    assert!(scalar.is_scalar());
    assert_eq!(test_support::written_uses(&scalar, port), 2);
    assert_eq!(fresh_private(&scalar, &[&pair_with_port, &dotted]).len(), 1);

    let [m, n] = ["M", "N"].map(matrix_with_pair);
    let channel = MatrixChannel {
        input: 0,
        output: 1,
    };
    let chained = [
        m.compose(&n, channel, channel).unwrap(),
        ProductPlan::Compose(channel, channel)
            .apply(&m, &n)
            .unwrap(),
        Value::chain(slot("m:a"), slot("m:b"), &[m.clone(), n.clone()]).unwrap(),
    ];
    for product in &chained {
        assert_eq!(product.structure.logical_slots().len(), 2);
        assert_eq!(test_support::written_uses(product, port), 2);
        assert_eq!(fresh_private(product, &[&m]).len(), 1);
    }
    // A chain endpoint is public, so the factor's pair moves apart from it.
    let ended = Value::chain(port, slot("m:b"), slice::from_ref(&m)).unwrap();
    test_support::assert_port_kept_beside_renamed_pair(&ended, port);
}

#[test]
fn renaming_reaches_bindings_exposed_by_merged_summands() {
    test_support::test_initialize();
    let head = symbol!("binding_tests::h", tags = [SPENSO_TAG.index.clone()]);
    let h = Minkowski {}
        .new_rep(4)
        .to_lib()
        .slot(AbstractIndex::Named(head.into(), 7, 0));
    let j = slot("m:j");
    let [single_use, _] = single_use_bindings(j);
    // A checked rewrite records only the live identities of its payload, so
    // the summands scope `j`, whether from the pair `R_j S_j` or the single
    // use `dot(Q_j, P)`. Renaming `h` merges the summands and exposes that
    // binding, and renaming reaches it.
    for binding in [single_use, pair("R", "S", "m:j")] {
        let summand = |local| leaf_of("A", [named_slot(local)]) * &binding;
        let payload = leaf_of("B", [named_slot(None)]) * (summand(None) + summand(Some(0)));
        let source = admit(binding.clone());
        let live = source.with_checked_expression(payload).unwrap();
        assert_eq!(live.live_index_counts().unwrap().count(j), 0);
        let v = admit(leaf_of("V", [named_slot(None), j.to_atom()]));
        {
            let x = live;
            assert_keys(&x, vec![], vec![h], vec![key("m:j")]);
            for product in [
                x.try_mul(&v).unwrap(),
                v.try_mul(&x).unwrap(),
                Value::try_mul_many([&x, &v]).unwrap(),
                Value::try_mul_many([&v, &x]).unwrap(),
            ] {
                assert_eq!(product.structure.logical_slots().len(), 2);
                for port in [h, j] {
                    test_support::assert_port_kept_beside_renamed_pair(&product, port);
                }
                assert_eq!(fresh_private(&product, &[&x, &v]).len(), 2);
            }
        }
    }

    // Split-written path: freshening `i` and `h` simultaneously splits
    // `S_i dot(Q_i, P)` and exposes `R_j S_j` without double-counting the
    // `j` pair.
    let i = slot("m:i");
    let [dot_i, _] = single_use_bindings(i);
    let shared_i = leaf_of("S", [i.to_atom()]) * dot_i;
    let pair_j = pair("R", "S", "m:j");
    let summand = |local| leaf_of("A", [named_slot(local)]) * &pair_j;
    let split_payload =
        &shared_i * leaf_of("B", [named_slot(None)]) * (summand(None) + summand(Some(0)));
    let retained_ihj = admit(
        &shared_i * leaf_of("B", [named_slot(None)]) * leaf_of("A", [named_slot(None)]) * &pair_j,
    );
    let split_x = retained_ihj.with_checked_expression(split_payload).unwrap();
    let v_ihj = admit(leaf_of("V", [i.to_atom(), named_slot(None), j.to_atom()]));
    let split_product = split_x.try_mul(&v_ihj).unwrap();
    assert_eq!(split_product.structure.logical_slots().len(), 2);
    for port in [h, j] {
        test_support::assert_port_kept_beside_renamed_pair(&split_product, port);
    }
    assert_eq!(fresh_private(&split_product, &[&split_x, &v_ihj]).len(), 3);

    // Simultaneous split-written freshening and sum cancellation to zero keeps
    // the nominal `h` port, while the contracted `i` is dead and free again.
    let cancel_payload = &shared_i
        * leaf_of("B", [named_slot(None)])
        * (leaf_of("A", [named_slot(None)]) - leaf_of("A", [named_slot(Some(0))]));
    let cancel_x = admit(cancel_payload);
    let v_ih = admit(leaf_of("V", [i.to_atom(), named_slot(None)]));
    let cancelled = cancel_x.try_mul(&v_ih).unwrap();
    assert!(cancelled.is_zero());
    assert_eq!(cancelled.structure.slots().unwrap(), vec![h]);
    let history = cancelled.live_index_counts().unwrap();
    assert_eq!(history.count(i), 0);
    assert_eq!(history.count(h), 1);
    let third_i = admit(leaf_of("U", [i.to_atom()]));
    let continued = cancelled.try_mul(&third_i).unwrap();
    assert!(continued.is_zero());
    assert_eq!(
        sorted(continued.structure.slots().unwrap()),
        sorted(vec![h, i])
    );
}

/// `S_i` beside the single-use binding of `i` of [`single_use_bindings`], and
/// the compound metric of a rank-two `T(i, P)` and `Q_i`, each exposing the
/// public port `i` while binding `i` privately inside the consuming call.
fn ports_beside_single_use(index: SlotKey) -> [Atom; 3] {
    let compact = Minkowski {}.new_rep(4).to_lib().to_symbolic([]);
    let q = SPENSO_TAG.rank_one_tensor_symbol("binding_tests::Q1");
    let [dot, metric] = single_use_bindings(index);
    let s = leaf_of("S", [index.to_atom()]);
    [
        &s * dot,
        &s * metric,
        function!(
            ETS.metric,
            leaf_of("T", [index.to_atom(), compact]),
            function!(q, index.to_atom())
        ),
    ]
}

#[test]
fn private_bindings_beside_an_equal_port_are_renamed() {
    test_support::test_initialize();
    let port = slot("m:i");
    let u = admit(leaf("U", &["m:i"]));
    for source in ports_beside_single_use(port) {
        let x = admit(source);
        assert_eq!(x.structure.logical_slots().len(), 1);
        assert_eq!(x.live_index_counts().unwrap().count(port), 2);
        for product in [
            x.try_mul(&u).unwrap(),
            u.try_mul(&x).unwrap(),
            Value::try_mul_many([&x, &u]).unwrap(),
        ] {
            assert!(product.is_scalar(), "{}", product.expression);
            // The public ports `i` contract; only the consumed operand moves.
            assert_eq!(test_support::written_uses(&product, port), 2);
            let history = product.live_index_counts().unwrap();
            assert_eq!(history.count(port), 2, "{}", product.expression);
            let [fresh] = fresh_private(&product, &[&x, &u])[..] else {
                panic!("one renamed binding in {}", product.expression);
            };
            assert_eq!(history.count(fresh), 1);
            assert_eq!(test_support::written_uses(&product, fresh), 1);
        }
        // Both factors bind `i` beside their port: each binding moves, and
        // the equal ports `S_i` contract as the power `S_i^2`.
        let square = x.try_mul(&x).unwrap();
        assert!(square.is_scalar(), "{}", square.expression);
        let history = square.live_index_counts().unwrap();
        assert_eq!(history.count(port), 2, "{}", square.expression);
        assert_eq!(fresh_private(&square, &[&x]).len(), 2);
    }
}

#[test]
fn port_contractions_classify_no_bindings() {
    test_support::test_initialize();
    let [a, b] = ["A", "B"].map(|name| admit(leaf(name, &["m:i"])));
    assert!(a.try_mul(&b).unwrap().is_scalar());
    assert!(Value::try_mul_many([&a, &b, &admit(leaf("C", &["m:j"]))]).is_ok());
    assert!(a.work.index_bindings.get().is_none());
    assert!(b.work.index_bindings.get().is_none());
}

#[test]
fn renaming_beside_a_bare_slot_keeps_its_reservation() {
    test_support::test_initialize();
    let port = slot("m:i");
    let bare = port.to_atom();
    for (kind, binding) in single_use_bindings(port).into_iter().enumerate() {
        let x = admit(&bare * &binding);
        assert_eq!(x.live_index_counts().unwrap().count(port), 2);
        let v = admit(leaf("V", &["m:i"]));
        for product in [
            x.try_mul(&v).unwrap(),
            v.try_mul(&x).unwrap(),
            Value::try_mul_many([&x, &v]).unwrap(),
        ] {
            let [fresh] = fresh_private(&product, &[&x, &v])[..] else {
                panic!("one renamed binding in {}", product.expression);
            };
            assert_eq!(
                product.expression,
                &bare * &single_use_bindings(fresh)[kind] * &v.expression
            );
            assert_eq!(product.index_bindings().unwrap().ports(), keys(&["m:i"]));
            // The bare literal keeps its reservation of `i` beside the port;
            // only the renamed binding moves to the dummy.
            let history = product.live_index_counts().unwrap();
            assert_eq!(history.count(port), 2, "{}", product.expression);
            assert_eq!(history.count(fresh), 1);
            // A further port meets the retained bare reservation and the
            // port, so a third use of `i` stays ambiguous.
            let w = admit(leaf("W", &["m:i"]));
            assert!(product.try_mul(&w).is_err());
        }
        // Freshening alone splits the history exactly.
        let (freshened, _) = freshen_all(&x);
        let fresh = fresh_index(&x, &freshened, "m:i");
        let fresh = key("m:i").rep().slot(fresh);
        assert_eq!(
            freshened.expression,
            &bare * &single_use_bindings(fresh)[kind]
        );
        let history = freshened.live_index_counts().unwrap();
        assert_eq!(history.count(port), 1);
        assert_eq!(history.count(fresh), 1);
        // A pair of `i` meets the bare reservation and is renamed apart.
        let pair = admit(pair("P", "Q", "m:i"));
        let product = freshened.try_mul(&pair).unwrap();
        assert!(product.is_scalar());
        assert_eq!(test_support::written_uses(&product, port), 1);
    }
}

#[test]
fn claimed_exponents_keep_bare_scalar_literals_opaque() {
    test_support::test_initialize();
    let owner = symbol!("binding_tests::exponent_owner");
    let x = Atom::var(symbol!("binding_tests::x"));
    let bare = slot("m:i").to_atom();
    let v_i = admit(leaf("V", &["m:i"]));
    let scoped = |spec: &str| {
        let written = slot(spec);
        written.rep().slot(written.aind().scoped(owner))
    };
    // A tensor-free power keeps its literal: it binds nothing.
    let literal = admit(x.pow(&bare)).claim_private_indices(owner).unwrap();
    for product in [
        literal.try_mul(&v_i).unwrap(),
        v_i.try_mul(&literal).unwrap(),
        Value::try_mul_many([&literal, &v_i]).unwrap(),
    ] {
        assert_eq!(
            product.expression,
            x.pow(&bare) * &v_i.expression,
            "{}",
            product.expression
        );
        assert_eq!(test_support::written_uses(&product, scoped("m:i")), 0);
    }
    // A closed pair inside the exponent keeps its owner beside the literal.
    let mixed = admit(x.pow(&bare * pair("P", "Q", "m:j")))
        .claim_private_indices(owner)
        .unwrap();
    let product = mixed.try_mul(&v_i).unwrap();
    assert!(
        product.expression.contains(bare.as_view()),
        "{}",
        product.expression
    );
    assert_eq!(test_support::written_uses(&product, scoped("m:i")), 0);
    let w_j = admit(leaf("W", &["m:j"]));
    let product = mixed.try_mul(&w_j).unwrap();
    assert!(
        product.expression.contains(bare.as_view()),
        "{}",
        product.expression
    );
    assert_eq!(test_support::written_uses(&product, scoped("m:i")), 0);
    assert_eq!(test_support::written_uses(&product, scoped("m:j")), 2);
    test_support::assert_port_kept_beside_renamed_pair(&product, slot("m:j"));
}

#[test]
fn standalone_bare_slot_participates_in_tensor_product_hygiene_and_validation() {
    test_support::test_initialize();
    let bare = slot("m:i").to_atom();
    let bare_scalar = admit(bare.clone());
    let contracted = admit(pair("P", "Q", "m:i"));
    for product in [
        bare_scalar.try_mul(&contracted).unwrap(),
        contracted.try_mul(&bare_scalar).unwrap(),
        Value::try_mul_many([&bare_scalar, &contracted]).unwrap(),
        contracted.try_scale(&bare).unwrap(),
    ] {
        assert!(product.is_scalar());
        assert!(product.expression.contains(bare.as_view()));
        assert!(Value::infer(product.expression.clone()).is_ok());
        assert_eq!(test_support::written_uses(&product, slot("m:i")), 1);
    }

    let v_i = admit(leaf("V", &["m:i"]));
    let w_i = admit(leaf("W", &["m:i"]));
    assert!(matches!(
        Value::try_mul_many([&bare_scalar, &v_i, &w_i]),
        Err(TensorInferenceError::Composition(
            super::TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. }
        ))
    ));
    let left_pair = bare_scalar.try_mul(&v_i).unwrap();
    assert!(matches!(
        left_pair.try_mul(&w_i),
        Err(TensorInferenceError::Composition(
            super::TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. }
        ))
    ));

    let broadcast = symbol!(
        "binding_tests::bare_overflow_broadcast",
        tags = [SPENSO_TAG.broadcast.clone()]
    );
    let triple_bare = admit(
        FunctionBuilder::new(broadcast)
            .add_arg(bare.clone())
            .add_arg(bare.clone())
            .add_arg(bare)
            .finish(),
    );
    let v_j = admit(leaf("V", &["m:j"]));
    assert!(matches!(
        triple_bare.try_mul(&v_j),
        Err(TensorInferenceError::Composition(
            super::TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. }
        ))
    ));
    assert!(matches!(
        Value::try_mul_many([&triple_bare, &v_j]),
        Err(TensorInferenceError::Composition(
            super::TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. }
        ))
    ));
}

#[test]
fn expanding_keeps_bare_scalar_slots_literal_beside_ports() {
    test_support::test_initialize();
    let bare = slot("m:i").to_atom();
    let x = Atom::var(symbol!("binding_tests::expand_bare_x"));
    let v_i = leaf("V", &["m:i"]);
    let product = admit(&v_i * (&bare * pair("P", "Q", "m:j") + &x));
    let expanded = product.expanded(None, false).unwrap();
    assert_eq!(
        expanded.expression,
        &v_i * &bare * pair("P", "Q", "m:j") + &v_i * &x
    );
    assert!(Value::infer(expanded.expression.clone()).is_ok());
}

#[test]
fn dimension_mapping_callback_does_not_reseed_stale_outer_bindings() {
    test_support::test_initialize();
    let head = symbol!(
        "binding_tests::dim_callback_scalar",
        tags = [SPENSO_TAG.tensor.clone()],
        norm = |view, out| {
            let symbolica::atom::AtomView::Fun(fun) = view else {
                return;
            };
            let mut args = fun.iter();
            let (Some(first), Some(second), None) = (args.next(), args.next(), args.next()) else {
                return;
            };
            let rep6 = Minkowski {}.new_rep(6).to_lib();
            let i_slot = rep6
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(7101))
                .to_atom();
            let j_slot = rep6
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(7102))
                .to_atom();
            if first == i_slot.as_view() && second == i_slot.as_view() {
                **out = FunctionBuilder::new(fun.get_symbol())
                    .add_arg(&j_slot)
                    .add_arg(&j_slot)
                    .finish();
            }
        }
    );
    let rep4 = Minkowski {}.new_rep(4).to_lib();
    let rep6 = Minkowski {}.new_rep(6).to_lib();
    let i4 = rep4
        .slot::<AbstractIndex, _>(AbstractIndex::Normal(7101))
        .to_atom();
    let j6 = rep6
        .slot::<AbstractIndex, _>(AbstractIndex::Normal(7102))
        .to_atom();
    let source = admit(
        FunctionBuilder::new(head)
            .add_arg(&i4)
            .add_arg(&i4)
            .finish(),
    );
    // Warm the outer bindings cache before mapping 4 -> 6.
    assert_eq!(source.outer_bindings().unwrap().flat().len(), 1);
    let mapped = source
        .map_representation_dimensions(|rep, dim| {
            if rep == rep4.rep && dim == Atom::num(4).as_view() {
                Atom::num(6)
            } else {
                dim.to_owned()
            }
        })
        .unwrap();
    let v_j = admit(
        FunctionBuilder::new(SPENSO_TAG.tensor_symbol("binding_tests::dim_callback_v"))
            .add_arg(&j6)
            .finish(),
    );
    let product = mapped.try_mul(&v_j).unwrap();
    assert_eq!(product.rank(), 1);
    assert!(Value::infer(product.expression.clone()).is_ok());
}

#[test]
fn produced_expression_collapsing_powered_summand_passes_debug_bound() {
    test_support::test_initialize();
    let x = Atom::var(symbol!("binding_tests::powered_collapse_x"));
    let v_i_sq = leaf("V", &["m:i"]).pow(Atom::num(2));
    let source = admit(&x + &v_i_sq);
    let collapsed = source.with_algebra_result(v_i_sq.clone()).unwrap();
    assert_eq!(collapsed.expression, v_i_sq);
    assert!(collapsed.is_scalar());

    // Non-self-dual colour pair collapse must also preserve base/dual variance.
    let color_pair = leaf("P", &["i"]) * leaf("Q", &["~i"]);
    let color_source = admit(&x + &color_pair);
    let color_collapsed = color_source
        .with_algebra_result(color_pair.clone())
        .unwrap();
    assert_eq!(color_collapsed.expression, color_pair);
    assert!(color_collapsed.is_scalar());
}

#[test]
fn expanding_bare_slot_sum_freshens_colliding_sibling_pair() {
    test_support::test_initialize();
    let bare = slot("m:i").to_atom();
    let x = Atom::var(symbol!("binding_tests::expand_bare_pair_x"));
    let product = admit((&bare + &x) * pair("P", "Q", "m:i"));
    let expanded = product.expanded(None, false).unwrap();
    assert!(expanded.is_scalar());
    assert!(expanded.expression.contains(bare.as_view()));
    assert!(Value::infer(expanded.expression.clone()).is_ok());

    // A bare sibling beside a public port must NOT be treated as a contracted
    // pair: expanding `(b + x) * b * V_i` keeps the public port `V_i` fixed.
    let v_i = leaf("V", &["m:i"]);
    let bare_and_port = admit((&bare + &x) * &bare * &v_i);
    let expanded_port = bare_and_port.expanded(None, false).unwrap();
    assert_eq!(expanded_port.structure, bare_and_port.structure);
    assert_eq!(
        expanded_port.expression,
        bare.pow(Atom::num(2)) * &v_i + &x * &bare * &v_i
    );
    assert!(Value::infer(expanded_port.expression.clone()).is_ok());

    // A contraction spanning a distributing tensor sum `(P_i + R_i) * Q_i`
    // beside `(b + x)` must be freshened across all factors of the product.
    let spanning =
        admit((&bare + &x) * (leaf("P", &["m:i"]) + leaf("R", &["m:i"])) * leaf("Q", &["m:i"]));
    let expanded_spanning = spanning.expanded(None, false).unwrap();
    assert!(expanded_spanning.is_scalar());
    assert!(expanded_spanning.expression.contains(bare.as_view()));
    assert!(Value::infer(expanded_spanning.expression.clone()).is_ok());

    // A nested hidden bare slot inside a sum that also exports the port key
    // (`((b + x) * P_i + R_i) * Q_i`) must also freshen the private pair.
    let nested =
        admit(((&bare + &x) * leaf("P", &["m:i"]) + leaf("R", &["m:i"])) * leaf("Q", &["m:i"]));
    let expanded_nested = nested.expanded(None, false).unwrap();
    assert!(expanded_nested.is_scalar());
    assert!(expanded_nested.expression.contains(bare.as_view()));
    assert!(Value::infer(expanded_nested.expression.clone()).is_ok());

    // Same-orientation non-self-dual public colour ports cannot be renamed;
    // distributing a hidden bare slot of the same key onto them is rejected.
    let bare_color = slot("i").to_atom();
    let same_orientation = admit((&bare_color + &x) * leaf("V", &["i"]) * leaf("W", &["i"]));
    assert!(same_orientation.expanded(None, false).is_err());

    // Raised scalar sums containing a bare slot must still recognize the sum
    // as closed and freshen any colliding contracted pair regardless of term
    // order (both same-key `(b + P_i Q_i)^3` and distinct-key `(b + P_j Q_j)^3`).
    for (pair_label, power) in [("m:i", 2), ("m:i", 3), ("m:j", 3)] {
        let raised = admit((&bare + pair("P", "Q", pair_label)).pow(Atom::num(power)));
        let expanded_raised = raised.expanded(None, false).unwrap();
        assert!(expanded_raised.is_scalar());
        assert!(expanded_raised.expression.contains(bare.as_view()));
        assert!(Value::infer(expanded_raised.expression.clone()).is_ok());
    }

    // Squaring an open self-dual sum with a hidden bare slot of the same key
    // (`((b + x) * P_i + R_i)^2`) contracts `i` across the two copies, so `i`
    // must be freshened while keeping `b` fixed. Non-self-dual open squares
    // are rejected at admission.
    let open_square =
        admit(((&bare + &x) * leaf("P", &["m:i"]) + leaf("R", &["m:i"])).pow(Atom::num(2)));
    let expanded_square = open_square.expanded(None, false).unwrap();
    assert!(expanded_square.is_scalar());
    assert!(expanded_square.expression.contains(bare.as_view()));
    assert!(Value::infer(expanded_square.expression.clone()).is_ok());

    assert!(
        Value::infer(
            ((&bare_color + &x) * leaf("V", &["i"]) + leaf("W", &["i"])).pow(Atom::num(2))
        )
        .is_err()
    );

    // An independent outer public port `V_i` must not prevent freshening a
    // closed denominator's colliding contraction or open-sum square.
    let denom_square = admit(
        &v_i / (Atom::one()
            + ((&bare + &x) * leaf("P", &["m:i"]) + leaf("R", &["m:i"])).pow(Atom::num(2))),
    );
    let expanded_denom_square = denom_square.expanded(None, false).unwrap();
    assert_eq!(expanded_denom_square.structure, denom_square.structure);
    assert!(expanded_denom_square.expression.contains(bare.as_view()));
    assert!(Value::infer(expanded_denom_square.expression.clone()).is_ok());

    let denom_product = admit(&v_i / (Atom::one() + (&bare + &x) * pair("P", "Q", "m:i")));
    let expanded_denom_product = denom_product.expanded(None, false).unwrap();
    assert_eq!(expanded_denom_product.structure, denom_product.structure);
    assert!(expanded_denom_product.expression.contains(bare.as_view()));
    assert!(Value::infer(expanded_denom_product.expression.clone()).is_ok());
}

#[test]
fn unified_rust_arithmetic_api_covers_partial_and_indexed_tensors() {
    use spenso::algebra::ScalarMul;
    test_support::test_initialize();
    let v_a = admit(leaf("V", &["m:a"]));
    let w_a = admit(leaf("W", &["m:a"]));
    let two = admit(Atom::num(2));
    let x = Atom::var(symbol!("binding_tests::unified_arith_x"));

    // PartialStructure named methods + std::ops (+, -, *, /, unary - on &T and T)
    assert_eq!((&v_a + &w_a).unwrap(), v_a.try_add(&w_a).unwrap());
    assert_eq!((&v_a - &w_a).unwrap(), v_a.try_sub(&w_a).unwrap());
    assert_eq!((&v_a * &w_a).unwrap(), v_a.try_mul(&w_a).unwrap());
    assert_eq!((&v_a / &two).unwrap(), v_a.try_div(&two).unwrap());
    assert_eq!(-&v_a, v_a.try_neg().unwrap());
    assert_eq!(-v_a.clone(), v_a.try_neg().unwrap());
    assert_eq!(v_a.try_pow_int(2).unwrap(), v_a.try_pow(&two).unwrap());
    assert_eq!(
        v_a.try_scale(&x).unwrap(),
        v_a.try_mul(&admit(x.clone())).unwrap()
    );
    assert_eq!(v_a.scalar_mul(&x).unwrap(), v_a.try_scale(&x).unwrap());
    // Non-panicking ScalarMul returns None for a non-scalar factor.
    assert!(v_a.scalar_mul(&leaf("W", &["m:a"])).is_none());

    // Batch sum (empty -> scalar 0, single, multi, cancellation, owned private scopes)
    let empty_sum: Value = SymbolicTensor::try_add_many([]).unwrap();
    assert!(empty_sum.is_zero() && empty_sum.is_scalar());
    assert_eq!(SymbolicTensor::try_add_many([&v_a]).unwrap(), v_a);
    assert_eq!(
        SymbolicTensor::try_add_many([&v_a, &w_a, &v_a]).unwrap(),
        v_a.try_add(&w_a).unwrap().try_add(&v_a).unwrap()
    );
    let cancelled = SymbolicTensor::try_add_many([&v_a, &(-&v_a)]).unwrap();
    assert!(cancelled.is_zero() && cancelled.rank() == 1);
    let scope_a = symbol!("binding_tests::add_many_a");
    let scope_b = symbol!("binding_tests::add_many_b");
    let owned_a = admit(pair("P", "Q", "m:i"))
        .claim_private_indices(scope_a)
        .unwrap();
    let owned_b = admit(pair("R", "S", "m:i"))
        .claim_private_indices(scope_b)
        .unwrap();
    assert_eq!(
        SymbolicTensor::try_add_many([&owned_a, &owned_b]).unwrap(),
        owned_a.try_add(&owned_b).unwrap()
    );

    // Unadmitted carrier rejected by checked arithmetic entrypoints
    let mut unadmitted = v_a.clone();
    unadmitted.invalidate_proofs();
    assert!(unadmitted.try_neg().is_err());
    assert!(unadmitted.try_div(&two).is_err());

    // Negation of a named leaf with reversed logical axes publishes the
    // canonicalized root interface matching `structure` for both owned and &T.
    let reversed = SymbolicTensor::from_declared_parts(
        leaf("T", &["m:b", "m:a"]),
        PartialStructure::from_logical_slots([
            slot("m:b")
                .rep()
                .slot(PartialIndex::Explicit(slot("m:b").aind())),
            slot("m:a")
                .rep()
                .slot(PartialIndex::Explicit(slot("m:a").aind())),
        ]),
    )
    .unwrap();
    for negated in [-&reversed, -reversed.clone()] {
        assert_eq!(
            negated
                .proofs
                .retained_interface(negated.expression.as_view()),
            Some(negated.structure.clone())
        );
    }

    // Negative even power of an explicit rank-one tensor preserves private
    // producer ownership on untouched closed scalars.
    let inv_scope = symbol!("binding_tests::inv_pow_owner");
    let ranked_with_owner = admit(leaf("V", &["m:a"]) * (Atom::one() + pair("P", "Q", "m:i")))
        .claim_private_indices(inv_scope)
        .unwrap();
    let inv_sq = ranked_with_owner.try_pow_int(-2).unwrap();
    assert!(inv_sq.is_scalar());
    assert_eq!(
        inv_sq
            .proofs
            .private_owners
            .as_ref()
            .and_then(|owners| owners.owner_of(key("m:i"))),
        Some(inv_scope)
    );

    // Symmetric IndexedStructure API (all borrowing, same names, std::ops, batch sum/mul)
    let iv = SymbolicTensor::<IndexedStructure>::infer_indexed(leaf("V", &["m:a"])).unwrap();
    let iw = SymbolicTensor::<IndexedStructure>::infer_indexed(leaf("W", &["m:a"])).unwrap();
    let itwo = SymbolicTensor::<IndexedStructure>::infer_indexed(Atom::num(2)).unwrap();
    assert_eq!((&iv + &iw).unwrap(), iv.try_add(&iw).unwrap());
    assert_eq!((&iv - &iw).unwrap(), iv.try_sub(&iw).unwrap());
    assert_eq!((&iv * &iw).unwrap(), iv.try_mul(&iw).unwrap());
    assert_eq!((&iv / &itwo).unwrap(), iv.try_div(&itwo).unwrap());
    assert_eq!(-&iv, iv.try_neg().unwrap());
    assert_eq!(iv.try_pow_int(2).unwrap(), iv.try_pow(&itwo).unwrap());
    assert_eq!(iv.try_scale(&x).unwrap(), iv.scalar_mul(&x).unwrap());
    assert!(iv.scalar_mul(&leaf("W", &["m:a"])).is_none());
    assert_eq!(
        SymbolicTensor::try_add_many([&iv, &iw]).unwrap(),
        iv.try_add(&iw).unwrap()
    );
    assert_eq!(
        SymbolicTensor::try_mul_many([&iv, &iw]).unwrap(),
        iv.try_mul(&iw).unwrap()
    );
}
