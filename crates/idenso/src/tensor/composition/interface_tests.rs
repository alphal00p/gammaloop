//! Public interface propagation: binary and batched named products, additive
//! matching, and isolated timings of interface work.

use super::{PortPair, ProductPlan, TensorCompositionError};
use crate::representations::ColorFundamental;
use crate::tensor::composition;
use crate::tensor::inference::InterfaceInference;
use crate::tensor::regions::AdmittedInterfaces;
use crate::tensor::{SymbolicTensor, TensorProofs};
use crate::test_support;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::{
    Euclidean, LibraryRep, Minkowski, RepName, Representation,
};
use spenso::structure::slot::IsAbstractSlot;
use spenso::structure::{Canonicalized, OrderedStructure, TensorStructure};
use std::hint;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};
use symbolica::atom::{Atom, AtomView, FunctionBuilder};
use symbolica::symbol;

type Value = SymbolicTensor<PartialStructure>;

fn colour() -> Representation<LibraryRep> {
    ColorFundamental {}.new_rep(3).cast()
}

fn lorentz() -> Representation<LibraryRep> {
    Minkowski {}.new_rep(4).cast()
}

fn symbolic(representation: Representation<LibraryRep>, name: &str) -> Representation<LibraryRep> {
    Representation {
        rep: representation.rep,
        dim: Dimension::Symbolic(symbol!(name).into()),
    }
}

fn index(name: &str) -> AbstractIndex {
    AbstractIndex::Symbol(symbol!(name).into())
}

fn named(representation: Representation<LibraryRep>, name: &str) -> PartialSlot {
    representation.slot(PartialIndex::Explicit(index(name)))
}

fn interface(slots: impl IntoIterator<Item = PartialSlot>) -> PartialStructure {
    PartialStructure::from_logical_slots(slots)
}

fn leaf(head: &str, slots: &[PartialSlot]) -> Value {
    let atom = slots
        .iter()
        .fold(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("interface_tests::{head}"))),
            |builder, slot| {
                let PartialIndex::Explicit(index) = slot.aind else {
                    unreachable!("leaves use explicit ports");
                };
                builder.add_arg(slot.rep().slot::<AbstractIndex, _>(index).to_atom())
            },
        )
        .finish();
    Value::infer(atom).unwrap()
}

/// The binary product interface as `multiply` derives it.
fn binary_interface(left: &Value, right: &Value) -> PartialStructure {
    if Value::interface_is_named(&left.structure) && Value::interface_is_named(&right.structure) {
        return ProductPlan::named(&left.structure, &right.structure)
            .unwrap()
            .1;
    }
    match left.product_plan(right).unwrap() {
        ProductPlan::Scalar | ProductPlan::Outer => {
            ProductPlan::free_interface(&left.structure, &right.structure, &[])
        }
        ProductPlan::Contract(pairs) => {
            ProductPlan::free_interface(&left.structure, &right.structure, &pairs)
        }
        ProductPlan::Compose(..) => unreachable!("named operands never compose"),
    }
}

/// Named planning must agree with the general compatible-pair contract, and
/// its merged interface with the free interface of the planned pairs.
fn assert_named_plan_matches_pairs(left: &PartialStructure, right: &PartialStructure) {
    let candidates = composition::compatible_pairs(left, right);
    let ambiguous = candidates.iter().enumerate().any(|(position, pair)| {
        candidates[..position]
            .iter()
            .any(|previous| previous.left == pair.left || previous.right == pair.right)
    });
    let (pairs, interface) = match ProductPlan::named(left, right) {
        Ok((ProductPlan::Scalar, interface)) => {
            assert!(left.canonical().is_scalar() || right.canonical().is_scalar());
            (vec![], interface)
        }
        Ok((ProductPlan::Outer, interface)) => {
            assert!(candidates.is_empty() && !ambiguous);
            (vec![], interface)
        }
        Ok((ProductPlan::Contract(pairs), interface)) => {
            assert!(!ambiguous);
            assert_eq!(pairs, candidates);
            (pairs, interface)
        }
        Ok((ProductPlan::Compose(..), _)) => unreachable!("named operands never compose"),
        Err(TensorCompositionError::Ambiguous(pairs)) => {
            assert!(ambiguous);
            assert_eq!(pairs, candidates);
            return;
        }
        Err(error) => panic!("unexpected named planning error: {error}"),
    };
    assert_eq!(interface, ProductPlan::free_interface(left, right, &pairs));
}

#[test]
fn additive_matching_compares_ports_as_multisets_unless_unresolved() {
    test_support::test_initialize();
    let n = symbolic(colour(), "interface_tests_additive_n");
    let d = symbolic(lorentz(), "interface_tests_additive_d");
    let scalar = interface([]);
    assert!(InterfaceInference::additive_interfaces_match(
        &scalar, &scalar
    ));
    let slots = [
        named(n, "a"),
        named(n.dual(), "a"),
        named(d, "mu"),
        named(d, "mu"),
        named(colour(), "b"),
        named(lorentz(), "nu"),
    ];
    let forward = interface(slots);
    let reversed = interface(slots.into_iter().rev());
    assert!(InterfaceInference::additive_interfaces_match(
        &forward, &reversed
    ));
    // Repeated same-variance ports keep their multiplicity.
    let fewer = interface([
        named(n, "a"),
        named(n.dual(), "a"),
        named(d, "mu"),
        named(colour(), "b"),
        named(lorentz(), "nu"),
        named(lorentz(), "nu"),
    ]);
    assert!(!InterfaceInference::additive_interfaces_match(
        &forward, &fewer
    ));
    // Orientation, dimension and rank all distinguish ports.
    for different in [
        interface([named(n.dual(), "a")]),
        interface([named(symbolic(colour(), "interface_tests_additive_m"), "a")]),
        interface([named(n, "a"), named(n, "a")]),
    ] {
        assert!(!InterfaceInference::additive_interfaces_match(
            &interface([named(n, "a")]),
            &different
        ));
    }
    assert!(!InterfaceInference::additive_interfaces_match(
        &scalar,
        &interface([named(n, "a")])
    ));
    // Unresolved ports are positional, including relative to named ports.
    let open = |slots: [PartialSlot; 2]| interface(slots);
    let mixed = open([n.slot(PartialIndex::open(0)), named(d, "mu")]);
    let swapped = open([named(d, "mu"), n.slot(PartialIndex::open(0))]);
    assert!(InterfaceInference::additive_interfaces_match(
        &mixed, &mixed
    ));
    assert!(!InterfaceInference::additive_interfaces_match(
        &mixed, &swapped
    ));
    let anonymous = open([n.slot(PartialIndex::open(0)), d.slot(PartialIndex::open(1))]);
    let anonymous_swapped = open([d.slot(PartialIndex::open(0)), n.slot(PartialIndex::open(1))]);
    assert!(!InterfaceInference::additive_interfaces_match(
        &anonymous,
        &anonymous_swapped
    ));
    let named_only = open([named(n, "a"), named(d, "mu")]);
    assert!(!InterfaceInference::additive_interfaces_match(
        &mixed,
        &named_only
    ));
}

#[test]
fn named_planning_matches_compatible_pairs() {
    test_support::test_initialize();
    let n = symbolic(colour(), "interface_tests_plan_n");
    let d = symbolic(lorentz(), "interface_tests_plan_d");
    let cases: Vec<(Vec<PartialSlot>, Vec<PartialSlot>)> = vec![
        // Scalars.
        (vec![], vec![named(n, "a")]),
        // Dual/base in both directions, self-dual and symbolic dimensions.
        (
            vec![named(n, "a"), named(n.dual(), "b"), named(d, "mu")],
            vec![named(d, "mu"), named(n, "b"), named(n.dual(), "a")],
        ),
        // Equal orientations and different dimensions never contract.
        (
            vec![named(n, "a"), named(colour(), "b")],
            vec![named(n, "a"), named(n.dual(), "b")],
        ),
        // Repeated same-variance free ports on one side are ambiguous partners.
        (vec![named(d, "mu"), named(d, "mu")], vec![named(d, "mu")]),
        (
            vec![named(n, "a"), named(n, "a")],
            vec![named(n.dual(), "a")],
        ),
        // A trace-like pair on one side leaves exactly one partner.
        (
            vec![named(n, "a"), named(n.dual(), "a")],
            vec![named(n.dual(), "a")],
        ),
        // Two disjoint contractions of one key.
        (
            vec![named(n, "a"), named(n.dual(), "a")],
            vec![named(n.dual(), "a"), named(n, "a")],
        ),
        // Repeated equal-orientation ports remain free.
        (
            vec![named(n, "a"), named(n, "a"), named(n, "a")],
            vec![named(n, "a"), named(lorentz(), "nu")],
        ),
    ];
    for (left, right) in cases {
        let left = interface(left);
        let right = interface(right);
        assert_named_plan_matches_pairs(&left, &right);
        assert_named_plan_matches_pairs(&right, &left);
    }
}

#[test]
fn named_free_interface_is_canonical_and_matches_batched_product() {
    test_support::test_initialize();
    let n = symbolic(colour(), "interface_tests_free_n");
    let d = symbolic(lorentz(), "interface_tests_free_d");
    let left = leaf(
        "L",
        &[
            named(n, "a"),
            named(d, "mu"),
            named(n.dual(), "b"),
            named(lorentz(), "nu"),
        ],
    );
    let middle = leaf("M", &[named(n.dual(), "a"), named(n, "c"), named(d, "rho")]);
    let right = leaf("R", &[named(n, "b"), named(d, "rho"), named(d, "mu")]);
    let binary = left.multiply(&middle).unwrap().multiply(&right).unwrap();
    let batched = Value::multiply_many([&left, &middle, &right]).unwrap();
    assert_eq!(binary.structure, batched.structure);
    assert_eq!(
        binary.structure.logical_slots(),
        [named(lorentz(), "nu"), named(n, "c")]
    );
    assert_eq!(
        binary_interface(&left, &middle).logical_slots(),
        [
            named(lorentz(), "nu"),
            named(d, "mu"),
            named(d, "rho"),
            named(n, "c"),
            named(n.dual(), "b")
        ]
    );
}

#[test]
fn ranked_zero_and_scalar_products_keep_named_interfaces() {
    test_support::test_initialize();
    let n = symbolic(colour(), "interface_tests_zero_n");
    let tensor = leaf("T", &[named(n, "a"), named(lorentz(), "mu")]);
    let zero = tensor.try_sub(&tensor).unwrap();
    assert!(zero.is_zero());
    // Sums expose canonical named axes.
    assert_eq!(zero.structure.canonical(), tensor.structure.canonical());
    let scalar = Value::infer(Atom::num(3)).unwrap();
    for product in [
        zero.multiply(&scalar).unwrap(),
        scalar.multiply(&zero).unwrap(),
        Value::multiply_many([&scalar, &zero]).unwrap(),
    ] {
        assert!(product.is_zero());
        assert_eq!(product.structure, zero.structure);
    }
    let partner = leaf("P", &[named(n.dual(), "a")]);
    let contracted = zero.multiply(&partner).unwrap();
    assert!(contracted.is_zero());
    assert_eq!(
        contracted.structure.logical_slots(),
        [named(lorentz(), "mu")]
    );
    assert_eq!(
        Value::multiply_many([&zero, &partner]).unwrap().structure,
        contracted.structure
    );
}

/// A chain of `links` colour matrices `M_k(~a_{k-1}, a_k)`.
fn matrix_chain(links: usize) -> Vec<Value> {
    (0..links)
        .map(|link| {
            leaf(
                &format!("M{link}"),
                &[
                    named(colour().dual(), &format!("interface_tests_chain_{link}")),
                    named(colour(), &format!("interface_tests_chain_{}", link + 1)),
                ],
            )
        })
        .collect()
}

#[test]
fn binary_and_batched_matrix_chains_agree() {
    test_support::test_initialize();
    let chain = matrix_chain(6);
    let binary = chain[1..]
        .iter()
        .try_fold(chain[0].clone(), |product, link| product.multiply(link))
        .unwrap();
    let batched = Value::multiply_many(&chain).unwrap();
    assert_eq!(binary.structure, batched.structure);
    assert_eq!(binary.expression, batched.expression);
    assert_eq!(
        binary.structure.logical_slots(),
        [
            named(colour(), "interface_tests_chain_6"),
            named(colour().dual(), "interface_tests_chain_0")
        ]
    );
}

fn repeat<T>(iterations: usize, mut operation: impl FnMut() -> T) -> Duration {
    let started = Instant::now();
    for _ in 0..iterations {
        hint::black_box(operation());
    }
    started.elapsed() / u32::try_from(iterations).expect("iteration count fits u32")
}

/// Two high-rank named operands contracting `contracted` of `rank` ports.
fn high_rank_pair(rank: usize, contracted: usize) -> (Value, Value) {
    let port = |side: &str, position: usize| {
        named(
            if position.is_multiple_of(2) {
                lorentz()
            } else {
                colour()
            },
            &format!("interface_tests_rank_{side}_{position}"),
        )
    };
    let left = (0..rank)
        .map(|position| {
            if position < contracted {
                port("shared", position)
            } else {
                port("left", position)
            }
        })
        .collect::<Vec<_>>();
    let right = (0..rank)
        .rev()
        .map(|position| {
            if position < contracted {
                let slot = port("shared", position);
                slot.rep().dual().slot(slot.aind)
            } else {
                port("right", position)
            }
        })
        .collect::<Vec<_>>();
    (leaf("HL", &left), leaf("HR", &right))
}

/// Opt-in timings: `just backend=cargo test idenso --lib --run-ignored only
/// -E 'test(interface_propagation_timings)' --no-capture`.
#[test]
#[ignore = "prints isolated interface propagation timings"]
fn interface_propagation_timings() {
    test_support::test_initialize();
    println!("additive matching (per call)");
    for rank in [2, 8, 32] {
        let (left, _) = high_rank_pair(rank, 0);
        let slots = left.structure.logical_slots();
        let reversed = interface(slots.iter().rev().copied());
        let duration = repeat(20_000, || {
            InterfaceInference::additive_interfaces_match(&left.structure, &reversed)
        });
        println!("  rank {rank:3}: {duration:?}");
    }

    println!("binary named planning + free interface (per call)");
    for (rank, contracted) in [(2, 1), (16, 8), (64, 32)] {
        let (left, right) = high_rank_pair(rank, contracted);
        let duration = repeat(2_000, || binary_interface(&left, &right));
        let naming = repeat(2_000, || {
            Value::interface_is_named(&left.structure)
                && Value::interface_is_named(&right.structure)
        });
        let planned = repeat(2_000, || {
            ProductPlan::named(&left.structure, &right.structure)
        });
        // Quadratic pair scan and logical survivor filtering, for comparison.
        let reference = repeat(2_000, || {
            let pairs = composition::compatible_pairs(&left.structure, &right.structure);
            reference_free_interface(&left.structure, &right.structure, &pairs)
        });
        let multiply = repeat(200, || left.multiply(&right).unwrap());
        println!(
            "  rank {rank:3}, contracted {contracted:3}: interface {duration:?} \
             (naming check {naming:?}, named plan {planned:?}, quadratic reference \
             {reference:?}), multiply {multiply:?}"
        );
    }

    for links in [25, 100] {
        let chain = matrix_chain(links);
        let mut interface_time = Duration::ZERO;
        let mut inherit_time = Duration::ZERO;
        let mut multiply_time = Duration::ZERO;
        let mut product = chain[0].clone();
        for link in &chain[1..] {
            interface_time += repeat(20, || binary_interface(&product, link));
            inherit_time += repeat(20, || {
                let mut proofs = TensorProofs::default();
                proofs.inherit_interfaces([&product.proofs, &link.proofs]);
                proofs
            });
            let started = Instant::now();
            product = product.multiply(link).unwrap();
            multiply_time += started.elapsed();
        }
        let batched = repeat(5, || Value::multiply_many(&chain).unwrap());
        let other = Value::multiply_many(&chain).unwrap();
        let add = repeat(5, || product.try_add(&other).unwrap());
        let additive = repeat(20_000, || {
            InterfaceInference::additive_interfaces_match(&product.structure, &other.structure)
        });
        let add_inherit = repeat(5, || {
            let mut proofs = TensorProofs::default();
            proofs.inherit_interfaces([&product.proofs, &other.proofs]);
            proofs
        });
        let add_expression = repeat(5, || &product.expression + &other.expression);
        println!(
            "{links:3}-link chain: binary multiply {multiply_time:?} (interface {interface_time:?}, \
             inherit_interfaces {inherit_time:?}), multiply_many {batched:?}"
        );
        println!(
            "{links:3}-link chain: try_add {add:?} (matching {additive:?}, \
             inherit_interfaces {add_inherit:?}, expression {add_expression:?})"
        );
    }
}

#[test]
fn named_contract_pairs_use_operand_logical_positions() {
    test_support::test_initialize();
    let n = symbolic(colour(), "interface_tests_logical_n");
    let left = interface([named(lorentz(), "mu"), named(n, "a"), named(n.dual(), "b")]);
    let right = interface([named(n.dual(), "a"), named(n, "b")]);
    let Ok((ProductPlan::Contract(pairs), _)) = ProductPlan::named(&left, &right) else {
        panic!("named operands share two contractible keys");
    };
    assert_eq!(
        pairs,
        [
            PortPair { left: 1, right: 0 },
            PortPair { left: 2, right: 1 }
        ]
    );
}

#[test]
fn named_planning_keeps_dummy_and_distinct_self_dual_ports_free() {
    test_support::test_initialize();
    let dummy = Representation {
        rep: LibraryRep::Dummy,
        dim: Dimension::Concrete(4),
    };
    let euclidean: Representation<LibraryRep> = Euclidean {}.new_rep(4).cast();
    let cases = [
        (vec![named(dummy, "a")], vec![named(dummy, "a")]),
        (vec![named(euclidean, "a")], vec![named(lorentz(), "a")]),
        (
            vec![named(euclidean, "a"), named(dummy, "a")],
            vec![named(euclidean, "a"), named(dummy, "a")],
        ),
    ];
    for (left, right) in cases {
        let (left, right) = (interface(left), interface(right));
        assert_named_plan_matches_pairs(&left, &right);
        assert_named_plan_matches_pairs(&right, &left);
    }
}

#[test]
fn unsorted_declared_and_produced_structures_canonicalize_at_admission() {
    test_support::test_initialize();
    let mut slots = [named(lorentz(), "b"), named(lorentz(), "a")];
    slots.sort_unstable();
    let [small, large] = slots;
    assert!(small < large);

    // Simulate a directly decoded structure whose canonical storage is out of order
    // relative to the active Symbolica state.
    let unsorted = Canonicalized::identity(OrderedStructure::from_sorted_slots([large, small]));
    let canonical = interface([small, large]);
    let single = Value::from_declared_parts(Atom::Zero, interface([large])).unwrap();

    let declared_zero = Value::from_declared_parts(Atom::Zero, unsorted.clone()).unwrap();
    let fresh_zero = Value::from_declared_parts(Atom::Zero, canonical.clone()).unwrap();
    assert!(declared_zero.try_add(&fresh_zero).is_ok());
    let contracted = declared_zero.multiply(&single).unwrap();
    assert_eq!(contracted.structure().logical_slots(), vec![small]);

    let produced_zero = Value::from_produced_parts(Atom::Zero, unsorted.clone()).unwrap();
    assert!(produced_zero.try_add(&fresh_zero).is_ok());
    let produced_contracted = produced_zero.multiply(&single).unwrap();
    assert_eq!(produced_contracted.structure().logical_slots(), vec![small]);

    let expr = leaf("unsorted_admission_t", &[small, large])
        .expression()
        .clone();
    let declared_nonzero = Value::from_declared_parts(expr, unsorted).unwrap();
    assert!(declared_nonzero.try_add(&fresh_zero).is_ok());
    let nonzero_contracted = declared_nonzero.multiply(&single).unwrap();
    assert_eq!(nonzero_contracted.structure().logical_slots(), vec![small]);
}

/// The free interface of logical pairs, computed directly from logical slots.
fn reference_free_interface(
    left: &PartialStructure,
    right: &PartialStructure,
    pairs: &[PortPair],
) -> PartialStructure {
    let survivors = left
        .logical_slots()
        .into_iter()
        .enumerate()
        .filter(|(position, _)| pairs.iter().all(|pair| pair.left != *position))
        .chain(
            right
                .logical_slots()
                .into_iter()
                .enumerate()
                .filter(|(position, _)| pairs.iter().all(|pair| pair.right != *position)),
        )
        .map(|(_, slot)| slot)
        .collect::<Vec<_>>();
    if survivors
        .iter()
        .all(|slot| Value::index_is_named(slot.aind))
    {
        Canonicalized::identity(OrderedStructure::new(survivors).into_canonical())
    } else {
        interface(survivors)
    }
}

#[test]
fn free_interface_maps_logical_pairs_through_non_identity_layouts() {
    test_support::test_initialize();
    let n = symbolic(colour(), "interface_tests_layout_n");
    let left = interface([
        named(lorentz(), "mu"),
        n.slot(PartialIndex::open(0)),
        named(n.dual(), "b"),
        named(colour(), "z"),
        named(n, "a"),
    ]);
    let right = interface([
        named(n.dual(), "a"),
        named(lorentz(), "nu"),
        n.dual().slot(PartialIndex::open(0)),
        named(n, "b"),
    ]);
    for pairs in [
        vec![],
        vec![PortPair { left: 4, right: 0 }],
        vec![
            PortPair { left: 1, right: 2 },
            PortPair { left: 2, right: 3 },
        ],
        vec![
            PortPair { left: 1, right: 2 },
            PortPair { left: 2, right: 3 },
            PortPair { left: 4, right: 0 },
        ],
    ] {
        let actual = ProductPlan::free_interface(&left, &right, &pairs);
        let expected = reference_free_interface(&left, &right, &pairs);
        assert_eq!(actual.logical_slots(), expected.logical_slots());
        assert_eq!(actual.canonical(), expected.canonical());
    }
}

#[test]
fn high_rank_binary_and_batched_products_agree() {
    test_support::test_initialize();
    for (rank, contracted) in [(2, 1), (9, 4), (16, 16)] {
        let (left, right) = high_rank_pair(rank, contracted);
        let binary = left.multiply(&right).unwrap();
        let batched = Value::multiply_many([&left, &right]).unwrap();
        assert_eq!(binary.rank(), 2 * (rank - contracted));
        assert_eq!(binary.structure, batched.structure);
        assert_eq!(binary.expression, batched.expression);
        assert_eq!(
            binary_interface(&left, &right),
            binary.structure,
            "planning interface matches the product"
        );
    }
}

/// A chain of `links` colour matrices `M_k(~c_k, c_{k+1})` whose contracted
/// labels cycle through three names, so every later link's free port reuses
/// a private binding of the accumulated product.
fn colliding_matrix_chain(links: usize) -> Vec<Value> {
    let label = |position: usize| match position {
        0 => "interface_tests_cycle_start".to_owned(),
        _ => format!("interface_tests_cycle_{}", position % 3),
    };
    (0..links)
        .map(|link| {
            leaf(
                &format!("C{link}"),
                &[
                    named(colour().dual(), &label(link)),
                    named(colour(), &label(link + 1)),
                ],
            )
        })
        .collect()
}

/// Facts carrying only the authoritative root of `product`, ready to project
/// its operands' regional facts as a binary product does.
fn product_root(product: &Value) -> TensorProofs {
    TensorProofs {
        admitted_interfaces: OnceLock::from(Arc::new(AdmittedInterfaces::from_region(
            product.expression.as_view(),
            product.structure.clone(),
        ))),
        ..TensorProofs::default()
    }
}

/// Per-step timings of one binary chain: the product, and its regional
/// projection retaining every fact or releasing written leaves. Each
/// projection accumulates its own facts along the chain.
struct ChainTimings {
    total: Duration,
    last_tenth: Duration,
    retained: Duration,
    released: Duration,
}

/// Whether a projection along a chain keeps or releases written leaf facts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChainProjection {
    Retain,
    Release,
}

/// One step of a chain projection: multiply `accumulated` by `link` from
/// their hygienically prepared operands, as [`Value::multiply`] does, and
/// project the prepared operands' facts onto the product. Those facts follow
/// any renaming of a colliding private index, so the projection sees the
/// spelling which the product inherits. Preparation draws fresh dummies, so
/// each accumulator follows its own spelling of the chain. Returns the
/// product carrying the projected facts and the time spent projecting.
fn project_chain_step(
    accumulated: &Value,
    link: &Value,
    projection: ChainProjection,
) -> (Value, Duration) {
    let operands = [accumulated, link];
    let prepared = Value::hygienic_product_factors(&operands).unwrap();
    let [left, right] = [0, 1].map(|position| prepared.factor(position));
    // The prepared operands no longer collide, so the product keeps their
    // spelling.
    let mut next = prepared.finish(left.multiply(right).unwrap()).unwrap();
    assert_eq!(next.expression, &left.expression * &right.expression);
    let started = Instant::now();
    let mut proofs = product_root(&next);
    match projection {
        ChainProjection::Retain => proofs.inherit_interfaces([&left.proofs, &right.proofs]),
        ChainProjection::Release => {
            proofs.inherit_product_interfaces([&left.proofs, &right.proofs]);
        }
    }
    let elapsed = started.elapsed();
    next.proofs.admitted_interfaces = proofs.admitted_interfaces;
    next.proofs.leaf_interfaces = proofs.leaf_interfaces;
    (hint::black_box(next), elapsed)
}

fn chain_timings(chain: &[Value]) -> ChainTimings {
    let mut product = chain[0].clone();
    let mut steps = Vec::with_capacity(chain.len());
    let (mut retained, mut released) = (Duration::ZERO, Duration::ZERO);
    let mut retaining = chain[0].clone();
    let mut releasing = chain[0].clone();
    for link in &chain[1..] {
        let started = Instant::now();
        let next = product.multiply(link).unwrap();
        steps.push(started.elapsed());
        let (projected, elapsed) = project_chain_step(&retaining, link, ChainProjection::Retain);
        retained += elapsed;
        retaining = projected;
        let (projected, elapsed) = project_chain_step(&releasing, link, ChainProjection::Release);
        released += elapsed;
        releasing = projected;
        product = next;
    }
    // Retention keeps every surviving link's leaf facts under its final
    // spelling; release reads them back.
    let AtomView::Mul(links) = retaining.expression.as_view() else {
        panic!("a chain is a product: {}", retaining.expression)
    };
    assert_eq!(links.get_nargs(), chain.len());
    for leaf in links.iter() {
        assert!(retaining.proofs.leaf_interfaces.contains(leaf), "{leaf}");
        assert!(
            retaining.proofs.retained_interface(leaf).is_some(),
            "{leaf}"
        );
    }
    assert!(!releasing.proofs.leaf_interfaces.is_present());
    assert_eq!(product.rank(), 2);
    let tail = steps.len().div_ceil(10);
    ChainTimings {
        total: steps.iter().sum(),
        last_tenth: steps[steps.len() - tail..].iter().sum::<Duration>()
            / u32::try_from(tail).unwrap(),
        retained,
        released,
    }
}

/// Opt-in scaling timings: `just backend=cargo test idenso --lib --run-ignored
/// only -E 'test(chain_scaling_timings)' --no-capture`.
#[test]
#[ignore = "prints binary chain and repeated preparation timings"]
fn chain_scaling_timings() {
    test_support::test_initialize();
    println!("links kind      total        per-step     last-10%/step  retain/step  release/step");
    for links in [10, 25, 50, 100, 200] {
        for (kind, chain) in [
            ("disjoint", matrix_chain(links)),
            ("colliding", colliding_matrix_chain(links)),
        ] {
            let best = (0..3)
                .map(|_| chain_timings(&chain))
                .min_by_key(|timings| timings.total)
                .unwrap();
            let steps = u32::try_from(links - 1).unwrap();
            println!(
                "{links:5} {kind:9} {:>12.3?} {:>12.3?} {:>12.3?} {:>12.3?} {:>12.3?}",
                best.total,
                best.total / steps,
                best.last_tenth,
                best.retained / steps,
                best.released / steps
            );
        }
    }

    // Repeated products of one operand: a declared sum with named ports and
    // a sum with an unresolved positional port, whose readiness is uncertified.
    println!("repeated products (per call)");
    for terms in [16, 128, 1024] {
        let mu = named(lorentz(), "interface_tests_repeat_mu");
        let declared_sum = (0..terms)
            .map(|term| leaf(&format!("D{term}"), &[mu]).expression().clone())
            .fold(Atom::Zero, |sum, term| sum + term);
        let declared = Value::from_declared_parts(declared_sum, interface([mu])).unwrap();
        let open = lorentz().slot(PartialIndex::open(0));
        let positional_sum = (0..terms)
            .map(|term| {
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("interface_tests::O{term}")))
                    .add_arg(composition::port_atom(open))
                    .finish()
            })
            .fold(Atom::Zero, |sum, term| sum + term);
        let positional = Value::from_produced_parts(positional_sum, interface([open])).unwrap();
        let partner = leaf("Partner", &[mu]);
        let spectator = leaf("Spectator", &[named(colour(), "interface_tests_repeat_a")]);
        let declared_time = repeat(50, || declared.multiply(&partner).unwrap());
        let prepare = repeat(200, || {
            let operands = [&positional, &spectator];
            Value::hygienic_product_factors(&operands)
                .map(|prepared| prepared.factor(0).rank())
                .unwrap()
        });
        let positional_time = repeat(50, || positional.multiply(&spectator).unwrap());
        println!(
            "  {terms:5} terms: declared multiply {declared_time:>10.3?}, positional prepare \
             {prepare:>10.3?}, positional multiply {positional_time:>10.3?}"
        );
    }
}
