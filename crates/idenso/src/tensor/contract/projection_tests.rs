//! Contraction of metrics and projections `Π` on slices of one space, by both
//! contraction engines and through the typed entry points.

use crate::shorthands::schoonschip::{Schoonschip, SlotContraction};
use crate::tensor::{AlgebraSettings, ContractSettings, ReductionStatus, SymbolicTensor};
use crate::test_support::SlicedReps;
use spenso::network::library::symbolic::ETS;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{Minkowski, Representation};
use spenso::{g, p, q, s, tensor_symbol};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

fn slot(representation: Representation<Minkowski>, label: &str) -> Atom {
    representation.to_symbolic([Atom::var(symbolica::symbol!(&format!(
        "projection_tests::{label}"
    )))])
}

fn compact(representation: Representation<Minkowski>) -> Atom {
    representation.to_symbolic([])
}

fn infer(source: &Atom) -> SymbolicTensor<PartialStructure> {
    SymbolicTensor::infer(source.clone()).unwrap_or_else(|error| panic!("{source}: {error}"))
}

/// Contract with both engines, `contract()` and `simplify_algebra()`. All must
/// agree on an expression with the same free interface as the source.
#[track_caller]
fn contracted(source: &Atom) -> Atom {
    let typed = infer(source);
    let result = typed.contract(ContractSettings::default()).unwrap();
    let ordered = source.schoonschip();
    assert_eq!(result.expression, ordered, "typed and ordered, {source}");
    if let Some(factorized) =
        SlotContraction::new().contract_factorized(source.as_view(), None, true)
    {
        assert_eq!(
            factorized.root.schoonschip(),
            ordered,
            "factorized and ordered, {source}"
        );
    }
    let simplified = typed.simplify_algebra(&AlgebraSettings::default()).unwrap();
    assert_eq!(simplified.expression, ordered, "simplified, {source}");
    for value in [&result, &simplified] {
        assert_eq!(
            sorted_slots(value),
            sorted_slots(&typed),
            "interface of {source}"
        );
        // The recorded interface is the one read back from the result.
        if !value.expression.is_zero() {
            assert_eq!(
                sorted_slots(&infer(&value.expression)),
                sorted_slots(&typed)
            );
        }
    }
    assert_eq!(
        result
            .contract(ContractSettings::default())
            .unwrap()
            .expression,
        result.expression,
        "idempotence, {source}"
    );
    result.expression
}

fn sorted_slots(value: &SymbolicTensor<PartialStructure>) -> Vec<String> {
    let mut slots = value
        .structure
        .logical_slots()
        .iter()
        .map(|slot| format!("{slot:?}"))
        .collect::<Vec<_>>();
    slots.sort();
    slots
}

/// Require the factorized engine to finish without the ordered fallback.
#[track_caller]
fn factorized(source: &Atom) -> Atom {
    let result = SlotContraction::new()
        .contract_factorized(source.as_view(), None, true)
        .unwrap_or_else(|| panic!("factorized contraction refused {source}"));
    assert_eq!(result.status, ReductionStatus::Complete, "{source}");
    result.root
}

#[test]
fn a_projection_path_closes_only_through_a_containing_space() {
    let r = SlicedReps::new();
    let (mu, nu) = (slot(r.full, "mu"), slot(r.full, "nu"));
    let (x, y) = (slot(r.physical, "x"), slot(r.physical, "y"));
    let h = slot(r.extra, "y");

    let identity = ETS.proj(&x, &mu) * ETS.proj(&mu, &y);
    assert_eq!(contracted(&identity), g!(&x, &y));
    assert_eq!(factorized(&identity), g!(&x, &y));

    let disjoint = ETS.proj(&x, &mu) * ETS.proj(&mu, &h);
    assert_eq!(contracted(&disjoint), Atom::Zero);
    assert_eq!(factorized(&disjoint), Atom::Zero);

    // Summing the subspace does not give the metric of the whole space.
    let projector = ETS.proj(&mu, &x) * ETS.proj(&x, &nu);
    assert_eq!(contracted(&projector), projector);
    // The projector is idempotent.
    let rho = slot(r.full, "rho");
    let square = &projector * ETS.proj(&nu, &y) * ETS.proj(&y, &rho);
    let result = contracted(&square);
    let AtomView::Mul(factors) = result.as_view() else {
        panic!("{result}")
    };
    assert_eq!(factors.get_nargs(), 2);
    assert_eq!(
        contracted(&(result * ETS.metric(&mu, &rho))),
        Atom::num(4),
        "trace of the projector"
    );
}

#[test]
fn overlapping_slices_compose_through_a_space_holding_the_overlap() {
    let r = SlicedReps::new();
    let a = slot(r.full.slice(0, 3).unwrap(), "a");
    let c = slot(r.full.slice(2, 5).unwrap(), "c");
    let middle = slot(r.full.slice(1, 4).unwrap(), "m");
    let apart = slot(r.full.slice(1, 1).unwrap(), "m");
    assert_eq!(
        contracted(&(ETS.proj(&a, &middle) * ETS.proj(&middle, &c))),
        ETS.proj(&a, &c)
    );
    assert_eq!(
        contracted(&(ETS.proj(&a, &apart) * ETS.proj(&apart, &c))),
        Atom::Zero
    );
    assert_eq!(contracted(&ETS.proj(&a, &c).pow(2)), Atom::one());
}

#[test]
fn squares_count_the_shared_coordinates() {
    let r = SlicedReps::new();
    let mu = slot(r.full, "mu");
    let physical = [slot(r.physical, "x"), slot(r.physical, "y")];
    let extra = [slot(r.extra, "x"), slot(r.extra, "y")];
    for (pairing, size) in [
        (ETS.proj(&mu, &physical[0]), Atom::num(4)),
        (ETS.proj(&mu, &extra[0]), r.dh.clone()),
        (g!(&physical[0], &physical[1]), Atom::num(4)),
        (g!(&extra[0], &extra[1]), r.dh.clone()),
        (g!(&mu, slot(r.full, "nu")), Atom::var(s!(d))),
    ] {
        assert_eq!(contracted(&pairing.pow(2)), size);
        assert_eq!(factorized(&pairing.pow(2)), size);
        assert_eq!(pairing.pow(4).schoonschip(), size.pow(2));
        assert_eq!(pairing.pow(-2).schoonschip(), size.pow(-1));
    }
    // An index outside the pairing keeps its own closed loop.
    assert_eq!(
        contracted(&(g!(&physical[0], &physical[1]).pow(2) * g!(&extra[0], &extra[1]).pow(2))),
        4 * &r.dh
    );
    // An offset of unknown size leaves the overlap undecided.
    let n = s!(projection_tests_n);
    let hidden = slot(r.full.slice(n, 2).unwrap(), "x");
    let undecided = ETS.proj(&physical[1], &hidden).pow(2);
    assert_eq!(contracted(&undecided), undecided);
}

#[test]
fn a_projection_restricts_vectors_but_keeps_their_embedding() {
    let r = SlicedReps::new();
    let (mu, x) = (slot(r.full, "mu"), slot(r.physical, "x"));

    let restricted = ETS.proj(&x, &mu) * q!(&mu);
    assert_eq!(contracted(&restricted), q!(&x));
    assert_eq!(factorized(&restricted), q!(&x));

    // p has only physical components, so p(mu) would be a different tensor.
    let embedded = ETS.proj(&mu, &x) * p!(&x);
    let result = contracted(&embedded);
    assert_eq!(result, ETS.proj(&mu, p!(compact(r.physical))));

    // The embedding contracts with vectors and metrics of the full space.
    assert_eq!(
        contracted(&(&embedded * q!(&mu))),
        g!(p!(compact(r.physical)), q!(compact(r.physical)))
    );
    let nu = slot(r.full, "nu");
    assert_eq!(
        contracted(&(&embedded * g!(&mu, &nu))),
        ETS.proj(&nu, p!(compact(r.physical)))
    );
    // Restricting an embedding to a disjoint space gives zero.
    let h = slot(r.extra, "y");
    assert_eq!(contracted(&(embedded * ETS.proj(&mu, &h))), Atom::Zero);
}

#[test]
fn metrics_rename_projection_ports_and_projections_rename_nothing_else() {
    let r = SlicedReps::new();
    let (mu, nu) = (slot(r.full, "mu"), slot(r.full, "nu"));
    let (x, y) = (slot(r.physical, "x"), slot(r.physical, "y"));
    assert_eq!(
        contracted(&(ETS.proj(&x, &mu) * g!(&mu, &nu))),
        ETS.proj(&x, &nu)
    );
    assert_eq!(
        contracted(&(ETS.proj(&x, &mu) * g!(&x, &y))),
        ETS.proj(&y, &mu)
    );
    // A general tensor on the subspace has no port on the larger space.
    let tensor = FunctionBuilder::new(tensor_symbol!("projection_tests::T"))
        .add_arg(&x)
        .add_arg(&y)
        .finish();
    let embedded = ETS.proj(&mu, &x) * tensor;
    assert_eq!(contracted(&embedded), embedded);
}

#[test]
fn sums_contract_projections_term_by_term() {
    let r = SlicedReps::new();
    let (mu, nu) = (slot(r.full, "mu"), slot(r.full, "nu"));
    let (x, y) = (slot(r.physical, "x"), slot(r.physical, "y"));
    let h = slot(r.extra, "h");
    let projectors = ETS.proj(&mu, &x) * ETS.proj(&x, &nu) + ETS.proj(&mu, &h) * ETS.proj(&h, &nu);
    let source = ETS.proj(&y, &mu) * projectors * q!(&nu);
    let result = infer(&source)
        .contract(ContractSettings::default())
        .unwrap()
        .expression;
    assert_eq!(result, q!(&y));
    assert_eq!(source.schoonschip(), q!(&y));

    let source = ETS.proj(&x, &mu) * (p!(&mu) + q!(&mu));
    let result = infer(&source)
        .contract(ContractSettings::default())
        .unwrap()
        .expression;
    assert_eq!(result, p!(&x) + q!(&x));
}

#[test]
fn equally_long_slices_are_distinct_spaces() {
    let r = SlicedReps::new();
    // The same label on two spaces names two indices.
    let [a, b] = [r.physical, r.extra4].map(|space| [slot(space, "i"), slot(space, "j")]);
    let source = g!(&a[0], &a[1]) * g!(&b[0], &b[1]) * p!(&a[0]) * q!(&b[0]);
    assert_eq!(contracted(&source), p!(&a[1]) * q!(&b[1]));
    assert_eq!(factorized(&source), p!(&a[1]) * q!(&b[1]));
}

#[test]
fn a_pass_budget_sees_composable_projections_only() {
    let r = SlicedReps::new();
    let (mu, nu) = (slot(r.full, "mu"), slot(r.full, "nu"));
    let (x, y) = (slot(r.physical, "x"), slot(r.physical, "y"));
    let settings = ContractSettings {
        expand: false,
        collect_chains: false,
        collect_traces: false,
        max_passes: Some(0),
        ..Default::default()
    };
    let status = |source: Atom| {
        infer(&source)
            .contract(settings)
            .unwrap()
            .reduction_status()
    };
    assert_ne!(
        status(ETS.proj(&x, &mu) * ETS.proj(&mu, &y)),
        ReductionStatus::Complete
    );
    assert_eq!(
        status(ETS.proj(&mu, &x) * ETS.proj(&x, &nu)),
        ReductionStatus::Complete
    );
}

#[test]
fn opening_shorthands_gives_an_embedding_its_own_index() {
    let r = SlicedReps::new();
    let mu = slot(r.full, "mu");
    let embedded = ETS.proj(&mu, p!(compact(r.physical)));
    let opened = infer(&embedded).undo_shorthands().unwrap();
    let AtomView::Mul(product) = opened.expression.as_view() else {
        panic!("{}", opened.expression)
    };
    let factors = product.iter().collect::<Vec<_>>();
    let vector = factors
        .iter()
        .find_map(|factor| match factor {
            AtomView::Fun(vector) if vector.get_symbol() == p!().get_symbol().unwrap() => {
                Some(*vector)
            }
            _ => None,
        })
        .expect("the vector has its own factor");
    let index = vector.get(0);
    assert_eq!(factors.len(), 2);
    assert!(matches!(index, AtomView::Fun(slot) if slot.get_nargs() == 2
            && slot.get(0) == r.physical.dim.to_symbolic().as_view()));
    assert_eq!(opened.expression, ETS.proj(&mu, index) * p!(index));
    assert_eq!(sorted_slots(&opened), sorted_slots(&infer(&embedded)));
    assert_eq!(contracted(&opened.expression), embedded);
}

/// Equal labels on two different spaces are two different slots, so the square
/// of `Π` sums both whatever their labels.
#[test]
fn squared_projections_do_not_depend_on_index_spelling() {
    let r = SlicedReps::new();
    let full = slot(r.full, "spelling_i");
    for (space, size) in [(r.physical, Atom::num(4)), (r.extra, r.dh.clone())] {
        for label in ["spelling_i", "spelling_j"] {
            let pairing = ETS.proj(&full, slot(space, label));
            assert_eq!(contracted(&pairing.pow(2)), size, "{pairing}");
            assert_eq!(pairing.pow(2).schoonschip(), size, "{pairing}");
            assert_eq!(pairing.pow(4).schoonschip(), size.pow(2), "{pairing}");
        }
    }
}
