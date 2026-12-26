//! The writer's decisions (group zero, non-zero, the declared products and the coordinates of the index layout) are
//! candidates registered before their decisions, recorded by the one writer and verified by the writer's own gate at
//! the end of every writing, bound to the composition (model, layout, options, entries) and to the emitted text.
//! Plants: an undeclared store, a kept candidate dropped without a decision, a dropped candidate whose record is
//! withheld: each refused by name.

mod store_support;

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use feynkit_renorm::{
    antighost::RemainderImages,
    bases::AllOrderBasis,
    certificate::{self, Boundary, Identity, Verdict},
    functional::LocalFunctional,
    spec::Model,
    store::{Bookkeeping, OrderStore, json::Json},
    writer::{
        MassBasis, NativeColour, WriterOptions, composition_sha256, index_rules::IndexLayout,
        insertion_model,
    },
};
use store_support::text;
use symbolica::domains::rational::Rational;

fn toy() -> Model {
    Model::from_toml(&text("written/toy/toy_two_loop.toml")).expect("toy model")
}

fn toy_store(m: &Model) -> OrderStore {
    OrderStore::from_json(m, &text("written/toy/toy_store_hatted.json.gz")).expect("toy store")
}

/// The producers' fields of this process's fits (prime offset 0), declared as a binary's main declares them.
fn declare() {
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
}

const WRITER: [Boundary; 4] = [
    Boundary::WriterGroupZero,
    Boundary::WriterNonzero,
    Boundary::WriterIndexProduct,
    Boundary::WriterCoordinates,
];

#[test]
fn the_writers_decisions_are_verified_and_bound_to_the_written_text() {
    declare();
    let m = toy();
    let store = toy_store(&m);
    let written = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let c = &written.certificate;
    let i = &c.invocation;
    assert_eq!(
        i.result_sha256,
        certificate::sha256_hex(written.json_text().as_bytes())
    );
    assert!(c.report.obligations > 0, "{:?}", c.report);
    assert_eq!(c.report.obligations, i.candidates.len());
    assert_eq!(i.records, c.records.len());
    assert_eq!(i.records_sha256, certificate::records_sha256(&c.records));
    assert_eq!(i.producer_fields, {
        let mut v = certificate::engine_and_fit_window(0).unwrap();
        v.sort_unstable();
        v.dedup();
        v
    });
    assert!(
        c.records
            .iter()
            .all(|r| WRITER.contains(&r.identity.boundary) && r.identity.scope == i.input_sha256),
        "every record is the writer's, in this writing's scope"
    );
    assert!(
        c.records
            .iter()
            .any(|r| r.identity.boundary == Boundary::WriterNonzero),
        "the non-zero decisions are recorded"
    );
    // the same composition, the same invocation (the scope is the composition's digest)
    let again = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written again");
    assert_eq!(again.certificate.invocation, *i);
    // another composition (the physical options' name), another scope
    let mut o = WriterOptions::couplings(&m);
    o.name = Some("another composition".into());
    let other = insertion_model(&m, &store, &o).expect("written");
    assert_ne!(other.certificate.invocation.input_sha256, i.input_sha256);
}

/// An empty sampling domain certifies nothing. The same live writing with `dimensions = []`, or with no sample, is
/// refused before any evaluation; an honest writing's non-zero records name the dimensions they evaluated (never
/// an empty list).
#[test]
fn an_empty_sampling_domain_is_refused_and_the_evaluated_dimensions_are_recorded() {
    declare();
    let m = toy();
    let store = toy_store(&m);
    let honest = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let nonzero: Vec<_> = honest
        .certificate
        .records
        .iter()
        .filter(|r| r.identity.boundary == Boundary::WriterNonzero)
        .collect();
    assert!(!nonzero.is_empty());
    let options = WriterOptions::couplings(&m);
    for r in &nonzero {
        let certificate::Evidence::Modular { dims, .. } = &r.evidence else {
            panic!("a modular non-zero record: {r:?}")
        };
        assert!(
            !dims.is_empty() && dims.iter().all(|d| options.dimensions.contains(d)),
            "the dimensions evaluated: {dims:?}"
        );
    }
    let mut empty = WriterOptions::couplings(&m);
    empty.dimensions = vec![];
    let err = insertion_model(&m, &store, &empty).unwrap_err().to_string();
    assert!(err.contains("EmptySamplingDomain"), "{err}");
    let mut none = WriterOptions::couplings(&m);
    none.samples = 0;
    let err = insertion_model(&m, &store, &none).unwrap_err().to_string();
    assert!(err.contains("EmptySamplingDomain"), "{err}");
}

#[test]
fn a_writing_of_an_undeclared_store_is_refused_by_name() {
    certificate::clear_producer_fields();
    let m = toy();
    let err = insertion_model(&m, &toy_store(&m), &WriterOptions::couplings(&m))
        .unwrap_err()
        .to_string();
    assert!(err.contains("ProducerFieldsMissing"), "{err}");
}

#[test]
fn a_kept_candidate_dropped_without_a_decision_is_refused() {
    declare();
    let m = toy();
    let store = toy_store(&m);
    let honest = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let kept = honest
        .certificate
        .records
        .iter()
        .find(|r| r.identity.boundary == Boundary::WriterNonzero && r.verdict == Verdict::Fails)
        .expect("a kept candidate with its record")
        .identity
        .clone();
    certificate::plant_skip(kept);
    let err = insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .unwrap_err()
        .to_string();
    assert!(err.contains("UnaccountedDecision"), "{err}");
    certificate::plant_clear();
    insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .expect("the unplanted writing passes");
}

/// The writer's composition is CANONICAL. The canonical options name exactly the 21 fields of `WriterOptions` (a
/// field added and not hashed fails here, or does not compile), and each field changed alone changes them; the
/// writing's scope changes with the sampling dimensions alone (the example: the scope was the same before), with the
/// number of samples, with the antighost rule's parameters and with the store.
#[test]
fn the_composition_binds_every_option_the_model_and_the_store() {
    declare();
    let m = toy();
    let store = toy_store(&m);
    let base = WriterOptions::couplings(&m);
    let c0 = base.canonical();
    let keys: BTreeSet<&str> = c0
        .as_object()
        .expect("an object")
        .keys()
        .map(String::as_str)
        .collect();
    const FIELDS: [&str; 21] = [
        "antighost",
        "bases",
        "coefficient_parameters",
        "dimension",
        "dimensions",
        "hat_dimension",
        "hatted_form",
        "index_layout",
        "insertion_model",
        "mass_basis",
        "max_loop_order",
        "name",
        "native_colour",
        "operators",
        "orders",
        "regulator",
        "samples",
        "scale",
        "split_full_objects",
        "substitutions",
        "tag",
    ];
    assert_eq!(keys, FIELDS.into_iter().collect::<BTreeSet<_>>());
    type Variation = Box<dyn Fn(&mut WriterOptions)>;
    fn v(f: impl Fn(&mut WriterOptions) + 'static) -> Variation {
        Box::new(f)
    }
    let variations: Vec<(&str, Variation)> = vec![
        ("name", v(|o| o.name = Some("x".into()))),
        ("native_colour", v(|o| o.native_colour = NativeColour::None)),
        (
            "substitutions",
            v(|o| o.substitutions.push(("x".into(), Rational::from(2)))),
        ),
        ("max_loop_order", v(|o| o.max_loop_order = Some(1))),
        ("orders", v(|o| o.orders.gauge = "G2".into())),
        ("regulator", v(|o| o.regulator = "eps2".into())),
        ("tag", v(|o| o.tag = "eta2".into())),
        ("dimensions", v(|o| o.dimensions = vec![6, 8])),
        ("samples", v(|o| o.samples += 1)),
        ("dimension", v(|o| o.dimension = "d2".into())),
        ("hat_dimension", v(|o| o.hat_dimension = "dh2".into())),
        ("scale", v(|o| o.scale = None)),
        (
            "operators",
            v(|o| o.operators.push(("op".into(), Json::Null))),
        ),
        (
            "insertion_model",
            v(|o| o.insertion_model = !o.insertion_model),
        ),
        ("hatted_form", v(|o| o.hatted_form = !o.hatted_form)),
        (
            "split_full_objects",
            v(|o| o.split_full_objects = !o.split_full_objects),
        ),
        (
            "antighost",
            v(|o| o.antighost = Some(Arc::new(RemainderImages::default()))),
        ),
        (
            "mass_basis",
            v(|o| {
                o.mass_basis = Some(MassBasis {
                    diagonal: vec!["y".into()],
                    mixed: vec![],
                })
            }),
        ),
        (
            "coefficient_parameters",
            v(|o| o.coefficient_parameters = !o.coefficient_parameters),
        ),
        (
            "bases",
            v(|o| {
                o.bases = Some(BTreeMap::from([(
                    0,
                    Arc::new(AllOrderBasis {
                        ghost_number: 0,
                        hermitian: true,
                        elements: vec![],
                        pinned: false,
                        forms: feynkit_renorm::bases::BasisForms::All,
                        targets: BTreeMap::new(),
                    }),
                )]))
            }),
        ),
        (
            "index_layout",
            v(|o| {
                o.index_layout = Some(IndexLayout {
                    declared: BTreeSet::from(["SU2".to_owned()]),
                })
            }),
        ),
    ];
    assert_eq!(variations.len(), FIELDS.len());
    for (field, f) in &variations {
        let mut o = base.clone();
        f(&mut o);
        let c = o.canonical();
        assert_ne!(
            c[*field], c0[*field],
            "{field}: the canonical options do not change"
        );
        for other in FIELDS.iter().filter(|k| *k != field) {
            assert_eq!(c[*other], c0[*other], "{field} changed {other}");
        }
    }
    // the antighost rule by its parameters
    let a = |d: Vec<usize>| {
        let mut o = base.clone();
        o.antighost = Some(Arc::new(RemainderImages { dimensions: d }));
        o.canonical()["antighost"].clone()
    };
    assert_ne!(a(vec![6, 8]), a(vec![6]));
    // the writing's scope: the sampling dimensions alone (the example), the samples, the store
    let scope = |o: &WriterOptions, s: &OrderStore| {
        composition_sha256(&m, s, o).unwrap_or_else(|e| panic!("the composition: {e}"))
    };
    let s0 = scope(&base, &store);
    assert_eq!(s0, scope(&base, &store), "deterministic");
    let mut o = base.clone();
    o.dimensions = vec![6, 8];
    assert_ne!(scope(&o, &store), s0, "the sampling dimensions alone");
    let mut o = base.clone();
    o.samples += 1;
    assert_ne!(scope(&o, &store), s0, "the samples alone");
    assert_ne!(scope(&base, &with_a_zero_slot(&store)), s0, "the store");
    // through the writing itself: the invocation's input differs with the dimensions alone
    let honest = insertion_model(&m, &store, &base).expect("written");
    let mut o = base.clone();
    o.dimensions = vec![6, 8];
    let other = insertion_model(&m, &store, &o).expect("written with two dimensions");
    assert_ne!(
        other.certificate.invocation.input_sha256,
        honest.certificate.invocation.input_sha256
    );
}

/// BEFORE REGISTRATION: the component obligations are derived before the filter. PLANT: a filter that reads a live
/// candidate as erased (`plant_erase`) is refused (the exact witness's operand is not the exact zero form). The honest
/// writing witnesses its exact erasures exactly (the zero form, replayed):
/// `writer_written.rs::the_exact_erasures_of_the_components_are_witnessed_exactly`.
#[test]
fn a_live_candidate_erased_by_the_filter_is_refused() {
    declare();
    let m = toy();
    let store = toy_store(&m);
    let honest = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let kept = honest
        .certificate
        .records
        .iter()
        .find(|r| r.identity.boundary == Boundary::WriterNonzero && r.verdict == Verdict::Fails)
        .expect("a kept candidate with its record")
        .identity
        .clone();
    certificate::plant_erase(kept);
    let err = insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .map(|_| ())
        .err()
        .map(|e| e.to_string())
        .unwrap_or_else(|| {
            "ACCEPTED: the candidate erased by the filter went unnoticed".to_owned()
        });
    certificate::plant_clear();
    assert!(
        err.contains("SubstitutedEvidence") && err.contains("not the exact zero form"),
        "{err}"
    );
    insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .expect("the unplanted writing passes");
    // the honest side (exact erasures witnessed exactly) needs expanded group slots, which the toy has none of:
    // writer_written.rs::the_exact_erasures_of_the_components_are_witnessed_exactly (the one-family Q Qbar classes)
}

/// AFTER THE DECISION: a candidate decided non-zero is kept only once its contribution reached the cells. PLANTS: a
/// kept candidate's contribution dropped before the cells (`plant_drop`; its component keeps another candidate, so
/// the component still writes a vertex) is refused; a written cell dropped without its decision is refused.
#[test]
fn a_kept_contribution_or_a_cell_dropped_after_the_decision_is_refused() {
    declare();
    let m = toy();
    // the toy stores one Laurent slot per entry: a second, non-zero slot of `deltaS1` makes two candidates of one
    // component (its two rules), both decided non-zero
    let store = with_a_second_slot(&toy_store(&m));
    let honest = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let fails: Vec<&Identity> = honest
        .certificate
        .records
        .iter()
        .filter(|r| r.identity.boundary == Boundary::WriterNonzero && r.verdict == Verdict::Fails)
        .map(|r| &r.identity)
        .collect();
    let at = |i: &Identity| {
        let parts: Vec<&str> = i.key.split('|').collect();
        (
            i.class.clone(),
            parts[0].to_owned(),
            parts[parts.len() - 1].to_owned(),
        )
    };
    let dropped = (*fails
        .iter()
        .find(|a| fails.iter().any(|b| b.key != a.key && at(b) == at(a)))
        .expect("a component with two kept candidates"))
    .clone();
    certificate::plant_drop(dropped);
    let err = insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .map(|_| ())
        .err()
        .map(|e| e.to_string())
        .unwrap_or_else(|| "ACCEPTED: the dropped contribution went unnoticed".to_owned());
    certificate::plant_clear();
    assert!(
        err.contains("UnaccountedDecision")
            && err.contains("decided non-zero and absent from the result"),
        "{err}"
    );
    // a written cell dropped without its decision, in a component that writes another cell (the only cell of a
    // component dropped empties its vertex, which the writer refuses before the gate: "non-zero but its terms cancel")
    let i = &honest.certificate.invocation;
    let cells: Vec<&Vec<String>> = i
        .survivors
        .iter()
        .filter(|r| r[0] == Boundary::WriterNonzero.name() && r[2].contains("|cell|"))
        .collect();
    let component = |r: &Vec<String>| {
        (
            r[1].clone(),
            r[2].split("|cell|").next().unwrap_or_default().to_owned(),
        )
    };
    let row = *cells
        .iter()
        .find(|a| {
            cells
                .iter()
                .any(|b| b[2] != a[2] && component(b) == component(a))
        })
        .unwrap_or_else(|| panic!("a component with two written cells ({} cells)", cells.len()));
    let class: Vec<String> = row[1].split(' ').map(str::to_owned).collect();
    let mut cell = Identity::new(
        Boundary::WriterNonzero,
        &i.input_sha256,
        "writer",
        Boundary::WriterNonzero.name(),
        &class,
    );
    cell.key = row[2].clone();
    certificate::plant_skip(cell);
    let err = insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .map(|_| ())
        .err()
        .map(|e| e.to_string())
        .unwrap_or_else(|| "ACCEPTED: the dropped cell went unnoticed".to_owned());
    certificate::plant_clear();
    assert!(
        err.contains("UnaccountedDecision") && err.contains("|cell|"),
        "{err}"
    );
    insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .expect("the unplanted writing passes");
}

/// The toy's store with a slot of `deltaS1` stored as ZERO (as the direct closing stores a zero slot,
/// `LocalFunctional::default()`): the writer meets rules whose value is the zero expression and drops them with exact
/// records.
fn with_a_zero_slot(store: &OrderStore) -> OrderStore {
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        if e.name == "deltaS1" {
            assert!(e.bookkeeping != Bookkeeping::B && e.keys() == [(0, -1)]);
            e.laurent.insert((0, -2), LocalFunctional::default());
        }
        out.add(e).unwrap();
    }
    assert!(out.entry("deltaS1").is_some());
    out
}

/// The toy's store with a second, NON-ZERO slot of `deltaS1` (its `(0, -1)` functional again at `(0, -2)`): two rules
/// of one entry, so every component of its classes has two candidates decided non-zero.
fn with_a_second_slot(store: &OrderStore) -> OrderStore {
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        if e.name == "deltaS1" {
            assert!(e.bookkeeping != Bookkeeping::B && e.keys() == [(0, -1)]);
            let f = e.laurent[&(0, -1)].clone();
            e.laurent.insert((0, -2), f);
        }
        out.add(e).unwrap();
    }
    assert_eq!(out.entry("deltaS1").map(|e| e.keys().len()), Some(2));
    out
}

#[test]
fn a_dropped_candidate_whose_record_is_withheld_is_refused() {
    declare();
    let m = toy();
    let store = with_a_zero_slot(&toy_store(&m));
    let honest = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let dropped = honest
        .certificate
        .records
        .iter()
        .find(|r| r.verdict == Verdict::Holds)
        .expect("a candidate dropped with its record")
        .identity
        .clone();
    assert_eq!(dropped.boundary, Boundary::WriterGroupZero);
    certificate::plant_suppress(dropped);
    let err = insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .unwrap_err()
        .to_string();
    assert!(err.contains("UnaccountedDecision"), "{err}");
    certificate::plant_clear();
    insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .expect("the unplanted writing passes");
}

/// The expected contributions, recorded on their own and mapped through the index reduction and the minimisation, are
/// reconciled with the FINAL matrix by exact value. PLANT (a): the contributions of one candidate lost at cells that
/// another candidate's contributions occupy (the toy's two slots of `deltaS1` carry the same functional, so every
/// contribution of the second shares its cell with one of the first), the candidate still counted as having reached
/// them (`plant_lose`: every cell stays written, so the occupancy and the gate pass it): refused
/// `UnreconciledContribution`; the unplanted writing passes. Plants (b) and (c), a null and a wrong coupling in one of
/// two written cells of a final rule (the toy's final rules have one written cell each): `tests/writer_written.rs::
/// a_null_or_wrong_coupling_in_one_of_two_final_cells_is_refused_by_the_reconciliation`.
#[test]
fn a_contribution_lost_at_an_occupied_cell_is_refused_by_the_reconciliation() {
    declare();
    let m = toy();
    let store = with_a_second_slot(&toy_store(&m));
    let honest = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let fails: Vec<&Identity> = honest
        .certificate
        .records
        .iter()
        .filter(|r| r.identity.boundary == Boundary::WriterNonzero && r.verdict == Verdict::Fails)
        .map(|r| &r.identity)
        .collect();
    let at = |i: &Identity| {
        let parts: Vec<&str> = i.key.split('|').collect();
        (
            i.class.clone(),
            parts[0].to_owned(),
            parts[parts.len() - 1].to_owned(),
        )
    };
    let lost = (*fails
        .iter()
        .find(|a| fails.iter().any(|b| b.key != a.key && at(b) == at(a)))
        .expect("a component with two kept candidates"))
    .clone();
    let writing = || {
        insertion_model(&m, &store, &WriterOptions::couplings(&m))
            .map(|_| ())
            .err()
            .map(|e| e.to_string())
    };
    // (a) the occupancy-only omission
    certificate::plant_lose(lost.clone());
    let err =
        writing().unwrap_or_else(|| "ACCEPTED: the lost contribution went unnoticed".to_owned());
    certificate::plant_clear();
    assert!(
        err.contains("UnreconciledContribution")
            && err.contains("its final matrix is not the sum of its expected contributions"),
        "(a) a contribution lost at an occupied cell ({lost:?}): {err}"
    );
    insertion_model(&m, &store, &WriterOptions::couplings(&m))
        .expect("the unplanted writing passes");
}
