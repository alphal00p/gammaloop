//! Focused tests of the reader's pre-use decision (C2, C3): the route logic with a TEST DOUBLE of the record check (the
//! double records what the reader handed it). A genuine record through the production check is the fixture
//! (`tests/ng_preuse_prelaunch.rs`), not used here.

use std::cell::RefCell;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};

use super::*;
use crate::model_admission::{MAKER_INPUT, RECORD_NOT_THE_PIN};

const PIN: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
const OTHER: &str = "fedcba9876543210fedcba9876543210fedcba9876543210fedcba9876543210";

/// A run model holding only an index-model block: two dual generation spaces of dimension `dim` in a flavour group
/// (`flavour` true) or in no group, and a symbolic colour-like space in no group.
fn model(dim: Value, flavour: bool) -> Vec<u8> {
    let mut block = json!({
        "format": crate::index_model::FORMAT,
        "conventions": {},
        "index_spaces": [
            {"name": "gen", "dim": dim, "dual": "genbar"},
            {"name": "genbar", "dim": dim, "dual": "gen"},
            {"name": "col", "dim": "N_c", "dual": "colbar"},
            {"name": "colbar", "dim": "N_c", "dual": "col"},
        ],
        "gradings": [],
        "tensors": [],
        "particles": {},
        "rules": {},
    });
    if flavour {
        block["groups"] = json!([{"name": "flavour", "kind": "flavour", "spaces": {"Q": "gen", "Qbar": "genbar"}}]);
    }
    serde_json::to_vec(&json!({"extensions": {"hepkit_renorm": {"index_model": block}}})).expect("serialises")
}

fn symbolic() -> Vec<u8> {
    model(json!("N_g"), true)
}

fn numeric() -> Vec<u8> {
    model(json!(3), true)
}

/// What the double saw: (record, pin, model bytes, port, order, rank table bytes).
type Seen = RefCell<Vec<(PathBuf, String, Vec<u8>, String, u32, Option<Vec<u8>>)>>;

fn double<'s>(seen: &'s Seen, answer: Result<&'s str, Refusal>) -> impl FnOnce(&Path, &str, &PreUseSubject<'_>, Option<CompositionAnchor<'_>>) -> Result<Admitted, Refusal> + 's {
    move |record, pin, s, _| {
        seen.borrow_mut().push((
            record.to_path_buf(),
            pin.to_owned(),
            s.model_bytes.to_vec(),
            s.port_model.to_owned(),
            s.order,
            s.rank_table_bytes.map(<[u8]>::to_vec),
        ));
        answer.map(|p| Admitted { pin: p.to_owned(), report: Value::Null })
    }
}

fn stated<'a>(pin: Option<&'a str>, record: Option<&'a Path>) -> Stated<'a> {
    Stated { pin, record, ..Stated::default() }
}

fn name<T: std::fmt::Debug>(r: Result<T, Refusal>) -> &'static str {
    r.expect_err("a refusal").name
}

#[test]
fn the_block_predicate_reads_a_symbolic_flavour_space_only() {
    let read = |b: Vec<u8>| run_model_symbolic(&b).expect("the block reads");
    assert!(read(symbolic()));
    assert!(!read(numeric()), "a flavour group of integer dimension is not symbolic");
    assert!(!read(model(json!("N_g"), false)), "a symbolic space outside a flavour group is not the port's multiplicity");
    assert!(!read(b"{}".to_vec()), "no block: not symbolic");
    assert_eq!(name(run_model_symbolic(b"not json")), RUN_MODEL_UNREADABLE);
}

#[test]
fn a_sealed_order_reads_nothing_and_refuses_a_statement() {
    let seen = Seen::default();
    let record = Path::new("/nonexistent/record.json");
    for order in [0, 1, 2] {
        // an unknown port and bytes that are not JSON: nothing is read at a sealed order
        let r = admit_with(order, "no_such_port", b"not json", None, Stated::default(), double(&seen, Ok(PIN)));
        assert!(matches!(r, Ok(None)), "order {order}");
        for s in [stated(Some(PIN), None), stated(None, Some(record)), stated(Some(PIN), Some(record))] {
            let r = admit_with(order, "sm_ng", &symbolic(), None, s, double(&seen, Ok(PIN)));
            assert_eq!(name(r), STATED_NOT_REQUIRED, "order {order}");
        }
    }
    assert!(seen.borrow().is_empty(), "the record's check never ran");
}

#[test]
fn a_numeric_port_on_the_route_needs_an_agreeing_model_and_no_statement() {
    let seen = Seen::default();
    let record = Path::new("/nonexistent/record.json");
    let r = admit_with(3, "sm_one_family", &numeric(), None, Stated::default(), double(&seen, Ok(PIN)));
    assert!(matches!(r, Ok(None)));
    // the relabelled port: a numeric port over a symbolic run model cannot downgrade the route
    let r = admit_with(3, "sm_one_family", &symbolic(), None, Stated::default(), double(&seen, Ok(PIN)));
    assert_eq!(name(r), PORT_NOT_THE_RUN_MODEL);
    let r = admit_with(4, "sm_one_family", &numeric(), None, stated(Some(PIN), Some(record)), double(&seen, Ok(PIN)));
    assert_eq!(name(r), STATED_NOT_REQUIRED);
    assert_eq!(name(admit_with(3, "no_such_port", &numeric(), None, Stated::default(), double(&seen, Ok(PIN)))), MAKER_INPUT);
    assert!(seen.borrow().is_empty());
}

#[test]
fn a_symbolic_port_on_the_route_requires_the_pin_and_the_record() {
    let seen = Seen::default();
    let record = Path::new("/nonexistent/record.json");
    let r = admit_with(3, "sm_ng", &symbolic(), None, Stated::default(), double(&seen, Ok(PIN)));
    assert_eq!(name(r), PIN_NOT_STATED, "an older plan or a writer without the record");
    let r = admit_with(3, "sm_ng", &symbolic(), None, stated(None, Some(record)), double(&seen, Ok(PIN)));
    assert_eq!(name(r), PIN_NOT_STATED);
    let r = admit_with(3, "sm_ng", &symbolic(), None, stated(Some(PIN), None), double(&seen, Ok(PIN)));
    assert_eq!(name(r), RECORD_NOT_GIVEN);
    assert!(seen.borrow().is_empty());
}

#[test]
fn the_record_is_checked_over_the_readers_own_bytes_port_order_and_rank_table() {
    let seen = Seen::default();
    let record = Path::new("/nonexistent/record.json");
    let bytes = symbolic();
    let table = b"the rank table".to_vec();
    let a = admit_with(3, "sm_ng", &bytes, Some(&table), stated(Some(PIN), Some(record)), double(&seen, Ok(PIN)))
        .expect("admitted")
        .expect("on the route");
    assert_eq!(a.pin, PIN);
    let seen = seen.into_inner();
    assert_eq!(seen.len(), 1);
    assert_eq!(seen[0], (record.to_path_buf(), PIN.to_owned(), bytes, "sm_ng".to_owned(), 3, Some(table)));
    // the plan writer holds no rank table
    let seen = Seen::default();
    admit_with(5, "sm_ng", &symbolic(), None, stated(Some(PIN), Some(record)), double(&seen, Ok(PIN))).expect("admitted");
    assert_eq!((seen.borrow()[0].4, seen.borrow()[0].5.clone()), (5, None));
}

#[test]
fn the_check_runs_before_the_model_is_parsed_and_its_refusal_passes_through() {
    let record = Path::new("/nonexistent/record.json");
    // the check first: a refusal of the check is the answer even for bytes that are not JSON
    let seen = Seen::default();
    let foreign = Refusal { name: crate::model_admission::FOREIGN_MODEL, detail: "another model".into() };
    let r = admit_with(3, "sm_ng", b"not json", None, stated(Some(PIN), Some(record)), double(&seen, Err(foreign)));
    assert_eq!(name(r), crate::model_admission::FOREIGN_MODEL);
    // an admitted check, then the model's agreement: bytes that are not JSON are refused after the check ran
    let seen = Seen::default();
    let r = admit_with(3, "sm_ng", b"not json", None, stated(Some(PIN), Some(record)), double(&seen, Ok(PIN)));
    assert_eq!(name(r), RUN_MODEL_UNREADABLE);
    assert_eq!(seen.borrow().len(), 1);
    // a symbolic port over a numeric run model: refused after the check
    let seen = Seen::default();
    let r = admit_with(3, "sm_ng", &numeric(), None, stated(Some(PIN), Some(record)), double(&seen, Ok(PIN)));
    assert_eq!(name(r), PORT_NOT_THE_RUN_MODEL);
    // a check that admits another pin than the reader's
    let seen = Seen::default();
    let r = admit_with(3, "sm_ng", &symbolic(), None, stated(Some(PIN), Some(record)), double(&seen, Ok(OTHER)));
    assert_eq!(name(r), RECORD_NOT_THE_PIN);
}

#[test]
fn the_production_check_refuses_a_missing_record_file() {
    let r = admit(3, "sm_ng", &symbolic(), None, stated(Some(PIN), Some(Path::new("/nonexistent/record.json"))));
    assert_eq!(name(r), crate::model_admission::RECORD_UNREADABLE);
}

#[test]
fn the_plan_port_is_the_steps_resolver_on_the_route_and_the_builtin_off_it() {
    use crate::classes::step_model;
    use crate::spec::Model;
    // on the route a symbolic port is the step's own model (classes::step_model(port, order, None))
    for order in [3, 4] {
        let port = plan_port("sm_ng", order).expect("the symbolic port loads on the route");
        let (step, sampling) = step_model("sm_ng", order, None).expect("the step's resolver");
        assert_eq!(port, step, "order {order}: the very model the consuming step loads");
        assert!(port.is_symbolic() && port.name() == "sm_ng");
        let (s, size) = sampling.expect("a symbolic port is sampled");
        assert_eq!((port.generations(), size.margin, s.loop_order), (size.size(), 0, order), "order {order}");
    }
    // off the route: Model::builtin as before (a symbolic port refused there, the sealed plans untouched)
    for order in [0, 1, 2] {
        let e = plan_port("sm_ng", order).expect_err("a symbolic port off the route");
        assert!(e.contains("NoSamplingSize"), "order {order}: {e}");
    }
    // a numeric port: the same model on and off the route (a numeric plan keeps its bytes)
    let builtin = Model::builtin("sm_one_family").expect("the one-family model");
    for order in [1, 2, 3, 4] {
        assert_eq!(plan_port("sm_one_family", order).expect("a numeric port"), builtin, "order {order}");
    }
    // an unknown port is refused by name on and off the route: no fallback
    for order in [2, 3] {
        assert!(plan_port("no_such_port", order).expect_err("unknown").contains("no_such_port"), "order {order}");
    }
}

#[test]
fn the_writer_admits_then_resolves_the_one_named_port_and_never_falls_back() {
    let record = Path::new("/nonexistent/record.json");
    // the successful symbolic route (the check DOUBLED): the named port is the one the check saw, and the plan's port
    // is that port, resolved by the step's resolver
    let seen = Seen::default();
    let a = admit_with(3, "sm_ng", &symbolic(), None, stated(Some(PIN), Some(record)), double(&seen, Ok(PIN)))
        .expect("admitted")
        .expect("on the route");
    assert_eq!(a.pin, PIN);
    let port = plan_port("sm_ng", 3).expect("resolved");
    assert!(port.is_symbolic());
    assert_eq!(port.name(), seen.borrow()[0].3, "planning port = the port the record was checked for");
    // a wrong numeric port on symbolic bytes: refused by the admission, which the writer runs before the resolver,
    // with or without a record (no fallback to the one-family model)
    let seen = Seen::default();
    for s in [Stated::default(), stated(Some(PIN), Some(record))] {
        let r = admit_with(3, "sm_one_family", &symbolic(), None, s, double(&seen, Ok(PIN)));
        assert_eq!(name(r), PORT_NOT_THE_RUN_MODEL);
    }
    assert!(seen.borrow().is_empty(), "the record's check never ran for the wrong port");
}

#[test]
fn every_refusal_name_is_listed_once() {
    let set: std::collections::BTreeSet<&str> = REFUSALS.iter().copied().collect();
    assert_eq!(set.len(), REFUSALS.len());
}

// ------------------------------------------ the trusted composition and the seal

/// A double that admits `PIN` and records the trusted composition it was handed.
fn double_anchor<'s>(
    seen: &'s RefCell<Vec<Option<String>>>,
) -> impl FnOnce(&Path, &str, &PreUseSubject<'_>, Option<CompositionAnchor<'_>>) -> Result<Admitted, Refusal> + 's {
    move |_, _, _, anchor| {
        seen.borrow_mut().push(anchor.map(|a| format!("{a:?}")));
        Ok(Admitted { pin: PIN.to_owned(), report: Value::Null })
    }
}

#[test]
fn the_trusted_composition_is_a_statement_refused_where_nothing_is_read() {
    let seen = Seen::default();
    let record = Path::new("/nonexistent/record.json");
    let alone = Stated { composition_producer: Some(OTHER), ..Stated::default() };
    let full = Stated { composition_producer: Some(OTHER), ..stated(Some(PIN), Some(record)) };
    for order in [0, 1, 2] {
        for s in [alone, full, Stated { sealed: true, ..full }] {
            let r = admit_with(order, "sm_ng", &symbolic(), None, s, double(&seen, Ok(PIN)));
            assert_eq!(name(r), STATED_NOT_REQUIRED, "order {order}: a sealed order");
        }
    }
    for s in [alone, full] {
        let r = admit_with(3, "sm_one_family", &numeric(), None, s, double(&seen, Ok(PIN)));
        assert_eq!(name(r), STATED_NOT_REQUIRED, "a numeric port");
    }
    // the seal alone is no statement (a frozen numeric or sealed-order run reads nothing, as before)
    let r = admit_with(2, "sm_ng", &symbolic(), None, Stated { sealed: true, ..Stated::default() }, double(&seen, Ok(PIN)));
    assert!(matches!(r, Ok(None)), "{r:?}");
    assert!(seen.borrow().is_empty(), "the record's check never ran");
}

#[test]
fn the_trusted_composition_reaches_the_check_with_the_runs_phase() {
    let record = Path::new("/nonexistent/record.json");
    for (s, want) in [
        (stated(Some(PIN), Some(record)), None),
        (Stated { composition_producer: Some(OTHER), ..stated(Some(PIN), Some(record)) }, Some(format!("{:?}", CompositionAnchor::BeforeSeal(OTHER)))),
        (
            Stated { composition_producer: Some(OTHER), sealed: true, ..stated(Some(PIN), Some(record)) },
            Some(format!("{:?}", CompositionAnchor::Sealed(OTHER))),
        ),
    ] {
        let seen = RefCell::new(Vec::new());
        admit_with(3, "sm_ng", &symbolic(), None, s, double_anchor(&seen)).expect("admitted").expect("on the route");
        assert_eq!(seen.into_inner(), vec![want]);
    }
}

#[test]
fn the_production_check_refuses_an_owed_trusted_composition_after_the_records_own_refusals() {
    // the record's own refusal first (a missing file), with and without the anchor
    for s in [stated(Some(PIN), Some(Path::new("/nonexistent/record.json"))), Stated { composition_producer: Some(OTHER), ..stated(Some(PIN), Some(Path::new("/nonexistent/record.json"))) }] {
        assert_eq!(name(admit(3, "sm_ng", &symbolic(), None, s)), crate::model_admission::RECORD_UNREADABLE);
    }
}

// ------------------------------------------------------------------------------------------ the vertex cut

#[test]
fn a_run_without_a_counterterm_vertex_needs_no_record_and_takes_none() {
    let record = Path::new("/nonexistent/record.json");
    let cut = |s: Stated<'static>| Stated { vertex_cut: VertexCut::LoopOrderZero, ..s };
    let seen = Seen::default();
    for order in [3, 4] {
        assert_eq!(admit_with(order, "sm_ng", &symbolic(), None, cut(Stated::default()), double(&seen, Ok(PIN))), Ok(None));
        // whatever part of a record is stated: refused, never read and never ignored
        for s in [
            stated(Some(PIN), None),
            stated(None, Some(record)),
            stated(Some(PIN), Some(record)),
            Stated { composition_producer: Some(OTHER), ..Stated::default() },
        ] {
            let r = admit_with(order, "sm_ng", &symbolic(), None, cut(s), double(&seen, Ok(PIN)));
            assert_eq!(name(r), STATED_NOT_REQUIRED, "order {order}: {s:?}");
        }
        // the port is still the run model's, in both directions
        for (port, model) in [("sm_ng", numeric()), ("sm_one_family", symbolic())] {
            let r = admit_with(order, port, &model, None, cut(Stated::default()), double(&seen, Ok(PIN)));
            assert_eq!(name(r), PORT_NOT_THE_RUN_MODEL, "order {order}, port {port}");
        }
        // without the cut the record is needed as before
        let r = admit_with(order, "sm_ng", &symbolic(), None, Stated::default(), double(&seen, Ok(PIN)));
        assert_eq!(name(r), PIN_NOT_STATED);
    }
    assert!(seen.borrow().is_empty(), "the record's check never ran");
}
