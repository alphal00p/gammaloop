//! The consumer's obligations of the reader's decoding are derived from the BOUND classes before any decoding
//! (`certificate::class_obligations`), met by records (`verify`, must hold) or by the reader's verified class-level
//! result (`certificate::consume_class_results`); the `N_g` envelope is bound to its solve input, its entries' slots
//! (structural zeros included) and its powers when the record is made (`ng_envelope::NgEnvelope::bind`). Honest
//! read-back passes; missing evidence refuses. The envelope's entry set comes from the solve's order and the store
//! contract, its powers from the graded report's own results, its covariance verdicts per required slot (zeros
//! included); null payloads refuse. The envelope is a RECORD only; its admission (`NgEnvelope::admit`) and the plants
//! that tested it are deleted with it; an `N_g` result is admitted only by the reader of the result file
//! (tests/d18_result.rs).

mod store_support;

use feynkit_renorm::{
    certificate::{
        self, Boundary, Certificate, ClassResult, Disposition, Identity, Operand, RefusalName,
        certify_in_fields, class_obligations, consume_class_results, verify,
    },
    flavour_checks::FlavourCheck,
    functional::LocalFunctional,
    ng_envelope::{
        ENVELOPE_SCHEMA_R6, NgEnvelope, covariance_key, covariance_verdict, required_covariance,
        solve_entries, store_slots, zero_slot_verdict,
    },
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use serde_json::{Value, json};
use store_support::text;

const SCOPE: &str = "read-back scope";

fn window() -> Vec<u64> {
    certificate::engine_and_fit_window(0).unwrap()
}

fn classes() -> Vec<Vec<String>> {
    [["X", "X"], ["E", "E"], ["F", "gh_X"]]
        .iter()
        .map(|c| c.iter().map(|s| (*s).to_owned()).collect())
        .collect()
}

fn operand_text(class: &[String]) -> String {
    format!("decoded {}", class.join(" "))
}

/// The consumer's replay of a read-back operand: from the class it bound.
fn replay(c: &Certificate) -> Option<String> {
    Some(certificate::sha256_hex(
        operand_text(&c.identity.class).as_bytes(),
    ))
}

/// A reader decoding each class in `read` (a stand-in for the reader's per-class decision in the fields of
/// `decision_fields`); `unequal` decodes to something else than its record.
fn read_back(read: &[Vec<String>], unequal: Option<&[String]>) -> Vec<Certificate> {
    let _scope = certificate::ScopeGuard::hold_bound(&window());
    for c in read {
        let equal = unequal != Some(c.as_slice());
        certify_in_fields(
            Identity::new(Boundary::ReadBack, SCOPE, "read back", "reader decoding", c),
            "the decoded class equals its record",
            Disposition::Admitted,
            Disposition::Admitted,
            Some(Operand::of_text(&operand_text(c), &[SCOPE.to_owned()])),
            &[],
            "test",
            |_, _| Ok::<bool, String>(equal),
            |r| r.to_string(),
        )
        .unwrap();
    }
    certificate::take_scope(SCOPE)
}

fn obligations() -> Vec<Identity> {
    // derived from the bound classes BEFORE any decoding (a repeated class is one obligation)
    let mut bound = classes();
    bound.push(bound[0].clone());
    class_obligations(
        Boundary::ReadBack,
        SCOPE,
        "read back",
        "reader decoding",
        &bound,
    )
}

#[test]
fn an_honest_read_back_passes_and_missing_or_foreign_evidence_is_refused() {
    let obligations = obligations();
    assert_eq!(obligations.len(), 3);
    let honest = read_back(&classes(), None);
    let report = verify(&obligations, &[], &honest, &window(), &replay, true).expect("honest");
    assert_eq!((report.obligations, report.holds), (3, 3));
    // missing evidence: one class not read (or its record omitted)
    let omitted: Vec<Certificate> = honest[1..].to_vec();
    let e = verify(&obligations, &[], &omitted, &window(), &replay, true).unwrap_err();
    assert_eq!(e.name, RefusalName::UnaccountedDecision, "{e}");
    // a record for a class that was not bound
    let mut foreign = honest.clone();
    foreign.extend(read_back(&[vec!["H".to_owned(), "H".to_owned()]], None));
    let e = verify(&obligations, &[], &foreign, &window(), &replay, true).unwrap_err();
    assert_eq!(e.name, RefusalName::SubstitutedEvidence, "{e}");
    // a read-back that does not hold
    let all = classes();
    let wrong = read_back(&all, Some(all[2].as_slice()));
    let e = verify(&obligations, &[], &wrong, &window(), &replay, true).unwrap_err();
    assert_eq!(e.name, RefusalName::CheckFails, "{e}");
}

#[test]
fn the_readers_verified_class_results_are_consumed_for_the_bound_inventory() {
    let obligations = obligations();
    let result = |c: &Vec<String>, mismatches| ClassResult {
        class: c.clone(),
        compared: 12,
        mismatches,
    };
    let honest: Vec<ClassResult> = classes().iter().map(|c| result(c, 0)).collect();
    let report = consume_class_results(&obligations, &honest).expect("honest");
    assert_eq!((report.obligations, report.holds), (3, 3));
    // an omitted class result
    let e = consume_class_results(&obligations, &honest[..2]).unwrap_err();
    assert_eq!(e.name, RefusalName::UnaccountedDecision, "{e}");
    // a returned mismatch
    let mut wrong = honest.clone();
    wrong[0].mismatches = 1;
    let e = consume_class_results(&obligations, &wrong).unwrap_err();
    assert_eq!(e.name, RefusalName::ReaderMismatch, "{e}");
    // a result for a class not bound; two results for one class
    let mut foreign = honest.clone();
    foreign.push(result(&vec!["H".to_owned(), "H".to_owned()], 0));
    let e = consume_class_results(&obligations, &foreign).unwrap_err();
    assert_eq!(e.name, RefusalName::SubstitutedEvidence, "{e}");
    let mut twice = honest.clone();
    twice.push(honest[0].clone());
    let e = consume_class_results(&obligations, &twice).unwrap_err();
    assert_eq!(e.name, RefusalName::DuplicateEvidence, "{e}");
}

fn toy() -> Model {
    Model::from_toml(&text("written/toy/toy_two_loop.toml")).expect("toy model")
}

/// The toy's store as the solve of order 1 leaves it (target 2), `change` applied to its entries: the toy's entries
/// with the solve's entries completed ([`solve_entries`]: `deltaS1` is the toy's; `DeltaS1` and the source `a1` are
/// made here from the toy's `bd_DeltaS1` and `bd_deltaS1`).
fn store(m: &Model, change: impl Fn(&mut StoreEntry, usize)) -> OrderStore {
    let base =
        OrderStore::from_json(m, &text("written/toy/toy_store_hatted.json.gz")).expect("toy store");
    let from = |name: &str, key: (u32, i32)| base.entry(name).expect(name).coefficient(key);
    let mut all: Vec<StoreEntry> = base.entries().to_vec();
    all.push(
        StoreEntry::new(
            "DeltaS1",
            1,
            Role::Breaking,
            [((0, 0), from("bd_DeltaS1", (0, 0)))],
            "the solve's DeltaS1 (test fixture)",
        )
        .unwrap(),
    );
    all.push(
        StoreEntry::new(
            "a1",
            1,
            Role::Breaking,
            [((0, -1), from("bd_deltaS1", (0, -1)))],
            "the solve's source a1 (test fixture)",
        )
        .unwrap(),
    );
    let mut out = OrderStore::new(base.model(), base.target()).unwrap();
    for (n, mut e) in all.into_iter().enumerate() {
        change(&mut e, n);
        out.add(e).unwrap();
    }
    assert_eq!(solve_entries(1, out.target()), ["deltaS1", "DeltaS1", "a1"]);
    out
}

/// The toy's `deltaS1` (its index in the store and its one slot, `eps^-1`): the entry the other run changes and the
/// one that gets a slot stored as zero (`eps^-2`).
fn delta_s1(s: &OrderStore) -> (usize, (u32, i32), (u32, i32)) {
    let n = s
        .entries()
        .iter()
        .position(|e| e.name == "deltaS1")
        .expect("the toy's deltaS1");
    assert_eq!(s.entries()[n].keys(), [(0, -1)]);
    (n, (0, -1), (0, -2))
}

/// A graded report as `GradedReport::to_json` writes it (`st_solve/graded.rs:195-207`), certifying the powers
/// `powers`.
fn graded(powers: &[u32]) -> Value {
    json!({
        "fields": [2_305_843_009_213_693_951_u64, 2_305_843_009_213_693_723_u64],
        "rank_complex": [3, 3],
        "powers": powers.iter().map(|k| json!({
            "power": k,
            "columns": 3,
            "excluded": 0,
            "unique": true,
            "stages": [
                {"stage": "b(Q) (x) C, embedding +i", "rank": 3, "consistent": true},
                {"stage": "real", "rank": 3, "consistent": true},
            ],
        })).collect::<Vec<_>>(),
        "verified_classes": 4,
        "verified_samples": 12,
        "verified_condition_rows": 2,
    })
}

/// The covariance verdicts of every required slot of `s` (the provider helpers): a checked slot passes in its
/// classes, a slot stored as zero carries the explicit zero verdict.
fn covariance(s: &OrderStore) -> Value {
    Value::Object(
        required_covariance(1, s)
            .unwrap()
            .into_iter()
            .map(|(k, zero)| {
                let w = if zero {
                    zero_slot_verdict()
                } else {
                    covariance_verdict(&FlavourCheck {
                        classes: 2,
                        nonzero: 1,
                        failed: vec![],
                    })
                };
                (k, w)
            })
            .collect(),
    )
}

/// The `N_g` envelope is a RECORD only. What its producer binds is checked when the record is MADE
/// ([`NgEnvelope::bind`]: the coverage derived from the evidence, every slot of the solve's entries with its digest,
/// the structural zeros by name), and the record READS back (its schema, its fields' types, no null payload). Nothing
/// admits a store or a result by it.
#[test]
fn the_ng_envelope_is_a_record_bound_to_its_solve_input_slots_and_powers() {
    let m = toy();
    let a = store(&m, |_, _| {});
    let (n, _, zero_key) = delta_s1(&a);
    let env = |s: &OrderStore, x: &str| {
        NgEnvelope::bind(1, graded(&[0, 1]), covariance(s), x, s).unwrap()
    };
    let env_a = env(&a, "x_a");
    // the record reads back as written, with what it binds
    assert_eq!(NgEnvelope::from_json(&env_a.to_json()).unwrap(), env_a);
    assert_eq!(env_a.solve_input_sha256, "x_a");
    assert_eq!(env_a.powers, [0, 1]);
    let entries = solve_entries(1, a.target());
    let (slots_a, zeros_a) = store_slots(&a, &entries).unwrap();
    assert_eq!((&env_a.slots, &env_a.zero_slots), (&slots_a, &zeros_a));
    // the powers: k = 0..=l, from the graded report (the producer cannot bind a short report)
    let e = NgEnvelope::bind(1, graded(&[0]), covariance(&a), "x_a", &a).unwrap_err();
    assert_eq!(e.name, RefusalName::NgEvidenceMismatch, "{e}");
    assert!(e.detail.contains("powers"), "{e}");
    // a STRUCTURAL ZERO: a slot stored as zero is covered by name
    let z = store(&m, |e, k| {
        if k == n {
            e.laurent.insert(zero_key, LocalFunctional::default());
        }
    });
    let (_, zeros) = store_slots(&z, &entries).unwrap();
    let new: Vec<&String> = zeros.iter().filter(|s| !zeros_a.contains(*s)).collect();
    assert_eq!(new, ["deltaS1|-2"], "{zeros:?}");
    let env_z = env(&z, "x_z");
    assert_eq!(env_z.zero_slots, zeros);
    assert!(env_z.slots.contains_key("deltaS1|-2"));
}

/// The store of the plants: the solve's store of order 1 with a slot of `deltaS1` stored as zero.
fn zero_store() -> OrderStore {
    let m = toy();
    store(&m, |e, _| {
        if e.name == "deltaS1" {
            e.laurent.insert((0, -2), LocalFunctional::default());
        }
    })
}

/// The record made from planted evidence: its refusal's detail (`NgEvidenceMismatch`); a record made is the plant's
/// failure.
fn bind_refused(z: &OrderStore, graded_report: Value, verdicts: Value) -> String {
    match NgEnvelope::bind(1, graded_report, verdicts, "x", z) {
        Ok(_) => panic!("BOUND: the planted evidence made a record"),
        Err(e) => {
            assert_eq!(e.name, RefusalName::NgEvidenceMismatch, "{e}");
            e.detail
        }
    }
}

/// The honest record with `f` applied to its JSON, read back: its refusal's detail (`NgEvidenceMismatch`).
fn read_refused(honest: &NgEnvelope, f: &dyn Fn(&mut Value)) -> String {
    let mut v = honest.to_json();
    f(&mut v);
    match NgEnvelope::from_json(&v) {
        Ok(_) => panic!("READ: the planted record read"),
        Err(e) => {
            assert_eq!(e.name, RefusalName::NgEvidenceMismatch, "{e}");
            e.detail
        }
    }
}

/// The entry set comes from the solve's order and the store contract ([`solve_entries`]), never a caller's list: a
/// store without one of the solve's entries makes no record.
#[test]
fn a_whole_entry_missing_from_the_store_makes_no_record() {
    let z = zero_store();
    let mut without = OrderStore::new(z.model(), z.target()).unwrap();
    for e in z.entries().iter().filter(|e| e.name != "DeltaS1") {
        without.add(e.clone()).unwrap();
    }
    let d = bind_refused(&without, graded(&[0, 1]), covariance(&z));
    assert!(d.contains("DeltaS1 is not in the store"), "{d}");
}

/// The powers are the graded report's own coverage, checked when the record is made: an INNER power missing (the
/// power-1 certificate deleted, the outer list intact); a stage that is not consistent.
#[test]
fn an_inner_power_missing_or_an_inconsistent_stage_makes_no_record() {
    let z = zero_store();
    let mut g = graded(&[0, 1]);
    g["powers"]
        .as_array_mut()
        .unwrap()
        .retain(|p| p["power"] != 1);
    let d = bind_refused(&z, g, covariance(&z));
    assert!(d.contains("covers the powers [0]"), "{d}");
    let mut g = graded(&[0, 1]);
    g["powers"][1]["stages"][0]["consistent"] = json!(false);
    let d = bind_refused(&z, g, covariance(&z));
    assert!(d.contains("not consistent"), "{d}");
}

/// A NULL graded report or NULL covariance verdicts (a payload of another shape) make no record, and a record holding
/// one does not read.
#[test]
fn null_payloads_are_refused() {
    let z = zero_store();
    let d = bind_refused(&z, Value::Null, covariance(&z));
    assert!(d.contains("graded report is null"), "{d}");
    let d = bind_refused(&z, graded(&[0, 1]), Value::Null);
    assert!(d.contains("covariance verdicts are null"), "{d}");
    let honest = NgEnvelope::bind(1, graded(&[0, 1]), covariance(&z), "x", &z).unwrap();
    let d = read_refused(&honest, &|v: &mut Value| v["graded_report"] = Value::Null);
    assert!(d.contains("graded report is null"), "{d}");
    let d = read_refused(&honest, &|v: &mut Value| {
        v["covariance_verdicts"] = Value::Null;
    });
    assert!(d.contains("covariance verdicts are null"), "{d}");
    let d = read_refused(&honest, &|v: &mut Value| v["graded_report"] = json!([]));
    assert!(d.contains("graded report is a list"), "{d}");
}

/// The required covariance slots, their explicit zero cases included, checked when the record is made: the
/// covariance results deleted; the zero slot's verdict left out; a checked verdict in place of the zero verdict; a
/// failing verdict. A record of the older schema does not read.
#[test]
fn the_covariance_slots_and_their_zero_cases_are_required() {
    let z = zero_store();
    let honest_verdicts = covariance(&z);
    let with = |f: &dyn Fn(&mut Value)| {
        let mut v = honest_verdicts.clone();
        f(&mut v);
        bind_refused(&z, graded(&[0, 1]), v)
    };
    let d = with(&|v: &mut Value| *v = json!({}));
    assert!(d.contains("has no verdict"), "{d}");
    let zero = covariance_key("deltaS1|-2", 6);
    let d = with(&|v: &mut Value| {
        v.as_object_mut().unwrap().remove(&zero);
    });
    assert!(
        d.contains(&format!("the covariance slot {zero} has no verdict")),
        "{d}"
    );
    let d = with(&|v: &mut Value| {
        v[&zero] = covariance_verdict(&FlavourCheck {
            classes: 1,
            nonzero: 0,
            failed: vec![],
        });
    });
    assert!(d.contains("explicit zero verdict"), "{d}");
    let live = covariance_key("deltaS1|-1", 8);
    let d = with(&|v: &mut Value| {
        v[&live] = covariance_verdict(&FlavourCheck {
            classes: 2,
            nonzero: 1,
            failed: vec![vec!["E".into(), "E".into()]],
        });
    });
    assert!(d.contains("fails in 1 of its 2 classes"), "{d}");
    let honest = NgEnvelope::bind(1, graded(&[0, 1]), honest_verdicts.clone(), "x", &z).unwrap();
    let d = read_refused(&honest, &|v: &mut Value| {
        v["schema"] = json!(ENVELOPE_SCHEMA_R6);
    });
    assert!(d.contains("an earlier form"), "{d}");
}
