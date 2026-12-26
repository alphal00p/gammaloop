//! The run evidence of a direct verdict through the public API: `DirectRunEvidence`, the binding kind `GateVerdictDirect`
//! and the verdict reader's format branch: a direct verdict is `gamma5-groups-gate-verdict/3`, a tagged one stays `/2`,
//! and the reader branches on the format; a `/3` goes through the `DirectVerdict::admit`, which refuses a `/3` without
//! its two fields (`DirectVerdictMalformed`). The admitted direct path is tested in the crate's unit tests
//! (`mu_ladder::binding::direct_run_evidence_tests`). The validator of the evidence takes the run that the gate
//! verified and refuses another run's evidence. Every refusal asserted by its name.

use feynkit_renorm::direct::DirectOptionLabel;
use feynkit_renorm::mu_ladder::binding::{
    BindingInput, BindingKind, DIRECT_RECORDS_KEY, DIRECT_RUN_EVIDENCE_KEY, DIRECT_RUN_EVIDENCE_SCHEMA,
    DIRECT_VERDICT_FORMAT, DirectRunEvidence, ErasedGroup, RunBindings, Sha256Hex, VERDICT_FORMAT, VerifiedBinding,
};
use serde_json::{Value, json};

fn sha(bytes: &[u8]) -> String {
    feynkit_renorm::group_graphs::sha256_hex(bytes)
}

/// A verdict of one generated class in `format`, with extra fields.
fn verdict(format: &str, extra: &[(&str, Value)]) -> Vec<u8> {
    let mut v = json!({
        "format": format, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {},
        "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    });
    for (k, x) in extra {
        v[*k] = x.clone();
    }
    serde_json::to_vec(&v).unwrap()
}

fn admit(bytes: &[u8]) -> Result<VerifiedBinding, String> {
    let pin = sha(bytes);
    VerifiedBinding::admit(&BindingInput { bytes, pin: &pin }, 2)
}

#[test]
fn the_direct_kind_round_trips_and_is_final() {
    for k in [BindingKind::GateVerdict, BindingKind::GateVerdictDirect, BindingKind::RehearsalIndex] {
        assert_eq!(BindingKind::from_report_kind(k.report_kind()), Some(k));
    }
    assert_ne!(BindingKind::GateVerdictDirect.report_kind(), BindingKind::GateVerdict.report_kind());
    assert!(BindingKind::GateVerdictDirect.allows_final());
    assert!(BindingKind::GateVerdict.allows_final());
    assert!(!BindingKind::RehearsalIndex.allows_final());
}

#[test]
fn a_direct_verdict_without_package_gs_fields_is_refused_by_its_admission() {
    let e = DirectRunEvidence { schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(), ..Default::default() };
    let bytes = verdict(DIRECT_VERDICT_FORMAT, &[(DIRECT_RUN_EVIDENCE_KEY, e.to_json()), (DIRECT_RECORDS_KEY, json!({}))]);
    let err = admit(&bytes).unwrap_err();
    assert!(err.contains("DirectVerdictMalformed: "), "{err}");
}

#[test]
fn a_tagged_verdict_is_unchanged_and_carries_no_direct_evidence() {
    let b = admit(&verdict(VERDICT_FORMAT, &[])).expect("a tagged verdict");
    assert_eq!(b.kind(), BindingKind::GateVerdict);
    assert!(!b.is_direct_verdict());
    assert!(b.report().get("format").is_none(), "a tagged verdict's report is unchanged");
    assert!(b.direct_records().is_none());
    assert!(b.run_evidence().unwrap_err().starts_with("RunEvidenceMissing: "));
    // a tagged verdict never carries the direct keys
    for key in [DIRECT_RUN_EVIDENCE_KEY, DIRECT_RECORDS_KEY] {
        let e = admit(&verdict(VERDICT_FORMAT, &[(key, json!({}))])).unwrap_err();
        assert!(e.contains("VerdictMalformed: a tagged verdict"), "{e}");
    }
    // any other format is refused as before
    let e = admit(&verdict("gamma5-groups-gate-verdict/4", &[])).unwrap_err();
    assert!(e.contains("VerdictMalformed: format"), "{e}");
}

/// A run (the bindings that the gate verifies and passes to the validator).
fn run() -> RunBindings {
    RunBindings {
        option: DirectOptionLabel::A,
        plan_sha256: Sha256Hex::parse(&"a".repeat(64)).unwrap(),
        barrier_sha256: Sha256Hex::parse(&"d".repeat(64)).unwrap(),
        outputs_digest: Sha256Hex::parse(&"e".repeat(64)).unwrap(),
        run_id: "run-test".into(),
    }
}

#[test]
fn the_evidence_is_strict_and_absent_sections_stay_absent_never_zero() {
    let e = DirectRunEvidence {
        schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(),
        run: Some(run()),
        erased_groups: Some(vec![ErasedGroup::default()]),
        publication_manifest_sha256: Some(Sha256Hex::parse(&"c".repeat(64)).unwrap()),
        ..Default::default()
    };
    let back = DirectRunEvidence::from_json(&e.to_json()).unwrap();
    assert_eq!(back, e);
    assert_eq!(back.receipts, None);
    assert_eq!(back.constants, None);
    assert_eq!(e.to_json()["receipts"], Value::Null);
    let mut bad = e.to_json();
    bad["an_unknown_field"] = json!(1);
    assert!(DirectRunEvidence::from_json(&bad).unwrap_err().starts_with("RunEvidenceMalformed: "));
    let mut other = e.to_json();
    other["schema"] = json!("gamma5-direct-run-evidence/0");
    assert!(DirectRunEvidence::from_json(&other).unwrap_err().starts_with("RunEvidenceMalformed: "));
    // the read-side typing of publication_manifest_sha256: 64 lower-case hex digits or null, and the key present
    let mut not_hex = e.to_json();
    not_hex["publication_manifest_sha256"] = json!("C".repeat(64));
    assert!(DirectRunEvidence::from_json(&not_hex).unwrap_err().starts_with("RunEvidenceMalformed: "));
    let mut null = e.to_json();
    null["publication_manifest_sha256"] = Value::Null;
    assert_eq!(DirectRunEvidence::from_json(&null).unwrap().publication_manifest_sha256, None);
    // every key is written, an absent section as null: a missing key is refused
    for key in ["publication_manifest_sha256", "receipts", "run"] {
        let mut missing = e.to_json();
        missing.as_object_mut().unwrap().remove(key);
        let err = DirectRunEvidence::from_json(&missing).unwrap_err();
        assert!(err.starts_with(&format!("RunEvidenceMalformed: direct_run_evidence has no key \"{key}\"")), "{err}");
    }
    // the stated run is strict: an unknown option, a digest that is no sha256, an empty run id
    for (key, x) in [("option", json!("B")), ("barrier_sha256", json!("d")), ("run_id", json!(""))] {
        let mut bad_run = e.to_json();
        bad_run["run"][key] = x;
        let err = DirectRunEvidence::from_json(&bad_run).unwrap_err();
        assert!(err.starts_with(&format!("RunEvidenceMalformed: direct_run_evidence.run.{key}")), "{err}");
    }
}

#[test]
fn the_validator_takes_the_verified_run_and_refuses_another_runs_evidence() {
    // G passes the option and the typed run bindings; the evidence must state that run (the anti-swap check); no
    // count is compared
    let e = DirectRunEvidence { schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(), run: Some(run()), ..Default::default() };
    assert_eq!(DirectRunEvidence::admit(&e.to_json(), &run()).unwrap(), e);
    let mut c = run();
    c.option = DirectOptionLabel::C;
    let err = DirectRunEvidence::admit(&e.to_json(), &c).unwrap_err();
    assert!(err.starts_with("RunEvidenceMismatch: direct_run_evidence is evidence of another run"), "{err}");
    assert!(err.contains("option A (given C)"), "{err}");
    let mut o = run();
    o.outputs_digest = Sha256Hex::parse(&"f".repeat(64)).unwrap();
    o.run_id = "run-other".into();
    let err = DirectRunEvidence::admit(&e.to_json(), &o).unwrap_err();
    assert!(err.contains("outputs_digest ") && err.contains("run_id \"run-test\" (given \"run-other\")"), "{err}");
    let none = DirectRunEvidence { run: None, ..e };
    let err = DirectRunEvidence::admit(&none.to_json(), &run()).unwrap_err();
    assert!(err.starts_with("RunEvidenceMalformed: direct_run_evidence.run is null"), "{err}");
    // the typed digest
    assert!(Sha256Hex::parse(&"A".repeat(64)).is_err());
    assert!(Sha256Hex::parse(&"a".repeat(63)).is_err());
    assert_eq!(Sha256Hex::parse(&"a".repeat(64)).unwrap().to_string(), "a".repeat(64));
}
