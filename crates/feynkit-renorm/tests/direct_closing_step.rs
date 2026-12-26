//! The public `direct_closing::step` in PRODUCTION (an integration test: the library without its `#[cfg(test)]`
//! stand-ins). A refusal of the binding's admission is reported by its INNER name (`DirectClosingError::Binding`,
//! `VerifiedBinding::admit_typed`), never `Layer`; a direct verdict (`/3`) without the fields is refused by the
//! admission of the verdict by its name (`DirectVerdictMalformed`). Every other input is a nonexistent path, so that a
//! file read before the binding would show as that file's refusal. The public composition step refuses a composition
//! above order 3 `DirectAdmissionBeyondOrderThree` FIRST, before any admission, in production.

use std::path::Path;

use feynkit_renorm::certificate::sha256_hex;
use feynkit_renorm::direct::DirectOptionLabel;
use feynkit_renorm::direct_closing::{
    CompositionInputs, DirectClosingError, DirectStepInputs, composition_step, step,
};
use feynkit_renorm::mu_ladder::binding::{
    BindingInput, DIRECT_RECORDS_KEY, DIRECT_RUN_EVIDENCE_KEY, DIRECT_RUN_EVIDENCE_SCHEMA, DIRECT_VERDICT_FORMAT,
    DirectRunEvidence, VERDICT_FORMAT,
};
use feynkit_renorm::mu_ladder::order_l::{LowerInput, Sampling};
use feynkit_renorm::order_loop::BasesPaths;
use feynkit_renorm::spec::Model;
use serde_json::json;

fn nowhere() -> &'static Path {
    Path::new("/nonexistent/dc_step_production")
}

fn inputs<'a>(m: &'a Model, bytes: &'a [u8], pin: &'a str) -> DirectStepInputs<'a> {
    at(m, bytes, pin, 1, 2)
}

fn at<'a>(m: &'a Model, bytes: &'a [u8], pin: &'a str, order: u32, target: u32) -> DirectStepInputs<'a> {
    DirectStepInputs {
        model: m,
        model_file: nowhere(),
        classes_dir: nowhere(),
        bases: BasesPaths { counterterm: nowhere().into(), breaking: nowhere().into(), singular: nowhere().into() },
        class_bases: nowhere(),
        order,
        target,
        option: DirectOptionLabel::A,
        lower: None,
        plan_file: nowhere(),
        row_form: "unit",
        binding: BindingInput { bytes, pin },
        component_model: None,
        publication: None,
        provisional: false,
        admission_only: true,
        sampling: Sampling::default(),
        bases_dir: None,
        stage_scope: Default::default(),
        model_admission: None,
        joined: None,
    }
}

#[test]
fn a_binding_refusal_through_the_public_step_is_reported_by_its_inner_name() {
    let m = Model::builtin("sm_one_family").expect("model");
    let evidence = DirectRunEvidence { schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(), ..Default::default() };
    let mut verdict = json!({
        "format": DIRECT_VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {},
        "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    });
    verdict[DIRECT_RUN_EVIDENCE_KEY] = evidence.to_json();
    verdict[DIRECT_RECORDS_KEY] = json!({});
    let direct = serde_json::to_vec(&verdict).unwrap();
    let pin = sha256_hex(&direct);
    let other = "c".repeat(64);
    let text = b"not json".to_vec();
    let text_pin = sha256_hex(&text);
    // a refused TAGGED verdict with two failing conditions (the binding's list: its first condition's name)
    let refused = serde_json::to_vec(&json!({
        "format": VERDICT_FORMAT, "verdict": "refused", "refusals_total": 1, "refusals": [{"name": "ContractedCount"}],
        "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)},
                    {"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    }))
    .unwrap();
    let refused_pin = sha256_hex(&refused);
    for (bytes, pin, name) in [
        (&direct, pin.as_str(), "DirectVerdictMalformed"),
        (&direct, other.as_str(), "BindingNotThePin"),
        (&direct, "", "BindingNotPinned"),
        (&text, text_pin.as_str(), "BindingFormat"),
        (&refused, refused_pin.as_str(), "VerdictNotPassed"),
    ] {
        let r = match step(&inputs(&m, bytes, pin)) {
            Err(r) => r,
            Ok(_) => panic!("the step passed on a unit input"),
        };
        assert!(matches!(r.refusal, DirectClosingError::Binding(_)), "{name}: {}", r.refusal);
        assert_eq!(r.refusal.name(), name, "{}", r.refusal);
        // The detail holds no name prefix, and the line the CLI prints (`name: detail`) holds the name ONCE
        let detail = r.refusal.detail();
        assert!(!detail.is_empty() && !detail.starts_with(name), "{name}: {detail}");
        let line = format!("{}: {detail}", r.refusal.name());
        assert_eq!(line.matches(name).count(), 1, "{line}");
    }
}

#[test]
fn order_four_is_refused_first_by_the_public_composition_step() {
    let m = Model::builtin("sm_one_family").expect("model");
    let pin = "a".repeat(64);
    // nothing admitted: an admission would refuse LowerProducerUnreadable on these paths
    let r = composition_step(&CompositionInputs {
        model: &m,
        lower: LowerInput { store: nowhere(), producer: nowhere(), producer_pin: &pin },
        order: 4,
        target: 4,
        option: DirectOptionLabel::A,
    })
    .err()
    .expect("refused");
    assert_eq!(r.refusal.name(), "DirectAdmissionBeyondOrderThree", "{}", r.refusal);
    assert!(r.evidence.get("lower").is_none(), "nothing admitted: {}", r.evidence);
    // the order-3 composition passes the gate and reaches the admission, which refuses by its own name
    let r = composition_step(&CompositionInputs {
        model: &m,
        lower: LowerInput { store: nowhere(), producer: nowhere(), producer_pin: &pin },
        order: 3,
        target: 3,
        option: DirectOptionLabel::A,
    })
    .err()
    .expect("refused");
    assert_eq!(r.refusal.name(), "LowerProducerUnreadable", "{}", r.refusal);
}

#[test]
fn the_public_step_refuses_the_order_and_a_tagged_verdict_by_name_in_production() {
    // the refusal map's production group: step 0 before anything is read, step 2 on a passing TAGGED verdict (/2);
    // an order-3 step passes step 0 and is read (here step 2 refuses the unpinned binding by name; its
    // OrderThreeTreeTermsOwed comes after the reading and the admissions)
    let m = Model::builtin("sm_one_family").expect("model");
    for (l, t, name) in [(0, 2, "OrderOutsideTarget"), (3, 3, "BindingNotPinned")] {
        let r = step(&at(&m, b"never read", "", l, t)).err().expect("refused");
        assert_eq!(r.refusal.name(), name, "({l}, {t}): {}", r.refusal);
        assert!(r.evidence.get("binding").is_none(), "no binding admitted: {}", r.evidence);
    }
    let tagged = serde_json::to_vec(&json!({
        "format": VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {},
        "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    }))
    .unwrap();
    let pin = sha256_hex(&tagged);
    let r = step(&inputs(&m, &tagged, &pin)).err().expect("refused");
    assert_eq!(r.refusal.name(), "DirectBindingNotGateVerdict", "{}", r.refusal);
}
