//! The optional plan `/3` key `model_admission_sha256` ([`MODEL_ADMISSION_FIELD`]). A plan without a stated record
//! is written without the key (byte-identical to a plan written before the key existed) and reads back `None`; a
//! stated pin round-trips; a key that is `null`, not a string or not a lower-case sha256 is refused by the strict
//! reader.

use feynkit_renorm::group_plan::plan3::{MODEL_ADMISSION_FIELD, Plan3, Plan3Header, is_sha256_hex};
use serde_json::{Value, json};

const PIN: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";

fn plan(pin: Option<&str>) -> Plan3 {
    Plan3 {
        header: Plan3Header {
            generated_utc: "2026-12-16T00:00:00Z".into(),
            order: 3,
            model_name: "m".into(),
            model_sha256: "m".into(),
            model_fingerprint: "fp".into(),
            index_model_sha256: "im".into(),
            port_model: "sm_ng".into(),
            tool_commit: "c".into(),
            tool_binary_sha256: "b".into(),
            max_graphs_per_chunk: 5000,
            stages: json!(null),
            class_bases_sha256: Some("cb".into()),
            stage_scope: Default::default(),
            model_admission_sha256: pin.map(str::to_owned),
            vertex_cut: Default::default(),
        },
        classes: Vec::new(),
    }
}

fn text(doc: &Value) -> String {
    serde_json::to_string(doc).expect("a plan document serialises")
}

#[test]
fn a_plan_without_a_record_carries_no_key_and_reads_back_none() {
    let p = plan(None);
    let doc = p.to_json();
    assert!(doc.get(MODEL_ADMISSION_FIELD).is_none(), "no key without a stated record");
    let back = Plan3::read(&text(&doc)).expect("the plan reads");
    assert_eq!(back.header.model_admission_sha256, None);
    assert_eq!(back, p);
    // the bytes of a plan without the key are those of the same plan with the key removed (no other key moves)
    let mut stated = plan(Some(PIN)).to_json();
    stated.as_object_mut().expect("an object").remove(MODEL_ADMISSION_FIELD);
    assert_eq!(text(&stated), text(&doc));
}

#[test]
fn a_stated_pin_round_trips() {
    let p = plan(Some(PIN));
    let doc = p.to_json();
    assert_eq!(doc[MODEL_ADMISSION_FIELD], json!(PIN));
    let back = Plan3::read(&text(&doc)).expect("the plan reads");
    assert_eq!(back.header.model_admission_sha256.as_deref(), Some(PIN));
    assert_eq!(back, p);
    assert_eq!(text(&back.to_json()), text(&doc), "the bytes are reproduced");
}

#[test]
fn a_null_mistyped_or_malformed_pin_is_refused() {
    let upper = PIN.to_uppercase();
    let short = &PIN[..63];
    let long = format!("{PIN}0");
    let not_hex = format!("{}g", &PIN[..63]);
    for bad in [json!(null), json!(7), json!([PIN]), json!(upper), json!(short), json!(long), json!(not_hex), json!("")] {
        let mut doc = plan(None).to_json();
        doc.as_object_mut().expect("an object").insert(MODEL_ADMISSION_FIELD.to_owned(), bad.clone());
        let err = Plan3::read(&text(&doc)).expect_err("a malformed pin is refused");
        assert!(err.0.contains(MODEL_ADMISSION_FIELD), "{bad}: {}", err.0);
    }
}

#[test]
fn the_pin_form_is_lower_case_sha256_only() {
    assert!(is_sha256_hex(PIN));
    assert!(!is_sha256_hex(&PIN.to_uppercase()));
    assert!(!is_sha256_hex(&PIN[..63]));
    assert!(!is_sha256_hex(""));
}
