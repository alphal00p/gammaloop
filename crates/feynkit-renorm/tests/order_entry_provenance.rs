//! The lower store's provenance and the model admission as a precondition of the closing.

use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::mu_ladder::order_l::{
    LowerBytes, NOT_FINAL_REHEARSAL, lower_provenance,
};
use serde_json::{Value, json};

const REHEARSAL_KIND: &str = "the run's merged outputs index (order 1; solve2 D-0b: a REHEARSAL binding, the run has no end gate)";

fn producer(store_text: &str, kind: &str, extra: &Value) -> Vec<u8> {
    // the one accepted form: provenance.final stated, as every order-1 report states it
    let mut p = json!({"order": 1, "target": 2, "store": {"sha256": sha256_hex(store_text.as_bytes())},
        "binding": {"kind": kind, "run_dir": "/runs/o1", "run_id": "o1", "pin": "p", "sha256": "s"},
        "provenance": {"final": kind == "gate verdict"}});
    for (k, v) in extra.as_object().unwrap() {
        p[k] = v.clone();
    }
    serde_json::to_vec(&p).unwrap()
}

/// The provenance of `store_text` with the producer report `report` given with its true pin.
fn lp(store_text: &str, report: &[u8]) -> Result<Value, String> {
    let pin = sha256_hex(report);
    lower_provenance(
        &LowerBytes {
            store: store_text.as_bytes(),
            producer_report: report,
            producer_pin: &pin,
        },
        2,
        2,
    )
}

#[test]
fn the_producer_report_is_read_only_with_its_pin() {
    let text = "{\"store\": \"synthetic\"}";
    let p = producer(text, REHEARSAL_KIND, &json!({}));
    let e = lower_provenance(
        &LowerBytes {
            store: text.as_bytes(),
            producer_report: &p,
            producer_pin: "",
        },
        2,
        2,
    )
    .unwrap_err();
    assert!(e.starts_with("LowerProducerNotPinned"), "{e}");
    let e = lower_provenance(
        &LowerBytes {
            store: text.as_bytes(),
            producer_report: &p,
            producer_pin: &"0".repeat(64),
        },
        2,
        2,
    )
    .unwrap_err();
    assert!(e.starts_with("LowerProducerNotThePin") && e.contains(&sha256_hex(&p)), "{e}");
    // a forged report (the kind relabelled a gate verdict, final) is refused by the pin of the genuine report
    let genuine_pin = sha256_hex(&p);
    let forged = producer(text, "gate verdict", &json!({"provenance": {"final": true}}));
    let e = lower_provenance(
        &LowerBytes {
            store: text.as_bytes(),
            producer_report: &forged,
            producer_pin: &genuine_pin,
        },
        2,
        2,
    )
    .unwrap_err();
    assert!(e.starts_with("LowerProducerNotThePin"), "{e}");
    // the pin is recorded
    assert_eq!(lp(text, &p).unwrap()["producer_report_pin"], genuine_pin.as_str());
}

#[test]
fn the_lower_store_is_bound_to_its_producer_and_its_provenance_carried() {
    let text = "{\"store\": \"synthetic\"}";
    // a rehearsal producer: not final, the note on the report's first lines
    let p = producer(text, REHEARSAL_KIND, &json!({}));
    let v = lp(text, &p).unwrap();
    assert_eq!(v["final"], false);
    assert_eq!(v["note"], NOT_FINAL_REHEARSAL);
    assert_eq!(v["lower_store_binding"], REHEARSAL_KIND);
    assert_eq!(v["producer_binding"]["run_id"], "o1");
    // a gated producer: final; a gated producer whose own lower store was not final: not final (the chain)
    let p = producer(text, "gate verdict", &json!({}));
    assert_eq!(lp(text, &p).unwrap()["final"], true);
    let p = producer(text, "gate verdict", &json!({"provenance": {"final": false}}));
    assert_eq!(lp(text, &p).unwrap()["final"], false);
    // the store read is not the producer's; another order; another target; no binding; not JSON
    let p = producer("{\"store\": \"another\"}", "gate verdict", &json!({}));
    let e = lp(text, &p).unwrap_err();
    assert!(e.contains("LowerStoreNotTheProducers"), "{e}");
    let p = producer(text, "gate verdict", &json!({"order": 2}));
    assert!(lp(text, &p).unwrap_err().contains("LowerProducerOrder"));
    let p = producer(text, "gate verdict", &json!({"target": 3}));
    assert!(lp(text, &p).unwrap_err().contains("LowerProducerTarget"));
    let p = producer(text, "gate verdict", &json!({"binding": null}));
    assert!(lp(text, &p).unwrap_err().contains("LowerProducerUnbound"));
    let e = lp(text, b"not json").unwrap_err();
    assert!(e.starts_with("LowerProducerUnreadable"), "{e}");
    // integration: the producer report's one form; no default is read as final
    let prov = |p: &Value| lp(text, &serde_json::to_vec(p).unwrap());
    let base: Value = serde_json::from_slice(&producer(text, "gate verdict", &json!({}))).unwrap();
    for (case, plant, name) in [
        ("no provenance", json!({"provenance": null}), "LowerProducerMalformed"),
        ("final as a string", json!({"provenance": {"final": "true"}}), "LowerProducerMalformed"),
        ("order as a string", json!({"order": "1"}), "LowerProducerMalformed"),
        ("store digest upper-case", json!({"store": {"sha256": sha256_hex(text.as_bytes()).to_uppercase()}}), "LowerProducerMalformed"),
        ("an unknown binding kind", json!({"binding": {"kind": "gate verdict (made by hand)"}}), "LowerProducerUnbound"),
        ("a rehearsal said final", json!({"binding": {"kind": REHEARSAL_KIND}, "provenance": {"final": true}}), "LowerProducerContradicts"),
    ] {
        let mut p = base.clone();
        for (k, v) in plant.as_object().unwrap() {
            p[k] = v.clone();
        }
        let e = prov(&p).map(|v| v.to_string()).unwrap_err();
        assert!(e.contains(name), "{case}: {e}");
    }
    assert_eq!(prov(&base).unwrap()["final"], true, "the control");
}

#[test]
fn a_store_states_its_provenance_on_its_first_lines_and_reads_it_back() {
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let mut store = feynkit_renorm::store::OrderStore::new(model.name(), 2).unwrap();
    let prov = json!({"final": false, "lower_store_binding": REHEARSAL_KIND, "note": NOT_FINAL_REHEARSAL});
    store.set_provenance(prov.clone());
    let text = store.to_native_json().unwrap();
    let head: Vec<&str> = text.lines().take(4).collect();
    assert!(head.iter().any(|l| l.contains("\"provenance\"")), "{head:?}");
    assert!(text.contains("NOT FINAL"));
    let back = feynkit_renorm::store::OrderStore::from_native_json(&model, &text).unwrap();
    assert_eq!(back.provenance(), Some(&prov));
    // a store without provenance keeps its bytes (the older order-1 store stays byte-comparable)
    let plain = feynkit_renorm::store::OrderStore::new(model.name(), 2).unwrap();
    assert!(!plain.to_native_json().unwrap().contains("provenance"));
}


