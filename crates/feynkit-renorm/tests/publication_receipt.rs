//! The writer's verified invocation bound to each FINAL byte stream (`writer::receipt`). The publication checks that a
//! step after the gate changes no member the gate verified, writes, reads back and hashes each file, and writes the
//! receipt last; the admission's check takes a supplied file only with the receipt that names its final bytes. The
//! entry's CLI requires the receipt with the component model.

use std::path::PathBuf;

use feynkit_renorm::{
    certificate::{Boundary, Invocation, engine_and_fit_window, sha256_hex},
    writer::receipt::{Base, Publication, check_receipt, unchanged_by_publication},
};
use serde_json::{Value, json};

/// A gated text of the written-model shape and its invocation record (the gate's digests of it).
fn gated() -> (String, Invocation) {
    let doc = json!({
        "parameters": [{"name": "g", "nature": "external", "value": 1}],
        "couplings": [{"name": "GC_0", "expression": "g^2", "orders": [], "value": null}],
        "vertex_rules": [{"name": "V_0", "particles": ["phi", "phi"], "couplings": [["GC_0"]]}],
        "extensions": {"hepkit_renorm": {"conventions": "the writer's sentence", "parameters": {"g": {"object": "deltaS"}},
                                         "lagrangian": {"names": {}}}},
    });
    let text = serde_json::to_string_pretty(&doc).unwrap();
    let inv = Invocation {
        boundary: Boundary::WriterNonzero,
        input_sha256: sha256_hex(b"the composition"),
        candidates: vec![],
        survivors: vec![],
        result_sha256: sha256_hex(text.as_bytes()),
        records: 0,
        records_sha256: sha256_hex(b""),
        producer_fields: engine_and_fit_window(0).unwrap(),
    };
    (text, inv)
}

/// `text` with `f` applied to its JSON value.
fn changed(text: &str, f: impl FnOnce(&mut Value)) -> String {
    let mut v: Value = serde_json::from_str(text).unwrap();
    f(&mut v);
    serde_json::to_string_pretty(&v).unwrap()
}

/// A plant: a change applied to a published text's JSON.
type Plant = Box<dyn Fn(&mut Value)>;

fn plant(f: impl Fn(&mut Value) + 'static) -> Plant {
    Box::new(f)
}

fn scratch(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("publication_receipt")
        .join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The honest publication: the gated text with a provenance step, published and read back; its receipt admits the
/// final bytes and nothing else (the gated text, one byte more), and names the steps from the gated text.
#[test]
fn a_publication_binds_each_final_byte_stream_to_the_verified_invocation() {
    let (text, inv) = gated();
    let d = scratch("honest");
    let with_provenance = changed(&text, |v| {
        v["extensions"]["hepkit_renorm"]["provenance"] = json!({"store_sha256": "s"});
    });
    let mut p = Publication::new(&inv);
    let sha = p
        .publish(
            "component",
            &d.join("model.json"),
            Base::Gated(&text),
            &[("provenance", with_provenance.as_str())],
        )
        .unwrap_or_else(|e| panic!("the honest publication: {e}"));
    assert_eq!(sha, sha256_hex(with_provenance.as_bytes()));
    assert_eq!(
        std::fs::read(d.join("model.json")).unwrap(),
        with_provenance.as_bytes()
    );
    let rsha = p.write_receipt(&d.join("model.receipt.json")).unwrap();
    let receipt = std::fs::read_to_string(d.join("model.receipt.json")).unwrap();
    assert_eq!(rsha, sha256_hex(receipt.as_bytes()));
    let c = check_receipt(&receipt, "component", with_provenance.as_bytes())
        .unwrap_or_else(|e| panic!("the honest receipt: {e}"));
    assert_eq!(c.file_sha256, sha);
    assert_eq!(c.invocation["result_sha256"], json!(inv.result_sha256));
    assert_eq!(c.file["base_sha256"], json!(inv.result_sha256));
    assert_eq!(c.file["steps"][0]["step"], "provenance");
    assert_eq!(c.producer_fields, engine_and_fit_window(0).unwrap());
    // the gated text is not the published bytes; nor is one byte more
    for other in [text.clone(), format!("{with_provenance}\n")] {
        let e = check_receipt(&receipt, "component", other.as_bytes()).unwrap_err();
        assert!(e.starts_with("ReceiptMismatch"), "{e}");
    }
    // a form the receipt does not name
    let e = check_receipt(&receipt, "physical", with_provenance.as_bytes()).unwrap_err();
    assert!(e.contains("0 files of the form physical"), "{e}");
}

/// D4 PLANT: a step after the gate that changes a member the gate verified is refused, by its path; steps that set
/// only the provenance, the conventions or the Lagrangian's texts are published.
#[test]
fn a_step_after_the_gate_that_changes_a_verified_member_is_refused() {
    let (text, inv) = gated();
    let d = scratch("d4");
    let plants: [(&str, Plant); 4] = [
        (
            "/couplings/0/expression",
            plant(|v| v["couplings"][0]["expression"] = json!("2*g^2")),
        ),
        (
            "/extensions/hepkit_renorm/parameters",
            plant(|v| {
                v["extensions"]["hepkit_renorm"]["parameters"]["g"]["object"] = json!("DeltaS")
            }),
        ),
        (
            "/vertex_rules/0/particles",
            plant(|v| v["vertex_rules"][0]["particles"][1] = json!("chi")),
        ),
        ("/extra (added)", plant(|v| v["extra"] = json!(1))),
    ];
    for (k, (path, f)) in plants.iter().enumerate() {
        let planted = changed(&text, |v| {
            v["extensions"]["hepkit_renorm"]["provenance"] = json!({"p": 1});
            f(v);
        });
        let mut p = Publication::new(&inv);
        let e = p
            .publish(
                "component",
                &d.join(format!("plant{k}.json")),
                Base::Gated(&text),
                &[("provenance", planted.as_str())],
            )
            .unwrap_err();
        assert!(
            e.starts_with("PublicationRefused") && e.contains(path),
            "{path}: {e}"
        );
        assert!(
            !d.join(format!("plant{k}.json")).exists(),
            "nothing written"
        );
        assert!(unchanged_by_publication(&text, &planted).is_err());
    }
    let texts = changed(&text, |v| {
        let hr = &mut v["extensions"]["hepkit_renorm"];
        hr["provenance"] = json!({"p": 1});
        hr["conventions"] = json!({"vertex_rules": "the writer's sentence", "stated": "a text"});
        hr["lagrangian"] = json!({"names": {"x": "y"}});
    });
    let mut p = Publication::new(&inv);
    p.publish(
        "physical",
        &d.join("physical.json"),
        Base::Gated(&text),
        &[
            ("provenance", texts.as_str()),
            ("physical_texts", texts.as_str()),
        ],
    )
    .unwrap_or_else(|e| panic!("the publication's own members: {e}"));
}

/// A base that is not the gated text, a form published twice, and a receipt of nothing are refused; a row form made
/// by a named library step is published and its receipt names the step.
#[test]
fn the_publication_refuses_what_the_invocation_does_not_bind() {
    let (text, inv) = gated();
    let d = scratch("bases");
    let other = changed(&text, |v| v["couplings"][0]["expression"] = json!("2*g^2"));
    let mut p = Publication::new(&inv);
    assert!(
        p.receipt_text()
            .unwrap_err()
            .contains("a receipt of no file")
    );
    let e = p
        .publish("component", &d.join("c.json"), Base::Gated(&other), &[])
        .unwrap_err();
    assert!(
        e.contains("is not the gated text the invocation binds"),
        "{e}"
    );
    p.publish(
        "basis",
        &d.join("basis.json"),
        Base::MadeBy(&other, "finish(basis)"),
        &[],
    )
    .unwrap();
    let e = p
        .publish(
            "basis",
            &d.join("basis2.json"),
            Base::MadeBy(&other, "finish(basis)"),
            &[],
        )
        .unwrap_err();
    assert!(e.contains("published twice"), "{e}");
    let receipt = p.receipt_text().unwrap();
    let c = check_receipt(&receipt, "basis", other.as_bytes()).unwrap();
    assert_eq!(c.file["made_by"], "finish(basis)");
    // a receipt whose invocation names no producers' fields, or whose file is made from neither the gated text nor
    // a named step
    let mut v: Value = serde_json::from_str(&receipt).unwrap();
    v["invocation"]["producer_fields"] = json!([]);
    let e = check_receipt(&v.to_string(), "basis", other.as_bytes()).unwrap_err();
    assert!(e.contains("names no producers' fields"), "{e}");
    let mut v: Value = serde_json::from_str(&receipt).unwrap();
    v["files"][0]["made_by"] = Value::Null;
    let e = check_receipt(&v.to_string(), "basis", other.as_bytes()).unwrap_err();
    assert!(e.contains("neither the gated text"), "{e}");
}

// The entry's CLI no longer requires `--component-model-receipt` (the pin admits the two pinned model files without
// one); the library refuses every other component model without its receipt: `ReceiptMissing`, in
// `order_l::order_step` before any other work and in `order_l::check_publication` (tests/run_pin.rs,
// tests/order_two_synthetic.rs).
