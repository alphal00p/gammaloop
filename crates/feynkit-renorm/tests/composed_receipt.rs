//! The composed publication of the ONE named step `writer::flavour_rows::write_loops` (in receipts
//! `ng_rules::write_loops`). No program of this repository calls it. Two honest pieces are published under `/1`
//! receipts from their gated texts; the unsplit store enters with its pinned producer report; a hand-made step
//! invocation is bound to `composition_sha256`; the merged GATED text is published by `ComposedPublication`, which
//! binds the prune evidence (merged, checked, covering the covered store) and writes the receipt LAST. Form A takes the
//! `"store"` input as the covered store; form B writes the covered store. Every plant asserts its EXACT refusal name
//! (`refusal_name`, a `RECEIPT_REFUSALS` entry), the `" (refused)"` suffix, and the identity or path it names.

use std::path::{Path, PathBuf};

use feynkit_renorm::{
    action::gauge_kinetic,
    brst::{self, Brst, CertifiedPrune},
    certificate::{
        self, BoundPrune, Boundary, Invocation, PruneBinding, PruneEvidence, sha256_hex,
    },
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
    writer::receipt::{
        Base, COMPOSED_OPTIONS, COMPOSED_SCHEMA, COMPOSED_STEP, ComposedInput, ComposedPublication,
        Covered, Publication, RECEIPT_REFUSALS, STORE_FORM, Supplied, check_composed_inputs,
        check_composed_receipt, check_prune_evidence, check_receipt, composition_sha256,
        prune_coverage, refusal_name,
    },
};
use serde_json::{Map, Value, json};

/// The form of the merged file.
const FORM: &str = "component";

fn window() -> Vec<u64> {
    certificate::engine_and_fit_window(0).unwrap()
}

fn text() -> &'static str {
    Model::builtin_text("toy_flavour").unwrap()
}

fn model() -> Model {
    Model::from_toml(text()).unwrap()
}

fn scratch(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("r9_composed")
        .join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// `receipt` with `f` applied to its JSON value (a forged receipt: nothing in it binds its own digest).
fn forge(receipt: &str, f: impl FnOnce(&mut Value)) -> String {
    let mut v: Value = serde_json::from_str(receipt).unwrap();
    f(&mut v);
    v.to_string()
}

/// A plant: the refusal NAME (a `RECEIPT_REFUSALS` entry, read by `refusal_name`), the `" (refused)"` suffix, and each
/// of `names` (the identity or path it names) in the text.
fn expect<T: std::fmt::Debug>(
    r: Result<T, String>,
    name: &str,
    names: &[&str],
    what: &str,
    fails: &mut Vec<String>,
) {
    let got = r.as_ref().err().and_then(|e| refusal_name(e));
    println!("PLANT\t{what}\t{}", got.unwrap_or("passed"));
    match &r {
        Err(e)
            if got == Some(name)
                && e.ends_with(" (refused)")
                && names.iter().all(|n| e.contains(n)) => {}
        _ => fails.push(format!(
            "{what}: expected {name} naming {names:?}, got {r:?}"
        )),
    }
}

/// A plant of a `PublicationRefused` that WRAPS `inner`, readable right after `"PublicationRefused: "`.
fn expect_inner<T: std::fmt::Debug>(
    r: Result<T, String>,
    inner: &str,
    names: &[&str],
    what: &str,
    fails: &mut Vec<String>,
) {
    let got = r.as_ref().err().and_then(|e| {
        e.strip_prefix("PublicationRefused: ")
            .and_then(refusal_name)
    });
    println!("PLANT\t{what}\tPublicationRefused/{}", got.unwrap_or("-"));
    match &r {
        Err(e)
            if got == Some(inner)
                && e.ends_with(" (refused)")
                && names.iter().all(|n| e.contains(n)) => {}
        _ => fails.push(format!(
            "{what}: expected PublicationRefused: {inner} naming {names:?}, got {r:?}"
        )),
    }
}

fn verdict(fails: &[String]) {
    assert!(
        fails.is_empty(),
        "{} plant(s) not refused as stated:\n{}",
        fails.len(),
        fails.join("\n")
    );
}

/// One piece: a writing published under a `/1` receipt.
struct Piece {
    form: &'static str,
    receipt: String,
    bytes: Vec<u8>,
}

/// The piece `k` of form `form`, its invocation bound to `fields`, published from its gated text (or, `made_by`, from a
/// text a library step made).
fn piece(d: &Path, form: &'static str, k: u32, fields: Vec<u64>, made_by: bool) -> Piece {
    let doc = json!({
        "parameters": [{"name": format!("g{k}"), "nature": "external", "value": k}],
        "couplings": [], "vertex_rules": [],
        "extensions": {"hepkit_renorm": {"conventions": "the writer's sentence", "piece": k}},
    });
    let text = serde_json::to_string_pretty(&doc).unwrap();
    let inv = Invocation {
        boundary: Boundary::WriterNonzero,
        input_sha256: sha256_hex(format!("piece {k}").as_bytes()),
        candidates: vec![],
        survivors: vec![],
        result_sha256: sha256_hex(text.as_bytes()),
        records: 0,
        records_sha256: sha256_hex(b""),
        producer_fields: fields,
    };
    let path = d.join(format!("{form}.json"));
    let mut p = Publication::new(&inv);
    let base = if made_by {
        Base::MadeBy(&text, "finish(part)")
    } else {
        Base::Gated(&text)
    };
    p.publish(form, &path, base, &[]).unwrap();
    Piece {
        form,
        receipt: p.receipt_text().unwrap(),
        bytes: std::fs::read(&path).unwrap(),
    }
}

/// `write_loops`'s options: every key of the closed list, each of its type.
fn options() -> Map<String, Value> {
    let v = json!({
        "loop_orders": [1], "physical": false, "card": 1.0, "name": null, "native_colour": "colour",
        "substitutions": [["a", "b"]], "orders": "orders", "regulator": "bmhv", "tag": "t", "dimensions": [4],
        "samples": 2, "dimension": "d", "hat_dimension": "dhat", "scale": null, "operators": [],
        "hatted_form": true, "split_full_objects": false, "index_layout": ["component"], "antighost_sha256": null,
    });
    v.as_object().unwrap().clone()
}

/// A native store of the model: its tree action, and (`delta1`) the `Delta1` entry `full_store` adds.
fn store_bytes(m: &Model, delta1: bool) -> Vec<u8> {
    let brst = Brst::new(m);
    let mut s = OrderStore::new(m.name(), 1).unwrap();
    let tree = brst.action().unwrap().clone();
    s.add(
        StoreEntry::new(
            "S0",
            0,
            Role::Tree,
            [((0u32, 0i32), tree)],
            "the model's tree action",
        )
        .unwrap(),
    )
    .unwrap();
    if delta1 {
        let breaking = brst.breaking().unwrap().clone();
        s.add(
            StoreEntry::new(
                "Delta1",
                0,
                Role::Breaking,
                [((0u32, 0i32), breaking)],
                "the model's tree breaking",
            )
            .unwrap(),
        )
        .unwrap();
    }
    s.to_native_json().unwrap().into_bytes()
}

/// `bytes` with ONE byte of the store's description changed (still a native store).
fn one_byte(bytes: &[u8]) -> Vec<u8> {
    let t = String::from_utf8(bytes.to_vec()).unwrap();
    assert!(t.contains("the model's tree action"));
    t.replacen("the model's tree action", "the model's tree actioN", 1)
        .into_bytes()
}

/// A producer report that names `store` at `store.sha256`, final and passing.
fn report(store: &[u8]) -> Vec<u8> {
    json!({"pass": true, "provenance": {"final": true}, "store": {"sha256": sha256_hex(store)}})
        .to_string()
        .into_bytes()
}

/// The merged GATED text.
fn merged() -> String {
    serde_json::to_string_pretty(&json!({
        "parameters": [{"name": "g1", "nature": "external", "value": 1}, {"name": "g2", "nature": "external", "value": 2}],
        "couplings": [], "vertex_rules": [],
        "extensions": {"hepkit_renorm": {"conventions": "the writer's sentence", "loops": [1, 2]}},
    }))
    .unwrap()
}

/// The merged text after the provenance step.
fn final_text(merged: &str) -> String {
    let mut v: Value = serde_json::from_str(merged).unwrap();
    v["extensions"]["hepkit_renorm"]["provenance"] = json!({"composed": true});
    serde_json::to_string_pretty(&v).unwrap()
}

/// The step's invocation: bound to the composition, its result the merged gated text.
fn composition_invocation(
    inputs: &[ComposedInput],
    options: &Map<String, Value>,
    fields: Vec<u64>,
) -> Invocation {
    Invocation {
        boundary: Boundary::WriterNonzero,
        input_sha256: composition_sha256(inputs, options),
        candidates: vec![],
        survivors: vec![],
        result_sha256: sha256_hex(merged().as_bytes()),
        records: 0,
        records_sha256: sha256_hex(b""),
        producer_fields: fields,
    }
}

/// The `Delta1` prune, bound `exact_from_model`.
fn delta1(m: &Model) -> BoundPrune {
    BoundPrune::exact(
        Brst::new(m).breaking_certified().unwrap().clone(),
        "brst_breaking",
    )
    .unwrap()
}

/// A bd prune (the producers' fields of the process).
fn bd(m: &Model) -> CertifiedPrune {
    certificate::set_producer_fields(&window());
    let (p, carried) = certificate::collect_bd_prunes(|| {
        Brst::new(m).bd_image_certified(&gauge_kinetic(m).unwrap())
    })
    .unwrap();
    assert_eq!(carried.len(), 1, "the collector carries the one bd prune");
    assert_eq!(carried[0].prune().invocation, p.invocation);
    p
}

/// What a composition wrote.
struct Composed {
    receipt: String,
    file: Vec<u8>,
    evidence: Vec<u8>,
}

/// The step's publication, in its order: `new`, `publish` (the merged gated text, a provenance step),
/// `bind_prune_evidence`, `write_receipt`.
fn compose(
    d: &Path,
    m: &Model,
    inputs: &[ComposedInput],
    options: &Map<String, Value>,
    inv: &Invocation,
    prunes: &[BoundPrune],
    covered: Covered<'_>,
) -> Result<Composed, String> {
    let mut c = ComposedPublication::new(inv, inputs.to_vec(), options.clone())?;
    let merged = merged();
    let fin = final_text(&merged);
    c.publish(
        FORM,
        &d.join("model.json"),
        &merged,
        &[("provenance", fin.as_str())],
    )?;
    c.bind_prune_evidence(prunes, m, &d.join("prune_evidence.json"), covered)?;
    c.write_receipt(&d.join("receipt.json"))?;
    Ok(Composed {
        receipt: std::fs::read_to_string(d.join("receipt.json")).unwrap(),
        file: std::fs::read(d.join("model.json")).unwrap(),
        evidence: std::fs::read(d.join("prune_evidence.json")).unwrap(),
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    /// The `"store"` input is the covered store.
    A,
    /// The covered store (a full store with `Delta1`) is written; the `"store"` input holds no `Delta1`.
    B,
}

/// An honest composition and everything a consumer is given.
struct Built {
    d: PathBuf,
    m: Model,
    p1: Piece,
    p2: Piece,
    store: Vec<u8>,
    report: Vec<u8>,
    pin: String,
    covered: Vec<u8>,
    inputs: Vec<ComposedInput>,
    options: Map<String, Value>,
    inv: Invocation,
    c: Composed,
}

impl Built {
    fn supplied(&self) -> Vec<Supplied<'_>> {
        vec![
            Supplied::Writing {
                form: self.p1.form,
                receipt: Some(&self.p1.receipt),
                bytes: &self.p1.bytes,
            },
            Supplied::Writing {
                form: self.p2.form,
                receipt: Some(&self.p2.receipt),
                bytes: &self.p2.bytes,
            },
            Supplied::Store {
                bytes: &self.store,
                report: Some(&self.report),
                pin: &self.pin,
            },
        ]
    }

    /// A new publication of the same composition, its merged file published in `dir` (for the step's plants).
    fn fresh(&self, dir: &Path) -> ComposedPublication {
        let mut c =
            ComposedPublication::new(&self.inv, self.inputs.clone(), self.options.clone()).unwrap();
        let merged = merged();
        let fin = final_text(&merged);
        c.publish(
            FORM,
            &dir.join("model.json"),
            &merged,
            &[("provenance", fin.as_str())],
        )
        .unwrap();
        c
    }

    /// The consumer's path on a (forged) receipt: `check_composed_receipt`, then `check_prune_evidence`.
    fn consumer(
        &self,
        receipt: &str,
        evidence: &[u8],
        covered: &[u8],
        m: &Model,
    ) -> Result<Vec<PruneEvidence>, String> {
        let checked = check_composed_receipt(receipt, FORM, &self.c.file)?;
        check_prune_evidence(&checked, evidence, covered, m)
    }
}

fn build(name: &str, kind: Kind) -> Built {
    let d = scratch(name);
    let m = model();
    let w = window();
    let p1 = piece(&d, "part_1", 1, w[..1].to_vec(), false);
    let p2 = piece(&d, "part_2", 2, w.clone(), false);
    let covered = store_bytes(&m, true);
    let store = match kind {
        Kind::A => covered.clone(),
        Kind::B => store_bytes(&m, false),
    };
    let report = report(&store);
    let pin = sha256_hex(&report);
    let inputs = vec![
        ComposedInput::admit(p1.form, &p1.receipt, &p1.bytes).unwrap(),
        ComposedInput::admit(p2.form, &p2.receipt, &p2.bytes).unwrap(),
        ComposedInput::admit_store(&store, &report, &pin).unwrap(),
    ];
    let options = options();
    let inv = composition_invocation(&inputs, &options, w);
    let cov_path = d.join("covered_store.json");
    let cov = match kind {
        Kind::A => Covered::StoreInput(&store),
        Kind::B => Covered::Written {
            path: &cov_path,
            bytes: &covered,
        },
    };
    let c = compose(&d, &m, &inputs, &options, &inv, &[delta1(&m)], cov)
        .unwrap_or_else(|e| panic!("the honest composition ({kind:?}): {e}"));
    Built {
        d,
        m,
        p1,
        p2,
        store,
        report,
        pin,
        covered,
        inputs,
        options,
        inv,
        c,
    }
}

/// The receipt's `prune_evidence` member replaced by one that names `evidence`, `list` and `covered`.
fn with_evidence(receipt: &str, evidence: &[u8], list: &[String], covered: &[u8]) -> String {
    forge(receipt, |v| {
        v["prune_evidence"] = json!({
            "file_sha256": sha256_hex(evidence), "bytes": evidence.len(), "input_sha256": list,
            "covered_store": {"file_sha256": sha256_hex(covered), "bytes": covered.len()},
        });
    })
}

fn inputs_of(entries: &[PruneEvidence]) -> Vec<String> {
    entries
        .iter()
        .map(|e| e.invocation.input_sha256.clone())
        .collect()
}

/// An honest composition passes `check_composed_receipt`, `check_composed_inputs` and `check_prune_evidence`, in
/// both forms; the receipt names the step, the inputs (the store's entry its pin), the options and the evidence.
#[test]
fn an_honest_composition_passes_every_check_in_both_forms() {
    let honest = options();
    let names: Vec<&str> = honest.keys().map(String::as_str).collect();
    let mut closed: Vec<&str> = COMPOSED_OPTIONS.iter().map(|(k, _)| *k).collect();
    closed.sort_unstable();
    assert_eq!(names, closed, "the honest options are the closed list");
    for kind in [Kind::A, Kind::B] {
        let b = build(&format!("honest_{kind:?}"), kind);
        let checked = check_composed_receipt(&b.c.receipt, FORM, &b.c.file).unwrap();
        assert_eq!(checked.inputs, b.inputs);
        assert_eq!(checked.options, b.options);
        assert_eq!(checked.producer_fields, window());
        assert_eq!(checked.file_sha256, sha256_hex(&b.c.file));
        assert_eq!(checked.receipt_sha256, sha256_hex(b.c.receipt.as_bytes()));
        assert_eq!(b.inputs[2].form, STORE_FORM);
        assert_eq!(b.inputs[2].receipt_sha256, b.pin);
        assert_eq!(b.inputs[2].file_sha256, sha256_hex(&b.store));
        check_composed_inputs(&checked, &b.supplied()).unwrap();
        let entries = check_prune_evidence(&checked, &b.c.evidence, &b.covered, &b.m).unwrap();
        assert_eq!(entries.len(), 1);
        assert_eq!(
            entries[0].binding,
            PruneBinding::ExactFromModel {
                source: "brst_breaking"
            }
        );
        assert_eq!(entries[0], delta1(&b.m).evidence());
        assert_eq!(checked.prune_evidence.input_sha256, inputs_of(&entries));
        assert_eq!(
            b.c.evidence,
            PruneEvidence::list_text(&entries).into_bytes(),
            "the evidence file is the one canonical text"
        );
        let v: Value = serde_json::from_str(&b.c.receipt).unwrap();
        assert_eq!(v["schema"], COMPOSED_SCHEMA);
        assert_eq!(v["step"], COMPOSED_STEP);
        assert!(!b.c.receipt.contains('\n'), "one line");
        assert_eq!(v["files"][0]["made_by"], Value::Null);
        assert_eq!(v["output_sha256"], json!(sha256_hex(merged().as_bytes())));
        // B writes the covered store, A writes none (its covered store is the "store" input)
        let cov = b.d.join("covered_store.json");
        assert_eq!(cov.exists(), kind == Kind::B, "{kind:?}");
        if kind == Kind::B {
            assert_eq!(std::fs::read(cov).unwrap(), b.covered);
            assert_ne!(b.store, b.covered);
        } else {
            assert_eq!(b.store, b.covered);
        }
        // the coverage function directly: a store without Delta1 has nothing to cover
        let without = OrderStore::from_native_json(
            &b.m,
            std::str::from_utf8(&store_bytes(&b.m, false)).unwrap(),
        )
        .unwrap();
        prune_coverage(&without, &[]).unwrap();
    }
}

/// The plants on a receipt and on its options, at `check_composed_receipt` and `check_receipt`.
#[test]
fn the_composed_receipt_refuses_by_name() {
    let b = build("plants_receipt", Kind::B);
    let r = &b.c.receipt;
    let check = |t: &str| check_composed_receipt(t, FORM, &b.c.file).map(|_| ());
    let mut fails = Vec::new();
    // the step
    expect(
        check(&forge(r, |v| v["step"] = json!("ng_rules::write_loop1"))),
        "StepNotAdmitted",
        &["ng_rules::write_loop1"],
        "the composed receipt names another step",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            v["files"][0]["made_by"] = json!("finish(component)")
        })),
        "StepNotAdmitted",
        &["finish(component)", FORM],
        "a composed file with a made_by",
        &mut fails,
    );
    // the schema, both ways
    expect(
        check_receipt(r, FORM, &b.c.file).map(|_| ()),
        "ReceiptRefused",
        &[COMPOSED_SCHEMA],
        "a composed receipt given to check_receipt",
        &mut fails,
    );
    expect(
        check_composed_receipt(&b.p1.receipt, b.p1.form, &b.p1.bytes).map(|_| ()),
        "ReceiptRefused",
        &["gamma5-writer-receipt/1"],
        "a /1 receipt given to check_composed_receipt",
        &mut fails,
    );
    // the inputs
    expect(
        check(&forge(r, |v| {
            v["inputs"][0]
                .as_object_mut()
                .unwrap()
                .remove("receipt_sha256");
        })),
        "InputUnreceipted",
        &["part_1", "receipt_sha256"],
        "an input entry without receipt_sha256",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| v["inputs"] = json!([]))),
        "InputUnreceipted",
        &["no input"],
        "a receipt of no input",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            let first = v["inputs"][0].clone();
            v["inputs"].as_array_mut().unwrap().push(first);
        })),
        "ReceiptRefused",
        &["part_1", "listed twice"],
        "an input entry listed twice",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            let mut second = v["inputs"][2].clone();
            second["file_sha256"] = json!(sha256_hex(b"another store"));
            v["inputs"].as_array_mut().unwrap().push(second);
        })),
        "ReceiptRefused",
        &["\"store\""],
        "two store entries",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            v["inputs"][1]["file_sha256"] = json!(sha256_hex(b"x"))
        })),
        "InputMismatch",
        &["composition"],
        "file_sha256 edited in the receipt",
        &mut fails,
    );
    // the options' closed list
    expect(
        check(&forge(r, |v| v["options"]["max_loop_order"] = json!(2))),
        "ReceiptRefused",
        &["\"max_loop_order\""],
        "an option key added",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            v["options"].as_object_mut().unwrap().remove("tag");
        })),
        "ReceiptRefused",
        &["\"tag\"", "missing"],
        "an option key removed",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| v["options"]["physical"] = json!("yes"))),
        "ReceiptRefused",
        &["\"physical\""],
        "an option of another JSON type",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| v["options"] = json!([]))),
        "ReceiptRefused",
        &["options"],
        "options not an object",
        &mut fails,
    );
    // the invocation's /1 checks
    expect(
        check(&forge(r, |v| {
            v["invocation"]["producer_fields"] = json!([])
        })),
        "ReceiptRefused",
        &["producers"],
        "an invocation with no producers' fields",
        &mut fails,
    );
    // the output
    expect(
        check(&forge(r, |v| {
            v["output_sha256"] = json!(sha256_hex(b"another output"))
        })),
        "OutputMismatch",
        &[&sha256_hex(b"another output")],
        "output_sha256 differs from result_sha256",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            v["files"][0]["base_sha256"] = json!(sha256_hex(b"another base"))
        })),
        "OutputMismatch",
        &[FORM, &sha256_hex(b"another base")],
        "a file's base_sha256 differs from output_sha256",
        &mut fails,
    );
    // the supplied bytes
    let mut more = b.c.file.clone();
    more.push(b'\n');
    expect(
        check_composed_receipt(r, FORM, &more).map(|_| ()),
        "ReceiptMismatch",
        &[FORM],
        "supplied merged bytes differ from the file entry",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| v["extra"] = json!(1))),
        "ReceiptRefused",
        &["\"extra\""],
        "an unknown member",
        &mut fails,
    );
    verdict(&fails);
}

/// The plants on the inputs: the store and its pinned report, and a final, passing report.
#[test]
fn the_inputs_are_admitted_or_refused_by_name() {
    let b = build("plants_inputs", Kind::B);
    let checked = check_composed_receipt(&b.c.receipt, FORM, &b.c.file).unwrap();
    let s = b.supplied();
    let w = window();
    let mut fails = Vec::new();
    // check_composed_inputs
    expect(
        check_composed_inputs(&checked, &s[..1]),
        "InputUnreceipted",
        &["part_2"],
        "a named piece not supplied",
        &mut fails,
    );
    let mut no_receipt = s.clone();
    no_receipt[1] = Supplied::Writing {
        form: b.p2.form,
        receipt: None,
        bytes: &b.p2.bytes,
    };
    expect(
        check_composed_inputs(&checked, &no_receipt),
        "InputUnreceipted",
        &["part_2"],
        "a piece supplied without its receipt",
        &mut fails,
    );
    let mut changed = b.p2.bytes.clone();
    changed.push(b'\n');
    let mut other_bytes = s.clone();
    other_bytes[1] = Supplied::Writing {
        form: b.p2.form,
        receipt: Some(&b.p2.receipt),
        bytes: &changed,
    };
    expect(
        check_composed_inputs(&checked, &other_bytes),
        "InputMismatch",
        &["part_2", "ReceiptMismatch"],
        "a piece whose bytes differ from its own receipt",
        &mut fails,
    );
    expect(
        ComposedInput::admit(b.p2.form, &b.p2.receipt, &changed),
        "ReceiptMismatch",
        &["part_2"],
        "admit: a piece whose bytes differ from its own receipt",
        &mut fails,
    );
    let mut extra = s.clone();
    extra.push(s[0]);
    expect(
        check_composed_inputs(&checked, &extra),
        "InputMismatch",
        &["4 inputs supplied"],
        "an extra input",
        &mut fails,
    );
    // a receipt whose entry digest is edited, its composition recomputed: the receipt passes, the pieces do not
    let mut forged_inputs = b.inputs.clone();
    forged_inputs[1].file_sha256 = sha256_hex(b"x");
    let scope = composition_sha256(&forged_inputs, &b.options);
    let forged = forge(&b.c.receipt, |v| {
        v["inputs"][1]["file_sha256"] = json!(sha256_hex(b"x"));
        v["invocation"]["input_sha256"] = json!(scope);
    });
    let fc = check_composed_receipt(&forged, FORM, &b.c.file).unwrap();
    expect(
        check_composed_inputs(&fc, &s),
        "InputMismatch",
        &["part_2", "differs from the entry"],
        "file_sha256 edited, composition recomputed",
        &mut fails,
    );
    // a piece published by made_by
    let made = piece(&b.d, "part_3", 3, w.clone(), true);
    expect(
        ComposedInput::admit(made.form, &made.receipt, &made.bytes),
        "InputMismatch",
        &["part_3", "finish(part)"],
        "a piece published by made_by",
        &mut fails,
    );
    expect(
        ComposedInput::admit("", &b.p1.receipt, &b.p1.bytes),
        "InputUnreceipted",
        &["without a form"],
        "admit with no form",
        &mut fails,
    );
    expect(
        ComposedInput::admit(b.p1.form, "", &b.p1.bytes),
        "InputUnreceipted",
        &["part_1"],
        "admit with no receipt text",
        &mut fails,
    );
    // the producers' union differs from the invocation's
    {
        let d = scratch("plants_inputs_union");
        let mut more_fields = w.clone();
        more_fields.push(w.iter().max().unwrap() + 1);
        let inv = composition_invocation(&b.inputs, &b.options, more_fields);
        let cov_path = d.join("covered_store.json");
        let c = compose(
            &d,
            &b.m,
            &b.inputs,
            &b.options,
            &inv,
            &[delta1(&b.m)],
            Covered::Written {
                path: &cov_path,
                bytes: &b.covered,
            },
        )
        .unwrap();
        let uc = check_composed_receipt(&c.receipt, FORM, &c.file).unwrap();
        expect(
            check_composed_inputs(&uc, &s),
            "InputMismatch",
            &["union"],
            "the producers' union differs",
            &mut fails,
        );
    }
    // C10: the store
    expect(
        ComposedInput::admit_store(&b.store, &b.report, &sha256_hex(b"another report")),
        "InputUnreceipted",
        &[&sha256_hex(b"another report")],
        "the report's sha256 differs from the pin",
        &mut fails,
    );
    let other_report = report(&b.covered);
    expect(
        ComposedInput::admit_store(&b.store, &other_report, &sha256_hex(&other_report)),
        "InputMismatch",
        &["store.sha256", &sha256_hex(&b.covered)],
        "the report names another store digest",
        &mut fails,
    );
    let store1 = one_byte(&b.store);
    expect(
        ComposedInput::admit_store(&store1, &b.report, &b.pin),
        "InputMismatch",
        &[&sha256_hex(&store1)],
        "the store bytes changed by one byte",
        &mut fails,
    );
    expect(
        ComposedInput::admit(STORE_FORM, &b.p1.receipt, &b.store),
        "ReceiptRefused",
        &["\"store\""],
        "\"store\" given to admit",
        &mut fails,
    );
    let piece_report = report(&b.p1.bytes);
    expect(
        ComposedInput::admit_store(&b.p1.bytes, &piece_report, &sha256_hex(&piece_report)),
        "ReceiptRefused",
        &["native"],
        "a writing given to admit_store",
        &mut fails,
    );
    let mut two = b.inputs.clone();
    two.push(
        ComposedInput::admit_store(
            &b.covered,
            &report(&b.covered),
            &sha256_hex(&report(&b.covered)),
        )
        .unwrap(),
    );
    expect(
        ComposedPublication::new(
            &composition_invocation(&two, &b.options, w.clone()),
            two,
            b.options.clone(),
        ),
        "ReceiptRefused",
        &["\"store\""],
        "two store entries at the publication",
        &mut fails,
    );
    // C10: the pinned report is final and passing (each field the JSON literal true; nothing defaulted)
    type Edit = Box<dyn Fn(&mut Value)>;
    let cases: Vec<(&str, &str, Edit)> = vec![
        (
            "pass false",
            "\"pass\"",
            Box::new(|v: &mut Value| v["pass"] = json!(false)) as Edit,
        ),
        (
            "provenance.final false",
            "\"provenance.final\"",
            Box::new(|v: &mut Value| v["provenance"]["final"] = json!(false)) as Edit,
        ),
        (
            "provenance.final missing",
            "\"provenance.final\"",
            Box::new(|v: &mut Value| {
                v["provenance"].as_object_mut().unwrap().remove("final");
            }) as Edit,
        ),
        (
            "pass the string true",
            "\"pass\"",
            Box::new(|v: &mut Value| v["pass"] = json!("true")) as Edit,
        ),
    ];
    for (what, field, f) in cases {
        let mut v: Value = serde_json::from_slice(&b.report).unwrap();
        f(&mut v);
        let rep = v.to_string().into_bytes();
        expect(
            ComposedInput::admit_store(&b.store, &rep, &sha256_hex(&rep)),
            "InputNotFinal",
            &[field],
            what,
            &mut fails,
        );
    }
    // C10 (d): check_composed_inputs repeats the store's admission, ONLY with its report and pin
    let mut no_report = s.clone();
    no_report[2] = Supplied::Store {
        bytes: &b.store,
        report: None,
        pin: &b.pin,
    };
    expect(
        check_composed_inputs(&checked, &no_report),
        "InputUnreceipted",
        &["producer report"],
        "the store supplied without its report",
        &mut fails,
    );
    let mut changed_store = s.clone();
    changed_store[2] = Supplied::Store {
        bytes: &store1,
        report: Some(&b.report),
        pin: &b.pin,
    };
    expect(
        check_composed_inputs(&checked, &changed_store),
        "InputMismatch",
        &[&sha256_hex(&store1)],
        "the store supplied with one byte changed",
        &mut fails,
    );
    verdict(&fails);
}

/// The step's publication refuses by name: its scope, the gated output, a step after the gate, a path that is not
/// new, the order (the receipt LAST, the evidence bound once).
#[test]
fn the_publication_refuses_by_name() {
    let b = build("plants_publication", Kind::B);
    let w = window();
    let mut fails = Vec::new();
    expect(
        ComposedPublication::new(&b.inv, Vec::new(), b.options.clone()),
        "InputUnreceipted",
        &["no input"],
        "new: no input",
        &mut fails,
    );
    let mut other = b.inv.clone();
    other.input_sha256 = sha256_hex(b"another scope");
    expect(
        ComposedPublication::new(&other, b.inputs.clone(), b.options.clone()),
        "InputMismatch",
        &[&sha256_hex(b"another scope")],
        "new: an input_sha256 other than the composition",
        &mut fails,
    );
    let mut none = b.inv.clone();
    none.producer_fields = Vec::new();
    expect(
        ComposedPublication::new(&none, b.inputs.clone(), b.options.clone()),
        "ReceiptRefused",
        &["producers"],
        "new: empty producers",
        &mut fails,
    );
    let mut off = b.options.clone();
    off.insert("mass_basis".into(), json!(true));
    expect(
        ComposedPublication::new(
            &composition_invocation(&b.inputs, &off, w.clone()),
            b.inputs.clone(),
            off,
        ),
        "ReceiptRefused",
        &["\"mass_basis\""],
        "new: an option off the closed list",
        &mut fails,
    );
    let mut twice = b.inputs.clone();
    twice.push(b.inputs[0].clone());
    expect(
        ComposedPublication::new(
            &composition_invocation(&twice, &b.options, w.clone()),
            twice,
            b.options.clone(),
        ),
        "ReceiptRefused",
        &["listed twice"],
        "new: an input listed twice",
        &mut fails,
    );
    let d = scratch("plants_publication_steps");
    let mut c = ComposedPublication::new(&b.inv, b.inputs.clone(), b.options.clone()).unwrap();
    let merged = merged();
    let fin = final_text(&merged);
    expect(
        c.publish(FORM, &d.join("other.json"), &fin, &[]),
        "OutputMismatch",
        &[FORM],
        "publish: a text that is not the gated output",
        &mut fails,
    );
    let mut changed: Value = serde_json::from_str(&merged).unwrap();
    changed["parameters"][0]["value"] = json!(7);
    let changed = changed.to_string();
    expect(
        c.publish(
            FORM,
            &d.join("changed.json"),
            &merged,
            &[("provenance", changed.as_str())],
        ),
        "PublicationRefused",
        &[FORM, "provenance"],
        "publish: a step that changes a verified member",
        &mut fails,
    );
    expect(
        c.receipt_text(),
        "PublicationRefused",
        &["no file"],
        "a receipt of no file",
        &mut fails,
    );
    std::fs::write(d.join("exists.json"), b"x").unwrap();
    expect(
        c.publish(FORM, &d.join("exists.json"), &merged, &[]),
        "PublicationRefused",
        &["exists.json"],
        "publish: a path that is not new",
        &mut fails,
    );
    assert_eq!(
        std::fs::read(d.join("exists.json")).unwrap(),
        b"x",
        "nothing truncated"
    );
    c.publish(
        FORM,
        &d.join("model.json"),
        &merged,
        &[("provenance", fin.as_str())],
    )
    .unwrap();
    expect(
        c.publish(FORM, &d.join("model2.json"), &merged, &[]),
        "PublicationRefused",
        &[FORM, "twice"],
        "publish: a form published twice",
        &mut fails,
    );
    expect(
        c.receipt_text(),
        "PublicationRefused",
        &["prune_evidence"],
        "a receipt without the prune_evidence member",
        &mut fails,
    );
    std::fs::write(d.join("prune_evidence.json"), b"[]").unwrap();
    expect(
        c.bind_prune_evidence(
            &[delta1(&b.m)],
            &b.m,
            &d.join("prune_evidence.json"),
            Covered::Published {
                form: FORM,
                bytes: &b.covered,
            },
        ),
        "PublicationRefused",
        &["the published component file"],
        "bind: a covered store that is not the named published file",
        &mut fails,
    );
    expect(
        c.bind_prune_evidence(
            &[delta1(&b.m)],
            &b.m,
            &d.join("prune_evidence.json"),
            Covered::StoreInput(&b.store),
        ),
        "PublicationRefused",
        &["prune_evidence.json"],
        "bind: an evidence path that is not new",
        &mut fails,
    );
    assert_eq!(
        std::fs::read(d.join("prune_evidence.json")).unwrap(),
        b"[]",
        "nothing truncated"
    );
    c.bind_prune_evidence(
        &[delta1(&b.m)],
        &b.m,
        &d.join("evidence.json"),
        Covered::StoreInput(&b.store),
    )
    .unwrap_or_else(|e| panic!("B's store input holds no Delta1, it covers nothing to cover: {e}"));
    expect(
        c.bind_prune_evidence(
            &[],
            &b.m,
            &d.join("evidence2.json"),
            Covered::StoreInput(&b.store),
        ),
        "PublicationRefused",
        &["bound once"],
        "bind twice",
        &mut fails,
    );
    std::fs::write(d.join("receipt.json"), b"x").unwrap();
    expect(
        c.write_receipt(&d.join("receipt.json")),
        "PublicationRefused",
        &["receipt.json"],
        "write_receipt: a path that is not new",
        &mut fails,
    );
    c.write_receipt(&d.join("receipt2.json")).unwrap();
    expect(
        c.publish("physical", &d.join("late.json"), &merged, &[]),
        "PublicationRefused",
        &["after the receipt"],
        "publish after the receipt",
        &mut fails,
    );
    expect(
        c.bind_prune_evidence(
            &[],
            &b.m,
            &d.join("evidence3.json"),
            Covered::StoreInput(&b.store),
        ),
        "PublicationRefused",
        &["before the receipt"],
        "bind after the receipt",
        &mut fails,
    );
    verdict(&fails);
}

/// C11: the prune evidence is bound by digest, checked entry by entry, and covers the COVERED store; each plant fires
/// by its name at the consumer (`check_prune_evidence`) and, where the step can meet it, at the step
/// (`PublicationRefused` with the inner name readable).
#[test]
fn c11_plants_the_prune_evidence_is_bound_checked_and_covers_the_covered_store() {
    let b = build("plants_evidence_b", Kind::B);
    let a = build("plants_evidence_a", Kind::A);
    let m = &b.m;
    let r = &b.c.receipt;
    let honest = PruneEvidence::list_from_bytes(&b.c.evidence).unwrap();
    let mut fails = Vec::new();
    // bytes
    let mut ev1 = b.c.evidence.clone();
    ev1.push(b' ');
    expect(
        b.consumer(r, &ev1, &b.covered, m),
        "ReceiptMismatch",
        &["prune evidence file"],
        "the evidence file changed by one byte",
        &mut fails,
    );
    let cov1 = one_byte(&b.covered);
    expect(
        b.consumer(r, &b.c.evidence, &cov1, m),
        "ReceiptMismatch",
        &["covered store", &sha256_hex(&cov1)],
        "the covered store changed by one byte",
        &mut fails,
    );
    expect(
        b.consumer(r, &b.c.evidence, &b.store, m),
        "ReceiptMismatch",
        &["covered store"],
        "B: the \"store\" input's bytes in place of the covered store",
        &mut fails,
    );
    let other = one_byte(&a.store);
    let forged_a = with_evidence(&a.c.receipt, &a.c.evidence, &inputs_of(&honest), &other);
    expect(
        a.consumer(&forged_a, &a.c.evidence, &a.store, m),
        "ReceiptMismatch",
        &["covered store", &sha256_hex(&other)],
        "A: covered_store names another store, the true input passed",
        &mut fails,
    );
    // the member (step 8)
    expect(
        check_composed_receipt(
            &forge(r, |v| {
                v.as_object_mut().unwrap().remove("prune_evidence");
            }),
            FORM,
            &b.c.file,
        )
        .map(|_| ()),
        "ReceiptRefused",
        &["prune_evidence"],
        "the member missing",
        &mut fails,
    );
    let x = inputs_of(&honest)[0].clone();
    expect(
        check_composed_receipt(
            &forge(r, |v| v["prune_evidence"]["input_sha256"] = json!([x, x])),
            FORM,
            &b.c.file,
        )
        .map(|_| ()),
        "ReceiptRefused",
        &["strictly ascending", &x],
        "the receipt's input list repeats a digest",
        &mut fails,
    );
    expect(
        check_composed_receipt(
            &forge(r, |v| {
                v["prune_evidence"]["input_sha256"] = json!([x.to_uppercase()])
            }),
            FORM,
            &b.c.file,
        )
        .map(|_| ()),
        "ReceiptRefused",
        &["lowercase"],
        "the receipt's input list in upper case",
        &mut fails,
    );
    expect(
        check_composed_receipt(
            &forge(r, |v| {
                v["prune_evidence"]["covered_store"] = json!({"file_sha256": x})
            }),
            FORM,
            &b.c.file,
        )
        .map(|_| ()),
        "ReceiptRefused",
        &["covered_store"],
        "covered_store without its byte count",
        &mut fails,
    );
    // the list (step 3)
    let zeros = "0".repeat(64);
    expect(
        b.consumer(
            &forge(r, |v| v["prune_evidence"]["input_sha256"] = json!([zeros])),
            &b.c.evidence,
            &b.covered,
            m,
        ),
        "ReceiptMismatch",
        &[&zeros],
        "a file entry whose input differs from the receipt's",
        &mut fails,
    );
    let dropped = b"[]".to_vec();
    expect(
        b.consumer(
            &with_evidence(r, &dropped, &inputs_of(&honest), &b.covered),
            &dropped,
            &b.covered,
            m,
        ),
        "ReceiptMismatch",
        &[&x],
        "an entry dropped from the file",
        &mut fails,
    );
    // the entries (step 4)
    let entry_plant = |what: &str,
                       f: &dyn Fn(&mut PruneEvidence),
                       name: &str,
                       names: &[&str],
                       fails: &mut Vec<String>| {
        let mut es = honest.clone();
        f(&mut es[0]);
        let t = PruneEvidence::list_text(&es).into_bytes();
        let list = inputs_of(&es);
        expect(
            b.consumer(&with_evidence(r, &t, &list, &b.covered), &t, &b.covered, m),
            name,
            names,
            what,
            fails,
        );
    };
    entry_plant(
        "a report with obligations != kept + records",
        &|e| e.report.obligations += 1,
        "ReceiptRefused",
        &["entry 0", "report"],
        &mut fails,
    );
    entry_plant(
        "a report.kept that differs from survivors.len()",
        &|e| e.report.kept += 1,
        "ReceiptRefused",
        &["entry 0", "report"],
        &mut fails,
    );
    entry_plant(
        "an entry whose boundary is not Prune",
        &|e| e.invocation.boundary = Boundary::WriterNonzero,
        "ReceiptRefused",
        &["entry 0", "writer_nonzero"],
        &mut fails,
    );
    entry_plant(
        "an entry whose records_sha256 is not a sha256",
        &|e| e.invocation.records_sha256 = "r".into(),
        "ReceiptRefused",
        &["entry 0", "records_sha256"],
        &mut fails,
    );
    entry_plant(
        "an exact_from_model entry with a non-empty list",
        &|e| e.invocation.producer_fields = vec![1],
        "ReceiptRefused",
        &["entry 0", "exact_from_model"],
        &mut fails,
    );
    // A bd entry, producers erased, relabelled exact_from_model
    let bdp = bd(m);
    let mut relabelled = BoundPrune::fields(bdp.clone()).unwrap().evidence();
    relabelled.invocation.producer_fields = Vec::new();
    relabelled.binding = PruneBinding::ExactFromModel {
        source: "brst_breaking",
    };
    {
        let mut es = vec![honest[0].clone(), relabelled.clone()];
        es.sort_by(|p, q| p.invocation.input_sha256.cmp(&q.invocation.input_sha256));
        let t = PruneEvidence::list_text(&es).into_bytes();
        expect(
            b.consumer(
                &with_evidence(r, &t, &inputs_of(&es), &b.covered),
                &t,
                &b.covered,
                m,
            ),
            "ExactInputMismatch",
            &[&relabelled.invocation.input_sha256],
            "a bd entry relabelled exact_from_model",
            &mut fails,
        );
    }
    // The model plant (i) direct, (iii) at the step; (iv) the control passes both
    let changed_text = text().replacen("coupling = \"e\"", "coupling = \"h\"", 1);
    assert_ne!(changed_text, text(), "the model plant changes a byte");
    let changed = Model::from_toml(&changed_text).unwrap();
    expect(
        b.consumer(r, &b.c.evidence, &b.covered, &changed),
        "ExactInputMismatch",
        &[&x],
        "(i) the Delta1 entry with one byte of the model changed",
        &mut fails,
    );
    let ds = scratch("plants_evidence_step_model");
    expect_inner(
        b.fresh(&ds).bind_prune_evidence(
            &[delta1(m)],
            &changed,
            &ds.join("prune_evidence.json"),
            Covered::Written {
                path: &ds.join("covered_store.json"),
                bytes: &b.covered,
            },
        ),
        "ExactInputMismatch",
        &[&x],
        "(iii) the step over the changed model with the OLD evidence",
        &mut fails,
    );
    assert!(
        !ds.join("prune_evidence.json").exists(),
        "nothing written on a refusal"
    );
    let control_text = text().replacen("# A small", "# a small", 1);
    assert_ne!(control_text, text(), "the control changes a byte");
    let control = Model::from_toml(&control_text).unwrap();
    b.consumer(r, &b.c.evidence, &b.covered, &control)
        .unwrap_or_else(|e| panic!("(iv) the control: {e}"));
    let dc = scratch("plants_evidence_step_control");
    b.fresh(&dc)
        .bind_prune_evidence(
            &[delta1(m)],
            &control,
            &dc.join("prune_evidence.json"),
            Covered::Written {
                path: &dc.join("covered_store.json"),
                bytes: &b.covered,
            },
        )
        .unwrap_or_else(|e| panic!("(iv) the control at the step: {e}"));
    // Evidence of another prune (an honest bd entry, passing step 4) is refused by the coverage ALONE
    let bd_entry = BoundPrune::fields(bdp.clone()).unwrap();
    {
        let es = vec![bd_entry.evidence()];
        let t = PruneEvidence::list_text(&es).into_bytes();
        es[0].check_binding(m).unwrap();
        let scope = brst::prune_scope(Brst::new(m).breaking().unwrap());
        expect(
            b.consumer(
                &with_evidence(r, &t, &inputs_of(&es), &b.covered),
                &t,
                &b.covered,
                m,
            ),
            "PruneEvidenceUncovered",
            &[&scope],
            "consumer: evidence of another prune",
            &mut fails,
        );
        let d2 = scratch("plants_evidence_step_other");
        expect_inner(
            b.fresh(&d2).bind_prune_evidence(
                std::slice::from_ref(&bd_entry),
                m,
                &d2.join("prune_evidence.json"),
                Covered::Written {
                    path: &d2.join("covered_store.json"),
                    bytes: &b.covered,
                },
            ),
            "PruneEvidenceUncovered",
            &[&scope],
            "step: evidence of another prune",
            &mut fails,
        );
        // A full store whose Delta1 is covered by no entry ([])
        let d3 = scratch("plants_evidence_step_none");
        expect_inner(
            b.fresh(&d3).bind_prune_evidence(
                &[],
                m,
                &d3.join("prune_evidence.json"),
                Covered::Written {
                    path: &d3.join("covered_store.json"),
                    bytes: &b.covered,
                },
            ),
            "PruneEvidenceUncovered",
            &[&scope],
            "step: a Delta1 covered by no entry",
            &mut fails,
        );
        assert!(
            !d3.join("covered_store.json").exists(),
            "nothing written on a refusal"
        );
        let none = b"[]".to_vec();
        expect(
            b.consumer(
                &with_evidence(r, &none, &[], &b.covered),
                &none,
                &b.covered,
                m,
            ),
            "PruneEvidenceUncovered",
            &[&scope],
            "consumer (forged): a Delta1 covered by no entry",
            &mut fails,
        );
    }
    // A's step fills covered_store only from its "store" input (here: A's store with one byte changed)
    let d4 = scratch("plants_evidence_step_a");
    let not_the_input = one_byte(&a.store);
    expect(
        a.fresh(&d4).bind_prune_evidence(
            &[delta1(m)],
            m,
            &d4.join("prune_evidence.json"),
            Covered::StoreInput(&not_the_input),
        ),
        "PublicationRefused",
        &["\"store\" input"],
        "A: the step's covered store is not its \"store\" input",
        &mut fails,
    );
    // a covered store that does not read: at the step, and at the consumer (forged)
    let garbage = b"{\"header\": 1}".to_vec();
    let d5 = scratch("plants_evidence_step_garbage");
    expect(
        b.fresh(&d5).bind_prune_evidence(
            &[delta1(m)],
            m,
            &d5.join("prune_evidence.json"),
            Covered::Written {
                path: &d5.join("covered_store.json"),
                bytes: &garbage,
            },
        ),
        "PublicationRefused",
        &["does not read"],
        "step: a covered store that does not read",
        &mut fails,
    );
    expect(
        b.consumer(
            &with_evidence(r, &b.c.evidence, &inputs_of(&honest), &garbage),
            &b.c.evidence,
            &garbage,
            m,
        ),
        "ReceiptRefused",
        &["covered store does not read"],
        "consumer: a covered store that does not read",
        &mut fails,
    );
    // The same prune twice merges; two different decisions on one input are refused
    let d6 = scratch("plants_evidence_merge");
    b.fresh(&d6)
        .bind_prune_evidence(
            &[delta1(m), delta1(m)],
            m,
            &d6.join("prune_evidence.json"),
            Covered::Written {
                path: &d6.join("covered_store.json"),
                bytes: &b.covered,
            },
        )
        .unwrap();
    assert_eq!(
        std::fs::read(d6.join("prune_evidence.json")).unwrap(),
        b.c.evidence,
        "merged into one entry"
    );
    let mut second = Brst::new(m).breaking_certified().unwrap().clone();
    second.report.holds += 1;
    let d7 = scratch("plants_evidence_conflict");
    expect(
        b.fresh(&d7).bind_prune_evidence(
            &[
                delta1(m),
                BoundPrune::exact(second, "brst_breaking").unwrap(),
            ],
            m,
            &d7.join("prune_evidence.json"),
            Covered::Written {
                path: &d7.join("covered_store.json"),
                bytes: &b.covered,
            },
        ),
        "PublicationRefused",
        &["two different prune decisions", &x],
        "two different decisions on one input",
        &mut fails,
    );
    verdict(&fails);
}

/// Two zero-drop prunes of DIFFERENT inputs (equal `records_sha256`) PASS, made in the order opposite to their
/// inputs'; the list is keyed by `invocation.input_sha256`, strictly ascending; its plants fire by name.
#[test]
fn c11i_two_zero_drop_prunes_of_different_inputs_pass_keyed_by_input() {
    let b = build("c11i_base", Kind::B);
    let m = &b.m;
    let w = window();
    let z1 = brst::prune_certified(m, Brst::new(m).breaking().unwrap(), &w).unwrap();
    let z2 = brst::prune_certified(m, &bd(m).result, &w).unwrap();
    for z in [&z1, &z2] {
        assert_eq!(z.invocation.records, 0, "a zero-drop prune");
    }
    assert_eq!(z1.invocation.records_sha256, z2.invocation.records_sha256);
    assert_ne!(z1.invocation.input_sha256, z2.invocation.input_sha256);
    let (hi, lo) = if z1.invocation.input_sha256 > z2.invocation.input_sha256 {
        (z1, z2)
    } else {
        (z2, z1)
    };
    let made = vec![
        BoundPrune::fields(hi).unwrap(),
        BoundPrune::fields(lo).unwrap(),
    ];
    let d = scratch("c11i_two");
    let cov_path = d.join("covered_store.json");
    let c = compose(
        &d,
        m,
        &b.inputs,
        &b.options,
        &b.inv,
        &made,
        Covered::Written {
            path: &cov_path,
            bytes: &b.covered,
        },
    )
    .unwrap_or_else(|e| panic!("two zero-drop prunes: {e}"));
    let checked = check_composed_receipt(&c.receipt, FORM, &c.file).unwrap();
    let entries = check_prune_evidence(&checked, &c.evidence, &b.covered, m).unwrap();
    let list = inputs_of(&entries);
    assert_eq!(list.len(), 2);
    assert!(list[0] < list[1], "strictly ascending");
    assert_eq!(checked.prune_evidence.input_sha256, list);
    let made_order: Vec<String> = made
        .iter()
        .map(|p| p.evidence().invocation.input_sha256)
        .collect();
    assert_ne!(
        made_order, list,
        "the inputs' order differs from the order the prunes were made"
    );
    let mut fails = Vec::new();
    let r = &c.receipt;
    let check = |t: &str| check_composed_receipt(t, FORM, &c.file).map(|_| ());
    expect(
        check(&forge(r, |v| {
            v["prune_evidence"]["input_sha256"] = json!([list[1], list[0]])
        })),
        "ReceiptRefused",
        &["strictly ascending"],
        "the receipt's list out of order",
        &mut fails,
    );
    expect(
        check(&forge(r, |v| {
            v["prune_evidence"]["input_sha256"] = json!([list[0], list[0]])
        })),
        "ReceiptRefused",
        &["strictly ascending"],
        "the receipt's list repeats a digest",
        &mut fails,
    );
    let consumer = |t: &str, ev: &[u8]| {
        check_composed_receipt(t, FORM, &c.file)
            .and_then(|k| check_prune_evidence(&k, ev, &b.covered, m))
    };
    let swapped = PruneEvidence::list_text(&[entries[1].clone(), entries[0].clone()]).into_bytes();
    expect(
        consumer(&with_evidence(r, &swapped, &list, &b.covered), &swapped),
        "ReceiptMismatch",
        &[&list[0], &list[1]],
        "the file's two entries swapped against the receipt's order",
        &mut fails,
    );
    let one = PruneEvidence::list_text(&entries[..1]).into_bytes();
    expect(
        consumer(&with_evidence(r, &one, &list, &b.covered), &one),
        "ReceiptMismatch",
        &[&list[1]],
        "an entry dropped from the file",
        &mut fails,
    );
    verdict(&fails);
}

/// The receipt's refusal names are ONE closed list, in its order, with ONE parser; every const entry round-trips; an
/// unknown prefix, a name without `": "`, and the names kept out on purpose give `None`; the inner name of a wrapped
/// `PublicationRefused` is read after its prefix. The `/1` publication refuses with the suffix too.
#[test]
fn c11g_the_receipt_refusal_names_are_a_closed_list_with_one_parser() {
    assert_eq!(
        RECEIPT_REFUSALS,
        [
            "StepNotAdmitted",
            "InputUnreceipted",
            "InputMismatch",
            "OutputMismatch",
            "ReceiptRefused",
            "ReceiptMismatch",
            "PublicationRefused",
            "InputNotFinal",
            "PruneEvidenceUncovered",
            "ExactInputMismatch",
        ]
    );
    for n in RECEIPT_REFUSALS {
        assert_eq!(
            refusal_name(&format!("{n}: a defect (refused)")),
            Some(n),
            "{n}"
        );
    }
    for t in [
        "ReceiptNameUnknown: x (refused)",
        "ReceiptRefused x (refused)",
        "ReceiptRefusedX: x (refused)",
        "RecordNotFinal: x (refused)",
        "UnaccountedDecision: x (refused)",
        " ReceiptRefused: x (refused)",
        "",
    ] {
        assert_eq!(refusal_name(t), None, "{t:?}");
    }
    let wrapped = "PublicationRefused: ExactInputMismatch: x (refused)";
    assert_eq!(refusal_name(wrapped), Some("PublicationRefused"));
    assert_eq!(
        wrapped
            .strip_prefix("PublicationRefused: ")
            .and_then(refusal_name),
        Some("ExactInputMismatch")
    );
    // the `/1` publication: each refusal starts with its name and ends with the suffix
    let d = scratch("c11g_publication");
    let mut fails = Vec::new();
    let doc = merged();
    let inv = Invocation {
        boundary: Boundary::WriterNonzero,
        input_sha256: sha256_hex(b"r7"),
        candidates: vec![],
        survivors: vec![],
        result_sha256: sha256_hex(doc.as_bytes()),
        records: 0,
        records_sha256: sha256_hex(b""),
        producer_fields: window(),
    };
    let mut q = Publication::new(&inv);
    expect(
        q.receipt_text(),
        "PublicationRefused",
        &["no file"],
        "/1: a receipt of no file",
        &mut fails,
    );
    expect(
        q.publish(FORM, &d.join("a.json"), Base::Gated(&final_text(&doc)), &[]),
        "PublicationRefused",
        &[FORM],
        "/1: a gated base that is not the gated text",
        &mut fails,
    );
    q.publish(FORM, &d.join("b.json"), Base::Gated(&doc), &[])
        .unwrap();
    expect(
        q.publish(FORM, &d.join("c.json"), Base::Gated(&doc), &[]),
        "PublicationRefused",
        &[FORM, "twice"],
        "/1: a form published twice",
        &mut fails,
    );
    expect(
        q.publish(
            "physical",
            &d.join("no_dir").join("d.json"),
            Base::Gated(&doc),
            &[],
        ),
        "PublicationRefused",
        &["d.json"],
        "/1: an I/O error",
        &mut fails,
    );
    verdict(&fails);
}

/// `check_receipt` refuses a `/1` file made by `COMPOSED_STEP`, `StepNotAdmitted` (the named step is admitted only
/// inside a composed receipt); `admit` passes the refusal through. A file made by another library step still reads
/// (the control).
#[test]
fn check_receipt_refuses_a_file_made_by_the_composed_step() {
    let d = scratch("check_receipt_step");
    let doc = merged();
    let inv = Invocation {
        boundary: Boundary::WriterNonzero,
        input_sha256: sha256_hex(b"r9 commit 4"),
        candidates: vec![],
        survivors: vec![],
        result_sha256: sha256_hex(doc.as_bytes()),
        records: 0,
        records_sha256: sha256_hex(b""),
        producer_fields: window(),
    };
    let mut p = Publication::new(&inv);
    p.publish(
        "part_9",
        &d.join("part_9.json"),
        Base::MadeBy(&doc, COMPOSED_STEP),
        &[],
    )
    .unwrap();
    p.publish(
        "part_8",
        &d.join("part_8.json"),
        Base::MadeBy(&doc, "finish(part_8)"),
        &[],
    )
    .unwrap();
    let receipt = p.receipt_text().unwrap();
    let nine = std::fs::read(d.join("part_9.json")).unwrap();
    let eight = std::fs::read(d.join("part_8.json")).unwrap();
    let mut fails = Vec::new();
    expect(
        check_receipt(&receipt, "part_9", &nine).map(|_| ()),
        "StepNotAdmitted",
        &[COMPOSED_STEP, "part_9"],
        "a /1 file with made_by = ng_rules::write_loops",
        &mut fails,
    );
    expect(
        ComposedInput::admit("part_9", &receipt, &nine),
        "StepNotAdmitted",
        &[COMPOSED_STEP],
        "admit: a piece made by the composed step",
        &mut fails,
    );
    check_receipt(&receipt, "part_8", &eight).unwrap_or_else(|e| panic!("the control: {e}"));
    verdict(&fails);
}
