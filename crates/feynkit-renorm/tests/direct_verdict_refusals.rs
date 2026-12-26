//! Every input is SYNTHETIC (built in memory from the crate's fixtures).

use std::io::Read;

use feynkit_renorm::direct_sources::{compare_with_store, sources_a1, sources_run};
use feynkit_renorm::mu_ladder::binding::{BindingInput, BindingKind, VERDICT_FORMAT, VerifiedBinding};
use feynkit_renorm::spec::Model;
use feynkit_renorm::store::{OrderStore, Role, StoreEntry};
use serde_json::{Value, json};

/// A test is a non-closing entry: its body runs in the not-carried scope, its producers' fields bound (where a
/// `bd_image` outside every scope refuses `BdPrunesNotCollected`). A panic inside unwinds through it.
fn not_carried(f: impl FnOnce()) {
    // with the producers' fields a binary's `main` declares for its own inputs (the engine's and the fits' window)
    let _bound = feynkit_renorm::certificate::bind_producers(&feynkit_renorm::certificate::engine_and_fit_window(0).expect("offset 0"));
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_verdict_refusals.rs", || -> Result<(), ()> {
        f();
        Ok(())
    })
    .expect("the body returns Ok");
}

fn sha(bytes: &[u8]) -> String {
    feynkit_renorm::group_graphs::sha256_hex(bytes)
}

/// A verdict document of one generated class (the form a gate writes), optionally with extra fields.
fn verdict(extra: &[(&str, Value)]) -> Vec<u8> {
    let mut v = json!({
        "format": VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {},
        "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    });
    for (k, x) in extra {
        v[*k] = x.clone();
    }
    serde_json::to_vec(&v).unwrap()
}

/// A verdict carrying the retired marker of a planted copy (`synthetic_fixture`, the deleted `plant-direct-run`)
/// is refused by name at admission, through the verdict reader itself; a genuine verdict is a gate verdict.
/// Before the fix the marked verdict was admitted as a gate verdict (and could close final).
#[test]
fn a_verdict_with_the_retired_synthetic_marker_is_refused() {
    let real = verdict(&[]);
    let b = VerifiedBinding::admit(&BindingInput { bytes: &real, pin: &sha(&real) }, 1).unwrap();
    assert_eq!(b.kind(), BindingKind::GateVerdict, "the control");
    let marked = verdict(&[(
        "synthetic_fixture",
        json!({"tool": "feynkit-mu-ladder plant-direct-run", "origin": "a planted copy"}),
    )]);
    match VerifiedBinding::admit(&BindingInput { bytes: &marked, pin: &sha(&marked) }, 1) {
        Ok(b) => panic!("a marked verdict admitted as {:?}", b.kind()),
        Err(e) => assert!(e.contains("RetiredSyntheticMarker"), "{e}"),
    }
    // on presence, whatever the value (null, false), and before the binding is read as any kind
    for v in [Value::Null, json!(false)] {
        let marked = verdict(&[("synthetic_fixture", v)]);
        let e = VerifiedBinding::admit(&BindingInput { bytes: &marked, pin: &sha(&marked) }, 1).unwrap_err();
        assert!(e.contains("RetiredSyntheticMarker"), "{e}");
    }
}

fn store_text() -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_string(&mut text).unwrap();
    text
}

/// A reference key missing from the compared window is refused by name, never read as zero; an explicit zero at that
/// key is read. The fixture's `hatDelta1` (certified to depth 1) holds only the key `(0, 0)`. Before the fix the
/// missing `(1, 0)` was compared as a zero.
#[test]
fn a_missing_reference_key_is_refused_an_explicit_zero_is_read() {
    not_carried(|| {
        let m = Model::builtin("sm_one_family").unwrap();
        let s = OrderStore::from_json(&m, &store_text()).unwrap();
        let a = sources_a1(&m, &s, 1).unwrap();
        let e = compare_with_store(&m, &a, &s, 1).unwrap_err();
        assert!(e.starts_with("MissingReferenceKey: the stored hatDelta1 has no key (1, 0)"), "{e}");
        compare_with_store(&m, &a, &s, 0).unwrap();
        let mut doc: Value = serde_json::from_str(&store_text()).unwrap();
        let hd = doc["entries"].as_array_mut().unwrap().iter_mut().find(|e| e["name"] == "hatDelta1").unwrap();
        hd["laurent"]["1,0"] = json!("0");
        let with_zero = OrderStore::from_json(&m, &doc.to_string()).unwrap();
        if with_zero.entry("hatDelta1").unwrap().keys().contains(&(1, 0)) {
            compare_with_store(&m, &a, &with_zero, 1).unwrap();
        } else {
            panic!("the store reader dropped the explicit zero key (1, 0): the control cannot be built this way");
        }
        // in the source step the comparison is a diagnostic: reported as refused, never fatal, never equal
        let run = sources_run(&m, &s, &s, 1).unwrap();
        assert!(run.report["equality"]["with_store"]["refusal"].as_str().unwrap().starts_with("MissingReferenceKey"));
    });
}

/// The standalone insertion-store writer applies the composition contract of the order step: a base that lacks the
/// tree entries (planted: `S0` removed) or holds an entry of loop order >= 2 gives no store (refused by name in the
/// report). Before the fix both were written.
#[test]
fn the_insertion_store_is_written_only_from_the_order_one_composition() {
    // a test is a non-closing entry: the not-carried scope, producers bound as `main` does
    not_carried(|| {
        let m = Model::builtin("sm_one_family").unwrap();
        let s = OrderStore::from_json(&m, &store_text()).unwrap();
        let mut doc: Value = serde_json::from_str(&store_text()).unwrap();
        doc["entries"].as_array_mut().unwrap().retain(|e| e["name"] != "S0");
        let no_tree = OrderStore::from_json(&m, &doc.to_string()).unwrap();
        let mut higher = s.clone();
        let f = s.entry("deltaS1").unwrap().coefficient((0, -1));
        higher.add(StoreEntry::new("deltaS2", 2, Role::CtSingular, [((0u32, -1i32), f)], "planted").unwrap()).unwrap();
        for (what, base) in [("no S0", &no_tree), ("an order-2 entry", &higher)] {
            let run = sources_run(&m, &s, base, 1).unwrap();
            assert!(run.store.is_none(), "{what}: a store was written");
            let r = run.report["direct_store"]["refusal"].as_str().unwrap_or_default();
            assert!(r.starts_with("BaseNotAComposition"), "{what}: {}", run.report["direct_store"]);
        }
        // the control: the composition itself
        assert!(sources_run(&m, &s, &s, 1).unwrap().store.is_some());
    });
}
