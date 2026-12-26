//! The producers' fields of a public call's inputs come from their PROVENANCE and are bound to the call.
//! `order_l::producer_offsets` reads a producer report's chain and refuses what it does not state;
//! `order_l::lower_provenance` carries it to the step; the standalone writer (`write`) and group-graphs' `tree-side`
//! refuse a store without its producer report (no process declaration stands in for it). The interleaving of two
//! public calls with different windows: `tests/order_two_synthetic.rs`,
//! `two_admissions_with_different_windows_interleaved_keep_their_own_producers`.

use feynkit_renorm::certificate::engine_and_fit_window;
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::mu_ladder::order_l::{
    LowerBytes, lower_provenance, producer_offsets, producer_union,
};
use serde_json::{Value, json};

#[test]
fn the_producer_offsets_are_read_from_the_report_chain_and_refused_when_not_stated() {
    // an order-1 report: its own offset
    let r1 = json!({"order": 1, "provenance": {"sampling": {"prime_offset": 0}}});
    assert_eq!(producer_offsets(&r1).unwrap(), vec![0]);
    // an order-2 report without the stated offsets: its own and its lower producer's (every one admitted is 0;
    // offsets 2, 10 and usize::MAX are refused: tests/prime_offsets.rs)
    let r2 = json!({"order": 2, "provenance": {"sampling": {"prime_offset": 0}},
        "lower_store": {"provenance": {"producer_provenance": {"sampling": {"prime_offset": 0}}}}});
    assert_eq!(producer_offsets(&r2).unwrap(), vec![0]);
    // a report states every offset of its chain
    let r3 = json!({"order": 3, "provenance": {"sampling": {"prime_offset": 0}, "producer_offsets": [0, 0]}});
    assert_eq!(producer_offsets(&r3).unwrap(), vec![0]);
    for (case, r, names) in [
        (
            "no own offset",
            json!({"order": 1, "provenance": {"final": true}}),
            "provenance.sampling.prime_offset",
        ),
        (
            "an offset as a string",
            json!({"order": 1, "provenance": {"sampling": {"prime_offset": "0"}}}),
            "provenance.sampling.prime_offset",
        ),
        (
            "order 2 without its lower producer's offset",
            json!({"order": 2, "provenance": {"sampling": {"prime_offset": 0}}, "lower_store": {"provenance": {}}}),
            "its lower producer's offset",
        ),
        (
            "order 3 without the list",
            json!({"order": 3, "provenance": {"sampling": {"prime_offset": 0}},
                "lower_store": {"provenance": {"producer_provenance": {"sampling": {"prime_offset": 0}}}}}),
            "provenance.producer_offsets",
        ),
        (
            "a list without its own offset",
            json!({"order": 3, "provenance": {"sampling": {"prime_offset": 0}, "producer_offsets": []}}),
            "holding its own",
        ),
        (
            "a list of texts",
            json!({"order": 3, "provenance": {"sampling": {"prime_offset": 0}, "producer_offsets": ["0"]}}),
            "as offsets",
        ),
        (
            "no order",
            json!({"provenance": {"sampling": {"prime_offset": 0}}}),
            "order",
        ),
    ] {
        let e = producer_offsets(&r).unwrap_err();
        assert!(
            e.starts_with("ProducerFieldsMissing") && e.contains(names),
            "{case}: {e}"
        );
    }
    // the union of the windows (of the admitted offset 0 only; the others are refused, tests/prime_offsets.rs)
    assert_eq!(
        producer_union(&[0]).unwrap(),
        engine_and_fit_window(0).unwrap()
    );
    let u = producer_union(&[0, 0]).unwrap();
    assert_eq!(u, engine_and_fit_window(0).unwrap());
    assert!(u.windows(2).all(|w| w[0] < w[1]), "sorted, each once");
}

#[test]
fn the_lower_provenance_carries_the_chains_offsets_or_their_refusal() {
    let text = "{\"store\": \"synthetic\"}";
    let report = |prov: Value| -> Vec<u8> {
        serde_json::to_vec(&json!({"order": 1, "target": 2, "store": {"sha256": sha256_hex(text.as_bytes())},
            "binding": {"kind": "gate verdict", "run_dir": "/runs/o1", "run_id": "o1", "pin": "p", "sha256": "s"},
            "provenance": prov}))
        .unwrap()
    };
    let lp = |r: &[u8]| {
        let pin = sha256_hex(r);
        lower_provenance(
            &LowerBytes {
                store: text.as_bytes(),
                producer_report: r,
                producer_pin: &pin,
            },
            2,
            2,
        )
        .unwrap()
    };
    let v = lp(&report(
        json!({"final": true, "sampling": {"prime_offset": 0}}),
    ));
    assert_eq!(v["producer_offsets"], json!([0]));
    // An offset outside {0} is carried as its refusal, never as a window
    let v = lp(&report(
        json!({"final": true, "sampling": {"prime_offset": 4}}),
    ));
    assert!(
        v["producer_offsets"]["refused"]
            .as_str()
            .is_some_and(|e| e.starts_with("UnsupportedPrimeOffset")),
        "{}",
        v["producer_offsets"]
    );
    let v = lp(&report(json!({"final": true})));
    assert!(
        v["producer_offsets"]["refused"]
            .as_str()
            .is_some_and(|e| e.starts_with("ProducerFieldsMissing")),
        "{}",
        v["producer_offsets"]
    );
}

/// A scratch directory of this test binary under Cargo's target tmp (removed at the end).
fn scratch(name: &str) -> std::path::PathBuf {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("producer_binding_{name}{}x{stamp}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Runs `bin` with `args` in the test's own environment (the subject is the producer refusal, not spawning or the
/// environment); its exit code and stderr.
fn run(bin: &str, args: &[&str]) -> (Option<i32>, String) {
    let o = std::process::Command::new(bin)
        .args(args)
        .output()
        .unwrap_or_else(|_| panic!("the binary did not start"));
    (
        o.status.code(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// The standalone writer declares no producers' fields: `write` without the store's producer report is refused before
/// anything is read; with a pinned producer report that states no offset, refused by name; with one that states its
/// offset, the producer stage passes (the planted store then fails to decode, by its own name).
#[test]
fn the_standalone_writer_refuses_a_store_without_its_producers() {
    let bin = env!("CARGO_BIN_EXE_feynkit-multiplet-writer");
    let d = scratch("writer");
    let out = d.join("model.json");
    let (o, s) = (out.to_str().unwrap(), d.join("store.json"));
    std::fs::write(&s, "{}").unwrap();
    let store = s.to_str().unwrap();
    let store_sha = sha256_hex(b"{}");
    let (code, err) = run(
        bin,
        &[
            "write",
            "--store",
            store,
            "--layout",
            "component",
            "--out",
            o,
        ],
    );
    assert_eq!(code, Some(2), "{err}");
    assert!(err.contains("ProducerFieldsMissing"), "{err}");
    let with_report = |prov: Value| {
        let r = d.join("report.json");
        let bytes = serde_json::to_vec(
            &json!({"order": 1, "store": {"sha256": store_sha}, "provenance": prov}),
        )
        .unwrap();
        std::fs::write(&r, &bytes).unwrap();
        run(
            bin,
            &[
                "write",
                "--store",
                store,
                "--store-sha256",
                &store_sha,
                "--producer",
                r.to_str().unwrap(),
                "--producer-sha256",
                &sha256_hex(&bytes),
                "--layout",
                "component",
                "--out",
                o,
            ],
        )
    };
    let (code, err) = with_report(json!({"final": true}));
    assert_eq!(code, Some(1), "{err}");
    assert!(
        err.contains("ProducerFieldsMissing") && err.contains("provenance.sampling.prime_offset"),
        "{err}"
    );
    let (code, err) = with_report(json!({"final": true, "sampling": {"prime_offset": 0}}));
    assert_eq!(code, Some(1), "{err}");
    assert!(
        !err.contains("ProducerFieldsMissing") && err.contains("REFUSE store"),
        "{err}"
    );
    assert!(!out.exists(), "nothing written");
    std::fs::remove_dir_all(&d).unwrap();
}

/// group-graphs' `tree-side` reads a store: its producers' fields from its pinned producer report, never from the
/// process's declaration: without the report it is refused by the missing option, before any file is read.
#[test]
fn tree_side_refuses_a_store_without_its_producer_report() {
    let bin = env!("CARGO_BIN_EXE_feynkit-group-graphs");
    let (code, err) = run(
        bin,
        &[
            "tree-side",
            "--port-model",
            "sm_one_family",
            "--store",
            "/no/such/store.json",
            "--store-sha256",
            &"0".repeat(64),
            "--order",
            "1",
            "--target",
            "2",
            "--out",
            "/no/such/out.json",
        ],
    );
    assert_ne!(code, Some(0), "{err}");
    assert!(err.contains("--producer is required"), "{err}");
}

/// The writer's `values` command, a caller of model values' `compare`, still REFUSES a model outside the closed
/// list, by the typed refusal's text (`REFUSE compare: NotInClosedList ...`, exit 1); the control (the same file
/// without the undeclared name, against itself) compares with no failure (exit 0).
#[test]
fn the_writer_values_command_still_refuses_a_model_outside_the_closed_list() {
    let bin = env!("CARGO_BIN_EXE_feynkit-multiplet-writer");
    let d = scratch("values");
    let model = |expression: &str| {
        json!({
            "parameters": [{"name": "g", "nature": "external", "parameter_type": "real"}],
            "particles": [{"name": "phi", "antiname": "phi", "color": 1}],
            "lorentz_structures": [{"name": "L1", "structure": "1"}],
            "couplings": [{"name": "GC_0", "expression": expression, "orders": [], "value": null}],
            "vertex_rules": [{"name": "V_0", "particles": ["phi", "phi"], "color_structures": ["1"],
                "lorentz_structures": ["L1"], "couplings": [["GC_0"]], "loop_order": 0, "role": "tree",
                "operator": "op_0", "grassmann_order": []}],
        })
    };
    let write = |name: &str, v: &Value| {
        let p = d.join(name);
        std::fs::write(&p, serde_json::to_vec(v).unwrap()).unwrap();
        p.to_str().unwrap().to_owned()
    };
    let (plain, eta) = (
        write("plain.json", &model("g")),
        write("eta.json", &model("g*eta")),
    );
    let (code, err) = run(bin, &["values", &plain, &plain]);
    assert_eq!(code, Some(0), "the control: {err}");
    for (what, a, b) in [
        ("eta against itself", &eta, &eta),
        ("eta against the control", &eta, &plain),
    ] {
        let (code, err) = run(bin, &["values", a, b]);
        assert_eq!(code, Some(1), "{what}: {err}");
        assert!(
            err.contains("REFUSE compare: NotInClosedList") && err.contains("eta"),
            "{what}: {err}"
        );
        println!(
            "CALLER\tfeynkit-multiplet-writer values\t{what}\t{}",
            err.trim()
        );
    }
    std::fs::remove_dir_all(&d).unwrap();
}
