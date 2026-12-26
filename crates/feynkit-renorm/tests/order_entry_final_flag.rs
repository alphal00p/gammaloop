//! The ONE rule for the `final` flag (`mu_ladder::provenance`), every path of `feynkit-mu-ladder` that writes
//! a report, a test per path; and the component model read only after the pin is verified.
//!
//! The CLI tests run the binary of this package (`CARGO_BIN_EXE_feynkit-mu-ladder`). Each writes into a new directory
//! under cargo's directory for the files of integration tests and deletes nothing.

use feynkit_renorm::mu_ladder::provenance::{Outcome, decide, seal};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::Command;

const EVERY: [Outcome; 9] = [
    Outcome::Step {
        store_written: true,
        checks_passed: true,
    },
    Outcome::Step {
        store_written: true,
        checks_passed: false,
    },
    Outcome::Step {
        store_written: false,
        checks_passed: true,
    },
    Outcome::Step {
        store_written: false,
        checks_passed: false,
    },
    Outcome::AdmissionOnly,
    Outcome::Partial,
    Outcome::Comparison,
    Outcome::Diagnostic,
    Outcome::Synthetic,
];

/// The rule itself: final only for the full step that wrote its store with every check passed, on inputs that allow
/// it; false for every other outcome whatever the inputs. `seal` sets the report's own flag by the rule, names the
/// outcome and keeps the rest of the provenance (the inputs' own, nested).
#[test]
fn the_rule_is_final_only_for_a_full_step_that_wrote_its_store() {
    for o in EVERY {
        for inputs_allow in [false, true] {
            let want = inputs_allow
                && o == Outcome::Step {
                    store_written: true,
                    checks_passed: true,
                };
            assert_eq!(
                decide(o, inputs_allow),
                want,
                "{o:?}, inputs allow {inputs_allow}"
            );
            let mut r = json!({"provenance": {"inputs_allow_final": inputs_allow, "note": "kept", "final": true},
                "lower_store": {"provenance": {"final": true}}});
            seal(&mut r, o).unwrap();
            assert_eq!(r["provenance"]["final"], want, "{o:?}");
            assert_eq!(r["provenance"]["outcome"], o.describe());
            assert_eq!(r["provenance"]["note"], "kept");
            assert_eq!(
                r["lower_store"]["provenance"]["final"], true,
                "the input's provenance stays nested"
            );
        }
        // a report without a provenance gets one; without the inputs' allowance nothing is final
        let mut r = json!({"x": 1});
        seal(&mut r, o).unwrap();
        assert_eq!(r["provenance"]["final"], false, "{o:?}");
    }
    assert!(seal(&mut json!([1]), Outcome::Diagnostic).is_err());
    assert!(seal(&mut json!({"provenance": "final"}), Outcome::Diagnostic).is_err());
}

// The source inventory of every path is in `mu_ladder_order_of_checks.rs`, extended by the three
// rules of order.

/// No `"final": true` is written anywhere in the crate's sources: a true flag comes only from `provenance::decide`.
#[test]
fn no_source_of_the_crate_writes_final_true() {
    fn walk(d: &Path, out: &mut Vec<PathBuf>) {
        for e in std::fs::read_dir(d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().is_some_and(|x| x == "rs") {
                out.push(p);
            }
        }
    }
    let mut files = Vec::new();
    walk(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("src"),
        &mut files,
    );
    assert!(files.len() > 50);
    for f in files {
        let text = std::fs::read_to_string(&f).unwrap();
        assert!(!text.contains("\"final\": true"), "{}", f.display());
    }
}

fn out_dir(name: &str) -> PathBuf {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("order_entry_final_flag")
        .join(format!("{name}-{}-{stamp}", std::process::id()));
    assert!(!d.exists());
    d
}

fn mu_ladder(args: &[&str]) -> (i32, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_feynkit-mu-ladder"))
        .args(args)
        .output()
        .unwrap();
    (
        o.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

fn report(p: &Path) -> Value {
    serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap()
}

/// Path `compare-stores`: never final (two equal stores, the comparison passes).
#[test]
fn path_compare_stores_is_never_final() {
    let out = out_dir("compare");
    std::fs::create_dir_all(&out).unwrap();
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let s = out.join("store.json");
    std::fs::write(
        &s,
        feynkit_renorm::store::OrderStore::new(model.name(), 2)
            .unwrap()
            .to_native_json()
            .unwrap(),
    )
    .unwrap();
    let r_path = out.join("compare.json");
    let (rc, err) = mu_ladder(&[
        "compare-stores",
        "--port-model",
        "sm_one_family",
        "--a",
        s.to_str().unwrap(),
        "--b",
        s.to_str().unwrap(),
        "--out",
        r_path.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "{err}");
    let r = report(&r_path);
    assert_eq!(r["pass"], true);
    assert_eq!(r["provenance"]["final"], false);
    assert_eq!(r["provenance"]["outcome"], Outcome::Comparison.describe());
    // the report opens with its provenance
    let text = std::fs::read_to_string(&r_path).unwrap();
    assert!(
        text.lines().nth(1).unwrap().contains("\"provenance\""),
        "{}",
        &text[..text.len().min(200)]
    );
}

/// The diagnostic paths (`Outcome::Diagnostic`: `same-records` here; the other eleven write through the same call,
/// `every_path_of_the_binary_follows_the_three_rules_of_order`): never final.
#[test]
fn path_diagnostic_is_never_final() {
    let out = out_dir("diagnostic");
    std::fs::create_dir_all(&out).unwrap();
    let f = out.join("records.jsonl");
    std::fs::write(&f, "{\"id\": \"g1\", \"keys\": []}\n").unwrap();
    // a tagged run's journal: its `begin` line
    std::fs::write(out.join("records.jsonl.journal"), "{\"event\":\"begin\"}\n").unwrap();
    let r_path = out.join("same.json");
    let (rc, err) = mu_ladder(&[
        "same-records",
        "--first",
        f.to_str().unwrap(),
        "--second",
        f.to_str().unwrap(),
        "--out",
        r_path.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "{err}");
    let r = report(&r_path);
    assert_eq!(r["provenance"]["final"], false);
    assert_eq!(r["provenance"]["outcome"], Outcome::Diagnostic.describe());
}
