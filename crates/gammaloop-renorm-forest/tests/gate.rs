//! The comparison of a driver run of the forest with a reference run (another
//! forest run's or the port's), graph by graph, on runs written by the tests.
//! Compared: the class directories (classes only in the driver's run are named),
//! every class's graph list (positions, component tuples, diagram names,
//! multiplet keys), every record's status, particles, legs and vertex rules, and
//! every key: equal as values, else through the port's one comparison
//! `feynkit_renorm::summed_labels::equal` (summed labels renamed per term). In
//! one key form a key neither decides is a difference (it never passes as
//! "undecided"); a comparison across key forms (raw with its error, version 1
//! against version 2) is made only when asked for, its undecided keys then named.
//! An unknown key form is a difference on either side.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use feynkit_renorm::summed_labels;
use symbolica::atom::{Atom, AtomCore};

fn dirs(root: &Path) -> BTreeMap<String, PathBuf> {
    std::fs::read_dir(root)
        .unwrap()
        .flatten()
        .filter(|e| e.path().join("graphs.json").is_file())
        .map(|e| (e.file_name().to_string_lossy().into_owned(), e.path()))
        .collect()
}

fn json(p: &Path) -> serde_json::Value {
    serde_json::from_slice(&std::fs::read(p).unwrap())
        .unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn atom(text: &str) -> Atom {
    Atom::parse(text, "gammalooprs", Default::default())
        .unwrap_or_else(|e| panic!("{text:.100}: {e}"))
}

/// The comparison of a driver run `a` with a reference run `b` (module
/// documentation); `mixed_forms`: the reference may be in another key form.
/// Returns the summary, the differences and the number of graphs compared.
fn compare(a: &Path, b: &Path, mixed_forms: bool) -> (serde_json::Value, Vec<String>, usize) {
    let (da, db) = (dirs(a), dirs(b));
    // classes the reference run does not have (e.g. classes it only listed) are
    // named and not compared; a class of the reference missing here is a difference
    let only_driver: Vec<&String> = da.keys().filter(|c| !db.contains_key(*c)).collect();
    let only_reference: Vec<&String> = db.keys().filter(|c| !da.contains_key(*c)).collect();
    let mut graphs = 0usize;
    let mut keys = 0usize;
    let mut nonzero = 0usize;
    let mut refused = 0usize;
    let mut differences: Vec<String> = only_reference
        .iter()
        .map(|c| format!("{c}: in the reference run only"))
        .collect();
    let mut same_text = 0usize;
    let mut dummy_only: Vec<String> = Vec::new();
    let mut same_per_term = 0usize;
    let mut key_form_raw = 0usize;
    // per record: "equal" (every key decided equal here) or "undecided"
    let mut verdicts: Vec<serde_json::Value> = Vec::new();
    for (class, pa) in &da {
        let Some(pb) = db.get(class) else {
            continue;
        };
        let (ga, gb) = (json(&pa.join("graphs.json")), json(&pb.join("graphs.json")));
        for field in ["fields", "multiplet_graphs", "fields_without_particle"] {
            // an absent list (an older runner) is the empty list
            let empty = serde_json::json!([]);
            let (x, y) = (
                if ga[field].is_null() {
                    &empty
                } else {
                    &ga[field]
                },
                if gb[field].is_null() {
                    &empty
                } else {
                    &gb[field]
                },
            );
            if x != y {
                differences.push(format!("{class}: graphs.json {field}"));
            }
        }
        let (la, lb) = (
            ga["graphs"].as_array().unwrap(),
            gb["graphs"].as_array().unwrap(),
        );
        if la.len() != lb.len() {
            differences.push(format!("{class}: {} graphs against {}", la.len(), lb.len()));
            continue;
        }
        for (x, y) in la.iter().zip(lb) {
            for field in [
                "position",
                "particles",
                "ghost",
                "index",
                "name",
                "multiplet_key",
            ] {
                if x[field] != y[field] {
                    differences.push(format!("{class} graph {}: {field}", x["position"]));
                }
            }
        }
        for g in la {
            let p = g["position"].as_u64().unwrap();
            let file = format!("{p:05}.json");
            let (ra, rb) = (json(&pa.join(&file)), json(&pb.join(&file)));
            graphs += 1;
            for field in [
                "status",
                "particles",
                "fields",
                "legs",
                "vertex_rules",
                "ghost_number",
                "loop_ratio",
                "loops",
            ] {
                if ra[field] != rb[field] {
                    differences.push(format!("{class}/{file}: {field}"));
                }
            }
            // every record's key form must be a known one, whether or not the two agree
            let known = |r: &serde_json::Value| {
                (r["key_form"] == "raw" && r["canonical_error"].is_string())
                    || r["key_form"] == "canonical"
                    || r["key_form"] == summed_labels::KEY_FORM
            };
            for (side, r) in [("driver", &ra), ("reference", &rb)] {
                if !known(r) {
                    differences.push(format!(
                        "{class}/{file}: unknown key_form {} ({side})",
                        r["key_form"]
                    ));
                }
            }
            // another key form (raw with its error, version 1 against version 2): compared only
            // when the caller says so; its undecided keys are then named only
            let forms_differ = ra["key_form"] != rb["key_form"];
            if forms_differ {
                key_form_raw += 1;
                if !mixed_forms {
                    differences.push(format!(
                        "{class}/{file}: key forms differ ({} against {}): a comparison across key forms is the port's record test's",
                        ra["key_form"], rb["key_form"]
                    ));
                }
            }
            if ra["status"] != "ok" {
                refused += 1;
            }
            let (ka, kb) = (
                ra["keys"].as_object().unwrap(),
                rb["keys"].as_object().unwrap(),
            );
            let all: std::collections::BTreeSet<&String> = ka.keys().chain(kb.keys()).collect();
            let mut undecided_keys: Vec<String> = Vec::new();
            for k in all {
                keys += 1;
                let va = ka
                    .get(k)
                    .and_then(|v| v.as_str())
                    .map(atom)
                    .unwrap_or(Atom::Zero);
                let vb = kb
                    .get(k)
                    .and_then(|v| v.as_str())
                    .map(atom)
                    .unwrap_or(Atom::Zero);
                // the port's one comparison of two keys (summed labels renamed per term);
                if (&va - &vb).expand().is_zero() {
                    same_text += 1;
                } else if summed_labels::equal(&va, &vb)
                    .unwrap_or_else(|e| panic!("{class}/{file}: key {k}: {e}"))
                {
                    same_per_term += 1;
                } else if forms_differ {
                    // across key forms: not decided here, named
                    dummy_only.push(format!("{class}/{file}: key {k}"));
                    undecided_keys.push(k.clone());
                } else {
                    // in one key form a key equal neither as a value nor through the port's
                    // form is a difference: undecided never passes
                    differences.push(format!("{class}/{file}: key {k} differs"));
                }
                if !va.is_zero() {
                    nonzero += 1;
                }
            }
            verdicts.push(serde_json::json!({
                "class": class, "record": file,
                "verdict": if undecided_keys.is_empty() { "equal" } else { "undecided" },
                "undecided_keys": undecided_keys,
            }));
            for flag in ["engine_checks", "engine_c12"] {
                if ra[flag]["clean"] != rb[flag]["clean"] {
                    differences.push(format!("{class}/{file}: {flag}.clean"));
                }
            }
        }
    }
    let undecided_records: Vec<&serde_json::Value> = verdicts
        .iter()
        .filter(|v| v["verdict"] == "undecided")
        .collect();
    let undecided_classes: std::collections::BTreeSet<&str> = undecided_records
        .iter()
        .filter_map(|v| v["class"].as_str())
        .collect();
    if let Ok(out) = std::env::var("FOREST_GATE_RECORDS") {
        let text: String = verdicts.iter().map(|v| format!("{v}\n")).collect();
        std::fs::write(out, text).unwrap();
    }
    let summary = serde_json::json!({
        "classes_only_in_the_driver_run": only_driver,
        "records_equal": verdicts.len() - undecided_records.len(),
        "records_undecided": undecided_records.len(),
        "classes_with_undecided_records": undecided_classes,
        "keys_equal_by_the_ports_form": same_per_term,
        "records_with_another_key_form": key_form_raw,
        "classes": da.len(), "graphs": graphs, "keys": keys, "nonzero_keys": nonzero,
        "refused": refused, "differences": differences.len(),
        "keys_equal_as_values": same_text,         "keys_not_decided_here": dummy_only.len(),
        "first_not_decided": dummy_only.iter().take(20).collect::<Vec<_>>(),
        "first_differences": differences.iter().take(50).collect::<Vec<_>>(),
    });
    (summary, differences, graphs)
}

/// Two one-graph runs in the class `G G`: the driver's record `a`, the reference's `b`.
fn planted(a: serde_json::Value, b: serde_json::Value) -> (tempfile::TempDir, PathBuf, PathBuf) {
    let dir = tempfile::tempdir().unwrap();
    let (ra, rb) = (dir.path().join("a"), dir.path().join("b"));
    for (root, rec) in [(&ra, a), (&rb, b)] {
        let c = root.join("G_G");
        std::fs::create_dir_all(&c).unwrap();
        let graphs = serde_json::json!({"fields": ["G", "G"], "multiplet_graphs": 1,
            "graphs": [{"position": 0, "particles": ["G", "G"], "ghost": 0, "index": 0,
                        "name": "d0", "multiplet_key": "k"}]});
        std::fs::write(c.join("graphs.json"), graphs.to_string()).unwrap();
        std::fs::write(c.join("00000.json"), rec.to_string()).unwrap();
    }
    (dir, ra, rb)
}

fn record(form: &str, key: &str) -> serde_json::Value {
    serde_json::json!({"status": "ok", "key_form": form, "keys": {"0,1": key},
        "engine_checks": {"clean": true}, "engine_c12": {"clean": true}})
}

// a planted key of another value in one key form fails the
// comparison (it is never only "undecided")
#[test]
fn a_key_of_another_value_fails_the_comparison() {
    gammalooprs::initialisation::initialise().unwrap();
    let v2 = summed_labels::KEY_FORM;
    let (_d, a, b) = planted(record(v2, "x^2"), record(v2, "x^2"));
    let (_, differences, graphs) = compare(&a, &b, false);
    assert!(differences.is_empty() && graphs == 1, "{differences:?}");
    let (_d, a, b) = planted(record(v2, "x^2"), record(v2, "2*x^2"));
    let (_, differences, _) = compare(&a, &b, false);
    assert!(
        differences.iter().any(|d| d.contains("differs")),
        "{differences:?}"
    );
    // across key forms: refused unless said, then named only
    let (_d, a, b) = planted(record(v2, "x^2"), record("canonical", "2*x^2"));
    let (_, differences, _) = compare(&a, &b, false);
    assert!(
        differences.iter().any(|d| d.contains("key forms differ")),
        "{differences:?}"
    );
    let (summary, differences, _) = compare(&a, &b, true);
    assert!(differences.is_empty(), "{differences:?}");
    assert_eq!(summary["keys_not_decided_here"], 1);
}

// an unknown key form is flagged even when both records carry it
#[test]
fn an_unknown_key_form_is_flagged_on_both_sides() {
    gammalooprs::initialisation::initialise().unwrap();
    let (_d, a, b) = planted(record("mystery/9", "x"), record("mystery/9", "x"));
    let (_, differences, _) = compare(&a, &b, false);
    assert_eq!(
        differences
            .iter()
            .filter(|d| d.contains("unknown key_form"))
            .count(),
        2,
        "{differences:?}"
    );
}
