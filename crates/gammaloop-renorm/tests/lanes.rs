//! Watchdog, crash bisection, quarantine, refusals, named errors and failing
//! checks: what happens to a slow, crashing or wrong unit.

mod common;
use common::*;

fn one_phase(classes: &str, limits: &str, rules: &str) -> String {
    let mut c = config(limits, "", rules);
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n");
    c.push_str(classes);
    c
}

const CLASSES: &str = r#"
[[backend.classes]]
phase = "o1.S"
name = "S"
units = 12
stratum = "s"
time_ms = 30
"#;

#[test]
fn the_watchdog_sends_a_slow_unit_to_the_heavy_lane() {
    let d = tempfile::tempdir().unwrap();
    // S#4 takes 2.5 s; the watchdog: max(20 x 0.03 s, floor 1 s) = 1 s
    let run = make_run(
        d.path(),
        &one_phase(
            CLASSES,
            "watchdog_floor_s = 1.0\npilot_median_s = { s = 0.03 }\nheavy_time_limit_s = 30.0",
            "[[backend.rules]]\nunits = [\"S#4\"]\ntime_ms = 2500\n",
        )
        .replace("watchdog_floor_s = 30.0\n", ""),
    );
    drive_ok(&run);
    let moved = events(&run, "to_heavy_lane");
    assert_eq!(moved.len(), 1);
    assert!(moved[0]["reason"].as_str().unwrap().starts_with("watchdog"));
    let recs = records(&run);
    assert!(
        recs.iter()
            .any(|r| r.unit == "S#4" && r.lane == gammaloop_renorm::phase::Lane::Heavy)
    );
    let sums: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/sums.json")).unwrap();
    assert!(sums["classes"]["S"].is_object());
}

#[test]
fn a_unit_slow_in_the_heavy_lane_too_is_quarantined() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &one_phase(
            CLASSES,
            "watchdog_floor_s = 1.0\npilot_median_s = { s = 0.03 }\nheavy_time_limit_s = 1.5",
            "[[backend.rules]]\nunits = [\"S#4\"]\ntime_ms = 4000\n",
        )
        .replace("watchdog_floor_s = 30.0\n", ""),
    );
    // a unit without a good result: the drive ends unfinished, the unit and its observed cause named
    let units = drive_unfinished(&run);
    assert_eq!(units.len(), 1, "{units:?}");
    assert!(units[0]["unit"] == "S#4" && units[0]["reason"].as_str().unwrap().starts_with("watchdog"), "{units:?}");
    assert_eq!(events(&run, "quarantined").len(), 1);
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/barrier.json")).unwrap();
    assert!(
        b["incomplete"]["S"][0]
            .as_str()
            .unwrap()
            .contains("quarantined")
    );
}

/// A quarantined unit ends the drive UNFINISHED (exit 5) naming it, on the synthetic back-end as on the real routes
/// (no back-end check folds a missing delivery into its own verdict).
#[test]
fn a_quarantined_unit_ends_the_drive_unfinished_naming_it() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &one_phase(
            CLASSES,
            "watchdog_floor_s = 1.0\npilot_median_s = { s = 0.03 }\nheavy_time_limit_s = 1.5",
            "[[backend.rules]]\nunits = [\"S#4\"]\ntime_ms = 4000\n",
        )
        .replace("watchdog_floor_s = 30.0\n", ""),
    );
    let units = drive_unfinished(&run);
    assert!(units.len() == 1 && units[0]["unit"] == "S#4", "{units:?}");
}

/// The memory guard applies to a unit in flight only. Every worker opens for 1 s (no unit in flight) with its own
/// memory above the 1 MB guard of both lanes: it is NOT killed (before, five such kills failed the drive naming no
/// unit); the unit, once started, is killed by its own guard in both lanes: unfinished, attributed.
#[test]
fn the_memory_guard_bounds_a_unit_in_flight_only() {
    let d = tempfile::tempdir().unwrap();
    let env = format!("numa = \"off\"\nenv = {{ {} = \"1000\" }}", gammaloop_renorm::synthetic::OPEN_SLEEP_ENV);
    let classes = "[[backend.classes]]\nphase = \"o1.S\"\nname = \"S\"\nunits = 1\nstratum = \"s\"\ntime_ms = 600\n\
                   rss_mb = 50\npredicted_rss_mb = 0.5\n";
    let cfg = one_phase(classes, "rss_guard_mb = 1.0\nheavy_rss_guard_mb = 1.0", "").replace("numa = \"off\"", &env);
    let run = make_run(d.path(), &cfg);
    let units = drive_unfinished(&run);
    assert!(units.len() == 1 && units[0]["unit"] == "S#0", "{units:?}");
    assert!(units[0]["reason"].as_str().unwrap().starts_with("rss"), "{units:?}");
    assert!(events(&run, "worker_failure").is_empty(), "{:?}", events(&run, "worker_failure"));
    assert_eq!(events(&run, "to_heavy_lane").len(), 1);
}

#[test]
fn a_chunk_that_crashes_twice_on_different_units_is_bisected() {
    let d = tempfile::tempdir().unwrap();
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &one_phase(CLASSES, "", ""));
    drive_ok(&reference);
    // two units of the same chunk crash once each: the second crash has another unit
    let run = make_run(
        d.path(),
        &one_phase(
            CLASSES,
            "",
            "[[backend.rules]]\nunits = [\"S#1\", \"S#3\"]\ncrash = 1\n",
        ),
    );
    drive_ok(&run);
    assert_eq!(events(&run, "crash").len(), 2);
    assert_eq!(events(&run, "bisected").len(), 1);
    let cmp = compare(&reference, &run);
    assert_eq!(cmp.units_compared, 12);
    assert!(cmp.differences.is_empty());
}

#[test]
fn a_unit_that_crashes_twice_goes_to_the_heavy_lane_then_quarantine() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &one_phase(
            CLASSES,
            "",
            "[[backend.rules]]\nunits = [\"S#2\"]\ncrash = 9\n",
        ),
    );
    // unfinished, the quarantine's reason with the observed cause (the worker's own signal)
    let units = drive_unfinished(&run);
    let why = units[0]["reason"].as_str().unwrap();
    assert!(why.contains("crashed 2 times in the heavy lane; the last: the worker ended: signal: 6"), "{why}");
    // crash 1: re-queued; crash 2 (same unit): heavy lane; two crashes there: quarantine
    assert_eq!(events(&run, "crash").len(), 4);
    assert!(records(&run).iter().filter(|r| r.unit == "S#2").all(|r| r.kind == "killed"));
    assert_eq!(events(&run, "to_heavy_lane").len(), 1);
    assert_eq!(events(&run, "quarantined").len(), 1);
}

/// The units' results (unit lines) of a run's verified result files, and the unit lines of its spills.
fn delivered(run: &std::path::Path) -> (Vec<String>, Vec<String>) {
    let mut results = Vec::new();
    for path in result_files(run).into_keys() {
        if let Ok(r) = gammaloop_renorm::chunkfile::read_result(&run.join(&path), None) {
            results.extend(r.units.into_iter().map(|u| u.unit));
        }
    }
    let mut spilled = Vec::new();
    let mut dirs = vec![run.join("spill")];
    while let Some(d) = dirs.pop() {
        for e in std::fs::read_dir(&d).into_iter().flatten().flatten() {
            let p = e.path();
            if p.is_dir() {
                dirs.push(p);
            } else {
                spilled.push(std::fs::read_to_string(&p).unwrap_or_default());
            }
        }
    }
    (results, spilled)
}

/// A RETURNED failure (a programmed refusal, a named error) is no result. It takes the item-failed route and the
/// crash rules bound it within the attempt (twice in the normal lane, twice in the heavy lane, then quarantine);
/// the drive ends UNFINISHED (exit 5) naming the units with their observed causes; the ledger records every
/// evaluation `failed` (never `killed`) with the cause; no result file and no spill holds them; a second drive of
/// the same attempt evaluates nothing again; a FRESH attempt evaluates them.
#[test]
fn a_failure_is_no_result_bounded_with_its_cause_and_a_fresh_attempt_evaluates_it() {
    let rules = "[[backend.rules]]\nunits = [\"S#5\"]\nrefuse = \"no diagram generated\"\n[[backend.rules]]\nunits = [\"S#6\"]\nerror = \"VakintUnsupported\"\n";
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &one_phase(CLASSES, "", rules));
    let units = drive_unfinished(&run);
    let why = |u: &str| -> String {
        units.iter().find(|x| x["unit"] == u).and_then(|x| x["reason"].as_str()).unwrap_or("").to_owned()
    };
    assert_eq!(units.len(), 2, "{units:?}");
    assert!(why("S#5").contains("unit S#5 failed at evaluate: refused: no diagram generated"), "{}", why("S#5"));
    assert!(why("S#6").contains("unit S#6 failed at evaluate: error VakintUnsupported"), "{}", why("S#6"));
    // bounded: two evaluations in the normal lane, two in the heavy lane
    let ev = evaluations(&run);
    for u in ["S#5", "S#6"] {
        assert_eq!(ev.iter().filter(|x| *x == u).count(), 4, "{u}: {ev:?}");
    }
    // the diagnosis kept: each evaluation in the ledger, `failed`, with the cause it returned
    for r in records(&run).iter().filter(|r| r.unit == "S#5" || r.unit == "S#6") {
        assert_eq!(r.kind, "failed", "{r:?}");
        let cause = r.cause.as_deref().unwrap_or("");
        assert!(cause.starts_with("item failed: unit ") && cause.contains("failed at evaluate"), "{cause}");
    }
    assert_eq!(events(&run, "item_failed").len(), 8);
    // no result and no spill holds them; their class has no sum
    let (results, spilled) = delivered(&run);
    assert_eq!(results.len(), 10, "{results:?}");
    assert!(!results.iter().any(|u| u == "S#5" || u == "S#6"), "{results:?}");
    assert!(!spilled.iter().any(|t| t.contains("\"S#5\"") || t.contains("\"S#6\"")), "{spilled:?}");
    let sums: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/sums.json")).unwrap();
    assert!(sums["classes"]["S"].is_null(), "a class with a failed unit has no sum");
    // the same attempt again: bounded (the marks hold), nothing evaluated, unfinished again
    let n = evaluations(&run).len();
    assert_eq!(drive_unfinished(&run).len(), 2);
    assert_eq!(evaluations(&run).len(), n);
    // a fresh attempt (a new run directory) evaluates them from their beginning
    let d2 = tempfile::tempdir().unwrap();
    let fresh = make_run(d2.path(), &one_phase(CLASSES, "", rules));
    assert_eq!(drive_unfinished(&fresh).len(), 2);
    assert_eq!(evaluations(&fresh).iter().filter(|x| *x == "S#5").count(), 4);
}

/// An OLD negative result and an OLD negative spill (written by an earlier format, which stored refusals) are no
/// deliveries for the normal readers. The scan takes the result file as corrupted (its unit line is not values) and
/// the unit is evaluated again; the worker skips the spill line and evaluates the unit.
#[test]
fn an_old_negative_result_or_spill_is_no_delivery() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &one_phase(CLASSES, "", ""));
    drive_ok(&run);
    let count = |u: &str| evaluations(&run).iter().filter(|x| *x == u).count();
    // the chunk result holding S#3, its header and lines
    let (path, text) = result_files(&run)
        .into_iter()
        .map(|(p, b)| (run.join(p), String::from_utf8(b).unwrap()))
        .find(|(p, t)| p.to_string_lossy().contains("results/") && t.contains("{\"unit\":\"S#3\""))
        .unwrap();
    let header: serde_json::Value = serde_json::from_str(text.lines().next().unwrap()).unwrap();
    let negative = serde_json::json!({"unit": "S#3", "stratum": "s", "loops": 1,
        "outcome": {"outcome": "refused", "reason": "an old stored refusal"}});
    // (1) the result file with the unit's line replaced by a negative one, its trailer made valid again
    let mut body = String::new();
    let lines: Vec<&str> = text.lines().collect();
    for l in &lines[..lines.len() - 1] {
        let line = if l.contains("{\"unit\":\"S#3\"") { negative.to_string() } else { (*l).to_owned() };
        body.push_str(&line);
        body.push('\n');
    }
    let trailer = serde_json::json!({"sha256": gammaloop_renorm::fsutil::sha256_hex(body.as_bytes()), "lines": lines.len() - 1});
    std::fs::write(&path, format!("{body}{trailer}\n")).unwrap();
    std::fs::remove_dir_all(run.join("merged/o1.S")).unwrap();
    let before = count("S#3");
    drive_ok(&run);
    assert_eq!(count("S#3"), before + 1, "the old negative result was taken as a delivery");
    assert!(!events(&run, "corrupt_result").is_empty());
    let again = gammaloop_renorm::chunkfile::read_result(&path, None).unwrap();
    assert!(again.units.iter().any(|u| u.unit == "S#3"));
    // (2) no result for the chunk, and a spill of it whose line for the unit is negative (under the item's hash)
    std::fs::remove_file(&path).unwrap();
    std::fs::remove_dir_all(run.join("merged/o1.S")).unwrap();
    let spill = gammaloop_renorm::config::Layout::new(&run).spill("o1.S", header["item"].as_str().unwrap());
    let line = serde_json::json!({"input_hash": header["input_hash"], "result": negative});
    gammaloop_renorm::fsutil::append_line(&spill, &line.to_string()).unwrap();
    let before = count("S#3");
    drive_ok(&run);
    assert_eq!(count("S#3"), before + 1, "the old negative spill line was taken as a delivery");
    let again = gammaloop_renorm::chunkfile::read_result(&path, None).unwrap();
    assert!(again.units.iter().any(|u| u.unit == "S#3"));
}

#[test]
fn a_failing_check_is_diagnosed_and_blocks_the_class() {
    let d = tempfile::tempdir().unwrap();
    let rules = "[[backend.rules]]\nunits = [\"S#7\"]\nwrong = \"C1\"\n";
    let run = make_run(d.path(), &one_phase(CLASSES, "", rules));
    drive_ok(&run);
    assert_eq!(events(&run, "diagnosed").len(), 1);
    let layout = gammaloop_renorm::config::Layout::new(&run);
    let diag: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&layout.mark("o1.S", "diagnosis", "S#7")).unwrap();
    assert_eq!(diag["agree"], true);
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/barrier.json")).unwrap();
    assert!(
        b["incomplete"]["S"][0]
            .as_str()
            .unwrap()
            .contains("failed check(s) C1")
    );
}

/// A segment line of a current item that its result does not declare (another value for one of its keys: what a
/// failed or dead evaluation of the item under the same inputs can leave) is no delivery: the merge drops it,
/// counted, and the merged store holds the declared value. (Two DECLARED values of one key stop the merge:
/// `store::tests::two_declared_values_of_one_key_stop_the_merge`.)
#[test]
fn a_store_line_no_result_declares_is_dropped() {
    let d = tempfile::tempdir().unwrap();
    let classes = r#"
[[backend.classes]]
phase = "o1.S"
name = "S"
units = 12
stratum = "s"
time_ms = 30
store_put = true
"#;
    let run = make_run(d.path(), &one_phase(classes, "", ""));
    drive_ok(&run);
    // a current line (the item and input hash of the chunk holding S#0) of
    // another node's segment with another value for one of its keys
    let (item, hash) = result_files(&run)
        .iter()
        .filter(|(k, _)| k.starts_with("results/o1.S/"))
        .find_map(|(_, b)| {
            let t = String::from_utf8(b.clone()).unwrap();
            let h: serde_json::Value = serde_json::from_str(t.lines().next().unwrap()).unwrap();
            h["units"]
                .as_array()
                .unwrap()
                .iter()
                .any(|u| u == "S#0")
                .then(|| {
                    (
                        h["item"].as_str().unwrap().to_owned(),
                        h["input_hash"].as_str().unwrap().to_owned(),
                    )
                })
        })
        .unwrap();
    let seg = run.join("stores/o1.S/node9.w0.jsonl");
    let line = serde_json::json!({"item": item, "input_hash": hash, "key": "child:S#0", "value": "12345/7"});
    gammaloop_renorm::fsutil::append_line(&seg, &line.to_string()).unwrap();
    std::fs::remove_dir_all(run.join("merged/o1.S")).unwrap();
    drive_ok(&run);
    assert!(events(&run, "store_merge_stopped").is_empty());
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/barrier.json")).unwrap();
    assert_eq!(b["store"]["dropped_undeclared"], 1, "{b}");
    let merged = gammaloop_renorm::store::read_merged_store(&run.join("merged/o1.S/store.jsonl")).unwrap();
    let v = merged.iter().find(|(k, _)| k == "child:S#0").map(|(_, v)| v.as_str());
    assert!(v.is_some() && v != Some("12345/7"), "{v:?}");
}
