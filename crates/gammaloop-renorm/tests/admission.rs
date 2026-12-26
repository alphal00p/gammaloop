//! Memory admission (a chunk starts only while the predicted RSS of the node
//! stays below 70 % of its memory), the RSS guard of the normal lane and the
//! heavy lane sized by memory.

mod common;
use common::*;

fn mem_config(rules: &str) -> String {
    let classes = r#"
[[backend.phases]]
id = "o1.S"
order = 1
[[backend.classes]]
phase = "o1.S"
name = "H"
units = 3
stratum = "heavy"
time_ms = 400
predicted_s = 1.0
rss_mb = 20
predicted_rss_mb = 400
[[backend.classes]]
phase = "o1.S"
name = "S"
units = 12
stratum = "small"
time_ms = 50
predicted_rss_mb = 20
"#;
    let mut c = config(
        "rss_guard_mb = 500.0\nheavy_rss_guard_mb = 2000.0\nheavy_time_limit_s = 60.0",
        "",
        rules,
    )
    .replace("node_mem_mb = 100000.0", "node_mem_mb = 1000.0")
    .replace("per_node = 3", "per_node = 4");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str(classes);
    c
}

/// (start, end) of the items with this predicted memory, from the events of the run.
fn intervals(run: &std::path::Path, predicted: impl Fn(f64) -> bool) -> Vec<(f64, f64)> {
    let starts = events(run, "item_start");
    let dones = events(run, "item_done");
    let mut v = Vec::new();
    for s in starts {
        let item = s["item"].as_str().unwrap().to_owned();
        if !predicted(s["predicted_rss_mb"].as_f64().unwrap()) {
            continue;
        }
        let d = dones
            .iter()
            .find(|d| d["item"] == item.as_str())
            .expect("done");
        v.push((s["t"].as_f64().unwrap(), d["t"].as_f64().unwrap()));
    }
    v
}

#[test]
fn memory_admission_keeps_heavy_units_apart() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &mem_config(""));
    drive_ok(&run);
    // 3 units predicted at 400 MB on a node of 1000 MB (admission 700 MB): never two at once
    let iv = intervals(&run, |mb| mb >= 100.0);
    assert_eq!(iv.len(), 3);
    for (i, a) in iv.iter().enumerate() {
        for b in &iv[i + 1..] {
            assert!(a.1 <= b.0 || b.1 <= a.0, "heavy units overlap: {a:?} {b:?}");
        }
    }
    for s in events(&run, "item_start") {
        let used = s["used_mb_before"].as_f64().unwrap();
        let eff = s["effective_rss_mb"].as_f64().unwrap();
        assert!(used + eff <= 700.0 + 1e-9 || used == 0.0, "{s}");
    }
    // the small units ran beside them or beside each other
    let small = intervals(&run, |mb| mb < 100.0);
    let together = |a: &(f64, f64), b: &(f64, f64)| a.0 < b.1 && b.0 < a.1;
    assert!(
        small.iter().enumerate().any(|(i, a)| iv.iter().chain(&small[i + 1..]).any(|b| together(a, b))),
        "one after the other: {small:?} {iv:?}"
    );
    assert_eq!(evaluations(&run).len(), 15);
}

/// A unit that fits the empty node and does not fit beside the memory of the workers that are idle: they end for it.
#[test]
fn idle_workers_make_room_for_a_large_unit() {
    let d = tempfile::tempdir().unwrap();
    let phases = mem_config("")
        .replace("[[backend.classes]]\nphase = \"o1.S\"\nname = \"H\"\nunits = 3", "[[backend.phases]]\nid = \"o1.D\"\norder = 1\ndeps = [\"o1.S\"]\n[[backend.classes]]\nphase = \"o1.D\"\nname = \"H\"\nunits = 1")
        .replace("predicted_rss_mb = 400", "predicted_rss_mb = 699");
    assert!(phases.contains("o1.D") && phases.contains("= 699"), "{phases}");
    let run = make_run(d.path(), &phases);
    drive_ok(&run);
    let ended = events(&run, "worker_exit").iter().filter(|e| e["killed_for"].as_str().is_some_and(|k| k.contains("its memory is needed"))).count();
    assert!(ended >= 1, "{:?}", events(&run, "worker_exit"));
    assert_eq!((evaluations(&run).len(), events(&run, "worker_failure").len()), (13, 0));
}

#[test]
fn the_rss_guard_sends_a_unit_to_the_heavy_lane() {
    let d = tempfile::tempdir().unwrap();
    // S#3 touches 800 MB for 1.5 s: above the normal lane's guard (500 MB)
    let rule = "[[backend.rules]]\nunits = [\"S#3\"]\nrss_mb = 800.0\ntime_ms = 1500\n";
    // a node of 2,000 MB (admission 1,400 MB): the 800 MB unit fits the heavy lane
    let run = make_run(
        d.path(),
        &mem_config(rule).replace("node_mem_mb = 1000.0", "node_mem_mb = 2000.0"),
    );
    drive_ok(&run);
    let moved = events(&run, "to_heavy_lane");
    assert_eq!(moved.len(), 1, "{moved:?}");
    assert_eq!(moved[0]["unit"], "S#3");
    assert!(moved[0]["reason"].as_str().unwrap().starts_with("rss"));
    // it finished in the heavy lane, and its class has a sum
    let recs = records(&run);
    assert!(
        recs.iter()
            .any(|r| r.unit == "S#3" && r.lane == gammaloop_renorm::phase::Lane::Heavy)
    );
    let sums: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/sums.json")).unwrap();
    assert!(sums["classes"]["S"].is_object(), "{sums}");
}

#[test]
fn a_unit_predicted_above_the_admission_limit_is_quarantined_by_name() {
    let d = tempfile::tempdir().unwrap();
    let rule =
        "[[backend.rules]]\nunits = [\"H#1\"]\npredicted_rss_mb = 900.0\n";
    let run = make_run(d.path(), &mem_config(rule));
    // a unit without a result: the drive ends unfinished, naming it and the admission's refusal
    let units = drive_unfinished(&run);
    assert!(units.len() == 1 && units[0]["reason"].as_str().unwrap().contains("admission refusal"), "{units:?}");
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/barrier.json")).unwrap();
    let why = b["incomplete"]["H"][0].as_str().unwrap();
    assert!(why.contains("admission refusal"), "{why}");
    assert!(!evaluations(&run).contains(&"H#1".to_owned()));
}
