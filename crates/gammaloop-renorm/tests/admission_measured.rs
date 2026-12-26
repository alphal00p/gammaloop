//! Memory admission from the run's OWN measurements. A unit without any measurement is admitted at the unknown
//! reservation (`[predictions] unknown_rss_mb`) only until a unit of its stratum has been measured in this run;
//! then at that stratum's largest measured peak with the margin, so that the configured worker count is reached
//! when the units are small. The guards are unchanged. Before the fix every unmeasured unit kept the unknown
//! reservation for the whole run: here 700 MB admitted / 400 MB = one at a time.

mod common;
use common::*;

/// Twelve units of one stratum that use ~20 MB each, whose back-end claims 20 MB (assumed: never used for memory);
/// four workers; a node of 1,000 MB (admission 700 MB); an unknown reservation of 400 MB.
fn measured_config() -> String {
    let mut c = config("rss_guard_mb = 500.0\nheavy_rss_guard_mb = 2000.0", "", "")
        .replace("node_mem_mb = 100000.0", "node_mem_mb = 1000.0")
        .replace("per_node = 3", "per_node = 4");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str(
        r#"
[[backend.phases]]
id = "o1.S"
order = 1
[[backend.classes]]
phase = "o1.S"
name = "U"
units = 12
stratum = "u"
time_ms = 600
predicted_s = 0.01
rss_mb = 20
predicted_rss_mb = 20
assumed = true
"#,
    );
    let b = c.find("[backend]").unwrap();
    // the plan's estimate and the admission's, equal
    c.insert_str(b, "[predictions]\nunknown_rss_mb = 400.0\n\n[admission]\nunknown_rss_mb = 400.0\n\n");
    c
}

/// The largest number of items running at once, from the run's item_start and item_done events.
fn max_concurrent(run: &std::path::Path) -> usize {
    let dones = events(run, "item_done");
    let mut edges: Vec<(f64, i32)> = Vec::new();
    for s in events(run, "item_start") {
        let d = dones
            .iter()
            .find(|d| d["item"] == s["item"])
            .expect("every started item is done");
        edges.push((s["t"].as_f64().unwrap(), 1));
        edges.push((d["t"].as_f64().unwrap(), -1));
    }
    // an end before a start at the same time
    edges.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let (mut n, mut max) = (0i32, 0i32);
    for (_, e) in edges {
        n += e;
        max = max.max(n);
    }
    max as usize
}

#[test]
fn a_measured_stratum_replaces_the_unknown_reservation() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &measured_config());
    assert_eq!(planned_units(&run), 12);
    assert_eq!(
        max_chunk_units(&run),
        1,
        "unmeasured units run in chunks of their own"
    );
    drive_ok(&run);
    let starts = events(&run, "item_start");
    assert_eq!(starts.len(), 12);
    // the pilot: admitted at the unknown reservation, alone (the stratum is not measured yet)
    let first = starts
        .iter()
        .min_by(|a, b| {
            a["t"]
                .as_f64()
                .unwrap()
                .total_cmp(&b["t"].as_f64().unwrap())
        })
        .unwrap();
    assert_eq!(first["effective_rss_mb"].as_f64(), Some(400.0), "{first}");
    // the later units: at the stratum's measured peak with the margin (1.25), far below the unknown reservation
    let peak = records(&run)
        .iter()
        .filter(|r| r.kind == "values")
        .filter_map(|r| r.peak_rss_mb)
        .fold(0.0, f64::max);
    assert!(peak > 0.0 && peak * 1.25 < 400.0, "measured peak {peak}");
    let measured: Vec<f64> = starts
        .iter()
        .filter_map(|s| s["effective_rss_mb"].as_f64())
        .filter(|e| *e < 400.0)
        .collect();
    assert!(measured.len() >= 10, "{starts:?}");
    for e in &measured {
        assert!(
            *e <= peak * 1.25 + 1e-6,
            "admitted at {e} MB, above the measured peak {peak} x 1.25"
        );
    }
    // the configured worker count is reached (was: one at a time)
    assert!(
        max_concurrent(&run) >= 3,
        "at most {} at once",
        max_concurrent(&run)
    );
    // no unit was killed: the guards are the lane's, unchanged
    assert_eq!(
        records(&run).iter().filter(|r| r.kind == "values").count(),
        12
    );
}

/// A later unit LARGER than the pilot: admitted at the small measured peak, it grows past the normal lane's guard,
/// is killed by it and goes to the heavy lane, where it finishes; the drive is not ended. The guard's kill is
/// recorded WITH the memory sample that tripped it (taken before the slot was cleared), and a killed record never
/// gives the stratum its peak: the units started after the kill and before the unit's own heavy-lane values are
/// not reserved at the killed attempt's peak.
#[test]
fn a_unit_larger_than_the_pilot_is_caught_by_the_guard_and_keeps_its_sample() {
    let d = tempfile::tempdir().unwrap();
    // U#7 touches 800 MB for 1.5 s: above the normal lane's guard (500 MB); a node of 2,000 MB (admission 1,400 MB)
    let rule = "\n[[backend.rules]]\nunits = [\"U#7\"]\nrss_mb = 800.0\ntime_ms = 1500\n";
    let run = make_run(
        d.path(),
        &(measured_config().replace("node_mem_mb = 1000.0", "node_mem_mb = 2000.0") + rule),
    );
    drive_ok(&run);
    let moved = events(&run, "to_heavy_lane");
    assert_eq!(moved.len(), 1, "{moved:?}");
    assert_eq!(moved[0]["unit"], "U#7");
    assert!(moved[0]["reason"].as_str().unwrap().starts_with("rss"), "{moved:?}");
    let recs = records(&run);
    let killed = recs.iter().find(|r| r.unit == "U#7" && r.kind == "killed").expect("the guard's kill is recorded");
    let sample = killed.peak_rss_mb.expect("the sample that tripped the guard, never unmeasured");
    assert!(sample > 500.0, "{killed:?}");
    let done = recs
        .iter()
        .find(|r| r.unit == "U#7" && r.kind == "values" && r.lane == gammaloop_renorm::phase::Lane::Heavy)
        .expect("U#7 finished in the heavy lane");
    assert_eq!(recs.iter().filter(|r| r.kind == "values").count(), 12);
    let t_kill = moved[0]["t"].as_f64().unwrap();
    let window: Vec<f64> = events(&run, "item_start")
        .iter()
        .filter(|s| s["t"].as_f64().unwrap() > t_kill && s["t"].as_f64().unwrap() < done.t_end && s["item"] != "unit:U#7")
        .map(|s| s["effective_rss_mb"].as_f64().unwrap())
        .collect();
    assert!(!window.is_empty(), "units started between the kill and the heavy lane's values");
    assert!(window.iter().all(|e| *e < sample), "raised by the kill: {window:?}");
}

/// `admission` (the driver's own rules on a planned run, nothing run): before the pilots one unit of the
/// unmeasured stratum at the unknown reservation; after them, the stratum at a measured 60 MB (x 1.25) fills the
/// four workers; a stratum's peak above what fits keeps fewer at once.
#[test]
fn the_admission_report_applies_the_drivers_rule_to_a_planned_run() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &measured_config());
    let report = |peak: f64| {
        let peaks = std::collections::BTreeMap::from([("u".to_owned(), peak)]);
        gammaloop_renorm::driver::admission_report(&run, &[4, 2], &peaks, None).unwrap()
    };
    let r = report(60.0);
    let w = &r["phases"]["o1.S"]["workers"];
    assert_eq!(r["admit_mb"], 700.0);
    assert_eq!(w["4"]["before_pilots"]["admitted_at_once"], 1, "{r}");
    assert_eq!(
        w["4"]["before_pilots"]["by_stratum"]["u"]["reservation_mb"],
        400.0
    );
    assert_eq!(w["4"]["after_pilots"]["admitted_at_once"], 4, "{r}");
    assert_eq!(
        w["4"]["after_pilots"]["by_stratum"]["u"]["reservation_mb"],
        75.0
    );
    assert_eq!(
        w["2"]["after_pilots"]["admitted_at_once"], 2,
        "the worker count bounds it"
    );
    // a measured peak of 300 MB (375 with the margin): one at a time in 700 MB
    let r = report(300.0);
    assert_eq!(
        r["phases"]["o1.S"]["workers"]["4"]["after_pilots"]["admitted_at_once"], 1,
        "{r}"
    );
}
