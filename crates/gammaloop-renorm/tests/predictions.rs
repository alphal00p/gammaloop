//! Predictions from measurements (`[predictions]`): a unit whose back-end
//! prediction is only assumed is never admitted on it. Without a measurement it
//! runs alone under the ceiling (which is also its guard) and its peak is
//! recorded. No run reads another run's records (a non-empty `records` is
//! refused by name; the import belongs to `run create`).

mod common;
use common::*;

/// One class of six units that use ~300 MB each and whose back-end claims
/// 20 MB (assumed); a node of 1,000 MB (admission 700 MB); a lane guard of
/// 100 MB, below what the units use.
fn pred_config(predictions: &str) -> String {
    let mut c = config("rss_guard_mb = 100.0\nheavy_rss_guard_mb = 150.0", "", "")
        .replace("node_mem_mb = 100000.0", "node_mem_mb = 1000.0");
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
units = 6
stratum = "u"
time_ms = 300
predicted_s = 0.01
rss_mb = 300
predicted_rss_mb = 20
assumed = true
"#,
    );
    // the [predictions] section goes before [backend]
    let b = c.find("[backend]").unwrap();
    c.insert_str(b, &format!("{predictions}\n"));
    c
}

/// `plan` of the run directory `run` with the configuration `text`.
fn plan(run: &std::path::Path, text: &str) -> std::process::Output {
    let cfg_dir = tempfile::tempdir().unwrap();
    let cfg = cfg_dir.path().join("c.toml");
    std::fs::write(&cfg, text).unwrap();
    std::process::Command::new(bin())
        .args(["plan", "--config"])
        .arg(&cfg)
        .arg("--run")
        .arg(run)
        .output()
        .unwrap()
}

#[test]
fn an_assumed_prediction_is_never_used_for_memory() {
    // no measurement and no ceiling: the phase is refused when planned, by name
    let d = tempfile::tempdir().unwrap();
    let o = plan(&d.path().join("run"), &pred_config(""));
    assert!(!o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("assumed") && err.contains("U#"), "{err}");

    // with a ceiling: every unit alone, admitted and guarded at the ceiling
    let d1 = tempfile::tempdir().unwrap();
    let run1 = make_run(
        d1.path(),
        &pred_config("[admission]\nunknown_rss_mb = 600.0\n[predictions]\nunknown_rss_mb = 600.0"),
    );
    assert_eq!(planned_units(&run1), 6);
    assert_eq!(max_chunk_units(&run1), 1, "unmeasured units run alone");
    drive_ok(&run1);
    let starts = events(&run1, "item_start");
    assert_eq!(starts.len(), 6);
    for s in &starts {
        assert_eq!(s["predicted_rss_mb"].as_f64(), Some(600.0), "{s}");
    }
    // 600 MB each against 700 MB admitted: never two at once
    let dones = events(&run1, "item_done");
    let mut iv: Vec<(f64, f64)> = starts
        .iter()
        .map(|s| {
            let d = dones.iter().find(|d| d["item"] == s["item"]).unwrap();
            (s["t"].as_f64().unwrap(), d["t"].as_f64().unwrap())
        })
        .collect();
    iv.sort_by(|a, b| a.0.total_cmp(&b.0));
    for w in iv.windows(2) {
        assert!(
            w[1].0 >= w[0].1 - 0.05,
            "two unmeasured units at once: {iv:?}"
        );
    }
    // the guard was the ceiling, not the lane's 100 MB: no unit killed
    let recs = records(&run1);
    assert_eq!(recs.iter().filter(|r| r.kind == "values").count(), 6);
    let peak = recs.iter().filter_map(|r| r.peak_rss_mb).fold(0.0, f64::max);
    assert!(peak > 250.0, "the units' memory was measured: {peak}");

    // a later run does not read those records (the import belongs to `run create`): refused by name
    let d2 = tempfile::tempdir().unwrap();
    let o = plan(
        &d2.path().join("run"),
        &pred_config(&format!(
            "[admission]\nunknown_rss_mb = 600.0\n[predictions]\nunknown_rss_mb = 600.0\nrecords = [\"{}\"]",
            run1.join("records/o1.S").display()
        )),
    );
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("`run create`"));
}

/// A floating command-line option is a finite number: `admission --peak` and `--node-mem-mb` refuse a non-finite
/// value by name.
#[test]
fn the_command_line_refuses_a_non_finite_number() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &pred_config("[admission]\nunknown_rss_mb = 600.0\n[predictions]\nunknown_rss_mb = 600.0"));
    for args in [["--peak", "u=inf"], ["--node-mem-mb", "nan"]] {
        let o = std::process::Command::new(bin())
            .args(["admission", "--run", run.to_str().unwrap()])
            .args(args)
            .output()
            .unwrap();
        assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains(args[0]), "{o:?}");
    }
}

/// `plan` writes the configuration LAST: a configuration it refuses (here while planning: an assumed memory
/// without a ceiling) is never written, and the run's prior configuration survives byte for byte.
#[test]
fn a_refused_configuration_is_never_written() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &pred_config("[admission]\nunknown_rss_mb = 600.0\n[predictions]\nunknown_rss_mb = 600.0"));
    let before = std::fs::read(run.join("config.toml")).unwrap();
    let o = plan(&run, &pred_config(""));
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("assumed"));
    assert_eq!(std::fs::read(run.join("config.toml")).unwrap(), before);
}

/// The plan's estimates and the admission's are two keys of the same names: the plan reads `[predictions]` (here
/// 250 MB: every unit planned alone, its manifest ceiling 250 MB, below the 300 MB it uses), the driver's
/// admission and guards read `[admission]` (600 MB). The first unit is admitted at 600 MB, and no unit is killed:
/// a guard at the plan's 250 MB would kill every one.
#[test]
fn the_admission_and_the_guards_read_the_admissions_estimates() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &pred_config("[admission]\nunknown_rss_mb = 600.0\n[predictions]\nunknown_rss_mb = 250.0"),
    );
    let manifest = std::fs::read_to_string(run.join("phases/o1.S/manifest.jsonl")).unwrap();
    assert!(manifest.contains("\"rss_ceiling_mb\":250.0") && !manifest.contains("600.0"), "{manifest}");
    drive_ok(&run);
    let mut starts = events(&run, "item_start");
    starts.sort_by(|a, b| a["t"].as_f64().unwrap().total_cmp(&b["t"].as_f64().unwrap()));
    assert_eq!(starts.len(), 6);
    assert_eq!(starts[0]["predicted_rss_mb"].as_f64(), Some(250.0), "{}", starts[0]);
    assert_eq!(starts[0]["effective_rss_mb"].as_f64(), Some(600.0), "{}", starts[0]);
    let recs = records(&run);
    assert_eq!(recs.iter().filter(|r| r.kind == "values").count(), 6, "a unit killed by the plan's ceiling");
    assert!(recs.iter().filter_map(|r| r.peak_rss_mb).fold(0.0, f64::max) > 250.0);
}
