//! The status file of a node, rewritten every `status_interval_s`.

mod common;
use common::*;

#[test]
fn the_status_file_is_rewritten_every_interval() {
    let d = tempfile::tempdir().unwrap();
    let cfg = config("", "", "").replace("status_interval_s = 1.0", "status_interval_s = 0.25");
    let run = make_run(d.path(), &cfg);
    let mut c = spawn_drive(&run, 0);
    let path = run.join("status/node0.json");
    let mut seen = std::collections::BTreeSet::new();
    let t0 = std::time::Instant::now();
    while c.try_wait().unwrap().is_none() && t0.elapsed().as_secs() < 120 {
        if let Ok(v) = gammaloop_renorm::fsutil::read_json::<serde_json::Value>(&path) {
            seen.insert(v["seq"].as_u64().unwrap());
        }
        std::thread::sleep(std::time::Duration::from_millis(50));
    }
    assert!(c.wait().unwrap().success());
    assert!(
        seen.len() >= 4,
        "status rewritten only {} times: {seen:?}",
        seen.len()
    );
    let v: serde_json::Value = gammaloop_renorm::fsutil::read_json(&path).unwrap();
    for f in [
        "utc",
        "phase",
        "allocated_core_h",
        "busy_core_h",
        "budget_core_h",
        "strata",
        "heavy_lane",
        "quarantined",
        "failures_by_kind",
        "stopped_strata",
        "projected_finish_utc",
    ] {
        assert!(!v[f].is_null(), "status lacks {f}: {v}");
    }
    assert_eq!(v["strata"]["L2.a"]["done"], 10);
    assert_eq!(v["strata"]["L2.a"]["planned"], 10);
    assert!(v["strata"]["L2.a"]["p99_s"].as_f64().unwrap() > 0.0);
}

#[test]
fn the_report_is_written() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let o = std::process::Command::new(bin())
        .args(["report", "--run"])
        .arg(&run)
        .output()
        .unwrap();
    assert!(o.status.success());
    let r: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("report.json")).unwrap();
    assert_eq!(r["phases"][1]["strata"]["L2.a"]["done"], 10);
    let md = std::fs::read_to_string(run.join("report.md")).unwrap();
    assert!(md.contains("## Phase o2.B"));
}

/// The records directory of a phase that exists and cannot be read is an error naming it, never "no record" (the
/// admission's measured peaks and the stop rule read the records); one that does not exist is none. `reader` reads
/// them (a test per site). Run as root, nothing is unreadable.
fn unreadable_records_are_an_error(reader: fn(&gammaloop_renorm::config::Layout) -> eyre::Result<()>) {
    use std::os::unix::fs::PermissionsExt;
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let layout = gammaloop_renorm::config::Layout::new(&run);
    let dir = layout.records_dir("o1.A");
    reader(&layout).unwrap();
    std::fs::set_permissions(&dir, std::fs::Permissions::from_mode(0o000)).unwrap();
    let root = std::fs::read_dir(&dir).is_ok();
    let r = reader(&layout);
    std::fs::set_permissions(&dir, std::fs::Permissions::from_mode(0o755)).unwrap();
    if root {
        return;
    }
    let e = format!("{:#}", r.unwrap_err());
    assert!(e.contains(&dir.display().to_string()) && e.contains("ermission denied"), "{e}");
    std::fs::rename(&dir, dir.with_extension("moved")).unwrap();
    reader(&layout).unwrap();
}

#[test]
fn unreadable_records_are_an_error_for_read_records() {
    unreadable_records_are_an_error(|l| gammaloop_renorm::status::read_records(l, "o1.A").map(|_| ()));
}

#[test]
fn unreadable_records_are_an_error_for_the_tracker() {
    unreadable_records_are_an_error(|l| {
        let m = gammaloop_renorm::manifest::Manifest::read(&l.manifest("o1.A"))?;
        gammaloop_renorm::status::Tracker::new(l, "o1.A", &m).refresh()
    });
}
