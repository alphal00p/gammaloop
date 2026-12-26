//! The stop rule: a stratum whose projection exceeds its
//! budget share by more than 20 % after 10 % of its units starts no more
//! units, and the driver reports it.

mod common;
use common::*;

fn stop_config(budget_slow: f64) -> String {
    let backend = r#"
[[backend.phases]]
id = "o1.S"
order = 1
[[backend.classes]]
phase = "o1.S"
name = "S"
units = 40
stratum = "slow"
time_ms = 100
predicted_s = 0.01
[[backend.classes]]
phase = "o1.S"
name = "F"
units = 12
stratum = "fast"
time_ms = 20
"#;
    let mut c = config(
        "",
        &format!("budget_s = {{ slow = {budget_slow}, fast = 100.0 }}"),
        "",
    );
    // keep only the stop-rule phase: drop the base phases and classes
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str(backend);
    c
}

#[test]
fn the_stop_rule_stops_an_over_budget_stratum() {
    let d = tempfile::tempdir().unwrap();
    // 40 units of 0.1 s project 4 s; the share is 1 s
    let run = make_run(d.path(), &stop_config(1.0));
    let o = drive(&run, 0);
    assert_eq!(
        o.status.code(),
        Some(3),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    let stops = events(&run, "stop_rule");
    assert_eq!(stops.len(), 1);
    assert_eq!(stops[0]["stratum"], "slow");
    assert!(
        stops[0]["done"].as_u64().unwrap() >= 4,
        "judged after 10 % of the units"
    );
    let ev = evaluations(&run);
    let slow = ev.iter().filter(|u| u.starts_with("S#")).count();
    assert!((4..40).contains(&slow), "{slow} slow units ran");
    assert_eq!(
        ev.iter().filter(|u| u.starts_with("F#")).count(),
        12,
        "the other stratum completes"
    );
    let status: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("status/node0.json")).unwrap();
    assert_eq!(status["stopped_strata"][0], "slow");
}

#[test]
fn a_stratum_within_its_share_is_not_stopped() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &stop_config(10.0));
    drive_ok(&run);
    assert!(events(&run, "stop_rule").is_empty());
}
