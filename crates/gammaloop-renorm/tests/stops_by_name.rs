//! Defects of the machinery and their repair: every way a run could end "complete" on wrong or
//! incomplete results is a re-run or a stop by name.

mod common;
use common::*;
use std::collections::BTreeSet;
use std::time::Duration;

fn plan_config(extra_class: &str) -> String {
    config("", "", "").replace(
        "[[backend.classes]]\nphase = \"o1.A\"\nname = \"A1\"",
        &format!("{extra_class}\n[[backend.classes]]\nphase = \"o1.A\"\nname = \"A1\""),
    )
}

const CLASS_FROM_LIST: &str = r#"[[backend.classes]]
phase = "o1.A"
name = "C"
units = 0
units_from = "classlist"
stratum = "L1.d"
time_ms = 20
"#;

// An input read while planning is in the plan hash; a changed variant changes the units' payloads,
// and the input hash of a chunk covers them.
#[test]
fn a_changed_plan_input_replans_and_reruns_what_changed() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &plan_config(CLASS_FROM_LIST));
    drive_ok(&run);
    let ev0 = evaluations(&run);
    assert_eq!(ev0.iter().filter(|u| u.starts_with("C#")).count(), 3);
    // more units: re-planned, the new units computed (their chunk with them)
    std::fs::write(run.join("inputs/classlist.txt"), "5 v1\n").unwrap();
    drive_ok(&run);
    let ev1 = evaluations(&run);
    for u in ["C#3", "C#4"] {
        assert!(ev1.iter().any(|x| x == u), "{u} not computed");
    }
    let a_before = ev0.iter().filter(|u| u.starts_with('A')).count();
    assert_eq!(
        ev1.iter().filter(|u| u.starts_with('A')).count(),
        a_before,
        "the other classes of the phase are not re-run"
    );
    let c1 = ev1.iter().filter(|u| u.starts_with("C#")).count();
    // the same units with another variant (same ids, same chunks): the
    // payloads changed, so every C unit runs again
    std::fs::write(run.join("inputs/classlist.txt"), "5 v2\n").unwrap();
    drive_ok(&run);
    let ev2 = evaluations(&run);
    assert_eq!(ev2.iter().filter(|u| u.starts_with("C#")).count(), c1 + 5);
    let d2 = tempfile::tempdir().unwrap();
    let fresh = make_run(d2.path(), &plan_config(CLASS_FROM_LIST));
    std::fs::write(fresh.join("inputs/classlist.txt"), "5 v2\n").unwrap();
    drive_ok(&fresh);
    // the chunk of the first plan (3 units) is an unused file now: compare
    // what the plans use, by value, and the merged files byte for byte
    let cmp = compare(&fresh, &run);
    assert!(
        cmp.differences.is_empty() && cmp.only_in_one == 0,
        "{cmp:?}"
    );
    let merged = |r: &std::path::Path| {
        result_files(r)
            .into_iter()
            .filter(|(k, _)| !k.starts_with("results/"))
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    assert_eq!(merged(&fresh), merged(&run));
}

// a class without a unit is a refusal, never an absence: the barrier record names it (the synthetic
// back-end's barrier, as the real routes', leaves the verdict on it to the end gate).
#[test]
fn a_class_without_a_unit_is_reported_refused() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &plan_config(CLASS_FROM_LIST));
    std::fs::write(run.join("inputs/classlist.txt"), "0\n").unwrap();
    let o = drive_within(&run, 0, 120.0);
    assert_eq!(o.status.code(), Some(0));
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.A/barrier.json")).unwrap();
    assert!(
        b["incomplete"]["C"][0]
            .as_str()
            .unwrap()
            .contains("has no unit"),
        "{b}"
    );
}

// A configuration edit during a drive stops it by name.
#[test]
fn a_configuration_edit_during_a_drive_stops_it_by_name() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    let mut c = spawn_drive(&run, 0);
    wait_until(60.0, || evaluations(&run).len() >= 4);
    let cfg = std::fs::read_to_string(run.join("config.toml")).unwrap();
    std::fs::write(
        run.join("config.toml"),
        cfg.replace("seed = 11", "seed = 13"),
    )
    .unwrap();
    let t0 = std::time::Instant::now();
    while c.try_wait().unwrap().is_none() {
        assert!(t0.elapsed() < Duration::from_secs(60));
        std::thread::sleep(Duration::from_millis(50));
    }
    let o = c.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(4));
    assert!(failed_reason(&o).contains("config.toml changed during the drive"));
    // the next drive runs under the new configuration and equals a fresh run
    drive_ok(&run);
    let d2 = tempfile::tempdir().unwrap();
    let fresh = make_run(
        d2.path(),
        &config("", "", "").replace("seed = 11", "seed = 13"),
    );
    drive_ok(&fresh);
    assert_same_files(&fresh, &run);
}

// An input edited during a drive: the worker's proof refuses it.
#[test]
fn an_input_edited_during_a_drive_stops_it_by_name() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    let mut c = spawn_drive(&run, 0);
    wait_until(60.0, || evaluations(&run).len() >= 2);
    std::fs::write(run.join("inputs/inA2.txt"), "inA2 v9\n").unwrap();
    let t0 = std::time::Instant::now();
    while c.try_wait().unwrap().is_none() {
        assert!(t0.elapsed() < Duration::from_secs(60));
        std::thread::sleep(Duration::from_millis(50));
    }
    let o = c.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(4));
    let why = failed_reason(&o);
    assert!(
        why.contains("inA2") && why.contains("changed during the drive"),
        "{why}"
    );
    drive_ok(&run);
    let d2 = tempfile::tempdir().unwrap();
    let fresh = make_run(d2.path(), &config("", "", ""));
    std::fs::write(fresh.join("inputs/inA2.txt"), "inA2 v9\n").unwrap();
    drive_ok(&fresh);
    assert_same_files(&fresh, &run);
}

/// A copy of the binary with one byte appended: the same build id, another
/// executable.
fn other_binary(dir: &std::path::Path) -> std::path::PathBuf {
    let p = dir.join("gammaloop-renorm-other");
    let mut b = std::fs::read(bin()).unwrap();
    b.push(0);
    std::fs::write(&p, b).unwrap();
    use std::os::unix::fs::PermissionsExt;
    std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
    p
}

// Results of another worker binary are not results of this run.
#[test]
fn results_of_another_worker_binary_are_recomputed() {
    let tmp = tempfile::tempdir().unwrap();
    let other = other_binary(tmp.path());
    let d = tempfile::tempdir().unwrap();
    let cfg = config("", "", "").replace(
        "numa = \"off\"",
        &format!(
            "numa = \"off\"\ncommand = [\"{}\", \"worker\"]",
            other.display()
        ),
    );
    let run = make_run(d.path(), &cfg);
    drive_ok(&run);
    let n0 = evaluations(&run).len();
    assert_eq!(n0, planned_units(&run));
    // the same run driven with this binary's workers: every unit again
    std::fs::write(
        run.join("config.toml"),
        std::fs::read_to_string(run.join("config.toml"))
            .unwrap()
            .replace(
                &format!("command = [\"{}\", \"worker\"]\n", other.display()),
                "",
            ),
    )
    .unwrap();
    drive_ok(&run);
    assert_eq!(evaluations(&run).len(), 2 * n0);
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);
    assert_same_files(&reference, &run);
}

// A result file whose input hash matches but whose proof is another's is not accepted (and the
// event names it).
#[test]
fn a_result_with_a_foreign_proof_is_not_accepted() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let n0 = evaluations(&run).len();
    let files = result_files(&run);
    let (path, bytes) = files
        .iter()
        .find(|(k, _)| k.starts_with("results/o1.A/A1/"))
        .unwrap();
    let text = String::from_utf8(bytes.clone()).unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let mut header: serde_json::Value = serde_json::from_str(&lines[0]).unwrap();
    header["proof"]["exe_sha256"] = serde_json::json!("0".repeat(64));
    lines[0] = serde_json::to_string(&header).unwrap();
    lines.pop();
    let mut body = lines.join("\n");
    body.push('\n');
    let t = format!(
        "{{\"sha256\":\"{}\",\"lines\":{}}}\n",
        gammaloop_renorm::fsutil::sha256_hex(body.as_bytes()),
        lines.len()
    );
    body.push_str(&t);
    std::fs::write(run.join(path), body).unwrap();
    drive_ok(&run);
    assert!(
        evaluations(&run).len() > n0,
        "the foreign chunk was recomputed"
    );
    assert_eq!(events(&run, "foreign_result").len(), 1);
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);
    assert_same_files(&reference, &run);
}

// A damaged file the driver wrote stops the drive by name, in bounded time;
// deleting the phase's merged directory recomputes it. One test per file (each
// drive costs a few seconds under load; together they passed the 60 s limit in
// the full suite).
fn damaged_barrier_file_stops_the_drive_by_name(file: &str, phase: &str) {
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let p = run.join(file);
    let mut b = std::fs::read(&p).unwrap();
    let i = b.len() / 2;
    b[i] ^= 0x04;
    std::fs::write(&p, &b).unwrap();
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(4), "{file}");
    let why = failed_reason(&o);
    let name = std::path::Path::new(file)
        .file_name()
        .unwrap()
        .to_string_lossy()
        .into_owned();
    assert!(why.contains(&name), "{file}: {why}");
    // `merge` sees the damage too, for the record and the class sums
    std::fs::remove_dir_all(run.join("merged").join(phase)).unwrap();
    drive_ok(&run);
    assert_same_files(&reference, &run);
}

#[test]
fn a_damaged_barrier_output_stops_the_drive_by_name() {
    damaged_barrier_file_stops_the_drive_by_name("merged/o1.A/outputs/synthetic_sums.json", "o1.A");
}

#[test]
fn a_damaged_model_stops_the_drive_by_name() {
    damaged_barrier_file_stops_the_drive_by_name("models/order2.model", "o1.A");
}

#[test]
fn damaged_class_sums_stop_the_drive_by_name() {
    damaged_barrier_file_stops_the_drive_by_name("merged/o1.A/sums.json", "o1.A");
}

#[test]
fn a_damaged_merged_store_stops_the_drive_by_name() {
    damaged_barrier_file_stops_the_drive_by_name("merged/o1.A/store.jsonl", "o1.A");
}

#[test]
fn a_damaged_barrier_record_stops_the_drive_by_name() {
    damaged_barrier_file_stops_the_drive_by_name("merged/o2.B/barrier.json", "o2.B");
}

// A worker that cannot start stops the drive by name, and leaves no marker that would outlive the
// cause.
#[test]
fn a_worker_that_cannot_start_stops_the_drive_by_name() {
    let d = tempfile::tempdir().unwrap();
    let cfg = config("", "", "").replace("numa = \"off\"", "numa = \"off\"\ncommand = [\"false\"]");
    let run = make_run(d.path(), &cfg);
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(4));
    assert!(failed_reason(&o).contains("worker failures"));
    assert!(
        !run.join("marks").exists(),
        "no lane marker from a worker failure"
    );
    // the cause removed, the run completes
    std::fs::write(
        run.join("config.toml"),
        std::fs::read_to_string(run.join("config.toml"))
            .unwrap()
            .replace("command = [\"false\"]\n", ""),
    )
    .unwrap();
    drive_ok(&run);
    assert_eq!(evaluations(&run).len(), planned_units(&run));
}

// A marker holds for its cause: under other inputs the unit is tried again.
#[test]
fn a_quarantine_marker_does_not_outlive_its_inputs() {
    let one = |rules: &str| {
        let mut c = config(
            "watchdog_floor_s = 0.5\npilot_median_s = { s = 0.02 }\nheavy_time_limit_s = 0.8",
            "",
            rules,
        )
        .replace("watchdog_floor_s = 30.0\n", "");
        let cut = c.find("[[backend.phases]]").unwrap();
        c.truncate(cut);
        c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n[[backend.classes]]\nphase = \"o1.S\"\nname = \"S\"\nunits = 6\nstratum = \"s\"\ntime_ms = 20\ninputs = [\"inA2\"]\n");
        c
    };
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &one("[[backend.rules]]\nunits = [\"S#2\"]\ntime_ms = 1500\n"),
    );
    assert_eq!(drive_unfinished(&run).len(), 1);
    assert_eq!(events(&run, "quarantined").len(), 1);
    // the unit's input changes (and the slowness is gone): tried again, no quarantine
    let cfg = std::fs::read_to_string(run.join("config.toml")).unwrap();
    std::fs::write(
        run.join("config.toml"),
        cfg.replace("time_ms = 1500", "time_ms = 10"),
    )
    .unwrap();
    drive_ok(&run);
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.S/barrier.json")).unwrap();
    assert!(b["incomplete"].as_object().unwrap().is_empty(), "{b}");
}

// The time of killed attempts is charged to the stratum.
#[test]
fn the_stop_rule_counts_the_time_of_killed_units() {
    let mut c = config(
        "watchdog_floor_s = 0.6\npilot_median_s = { s = 0.02 }\nheavy_time_limit_s = 0.6",
        "budget_s = { s = 3.0 }",
        "[[backend.rules]]\nunits = [\"S#1\", \"S#3\", \"S#5\", \"S#7\", \"S#9\", \"S#11\"]\ntime_ms = 4000\n",
    )
    .replace("watchdog_floor_s = 30.0\n", "");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n[[backend.classes]]\nphase = \"o1.S\"\nname = \"S\"\nunits = 30\nstratum = \"s\"\ntime_ms = 50\npredicted_s = 0.05\n");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let o = drive_within(&run, 0, 120.0);
    // finished units alone project 30 x 0.05 = 1.5 s (below 3 s); with the
    // killed attempts (0.6 s each, twice per slow unit) far above
    assert_eq!(
        o.status.code(),
        Some(3),
        "{}",
        String::from_utf8_lossy(&o.stdout)
    );
    let st = events(&run, "stop_rule");
    assert_eq!(st[0]["stratum"], "s");
}

// Fail closed: a stratum without a budget share or an exemption refuses.
#[test]
fn a_stratum_without_a_budget_refuses_the_phase() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "budget_s = { \"L1.a\" = 100.0 }", ""));
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(4));
    assert!(failed_reason(&o).contains("has no budget share"));
    assert_eq!(evaluations(&run).len(), 0);
}

// Under-predicted memory: admission learns the stratum's measured peak and the resident memory of
// the workers.
#[test]
fn admission_uses_measured_memory() {
    let mut c = config("rss_guard_mb = 2000.0", "", "")
        .replace("node_mem_mb = 100000.0", "node_mem_mb = 1000.0")
        .replace("per_node = 3", "per_node = 4")
        .replace("rss_sample_s = 0.05", "rss_sample_s = 0.02");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n[[backend.classes]]\nphase = \"o1.S\"\nname = \"U\"\nunits = 6\nstratum = \"u\"\ntime_ms = 600\npredicted_s = 1.0\nrss_mb = 400\npredicted_rss_mb = 20\n");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    drive_ok(&run);
    let status: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("status/node0.json")).unwrap();
    let max = status["max_node_rss_mb"].as_f64().unwrap();
    assert!(max > 300.0, "the units did touch their memory: {max}");
    assert!(max <= 700.0, "resident {max} MB above the admission limit");
}

// two nodes holding one unit (heartbeat slower than the stale limit):
// the second result is a recorded event, the files equal one node's.
#[test]
fn a_unit_computed_twice_is_recorded_not_silently_overwritten() {
    // node 0's driver hangs (SIGSTOP) while its three workers compute 4 s
    // units (three strata, so three pilots at once); its heartbeats stop,
    // node 1 takes the claims after 1 s and computes the units too; the
    // second results are compared with the first and recorded
    let cfg = || {
        let mut c = config("stale_factor = 0.1", "", "")
            .replace("heartbeat_s = 0.3", "heartbeat_s = 0.1")
            .replace("stale_min_s = 4.0", "stale_min_s = 1.0");
        let cut = c.find("[[backend.phases]]").unwrap();
        c.truncate(cut);
        c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n");
        for k in 0..3 {
            c.push_str(&format!(
                "[[backend.classes]]\nphase = \"o1.S\"\nname = \"D{k}\"\nunits = 1\nstratum = \"d{k}\"\ntime_ms = 4000\n"
            ));
        }
        c
    };
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &cfg().replace("nodes = 1", "nodes = 2"));
    let a = spawn_drive(&run, 0);
    wait_until(60.0, || events(&run, "item_start").len() >= 3);
    unsafe {
        libc::kill(a.id() as i32, libc::SIGSTOP);
    }
    let b = spawn_drive(&run, 1);
    // node 1 takes the claims while node 0 hangs (waited for, not slept:
    // under load node 1 may need longer than the units take)
    wait_until(300.0, || !events(&run, "claim_reclaimed").is_empty());
    unsafe {
        libc::kill(a.id() as i32, libc::SIGCONT);
    }
    assert!(a.wait_with_output().unwrap().status.success());
    assert!(b.wait_with_output().unwrap().status.success());
    assert!(!events(&run, "claim_reclaimed").is_empty());
    assert!(!events(&run, "duplicate_result").is_empty());
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &cfg());
    drive_ok(&reference);
    assert_same_files(&reference, &run);
}

// surviving mutation 7: with a heartbeat faster than the stale limit, a long
// unit is never taken over.
#[test]
fn the_heartbeat_keeps_a_long_unit_claimed() {
    let c = config("stale_factor = 0.1", "", "")
        .replace("nodes = 1", "nodes = 2")
        .replace("heartbeat_s = 0.3", "heartbeat_s = 0.1")
        .replace("stale_min_s = 4.0", "stale_min_s = 0.8")
        .replace("time_ms = 40", "time_ms = 1500");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let a = spawn_drive(&run, 0);
    let b = spawn_drive(&run, 1);
    assert!(a.wait_with_output().unwrap().status.success());
    assert!(b.wait_with_output().unwrap().status.success());
    assert!(events(&run, "claim_reclaimed").is_empty());
    let ev = evaluations(&run);
    let set: BTreeSet<&String> = ev.iter().collect();
    assert_eq!(set.len(), ev.len(), "a unit evaluated twice");
}

// surviving mutation 14: workers die with a driver killed alone.
#[test]
fn workers_die_with_their_driver() {
    // units of 20 s: a worker that only notices its closed stdin after its
    // unit would live on; with the parent-death signal it dies at once
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &config("", "", "").replace("time_ms = 40", "time_ms = 20000"),
    );
    let mut c = spawn_drive(&run, 0);
    // both workers inside a unit (their logs say so)
    let in_unit = |i: usize| {
        std::fs::read_to_string(run.join(format!("logs/node0.w{i}.log")))
            .is_ok_and(|t| t.contains("unit start"))
    };
    wait_until(60.0, || in_unit(0) && in_unit(1));
    std::thread::sleep(Duration::from_millis(300));
    let pids: Vec<i32> = events(&run, "worker_start")
        .iter()
        .map(|e| e["pid"].as_i64().unwrap() as i32)
        .collect();
    unsafe {
        libc::kill(c.id() as i32, libc::SIGKILL);
    }
    let _ = c.wait();
    wait_until(5.0, || {
        pids.iter()
            .all(|p| unsafe { libc::kill(*p, 0) } != 0 || zombie(*p))
    });
    // the workers are gone; nothing else is left running
    for p in &pids {
        unsafe {
            libc::kill(*p, libc::SIGKILL);
        }
    }
    release_slice(c.id());
}

fn zombie(pid: i32) -> bool {
    std::fs::read_to_string(format!("/proc/{pid}/stat"))
        .map(|s| s.split_whitespace().nth(2) == Some("Z"))
        .unwrap_or(true)
}

// surviving mutation 15: a restarted node releases its dead instance's
// claims at once (it does not wait for them to go stale).
#[test]
fn a_restarted_node_releases_its_own_dead_claims() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &config("", "", "")
            .replace("stale_min_s = 4.0", "stale_min_s = 600.0")
            .replace("time_ms = 40", "time_ms = 300"),
    );
    let mut c = spawn_drive(&run, 0);
    wait_until(60.0, || evaluations(&run).len() >= 3);
    kill_group(&mut c);
    let o = drive_within(&run, 0, 120.0);
    assert!(o.status.success());
    assert!(!events(&run, "claim_released").is_empty());
}

// surviving mutation 17: a phase waits for its diagnoses before its barrier.
#[test]
fn the_diagnosis_comes_before_the_barrier() {
    let d = tempfile::tempdir().unwrap();
    let rules = "[[backend.rules]]\nunits = [\"A1#7\"]\nwrong = \"C1\"\n";
    let run = make_run(d.path(), &config("", "", rules));
    let _ = drive_within(&run, 0, 120.0);
    let diag = events(&run, "diagnosed");
    assert_eq!(diag.len(), 1);
    let barrier = events(&run, "barrier")
        .into_iter()
        .find(|b| b["phase"] == "o1.A")
        .unwrap();
    assert!(diag[0]["t"].as_f64().unwrap() <= barrier["t"].as_f64().unwrap());
}

// a phase present in one run only is a difference.
#[test]
fn compare_fails_when_a_phase_is_missing() {
    let da = tempfile::tempdir().unwrap();
    let a = make_run(da.path(), &config("", "", ""));
    drive_ok(&a);
    let db = tempfile::tempdir().unwrap();
    let b = make_run(db.path(), &config("", "", ""));
    drive_ok(&b);
    std::fs::remove_dir_all(b.join("phases/o2.B")).unwrap();
    let cmp = compare(&a, &b);
    assert!(
        cmp.differences.iter().any(|d| d.what.contains("only in")),
        "{cmp:?}"
    );
    let o = std::process::Command::new(bin())
        .args(["merge", "--run"])
        .arg(&a)
        .arg("--compare")
        .arg(&b)
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2));
}

// Nothing is written outside the run directory.
#[test]
fn a_run_writes_nothing_outside_its_run_directory() {
    let outside = tempfile::tempdir().unwrap();
    let home = outside.path().join("home");
    let tmp = outside.path().join("tmp");
    std::fs::create_dir_all(&home).unwrap();
    std::fs::create_dir_all(&tmp).unwrap();
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    for args in [
        vec!["drive", "--run"],
        vec!["merge", "--run"],
        vec!["report", "--run"],
    ] {
        let o = std::process::Command::new(bin())
            .args(&args)
            .arg(&run)
            .env("HOME", &home)
            .env("TMPDIR", &tmp)
            .env("XDG_CONFIG_HOME", home.join(".config"))
            .env("XDG_CACHE_HOME", home.join(".cache"))
            .env_remove("GAMMALOOP_SCHEMA_PATH")
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
    let left: Vec<_> = walk(outside.path());
    assert!(
        left.is_empty(),
        "written outside the run directory: {left:?}"
    );
}

fn walk(p: &std::path::Path) -> Vec<std::path::PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![p.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap().flatten() {
            let q = e.path();
            if q.is_dir() {
                stack.push(q);
            } else {
                out.push(q);
            }
        }
    }
    out
}

// a chunk file that covers only part of its chunk (a unit's line and its
// header entry removed, checksum recomputed) is not a result of the chunk
#[test]
fn a_chunk_file_missing_a_unit_is_not_accepted() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let n0 = evaluations(&run).len();
    let files = result_files(&run);
    let (path, bytes) = files
        .iter()
        .find(|(k, v)| {
            k.starts_with("results/o1.A/A1/") && String::from_utf8_lossy(v).lines().count() > 3
        })
        .unwrap();
    let text = String::from_utf8(bytes.clone()).unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    lines.pop();
    let dropped: serde_json::Value = serde_json::from_str(&lines.remove(1)).unwrap();
    let mut header: serde_json::Value = serde_json::from_str(&lines[0]).unwrap();
    let units: Vec<serde_json::Value> = header["units"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|u| **u != dropped["unit"])
        .cloned()
        .collect();
    header["units"] = serde_json::json!(units);
    lines[0] = serde_json::to_string(&header).unwrap();
    let mut body = lines.join("\n");
    body.push('\n');
    let t = format!(
        "{{\"sha256\":\"{}\",\"lines\":{}}}\n",
        gammaloop_renorm::fsutil::sha256_hex(body.as_bytes()),
        lines.len()
    );
    body.push_str(&t);
    std::fs::write(run.join(path), body).unwrap();
    drive_ok(&run);
    assert!(evaluations(&run).len() > n0, "the chunk was recomputed");
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);
    assert_same_files(&reference, &run);
}

// the same with the wrong unit alone in its phase (its chunk is the last to
// finish, so nothing else runs when the phase could end)
#[test]
fn a_lone_wrong_unit_is_diagnosed_before_the_barrier() {
    let mut c = config(
        "",
        "",
        "[[backend.rules]]\nunits = [\"W#0\"]\nwrong = \"C1\"\n",
    );
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n[[backend.classes]]\nphase = \"o1.S\"\nname = \"W\"\nunits = 1\nstratum = \"w\"\ntime_ms = 50\n");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let _ = drive_within(&run, 0, 60.0);
    let diag = events(&run, "diagnosed");
    assert_eq!(diag.len(), 1, "the diagnosis ran");
    let barrier = &events(&run, "barrier")[0];
    assert!(diag[0]["t"].as_f64().unwrap() <= barrier["t"].as_f64().unwrap());
}
