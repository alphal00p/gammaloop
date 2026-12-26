//! The files that a run read are read again: what a barrier or a
//! finished item relied on is listed with its hash, and a later read of a
//! file that differs from it, or is absent, does not end a drive `complete`.

mod common;
use common::*;

/// The synthetic run of `config` whose barriers also read the run input
/// `verdict` (no unit reads it), with the text `verdict`.
fn verdict_run(dir: &std::path::Path, verdict: &str) -> std::path::PathBuf {
    let c = config("", "", "barrier_input = \"verdict\"\n")
        .replace("[inputs]\n", "[inputs]\nverdict = \"inputs/verdict.txt\"\n");
    std::fs::create_dir_all(dir.join("inputs")).unwrap();
    std::fs::write(dir.join("inputs/verdict.txt"), verdict).unwrap();
    make_run(dir, &c)
}

// An input read only by a barrier, changed after the barrier passed (e.g. a proof removed from a
// proof file), is seen at the next drive: the barrier is computed again and decides by name
#[test]
fn an_input_read_only_by_a_barrier_is_rechecked_after_it_passed() {
    let d = tempfile::tempdir().unwrap();
    let run = verdict_run(d.path(), "accept\n");
    drive_ok(&run);
    std::fs::write(run.join("inputs/verdict.txt"), "refuse\n").unwrap();
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(
        o.status.code(),
        Some(4),
        "{}",
        String::from_utf8_lossy(&o.stdout)
    );
    assert!(failed_reason(&o).contains("barrier_input_accepted"));
    assert!(!events(&run, "barrier_inputs_changed").is_empty());
    // the input back as it was: complete again
    std::fs::write(run.join("inputs/verdict.txt"), "accept\n").unwrap();
    drive_ok(&run);
}

// Every file a barrier wrote among its outputs, named output or not (the forest's run directory of
// records is read by others), is hashed and rechecked: edited, removed or a file added beside them,
// the drive stops by name; deleting the phase's merged directory recomputes the barrier (one test
// per change: three drives each, under 60 s at the load of the gate machine)
#[test]
fn an_edited_output_file_of_a_barrier_stops_the_drive() {
    output_file_rechecked("edited", 0);
}

#[test]
fn a_removed_output_file_of_a_barrier_stops_the_drive() {
    output_file_rechecked("removed", 1);
}

#[test]
fn a_file_added_beside_the_outputs_of_a_barrier_stops_the_drive() {
    output_file_rechecked("added", 2);
}

fn output_file_rechecked(what: &str, change: u8) {
    let c = config("", "", "");
    {
        let d = tempfile::tempdir().unwrap();
        let run = make_run(d.path(), &c);
        drive_ok_with(&run, &[(gammaloop_renorm::synthetic::BARRIER_DETAIL_ENV, "1")]);
        let detail = run.join("merged/o1.A/outputs/detail/o1.A.txt");
        assert!(detail.is_file());
        match change {
            0 => {
                let t = std::fs::read_to_string(&detail).unwrap();
                std::fs::write(&detail, t.replacen('1', "2", 1)).unwrap();
            }
            1 => std::fs::remove_file(&detail).unwrap(),
            _ => std::fs::write(detail.with_file_name("planted.txt"), "x").unwrap(),
        }
        let o = drive_within(&run, 0, 60.0);
        assert_eq!(
            o.status.code(),
            Some(4),
            "{what}: {}",
            String::from_utf8_lossy(&o.stdout)
        );
        let why = failed_reason(&o);
        assert!(
            why.contains(if change == 2 {
                "planted.txt"
            } else {
                "o1.A.txt"
            }),
            "{what}: {why}"
        );
        std::fs::remove_dir_all(run.join("merged/o1.A")).unwrap();
        drive_ok(&run);
    }
}

// N6 (verification 2): a worker whose parent is not the driver named in its
// environment exits at once (exit 3), whatever its parent is
#[test]
fn a_worker_whose_parent_is_not_its_driver_exits_at_once() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    let t0 = std::time::Instant::now();
    let o = std::process::Command::new(bin())
        .args(["worker", "--run"])
        .arg(&run)
        .args(["--node", "0", "--worker", "0"])
        // the driver's pid of another process (neither this test's nor 1)
        .env("GAMMALOOP_RENORM_DRIVER_PID", "2")
        .stdin(std::process::Stdio::piped())
        .output()
        .unwrap();
    assert_eq!(
        o.status.code(),
        Some(3),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(t0.elapsed().as_secs_f64() < 20.0);
}

// Empty cgroup directories of inactive driver slices are removed when a drive
// starts (a directory planted the way systemd leaves one): the sweep a drive
// runs at its start names what it removed; a drive of another test may sweep
// the planted directory first, so up to three attempts, one of which this sweep
// must win (without the sweep none does). That a drive runs the sweep: its
// event `stale_slice_dirs_removed` (seen in every suite run).
#[test]
fn a_drive_removes_empty_directories_of_inactive_slices() {
    let base = gammaloop_renorm::numa::user_manager_cgroup()
        .expect("the test runs under this user's systemd manager");
    let mut won = false;
    for attempt in 0..3 {
        let name = format!(
            "gammaloop_renorm_teststale{}x{attempt}.slice",
            std::process::id()
        );
        let stale = base.join(&name);
        std::fs::create_dir(&stale).unwrap();
        std::fs::create_dir(stale.join("run-p1-i1.scope")).unwrap();
        // the sweep a drive runs at its start, called at once (other tests' drives sweep too)
        let named = gammaloop_renorm::numa::sweep_stale_slice_dirs(&base)
            .iter()
            .any(|x| x == &name);
        if named {
            assert!(!stale.exists(), "{} left", stale.display());
            won = true;
            break;
        }
        // swept by another process (or not at all): clean up and try again
        let _ = std::fs::remove_dir(stale.join("run-p1-i1.scope"));
        let _ = std::fs::remove_dir(&stale);
    }
    assert!(
        won,
        "the sweep of this test never removed its planted directory"
    );
}

// verification 3, m2: the workers' memory ceiling below 64 MB is refused by
// name before systemd sees it; 64 MB itself is accepted
#[test]
fn a_worker_ceiling_below_64_mb_is_refused_by_name() {
    let d = tempfile::tempdir().unwrap();
    let c = config("", "", "").replace("[workers]\n", "[workers]\ngroup_memory_max_mb = 63.9\n");
    let run = make_run(d.path(), &c);
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("below 64 MB"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    let d = tempfile::tempdir().unwrap();
    let c = config("", "", "")
        .replace("[workers]\n", "[workers]\ngroup_memory_max_mb = 64.0\n")
        .replace("per_node = 3", "per_node = 1");
    let run = make_run(d.path(), &c);
    let o = drive_within(&run, 0, 60.0);
    assert!(
        !String::from_utf8_lossy(&o.stderr).contains("below 64 MB"),
        "64 MB is accepted"
    );
}

// verification 3, m3: the phase's plan.json and the model record, written at or
// before the barrier, are listed with their hash and rechecked
#[test]
fn the_plan_record_and_the_model_record_are_rechecked() {
    for f in ["phases/o1.A/plan.json", "models/order2.json"] {
        let d = tempfile::tempdir().unwrap();
        let run = make_run(d.path(), &config("", "", ""));
        drive_ok(&run);
        let p = run.join(f);
        let t = std::fs::read_to_string(&p).unwrap();
        std::fs::write(&p, t.replacen('"', "\" ", 1)).unwrap();
        let o = drive_within(&run, 0, 60.0);
        assert_eq!(
            o.status.code(),
            Some(4),
            "{f}: {}",
            String::from_utf8_lossy(&o.stdout)
        );
        let name = std::path::Path::new(f)
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        assert!(
            failed_reason(&o).contains(&name),
            "{f}: {}",
            failed_reason(&o)
        );
    }
}
