//! Further defects, and a default test for every guard whose removal no other test notices.

mod common;
use common::*;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

/// A stand-in for numactl: refuses node 99, otherwise drops the two binding
/// options and runs the command (the worker stays the real binary).
fn fake_numactl(dir: &Path) -> PathBuf {
    let p = dir.join("numactl");
    std::fs::write(
        &p,
        "#!/bin/sh\ncase \"$1\" in --cpunodebind=99) echo 'no node 99' >&2; exit 3;; esac\nshift 2\nexec \"$@\"\n",
    )
    .unwrap();
    use std::os::unix::fs::PermissionsExt;
    std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
    p
}

fn one_phase(classes: &str, limits: &str, rules: &str) -> String {
    let mut c = config(limits, "", rules);
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n");
    c.push_str(classes);
    c
}

fn proc_text(pid: i64, what: &str) -> String {
    std::fs::read_to_string(format!("/proc/{pid}/{what}")).unwrap_or_default()
}

fn worker_pids(run: &Path) -> Vec<i64> {
    events(run, "worker_start")
        .iter()
        .map(|e| e["pid"].as_i64().unwrap())
        .collect()
}

// the defaults. Workers bound with CPUs on the domain and memory
// PREFERRED there, in a systemd scope of the drive's slice whose MemoryMax
// is the admission limit, with OOM score 1000, and without the allocator
// settings of a single-process run.
#[test]
fn the_default_workers_follow_the_memory_rules() {
    let tmp = tempfile::tempdir().unwrap();
    let numactl = fake_numactl(tmp.path());
    let c = config("", "", "")
        .replace(
            "numa = \"off\"\n",
            &format!("numa = [0]\nnumactl = \"{}\"\n", numactl.display()),
        )
        .replace("time_ms = 40", "time_ms = 4000");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let mut drv = spawn_drive(&run, 0);
    // (the test's own unit may run with OOM score 1000 too: wait for the
    // cgroup move of systemd-run, then read the worker's own values)
    wait_until(60.0, || {
        let slice = events(&run, "workers_slice");
        !slice.is_empty()
            && worker_pids(&run).iter().any(|p| {
                proc_text(*p, "cgroup").contains(slice[0]["slice"].as_str().unwrap())
                    && std::fs::read_to_string(run.join("logs/node0.w0.log")).is_ok()
            })
    });
    std::thread::sleep(Duration::from_millis(300));
    let slice = events(&run, "workers_slice");
    assert_eq!(slice.len(), 1, "a slice per drive");
    let name = slice[0]["slice"].as_str().unwrap().to_owned();
    assert_eq!(
        slice[0]["memory_max_mb"].as_f64().unwrap(),
        70000.0,
        "the admission limit"
    );
    let pid = *worker_pids(&run)
        .iter()
        .find(|p| proc_text(**p, "cgroup").contains(&name))
        .unwrap();
    let cg = proc_text(pid, "cgroup");
    assert!(
        cg.contains(&name),
        "the worker {pid} is in the slice {name}: {cg:?}; events {:?}; log {:?}",
        events(&run, "worker_start"),
        std::fs::read_to_string(run.join("logs/node0.w0.log")).unwrap_or_default()
    );
    assert_eq!(proc_text(pid, "oom_score_adj").trim(), "1000");
    // no core files: the worker's core limit is 0 (an abort leaves no core on the host), lowered
    // by the driver itself from the 1 byte it was started with (precondition: a hard limit of at
    // least 1 byte here, else the test cannot tell)
    let mut hard = libc::rlimit {
        rlim_cur: 0,
        rlim_max: 0,
    };
    // SAFETY: getrlimit with a valid pointer.
    assert_eq!(unsafe { libc::getrlimit(libc::RLIMIT_CORE, &mut hard) }, 0);
    assert!(
        hard.rlim_max >= 1,
        "the test runs under a core hard limit of 0: it cannot tell whether the driver lowers it"
    );
    let core = proc_text(pid, "limits")
        .lines()
        .find(|l| l.starts_with("Max core file size"))
        .map(|l| {
            l.split_whitespace()
                .skip(4)
                .take(2)
                .collect::<Vec<_>>()
                .join(" ")
        })
        .unwrap_or_default();
    assert_eq!(core, "0 0", "the worker's core limit");
    let environ = proc_text(pid, "environ");
    assert!(
        !environ.contains("MIMALLOC_ARENA_RESERVE") && !environ.contains("MIMALLOC_PURGE_DELAY")
    );
    let argv: Vec<String> = events(&run, "worker_start")
        .into_iter()
        .find(|e| e["pid"].as_i64() == Some(pid))
        .unwrap()["argv"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| a.as_str().unwrap().to_owned())
        .collect();
    assert!(argv.iter().any(|a| a == "--preferred=0"), "{argv:?}");
    assert!(!argv.iter().any(|a| a.starts_with("--membind")), "{argv:?}");
    assert_eq!(argv[0], "systemd-run");
    let max = std::process::Command::new("systemctl")
        .args(["--user", "show", &name, "-p", "MemoryMax", "--value"])
        .output()
        .unwrap();
    assert_eq!(
        String::from_utf8_lossy(&max.stdout).trim(),
        (70000u64 * 1024 * 1024).to_string()
    );
    // no swap: the slice and the worker's own scope (verification 2)
    let swap = std::process::Command::new("systemctl")
        .args(["--user", "show", &name, "-p", "MemorySwapMax", "--value"])
        .output()
        .unwrap();
    assert_eq!(
        String::from_utf8_lossy(&swap.stdout).trim(),
        "0",
        "the slice"
    );
    let scope_cg = cg
        .lines()
        .last()
        .unwrap()
        .split("::")
        .nth(1)
        .unwrap()
        .to_owned();
    assert!(scope_cg.ends_with(".scope"), "{scope_cg}");
    let scope_swap =
        std::fs::read_to_string(format!("/sys/fs/cgroup{scope_cg}/memory.swap.max")).unwrap();
    assert_eq!(scope_swap.trim(), "0", "the worker's scope {scope_cg}");
    kill_group(&mut drv);
}

// each option, chosen explicitly.
#[test]
fn the_memory_options_are_explicit_choices() {
    let tmp = tempfile::tempdir().unwrap();
    let numactl = fake_numactl(tmp.path());
    let c = config("", "", "")
        .replace(
            "numa = \"off\"\n",
            &format!(
                "numa = [0]\nnumactl = \"{}\"\nmembind = \"strict\"\nmemory = \"none\"\noom_score_adj = 500\n",
                numactl.display()
            ),
        )
        .replace("time_ms = 40", "time_ms = 4000");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let mut drv = spawn_drive(&run, 0);
    wait_until(60.0, || {
        worker_pids(&run)
            .iter()
            .any(|p| proc_text(*p, "oom_score_adj").trim() == "500")
    });
    assert!(
        events(&run, "workers_slice").is_empty(),
        "no slice with memory = \"none\""
    );
    let argv = events(&run, "worker_start")[0]["argv"].to_string();
    assert!(
        argv.contains("--membind=0") && !argv.contains("systemd-run"),
        "{argv}"
    );
    kill_group(&mut drv);
    // a group ceiling of its own
    let c = config("", "", "").replace(
        "numa = \"off\"\n",
        "numa = \"off\"\ngroup_memory_max_mb = 1234.0\n",
    );
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    drive_ok(&run);
    assert_eq!(
        events(&run, "workers_slice")[0]["memory_max_mb"]
            .as_f64()
            .unwrap(),
        1234.0
    );
    // the slice is removed when the drive ends
    let name = events(&run, "workers_slice")[0]["slice"]
        .as_str()
        .unwrap()
        .to_owned();
    let gone = std::process::Command::new("systemctl")
        .args(["--user", "is-active", &name])
        .output()
        .unwrap();
    assert_ne!(
        String::from_utf8_lossy(&gone.stdout).trim(),
        "active",
        "{name} left behind"
    );
}

// a damaged line of a store segment, with the phase merged again, is a
// named stop, never a silent drop.
#[test]
fn a_damaged_segment_line_stops_the_drive_by_name() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let seg_dir = run.join("stores/o1.A");
    let seg = std::fs::read_dir(&seg_dir)
        .unwrap()
        .flatten()
        .map(|e| e.path())
        .find(|p| std::fs::metadata(p).unwrap().len() > 200)
        .unwrap();
    let mut b = std::fs::read(&seg).unwrap();
    b[100] ^= 0x01;
    std::fs::write(&seg, b).unwrap();
    std::fs::remove_dir_all(run.join("merged/o1.A")).unwrap();
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(4));
    let why = failed_reason(&o);
    assert!(
        why.contains("damaged line") && why.contains(&*seg.file_name().unwrap().to_string_lossy()),
        "{why}"
    );
}

// a guard below a worker's own memory never loops without end. The guard bounds a unit in flight only: each
// unit is killed by its own guard once per lane and quarantined; the drive ends unfinished naming them, with no
// worker failure and at most two worker starts per unit.
#[test]
fn a_guard_below_the_workers_own_memory_stops_by_name() {
    let c = config(
        "rss_guard_mb = 1.0\nheavy_rss_guard_mb = 1.0",
        "",
        "",
    )
    .replace("time_ms = 40", "time_ms = 300");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let t0 = Instant::now();
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(5), "{}", String::from_utf8_lossy(&o.stdout));
    let q = events(&run, "quarantined");
    assert!(!q.is_empty() && q.iter().all(|e| e["reason"].as_str().unwrap_or("").starts_with("rss")), "{q:?}");
    // a guard kill decided while a unit was in flight, whose unit ended before the worker did, is a worker failure
    // (bounded like every one: 1 run in 6); every worker failure here is such a kill
    let wf = events(&run, "worker_failure");
    assert!(wf.iter().all(|e| e["what"].as_str().unwrap_or("").contains("without a unit (rss")), "{wf:?}");
    let starts = events(&run, "worker_start").len();
    assert!(starts <= 2 * planned_units(&run) + 3, "{starts} worker starts in {:?}", t0.elapsed());
}

// a broken worker slot beside healthy ones stops the drive by name.
#[test]
fn a_broken_worker_slot_stops_the_drive_by_name() {
    let tmp = tempfile::tempdir().unwrap();
    let numactl = fake_numactl(tmp.path());
    let c = config("", "", "")
        .replace(
            "numa = \"off\"\n",
            &format!("numa = [0, 99]\nnumactl = \"{}\"\n", numactl.display()),
        )
        // units of 4 s: the healthy slot's 20 units of phase 1 take ~27 s, far beyond the broken
        // slot's five failures (backoff 7.75 s plus the spawns), also under load
        .replace("time_ms = 40", "time_ms = 4000");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(
        o.status.code(),
        Some(4),
        "{}",
        String::from_utf8_lossy(&o.stdout)
    );
    assert!(failed_reason(&o).contains("worker slot 1"));
}

// the guard "failures are counted until a unit finishes": a worker that
// becomes ready and then fails to open its back-end, again and again
#[test]
fn workers_that_fail_after_ready_stop_the_drive_by_name() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", "open_fail = true\n"));
    let o = drive_within(&run, 0, 60.0);
    assert_eq!(o.status.code(), Some(4));
    assert!(failed_reason(&o).contains("worker failures"));
}

// the guard "a worker sees only the stores its units declare": a reader that
// does not declare the store it reads finds nothing; its units fail (no
// result), bounded by the crash rules, and its class is refused with the
// observed cause (`StoreMiss`) kept in the quarantine's reason
#[test]
fn an_undeclared_store_reader_is_refused() {
    let c = config("", "", "").replace(
        "store_get = \"A1\"\n",
        "store_get = \"A1\"\nstore_get_undeclared = true\nstore_miss_error = true\n",
    );
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    // Unfinished (exit 5), every unit of the two readers of A1's store named with its cause
    let units = drive_unfinished(&run);
    assert!(units.iter().any(|u| u["unit"].as_str().unwrap().starts_with("B3#")), "{units:?}");
    assert!(units.iter().all(|u| u["reason"].as_str().unwrap().contains("StoreMiss")), "{units:?}");
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o2.B/barrier.json")).unwrap();
    assert!(
        b["incomplete"]["B3"].to_string().contains("StoreMiss"),
        "{b}"
    );
    assert!(records(&run).iter().filter(|r| r.class == "B3").all(|r| r.kind == "failed"));
}

// the guard "admission per NUMA domain": units touching 250 MB, two domains
// of 500 MB (admission 350 MB each): never two on one domain
#[test]
fn admission_holds_per_numa_domain() {
    let tmp = tempfile::tempdir().unwrap();
    let numactl = fake_numactl(tmp.path());
    let mut c = config("domain_mem_mb = 500.0\nrss_guard_mb = 2000.0", "", "")
        .replace(
            "numa = \"off\"\n",
            &format!("numa = [0, 1]\nnumactl = \"{}\"\n", numactl.display()),
        )
        .replace("per_node = 3", "per_node = 4")
        .replace("rss_sample_s = 0.05", "rss_sample_s = 0.02");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n[[backend.classes]]\nphase = \"o1.S\"\nname = \"U\"\nunits = 8\nstratum = \"u\"\ntime_ms = 400\npredicted_s = 1.0\nrss_mb = 250\npredicted_rss_mb = 260\n");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    drive_ok(&run);
    let starts = events(&run, "item_start");
    assert_eq!(starts.len(), 8);
    for s in &starts {
        let used = s["domain_used_mb_before"].as_f64().unwrap();
        let eff = s["effective_rss_mb"].as_f64().unwrap();
        let admit = s["domain_admit_mb"].as_f64().unwrap();
        assert_eq!(admit, 350.0);
        assert!(
            used + eff <= admit || used < 50.0,
            "over the domain's limit: {s}"
        );
    }
}

/// A copy of the binary with one byte appended (same build id).
fn binary_copy(dir: &Path, name: &str, extra: u8) -> PathBuf {
    let p = dir.join(name);
    let mut b = std::fs::read(bin()).unwrap();
    b.push(extra);
    std::fs::write(&p, b).unwrap();
    use std::os::unix::fs::PermissionsExt;
    std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
    p
}

// the guard "a worker proves its executable": the worker binary replaced on
// disk during a drive stops it by name (not a hang)
#[test]
fn a_worker_binary_swapped_during_a_drive_stops_it_by_name() {
    let tmp = tempfile::tempdir().unwrap();
    let w = binary_copy(tmp.path(), "worker-bin", 0);
    let c = config("", "", "")
        .replace(
            "numa = \"off\"\n",
            &format!(
                "numa = \"off\"\ncommand = [\"{}\", \"worker\"]\n",
                w.display()
            ),
        )
        .replace("time_ms = 40", "time_ms = 300");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let drv = spawn_drive(&run, 0);
    wait_until(60.0, || evaluations(&run).len() >= 2);
    let other = binary_copy(tmp.path(), "worker-bin.new", 1);
    std::fs::rename(&other, &w).unwrap();
    for p in worker_pids(&run) {
        unsafe {
            libc::kill(p as i32, libc::SIGKILL);
        }
    }
    let t0 = Instant::now();
    let mut drv = drv;
    while drv.try_wait().unwrap().is_none() {
        if t0.elapsed() > Duration::from_secs(60) {
            kill_group(&mut drv);
            panic!("the drive did not stop");
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    let o = drv.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(4));
    assert!(failed_reason(&o).contains("executable"));
}

// the guard "the driver re-hashes config.toml while units run": an edit
// stops the drive within seconds, while the workers are still inside units
#[test]
fn a_configuration_edit_is_seen_while_units_run() {
    let c = config("", "", "").replace("time_ms = 40", "time_ms = 15000");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let drv = spawn_drive(&run, 0);
    // all three workers inside items of units of 15 s: no worker starts an item (and re-hashes
    // config.toml itself, the other layer) for the next 15 s; only the driver's scan can see the
    // edit within 4 s
    wait_until(60.0, || events(&run, "item_start").len() >= 3);
    std::thread::sleep(Duration::from_millis(500));
    let t_edit = gammaloop_renorm::fsutil::now_s();
    let cfg = std::fs::read_to_string(run.join("config.toml")).unwrap();
    std::fs::write(
        run.join("config.toml"),
        cfg.replace("seed = 11", "seed = 12"),
    )
    .unwrap();
    let o = drv.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(4));
    let stop = events(&run, "stopped_by_name");
    assert!(
        stop[0]["reason"]
            .as_str()
            .unwrap()
            .contains("config.toml changed")
    );
    let dt = stop[0]["t"].as_f64().unwrap() - t_edit;
    assert!(
        dt < 4.0,
        "seen {dt:.1} s after the edit (units of 15 s were running)"
    );
}

// the guard "before reporting anything, the inputs are those the phases ran
// with": an input edited during the last barrier
#[test]
fn an_input_edited_during_the_last_barrier_stops_the_drive_by_name() {
    let c = config("", "", "");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let drv = spawn_drive_env(&run, 0, &[(gammaloop_renorm::synthetic::BARRIER_SLEEP_ENV, "4000")]);
    let total = 40;
    // the last phase's units are done: its barrier (3 s) is running
    wait_until(120.0, || {
        evaluations(&run).len() >= total && events(&run, "barrier").len() == 1
    });
    std::thread::sleep(Duration::from_millis(1000));
    std::fs::write(run.join("inputs/inA2.txt"), "inA2 v7\n").unwrap();
    let o = drv.wait_with_output().unwrap();
    assert_eq!(
        o.status.code(),
        Some(4),
        "{}",
        String::from_utf8_lossy(&o.stdout)
    );
    assert!(failed_reason(&o).contains("inA2"));
}

// the driver's own scan of config.toml when no worker runs: an edit during the last barrier
// (every unit done, the workers' re-hash no longer runs) stops the drive by name before it
// reports (the workers' re-hash covers an edit while units run, the driver's scan this)
#[test]
fn a_configuration_edit_during_the_last_barrier_stops_the_drive_by_name() {
    let c = config("", "", "");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let drv = spawn_drive_env(&run, 0, &[(gammaloop_renorm::synthetic::BARRIER_SLEEP_ENV, "4000")]);
    let total = 40;
    wait_until(120.0, || {
        evaluations(&run).len() >= total && events(&run, "barrier").len() == 1
    });
    std::thread::sleep(Duration::from_millis(1000));
    let cfg = std::fs::read_to_string(run.join("config.toml")).unwrap();
    std::fs::write(
        run.join("config.toml"),
        cfg.replace("seed = 11", "seed = 14"),
    )
    .unwrap();
    let o = drv.wait_with_output().unwrap();
    assert_eq!(
        o.status.code(),
        Some(4),
        "{}",
        String::from_utf8_lossy(&o.stdout)
    );
    assert!(
        failed_reason(&o).contains("config.toml changed"),
        "{}",
        failed_reason(&o)
    );
}

// a phase without classes is refused by name at once.
#[test]
fn a_phase_without_classes_is_refused_by_name() {
    let mut c = config("", "", "");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.E\"\norder = 1\n");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let o = drive_within(&run, 0, 30.0);
    assert_eq!(o.status.code(), Some(4));
    assert!(failed_reason(&o).contains("has no class"));
}

// wrong kinds in the configuration are refused when planning.
#[test]
fn a_wrong_kind_in_the_configuration_is_refused() {
    let d = tempfile::tempdir().unwrap();
    let cfg = config("", "", "").replace("numa = \"off\"", "numa = \"autoo\"");
    std::fs::create_dir_all(d.path()).unwrap();
    let p = d.path().join("c.toml");
    std::fs::write(&p, cfg).unwrap();
    let o = std::process::Command::new(bin())
        .args(["plan", "--config"])
        .arg(&p)
        .arg("--run")
        .arg(d.path().join("run"))
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("workers.numa"));
    let _ = one_phase;
}

// Workers start from a cleared environment. Allocator settings of a
// single-process timing run exported in the shell that starts the drive (in
// either spelling) reach no worker: at start, after a worker is killed and
// started again, and after a resume; a configured name passes.
#[test]
fn the_callers_environment_does_not_reach_the_workers() {
    let c = config("", "", "")
        .replace(
            "[workers]\n",
            "[workers]\npass_env = [\"RENORM_TEST_PASSED\"]\n",
        )
        .replace("time_ms = 40", "time_ms = 3000");
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let env = [
        ("MIMALLOC_ARENA_RESERVE", "1GIB"),
        ("MIMALLOC_ARENA_MAX_OBJECT_SIZE", "1GIB"),
        ("mimalloc_purge_delay", "-1"),
        ("RENORM_TEST_DROPPED", "1"),
        ("RENORM_TEST_PASSED", "yes"),
    ];
    // the environment of every live worker started so far, checked
    let check = |seen: usize| -> usize {
        wait_until(60.0, || {
            worker_pids(&run)
                .iter()
                .skip(seen)
                .any(|p| proc_text(*p, "environ").contains("GAMMALOOP_RENORM_DRIVER_PID"))
        });
        let pids = worker_pids(&run);
        let mut checked = 0;
        for p in pids.iter().skip(seen) {
            let environ = proc_text(*p, "environ");
            if environ.is_empty() {
                continue; // exited meanwhile
            }
            let names: Vec<&str> = environ
                .split('\0')
                .filter_map(|kv| kv.split_once('=').map(|(k, _)| k))
                .collect();
            for bad in ["MIMALLOC", "mimalloc", "RENORM_TEST_DROPPED"] {
                assert!(
                    !names.iter().any(|n| n.starts_with(bad)),
                    "worker {p} has {bad}*: {names:?}"
                );
            }
            assert!(names.contains(&"RENORM_TEST_PASSED"), "{names:?}");
            assert!(names.contains(&"GAMMALOOP_RENORM_DRIVER_PID"), "{names:?}");
            checked += 1;
        }
        assert!(checked > 0, "no live worker to check");
        pids.len()
    };
    let mut drv = spawn_drive_env(&run, 0, &env);
    let seen = check(0);
    // a worker killed: its successor is checked
    let victim = *worker_pids(&run).last().unwrap();
    unsafe {
        libc::kill(victim as i32, libc::SIGKILL);
    }
    wait_until(60.0, || worker_pids(&run).len() > seen);
    let seen = check(seen);
    // the driver killed with its workers, then resumed from the same shell
    kill_group(&mut drv);
    let mut drv = spawn_drive_env(&run, 0, &env);
    check(seen);
    kill_group(&mut drv);
}

// a drive asks the user manager for no reload (`systemctl revert` or `daemon-reload` reload every
// unit of the user, for every process at once): the drive runs in its own scope, so the manager's
// journal names that scope as the client of any reload it requested; none is there. Controls: the
// journal shows the scope's start (the query sees the drive's own lines), the drive used its
// slice, and the slice's runtime settings are gone afterwards.
#[test]
fn a_drive_requests_no_reload_of_the_user_manager() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &config("", "", "").replace(
            "numa = \"off\"\n",
            "numa = \"off\"\ngroup_memory_max_mb = 2000.0\n",
        ),
    );
    let since = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap();
    let unit = format!(
        "glr-noreload-{}-{}",
        std::process::id(),
        since.as_nanos() % 1_000_000_000
    );
    let o = std::process::Command::new("systemd-run")
        .args(["--user", "--scope", "--quiet", "--collect"])
        .arg(format!("--unit={unit}"))
        .arg(bin())
        .args(["drive", "--run"])
        .arg(&run)
        .args(["--node", "0"])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let slice = events(&run, "workers_slice")[0]["slice"]
        .as_str()
        .unwrap()
        .to_owned();
    assert!(
        events(&run, "worker_start").len() >= 2,
        "the drive ran workers"
    );
    assert!(
        !gammaloop_renorm::numa::runtime_dropin_dir(&slice)
            .unwrap()
            .exists(),
        "the runtime settings of {slice} are left behind"
    );
    let journal = || {
        let j = std::process::Command::new("journalctl")
            .args(["--user", "--no-pager", "-o", "cat", "--since"])
            .arg(format!("@{}", since.as_secs().saturating_sub(1)))
            .output()
            .unwrap();
        String::from_utf8_lossy(&j.stdout).into_owned()
    };
    let scope = format!("{unit}.scope");
    // the manager writes its lines asynchronously: wait for the control, its own lines about
    // the scope (field USER_UNIT: the start and the end of the drive's scope)
    let about_scope = || {
        let j = std::process::Command::new("journalctl")
            .args(["--user", "--no-pager", "-o", "cat"])
            .arg(format!("USER_UNIT={scope}"))
            .output()
            .unwrap();
        String::from_utf8_lossy(&j.stdout).lines().count()
    };
    let t0 = Instant::now();
    while about_scope() == 0 {
        assert!(
            t0.elapsed() < Duration::from_secs(30),
            "the journal shows nothing of {scope}"
        );
        std::thread::sleep(Duration::from_millis(500));
    }
    let text = journal();
    let reloads: Vec<&str> = text
        .lines()
        .filter(|l| l.contains("Reload requested") && l.contains(&scope))
        .collect();
    assert!(reloads.is_empty(), "{reloads:?}");
}
