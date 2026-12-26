//! Kill and resume: a driver killed (with its workers, SIGKILL) in the middle
//! of a run and started again gives byte-equal result files, and loses at
//! most one chunk per worker.

mod common;
use common::*;

#[test]
fn kill_and_resume_gives_byte_equal_results() {
    let cfg = config("", "", "");
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &cfg);
    drive_ok(&reference);
    let total = planned_units(&reference);
    assert_eq!(total, 40);
    assert_eq!(
        evaluations(&reference).len(),
        total,
        "a clean run evaluates every unit once"
    );

    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &cfg);
    // kill twice: once in order 1, once in order 2
    for at in [6usize, 26] {
        let mut c = spawn_drive(&run, 0);
        wait_until(60.0, || evaluations(&run).len() >= at);
        kill_group(&mut c);
    }
    drive_ok(&run);
    assert_same_files(&reference, &run);
    // no temporary file of a killed write is left anywhere in the run
    let mut stack = vec![run.clone()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap().flatten() {
            if e.path().is_dir() {
                stack.push(e.path());
            } else {
                assert!(
                    !e.file_name().to_string_lossy().contains(".tmp."),
                    "left behind: {}",
                    e.path().display()
                );
            }
        }
    }
    // what the kills cost: units evaluated more than once
    let ev = evaluations(&run);
    let mut seen = std::collections::BTreeSet::new();
    let again = ev.iter().filter(|u| !seen.insert(u.as_str())).count();
    let per_kill = 3 * max_chunk_units(&run);
    assert!(
        again <= 2 * per_kill,
        "{again} units evaluated twice after two kills"
    );
    // every unit was evaluated, or taken from the spill of an attempt whose
    // record the killed driver never wrote
    let mut done: std::collections::BTreeSet<String> = seen.iter().map(|s| s.to_string()).collect();
    done.extend(
        records(&run)
            .into_iter()
            .filter(|r| r.resumed)
            .map(|r| r.unit),
    );
    assert_eq!(done.len(), total);
}

#[test]
fn a_complete_run_started_again_evaluates_nothing() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let n = evaluations(&run).len();
    let before = result_files(&run);
    drive_ok(&run);
    assert_eq!(evaluations(&run).len(), n);
    assert_eq!(result_files(&run), before);
}

#[test]
fn an_induced_crash_mid_chunk_loses_at_most_one_chunk() {
    // the worker aborts in the middle of unit A1#7 (after 10 ms) on its first attempt
    let rule = "[[backend.rules]]\nunits = [\"A1#7\"]\ncrash = 1\ncrash_after_ms = 10\n";
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", rule));
    drive_ok(&run);
    assert_eq!(events(&run, "crash").len(), 1);
    // lost work: evaluations beyond one per unit (the crashed unit has no record)
    let ev = evaluations(&run);
    let total = planned_units(&run);
    let lost = ev.len() + 1 - total;
    assert!(
        lost <= max_chunk_units(&run),
        "the crash cost {lost} unit evaluations, more than one chunk ({})",
        max_chunk_units(&run)
    );
    // and the values are those of the run without the crash
    let cmp = compare(&reference, &run);
    assert_eq!(cmp.units_compared, total);
    assert!(cmp.differences.is_empty(), "{:?}", cmp.differences);
}
