//! A barrier record with a failed check is a verdict, not a result: the documented retry after a failed barrier
//! computes the barrier again, so a TRANSIENT failure (a killed sum, a full disk: nothing of the phase's state
//! changes) passes once its cause is gone, and a lasting one fails again by name. Before the fix the stored failed
//! verdict was replayed on every retry, so the phase could never pass.

mod common;
use common::*;

use gammaloop_renorm::driver::read_barrier_record;

fn record(run: &std::path::Path, phase: &str) -> gammaloop_renorm::driver::BarrierRecord {
    read_barrier_record(&run.join("merged").join(phase).join("barrier.json"))
        .unwrap()
        .expect("a barrier record")
}

#[test]
fn a_failed_barrier_is_computed_again_on_retry() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(
        d.path(),
        &config("", "", ""),
    );
    // the transient failure is a switch of the test harness, not science
    let env = [(gammaloop_renorm::synthetic::FAIL_WHILE_ENV, "transient.flag")];
    let flag = run.join("transient.flag");
    std::fs::write(&flag, "the cause of a transient barrier failure\n").unwrap();

    // the first drive: the barrier of o1.A fails by name, its record is written with the failed check
    let o = drive_with(&run, &env);
    assert!(!o.status.success(), "the drive passed a failing barrier");
    assert!(
        failed_reason(&o).contains("transient"),
        "{}",
        failed_reason(&o)
    );
    let failed = record(&run, "o1.A");
    assert_eq!(failed.failed_checks(), ["transient"]);
    assert!(!failed.passed());
    let units_a = |run: &std::path::Path| {
        evaluations(run)
            .into_iter()
            .filter(|u| u.starts_with('A'))
            .count()
    };
    let computed = units_a(&run);
    assert!(computed > 0);

    // a retry while the cause persists: computed again, fails again by name (no replay of the stored verdict)
    let o = drive_with(&run, &env);
    assert!(
        failed_reason(&o).contains("transient"),
        "{}",
        failed_reason(&o)
    );
    assert_eq!(
        events(&run, "barrier_recomputed_after_failed_checks").len(),
        1
    );

    // the cause gone (nothing of the phase's state changed): the retry computes the barrier again and it passes;
    // no unit of the phase is computed again
    std::fs::remove_file(&flag).unwrap();
    drive_ok_with(&run, &env);
    assert_eq!(
        events(&run, "barrier_recomputed_after_failed_checks").len(),
        2
    );
    let passed = record(&run, "o1.A");
    assert!(passed.passed(), "{:?}", passed.checks);
    assert_eq!(
        passed.state_hash, failed.state_hash,
        "the phase's state did not change"
    );
    assert_eq!(units_a(&run), computed, "a unit of o1.A was computed again");
    assert!(record(&run, "o2.B").passed());

    // a passed record is replayed, never computed again
    drive_ok_with(&run, &env);
    assert_eq!(
        events(&run, "barrier_recomputed_after_failed_checks").len(),
        2
    );
    assert_eq!(
        events(&run, "barrier").len(),
        4,
        "o1.A three times, o2.B once"
    );
}
