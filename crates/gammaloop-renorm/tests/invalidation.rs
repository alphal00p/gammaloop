//! A changed input re-runs exactly the chunks that read it (directly or
//! through a barrier output and the insertion model of the next order).

mod common;
use common::*;
use std::collections::BTreeSet;

/// The evaluations of `after` that are not in `before` (as multisets).
fn new_evals(before: &[String], after: &[String]) -> Vec<String> {
    let mut count: std::collections::BTreeMap<&String, usize> = Default::default();
    for u in before {
        *count.entry(u).or_default() += 1;
    }
    let mut out = Vec::new();
    for u in after {
        match count.get_mut(u) {
            Some(n) if *n > 0 => *n -= 1,
            _ => out.push(u.clone()),
        }
    }
    out
}

#[test]
fn a_changed_input_reruns_exactly_the_chunks_that_read_it() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let ev0 = evaluations(&run);

    // hatDelta1 is read by the units of B2 only (order 2)
    std::fs::write(run.join("inputs/hatDelta1.txt"), "hatDelta1 v2\n").unwrap();
    drive_ok(&run);
    let ev1 = evaluations(&run);
    let new = new_evals(&ev0, &ev1);
    let rerun: BTreeSet<String> = new.iter().cloned().collect();
    let b2: BTreeSet<String> = (0..6).map(|i| format!("B2#{i}")).collect();
    assert_eq!(rerun, b2);
    assert_eq!(new.len(), 6, "each once");

    // inA2 is read by A2 (order 1); its class sums change, so the model of
    // order 2 changes and B1 (which reads the model) re-runs; B2 and A1 do not
    std::fs::write(run.join("inputs/inA2.txt"), "inA2 v2\n").unwrap();
    drive_ok(&run);
    let ev2 = evaluations(&run);
    let new = new_evals(&ev1, &ev2);
    let rerun: BTreeSet<String> = new.iter().cloned().collect();
    let want: BTreeSet<String> = (0..8)
        .map(|i| format!("A2#{i}"))
        .chain((0..10).map(|i| format!("B1#{i}")))
        .collect();
    assert_eq!(
        rerun, want,
        "B3 reads the store of o1.A, which A2 does not write"
    );
    assert_eq!(new.len(), 18);

    // hatA1 is read by A1, whose units write the Δ entries B3 reads (through the input
    // "o1.A.store") and whose sums enter the order-2 model: A1, B1 and B3 re-run; the store merge
    // takes only the current lines
    std::fs::write(run.join("inputs/hatA1.txt"), "hatA1 v2\n").unwrap();
    drive_ok(&run);
    let ev3 = evaluations(&run);
    let new = new_evals(&ev2, &ev3);
    let rerun: BTreeSet<String> = new.iter().cloned().collect();
    let want: BTreeSet<String> = (0..12)
        .map(|i| format!("A1#{i}"))
        .chain((0..10).map(|i| format!("B1#{i}")))
        .chain((0..4).map(|i| format!("B3#{i}")))
        .collect();
    assert_eq!(rerun, want);
    assert_eq!(new.len(), 26);

    // a fresh run with the changed inputs gives the same files
    let d2 = tempfile::tempdir().unwrap();
    let fresh = make_run(d2.path(), &config("", "", ""));
    std::fs::write(fresh.join("inputs/hatDelta1.txt"), "hatDelta1 v2\n").unwrap();
    std::fs::write(fresh.join("inputs/inA2.txt"), "inA2 v2\n").unwrap();
    std::fs::write(fresh.join("inputs/hatA1.txt"), "hatA1 v2\n").unwrap();
    drive_ok(&fresh);
    assert_same_files(&fresh, &run);
}

#[test]
fn a_setting_changed_between_drives_reruns_everything_and_merges_the_store() {
    // the Δ store's old lines (other inputs) must not stop the merge
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let cfg = std::fs::read_to_string(run.join("config.toml")).unwrap();
    std::fs::write(
        run.join("config.toml"),
        cfg.replace("seed = 11", "seed = 12"),
    )
    .unwrap();
    drive_ok(&run);
    let d2 = tempfile::tempdir().unwrap();
    let fresh = make_run(
        d2.path(),
        &config("", "", "").replace("seed = 11", "seed = 12"),
    );
    drive_ok(&fresh);
    assert_same_files(&fresh, &run);
    let b: serde_json::Value =
        gammaloop_renorm::fsutil::read_json(&run.join("merged/o1.A/barrier.json")).unwrap();
    assert!(b["store"]["dropped_stale"].as_u64().unwrap() >= 12, "{b}");
}
