//! Two driver instances on this host as two simulated nodes (two claim
//! halves, stealing) give the result of one; every unit is evaluated once;
//! a claim left by a dead node is reclaimed after its heartbeat goes stale.

mod common;
use common::*;

fn two_node_config() -> String {
    config("", "", "").replace("nodes = 1", "nodes = 2")
}

#[test]
fn two_nodes_equal_one() {
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);

    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &two_node_config());
    let a = spawn_drive(&run, 0);
    let b = spawn_drive(&run, 1);
    let oa = a.wait_with_output().unwrap();
    let ob = b.wait_with_output().unwrap();
    assert!(
        oa.status.success(),
        "{}",
        String::from_utf8_lossy(&oa.stderr)
    );
    assert!(
        ob.status.success(),
        "{}",
        String::from_utf8_lossy(&ob.stderr)
    );
    assert_same_files(&reference, &run);
    let recs = records(&run);
    let total = planned_units(&run);
    let mut seen = std::collections::BTreeSet::new();
    for r in recs.iter().filter(|r| !r.resumed) {
        assert!(
            seen.insert(r.unit.clone()),
            "unit {} evaluated twice",
            r.unit
        );
    }
    assert_eq!(seen.len(), total);
    for node in [0, 1] {
        assert!(
            recs.iter().any(|r| r.node == node),
            "node {node} did no work"
        );
    }
}

#[test]
fn a_stale_claim_of_a_dead_node_is_reclaimed() {
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &two_node_config());
    // node 1 "died" holding a claim on the first chunk of o1.A
    let layout = gammaloop_renorm::config::Layout::new(&run);
    let m = gammaloop_renorm::manifest::Manifest::read(&layout.manifest("o1.A")).unwrap();
    let item = &m.chunks[0].id;
    let claim = layout.claim("o1.A", item);
    std::fs::create_dir_all(claim.parent().unwrap()).unwrap();
    std::fs::write(
        &claim,
        format!("{{\"node\":1,\"instance\":\"dead\",\"item\":\"{item}\",\"predicted_s\":0.1,\"utc\":\"x\"}}\n"),
    )
    .unwrap();
    // only node 0 runs: it does its half, steals node 1's half, and takes the
    // dead claim once its heartbeat is older than stale_min_s
    drive_ok(&run);
    let ev = events(&run, "claim_reclaimed");
    assert_eq!(ev.len(), 1, "{ev:?}");
    assert!(ev[0]["age_s"].as_f64().unwrap() >= 4.0);
    assert_eq!(evaluations(&run).len(), planned_units(&run));
}
