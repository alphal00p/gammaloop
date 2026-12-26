//! The cost of planning and scanning a phase of 120,000 one-unit chunks. Ignored by default; run
//! with `--run-ignored only`.

use gammaloop_renorm::backend::UnitSpec;
use gammaloop_renorm::chunkfile::Proof;
use gammaloop_renorm::config::Layout;
use gammaloop_renorm::manifest::{ChunkParams, Manifest, make_chunks};
use gammaloop_renorm::phase::{PhaseCtx, VerifyCache, scan};
use std::collections::BTreeMap;
use std::time::Instant;

#[test]
#[ignore]
fn scan_of_120000_chunks() {
    let n = 120_000;
    let units: Vec<UnitSpec> = (0..n)
        .map(|i| UnitSpec {
            id: format!("U#{i}"),
            class: format!("K{}", i % 100),
            stratum: "s".into(),
            loops: 3,
            sort_key: format!("{i:08}"),
            predicted_s: 10.0,
            predicted_rss_mb: 100.0,
            sample: false,
            last: false,
            inputs: vec![],
            payload: serde_json::json!({"index": i}),
            assumed: false,
            alone: false,
            rss_ceiling_mb: None,
            schedule: None,
            after: Vec::new(),
            start_check: None,
        })
        .collect();
    let t0 = Instant::now();
    let chunks = make_chunks(
        "p",
        units,
        ChunkParams {
            target_chunk_s: 1.0,
            max_units: 1,
        },
    )
    .unwrap();
    let classes: Vec<String> = (0..100).map(|i| format!("K{i}")).collect();
    let m = Manifest::build("p", "h", classes, chunks).unwrap();
    let plan = t0.elapsed().as_secs_f64();
    let dir = tempfile::tempdir().unwrap();
    let layout = Layout::new(dir.path());
    let shas = BTreeMap::new();
    let proof = Proof::default();
    let ctx = PhaseCtx {
        layout: &layout,
        phase: "p",
        manifest: &m,
        build: "b",
        science_text: "",
        shas: &shas,
        rss_guard_mb: 1e9,
        proof: &proof,
        delete_corrupt: true,
    };
    let mut cache = VerifyCache::default();
    let t1 = Instant::now();
    let s = scan(&ctx, &mut cache, None).unwrap();
    let first = t1.elapsed().as_secs_f64();
    let t2 = Instant::now();
    let _ = scan(&ctx, &mut cache, None).unwrap();
    let second = t2.elapsed().as_secs_f64();
    eprintln!(
        "chunks {} plan {plan:.2} s, first scan {first:.2} s, later scan {second:.2} s",
        s.items.len()
    );
    assert_eq!(s.items.len(), n);
}

/// Bytes of resident memory of this process now, in MB.
fn rss_mb() -> f64 {
    gammaloop_renorm::worker::proc_status_kb(std::path::Path::new("/proc/self/status"), "VmRSS:")
        .unwrap_or(0.0)
        / 1024.0
}

fn env_or(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// Plan, manifest and scan of a phase with very many units, with a part of it finished: seconds and
/// memory of each step. `DRIVE_SCALE_UNITS` units in 256 classes, the first `DRIVE_SCALE_DONE` with a result file,
/// in `DRIVE_SCALE_DIR` (default: a temporary directory).
#[test]
#[ignore]
fn plan_and_scan_at_production_size() {
    use gammaloop_renorm::backend::UnitOutcome;
    use gammaloop_renorm::chunkfile::{RESULT_SCHEMA, ResultHeader, UnitResult, write_result};
    use gammaloop_renorm::manifest::input_hash;

    let n = env_or("DRIVE_SCALE_UNITS", 57_000);
    let done = env_or("DRIVE_SCALE_DONE", 5_000).min(n);
    let units: Vec<UnitSpec> = (0..n)
        .map(|i| {
            let class = format!("K{}", i % 256);
            UnitSpec {
                id: format!("{class}#{}", i / 256),
                class: class.clone(),
                stratum: format!("s{}", i % 8),
                loops: 3,
                sort_key: format!("{i:08}"),
                predicted_s: 600.0,
                predicted_rss_mb: 1000.0,
                sample: false,
                last: false,
                inputs: ["engine", "plan", "rules", "settings"].map(str::to_owned).to_vec(),
                payload: serde_json::json!({"group": class, "class_fields": ["W", "W", "gh", "B", "B"],
                    "tuple": ["W", "W", "gh", "B", "B"], "chunk": i / 256, "chunks": n / 256, "first": 0,
                    "end": 40, "graphs_total": 1_000_000, "order": 3}),
                assumed: true,
                alone: false,
                rss_ceiling_mb: None,
                schedule: None,
                after: Vec::new(),
                start_check: None,
            }
        })
        .collect();
    let shas: BTreeMap<String, String> = ["engine", "plan", "rules", "settings"]
        .iter()
        .map(|k| ((*k).to_owned(), "0".repeat(64)))
        .collect();
    let t = Instant::now();
    let chunks = make_chunks("p", units, ChunkParams { target_chunk_s: 1.0, max_units: 1 }).unwrap();
    let t_chunks = t.elapsed().as_secs_f64();
    let classes: Vec<String> = (0..256).map(|i| format!("K{i}")).collect();
    let tmp = tempfile::tempdir().unwrap();
    let root = std::env::var("DRIVE_SCALE_DIR").map_or_else(|_| tmp.path().to_path_buf(), std::path::PathBuf::from);
    let layout = Layout::new(&root);
    let t = Instant::now();
    Manifest::build("p", "h", classes, chunks).unwrap().write(&layout.manifest("p")).unwrap();
    let t_write = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let m = Manifest::read(&layout.manifest("p")).unwrap();
    let t_read = t.elapsed().as_secs_f64();
    let manifest_mb = std::fs::metadata(layout.manifest("p")).unwrap().len() as f64 / 1e6;
    let rss_plan = rss_mb();
    let mut proof = Proof::default();
    let t = Instant::now();
    for c in m.chunks.iter().take(done) {
        let mut full = proof.clone();
        full.inputs = shas.clone();
        let header = ResultHeader {
            schema: RESULT_SCHEMA.into(),
            phase: "p".into(),
            item: c.id.clone(),
            chunk: c.id.clone(),
            class: c.class.clone(),
            input_hash: input_hash(&c.id, "b", "", &c.units, &shas).unwrap(),
            build: "b".into(),
            units: c.units.iter().map(|u| u.id.clone()).collect(),
            deferred: vec![],
            proof: full,
        };
        let results: Vec<UnitResult> = c
            .units
            .iter()
            .map(|u| UnitResult {
                unit: u.id.clone(),
                stratum: u.stratum.clone(),
                loops: 3,
                outcome: UnitOutcome::Values {
                    rows: vec![],
                    checks: BTreeMap::from([("whole".to_owned(), true)]),
                    record: serde_json::json!({"files": vec!["f".repeat(120); 9]}),
                },
                store: vec![],
                content_sha: None,
            })
            .collect();
        write_result(&layout.chunk_result("p", &c.class, &c.id), &header, &results).unwrap();
    }
    let t_results = t.elapsed().as_secs_f64();
    proof.inputs.clear();
    let ctx = PhaseCtx {
        layout: &layout,
        phase: "p",
        manifest: &m,
        build: "b",
        science_text: "",
        shas: &shas,
        rss_guard_mb: 1e9,
        proof: &proof,
        delete_corrupt: false,
    };
    let mut cache = VerifyCache::default();
    let mut scans = Vec::new();
    for _ in 0..4 {
        let t = Instant::now();
        let s = scan(&ctx, &mut cache, None).unwrap();
        scans.push(t.elapsed().as_secs_f64());
        assert_eq!(s.verified.len(), done);
        assert_eq!(s.items.len(), n - done);
    }
    eprintln!(
        "SCALE units {n} done {done}: chunks {t_chunks:.2} s, manifest write {t_write:.2} s read {t_read:.2} s \
         {manifest_mb:.1} MB, results written {t_results:.2} s, scans {scans:.3?} s, rss after plan {rss_plan:.0} MB, \
         at the end {:.0} MB",
        rss_mb()
    );
}

/// Seconds and resident memory of one JSON-lines file held as text and as parsed lines, the way a unit of the
/// `groups` backend reads the frozen group files of its class. The file is named by `DRIVE_JSONL`.
#[test]
#[ignore]
fn memory_of_a_parsed_group_file() {
    let path = std::env::var("DRIVE_JSONL").expect("DRIVE_JSONL names a JSON-lines file");
    let before = rss_mb();
    let t = Instant::now();
    let text = std::fs::read_to_string(&path).unwrap();
    let with_text = rss_mb();
    let lines: Vec<serde_json::Value> = text.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    let seconds = t.elapsed().as_secs_f64();
    eprintln!(
        "PARSED {path}: {:.1} MB of text, {} lines, {seconds:.2} s, resident {before:.0} MB before, {with_text:.0} MB \
         with the text, {:.0} MB with text and lines",
        text.len() as f64 / 1e6,
        lines.len(),
        rss_mb()
    );
}
