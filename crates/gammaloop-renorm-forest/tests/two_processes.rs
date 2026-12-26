//! Two real deliveries of one graph by two processes:
//! the same class driven in two runs (two driver and worker processes) gives
//! records of other bytes (timings) that are the same result by content
//! (`backend::same_record`), and a changed value is not.

use std::path::{Path, PathBuf};
use std::process::Command;

const MODEL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json"
);

fn run(dir: &Path) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    std::fs::write(dir.join("classes.txt"), "G G\n").unwrap();
    std::fs::write(dir.join("empty.json"), "[]").unwrap();
    let cfg = format!(
        "[run]\ntarget_chunk_s = 60.0\n[inputs]\nfrozen_model = \"{MODEL}\"\nclasses = \"{}\"\nempty_classes = \"{}\"\n[workers]\nper_node = 1\nnuma = \"off\"\n[stop_rule]\noff = \"a test\"\n[predictions]\nunknown_rss_mb = 4000.0\n[admission]\nunknown_rss_mb = 4000.0\n[backend]\nname = \"forest\"\nport_model = \"sm_one_family\"\nclass_list = \"subset\"\nsubset_reason = \"two deliveries of one small class\"\npredicted_s = 5.0\npredicted_rss_mb = 500.0\n",
        dir.join("classes.txt").display(),
        dir.join("empty.json").display()
    );
    std::fs::write(dir.join("c.toml"), cfg).unwrap();
    let r = dir.join("run");
    let bin = env!("CARGO_BIN_EXE_gammaloop-renorm-forest");
    for args in [
        vec![
            "plan",
            "--config",
            dir.join("c.toml").to_str().unwrap(),
            "--run",
            r.to_str().unwrap(),
        ],
        vec!["drive", "--run", r.to_str().unwrap()],
    ] {
        let o = Command::new(bin)
            .args(&args)
            .env("GAMMALOOP_SCHEMA_PATH", r.join("schemas"))
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "{args:?}: {}{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        );
    }
    r.join("merged/o1/outputs/forest_run/G_G")
}

#[test]
#[ignore = "two forest drives (generation and the forest of a class): over 60 s in a debug build"]
fn two_processes_deliver_the_same_result_in_other_bytes() {
    gammalooprs::initialisation::initialise().unwrap();
    let t = tempfile::tempdir().unwrap();
    let (a, b) = (run(&t.path().join("a")), run(&t.path().join("b")));
    let mut compared = 0;
    let mut other_bytes = 0;
    for e in std::fs::read_dir(&a).unwrap().flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if name == "graphs.json" {
            continue;
        }
        let (x, y) = (
            std::fs::read(e.path()).unwrap(),
            std::fs::read(b.join(&name)).unwrap(),
        );
        other_bytes += usize::from(x != y);
        let (rx, ry): (serde_json::Value, serde_json::Value) = (
            serde_json::from_slice(&x).unwrap(),
            serde_json::from_slice(&y).unwrap(),
        );
        assert!(
            gammaloop_renorm_forest::backend::same_record(&rx, &ry).unwrap(),
            "{name}: not the same result"
        );
        // a planted change of one key's value is not the same result
        let mut planted = ry.clone();
        if let Some((k, v)) = planted["keys"]
            .as_object()
            .and_then(|m| m.iter().next().map(|(k, v)| (k.clone(), v.clone())))
        {
            planted["keys"][&k] = serde_json::json!(format!("2*({})", v.as_str().unwrap()));
            assert!(!gammaloop_renorm_forest::backend::same_record(&rx, &planted).unwrap());
        }
        compared += 1;
    }
    assert!(compared > 0);
    assert!(
        other_bytes > 0,
        "the two processes wrote byte-equal records (timings?)"
    );
}
