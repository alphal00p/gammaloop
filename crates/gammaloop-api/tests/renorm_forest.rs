//! `gammaloop renorm` with the forest back-end: order 1 of two one-graph
//! classes and one class without a graph, end to end through the command;
//! the exit status says what happened and nothing is written outside the run
//! directory.

use std::path::Path;
use std::process::Command;

const MODEL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json"
);

const CONFIG: &str = r#"
[run]
target_chunk_s = 60.0
[inputs]
frozen_model = "MODEL"
classes = "CLASSES"
empty_classes = "EMPTY"
[workers]
per_node = 2
numa = "off"
[limits]
status_interval_s = 1.0
[stop_rule]
off = "a test: every unit is needed"
[predictions]
unknown_rss_mb = 4000.0
[admission]
unknown_rss_mb = 4000.0
[backend]
name = "forest"
port_model = "sm_one_family"
class_list = "subset"
subset_reason = "a test of the command: three small classes"
predicted_s = 5.0
predicted_rss_mb = 500.0
"#;

fn run(dir: &Path, home: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .arg("-n")
        .arg("-s")
        .arg(dir.join("state"))
        .arg("renorm")
        .args(args)
        .current_dir(dir)
        .env("HOME", home)
        .env("XDG_CONFIG_HOME", home.join(".config"))
        .env_remove("GAMMALOOP_SCHEMA_PATH")
        .output()
        .unwrap()
}

/// Plans a run of the classes `gh_G src_G`, `gh_G gh_G src_gh_G` (one graph
/// each) and `B gh_B src_B` (no graph), with the proofs `proofs` (JSON).
fn setup(dir: &Path, home: &Path, proofs: &str) -> String {
    std::fs::create_dir_all(dir).unwrap();
    let classes = dir.join("classes.txt");
    std::fs::write(&classes, "gh_G src_G\ngh_G gh_G src_gh_G\nB gh_B src_B\n").unwrap();
    let empty = dir.join("empty_classes.json");
    std::fs::write(&empty, proofs).unwrap();
    let cfg = dir.join("c.toml");
    std::fs::write(
        &cfg,
        CONFIG
            .replace("MODEL", MODEL)
            .replace("CLASSES", classes.to_str().unwrap())
            .replace("EMPTY", empty.to_str().unwrap()),
    )
    .unwrap();
    let r = dir.join("run");
    let o = run(
        dir,
        home,
        &[
            "plan",
            "--config",
            cfg.to_str().unwrap(),
            "--run",
            r.to_str().unwrap(),
        ],
    );
    assert!(
        o.status.success(),
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    r.to_string_lossy().into_owned()
}

const PROOF: &str = r#"[{"accepted": true, "fields": ["B", "gh_B", "src_B"],
  "proof": "no one-loop graph exists at multiplet level (a test's proof)"}]"#;

// minutes with a debug binary (generation and the forest in the workers): run
// in the gate with `--run-ignored only`
#[test]
#[ignore]
fn renorm_drives_the_forest_and_exits_with_its_status() {
    let outside = tempfile::tempdir().unwrap();
    let home = outside.path().join("home");
    std::fs::create_dir_all(&home).unwrap();
    let work = tempfile::tempdir().unwrap();

    // complete: 0, the empty class accepted by its proof; merge: 0
    let d = work.path().join("ok");
    let r = setup(&d, &home, PROOF);
    let o = run(&d, &home, &["drive", "--run", &r]);
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    let b: serde_json::Value = serde_json::from_slice(
        &std::fs::read(Path::new(&r).join("merged/o1/barrier.json")).unwrap(),
    )
    .unwrap();
    let text = b.to_string();
    assert!(text.contains("empty_classes_proved"), "{text}");
    assert!(
        text.contains("a test's proof"),
        "the proof is named: {text}"
    );
    for class in ["gh_G_src_G", "gh_G_gh_G_src_gh_G"] {
        assert!(
            Path::new(&r)
                .join("merged/o1/outputs/forest_run")
                .join(class)
                .join("00000.json")
                .is_file(),
            "{class}"
        );
    }
    assert_eq!(
        run(&d, &home, &["merge", "--run", &r]).status.code(),
        Some(0)
    );

    // the class without a graph and without its proof: stopped by name, 4
    let d = work.path().join("noproof");
    let r = setup(&d, &home, "[]");
    let o = run(&d, &home, &["drive", "--run", &r]);
    assert_eq!(o.status.code(), Some(4));
    let out = String::from_utf8_lossy(&o.stdout);
    let last = out.lines().last().unwrap_or("");
    assert!(last.contains("empty_classes_proved"), "{last}");

    // nothing written in the home directory
    let mut left = Vec::new();
    let mut stack = vec![home.clone()];
    while let Some(p) = stack.pop() {
        for e in std::fs::read_dir(&p).unwrap().flatten() {
            if e.path().is_dir() {
                stack.push(e.path());
            } else {
                left.push(e.path());
            }
        }
    }
    assert!(
        left.is_empty(),
        "written outside the run directory: {left:?}"
    );
}
