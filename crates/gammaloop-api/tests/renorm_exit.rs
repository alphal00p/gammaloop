//! `gammaloop renorm` outside the interactive session exits with the status
//! of its subcommand, and writes nothing outside its run directory.

use std::path::Path;
use std::process::Command;

const BASE: &str = r#"
[run]
target_chunk_s = 0.05
[workers]
per_node = 2
numa = "off"
[limits]
status_interval_s = 1.0
[stop_rule]
STOP
[backend]
name = "synthetic"
seed = 3
EXTRA
[[backend.phases]]
id = "p"
order = 1
[[backend.classes]]
phase = "p"
name = "A"
units = 20
stratum = "a"
time_ms = 60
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

fn setup(dir: &Path, home: &Path, stop: &str, extra: &str) -> String {
    let cfg = dir.join("c.toml");
    std::fs::write(&cfg, BASE.replace("STOP", stop).replace("EXTRA", extra)).unwrap();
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
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    r.to_string_lossy().into_owned()
}

// over 60 s with a debug binary (every process hashes its executable of several GB): run in the
// gate with `--run-ignored only`
#[test]
#[ignore]
fn renorm_exits_with_the_status_of_its_subcommand() {
    let outside = tempfile::tempdir().unwrap();
    let home = outside.path().join("home");
    std::fs::create_dir_all(&home).unwrap();
    let work = tempfile::tempdir().unwrap();

    // complete: 0; merge of a complete run: 0
    let d = work.path().join("ok");
    std::fs::create_dir_all(&d).unwrap();
    let r = setup(&d, &home, "off = \"test\"", "");
    assert_eq!(
        run(&d, &home, &["drive", "--run", &r]).status.code(),
        Some(0)
    );
    assert_eq!(
        run(&d, &home, &["merge", "--run", &r]).status.code(),
        Some(0)
    );
    // merge after damage: 2
    let res = Path::new(&r).join("results/p/A");
    let f = std::fs::read_dir(&res)
        .unwrap()
        .next()
        .unwrap()
        .unwrap()
        .path();
    let mut b = std::fs::read(&f).unwrap();
    let i = b.len() / 2;
    b[i] ^= 1;
    std::fs::write(&f, b).unwrap();
    assert_eq!(
        run(&d, &home, &["merge", "--run", &r]).status.code(),
        Some(2)
    );

    // stopped by the stop rule: 3
    let d = work.path().join("stop");
    std::fs::create_dir_all(&d).unwrap();
    let r = setup(&d, &home, "budget_s = { a = 0.01 }", "");
    assert_eq!(
        run(&d, &home, &["drive", "--run", &r]).status.code(),
        Some(3)
    );

    // stopped by name (a failing barrier check): 4
    let d = work.path().join("fail");
    std::fs::create_dir_all(&d).unwrap();
    let r = setup(&d, &home, "off = \"test\"", "barrier_fail = \"C2\"");
    assert_eq!(
        run(&d, &home, &["drive", "--run", &r]).status.code(),
        Some(4)
    );

    // an error: 1
    assert_eq!(run(&d, &home, &["nonsense"]).status.code(), Some(1));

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
