//! The barrier's memory does not grow with the records: 100
//! units whose results carry 512 KiB of record each (50 MiB in all) are
//! driven to `complete` by a driver held under a memory ceiling of 40 MiB. The
//! results are held as light copies and their rows read again one result file
//! at a time; a driver that held the results would be killed by the ceiling.

mod common;
use common::*;

#[test]
fn the_barrier_holds_one_result_file_not_all_records() {
    let mut c = config("", "", "");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str(
        r#"
[[backend.phases]]
id = "o1.S"
order = 1
[[backend.classes]]
phase = "o1.S"
name = "R"
units = 100
stratum = "r"
time_ms = 5
record_kb = 512
"#,
    );
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &c);
    let o = std::process::Command::new("systemd-run")
        .args([
            "--user",
            "--scope",
            "--quiet",
            "--collect",
            "-p",
            "MemoryMax=40M",
            "-p",
            "MemorySwapMax=0",
        ])
        .arg(bin())
        .args(["drive", "--run"])
        .arg(&run)
        .output()
        .unwrap();
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert_eq!(records(&run).len(), 100);
    // the records were written: the results hold them (about 50 MiB on disk)
    let bytes: u64 = walk(&run.join("results"))
        .iter()
        .map(|p| p.metadata().unwrap().len())
        .sum();
    assert!(bytes > 45 * 1024 * 1024, "{bytes}");
}

fn walk(p: &std::path::Path) -> Vec<std::path::PathBuf> {
    let mut out = Vec::new();
    for e in std::fs::read_dir(p).unwrap().flatten() {
        if e.path().is_dir() {
            out.extend(walk(&e.path()));
        } else {
            out.push(e.path());
        }
    }
    out
}
