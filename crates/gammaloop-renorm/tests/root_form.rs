//! The run's root at the command line's boundary (the condition of run control's checks split for its merge with
//! the driver): `drive --run` and a direct `worker --run` take the root in its one spelling (absolute, normalised),
//! or refuse it BY NAME before any run data is opened or any work dispatched. Both routes with a relative root, a
//! spelling that is not plain and a link at the root's name: the named refusal and the run directory untouched; a
//! valid absolute root under a parent that can be searched but not read: driven to its end (its workers started
//! with `worker --run` and the same bytes), and a direct worker opens it.

mod common;

use std::ffi::OsString;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

use common::*;

/// The command line `args` from the directory `cwd`, standard input empty.
fn cli(args: &[OsString], cwd: &Path) -> Output {
    Command::new(bin())
        .args(args)
        .current_dir(cwd)
        .stdin(Stdio::null())
        .output()
        .unwrap()
}

/// The two routes with the root `root`.
fn routes(root: &str) -> [(&'static str, Vec<OsString>); 2] {
    let o = |v: &[&str]| v.iter().map(OsString::from).collect::<Vec<_>>();
    [
        ("drive", o(&["drive", "--run", root])),
        ("worker", o(&["worker", "--run", root, "--node", "0", "--worker", "0"])),
    ]
}

/// Every entry below `dir` (no link followed) with its kind and length.
fn listing(dir: &Path) -> Vec<(PathBuf, bool, u64)> {
    let mut out = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            let m = std::fs::symlink_metadata(&p).unwrap();
            out.push((p.clone(), m.is_dir(), m.len()));
            if m.is_dir() {
                stack.push(p);
            }
        }
    }
    out.sort();
    out
}

#[test]
fn both_routes_refuse_a_root_not_in_its_one_form_before_anything_is_opened() {
    let d = tempfile::tempdir().unwrap();
    let parent = d.path().join("parent");
    let run = make_run(&parent.join("run"), &config("", "", ""));
    let link = d.path().join("link");
    std::os::unix::fs::symlink(&run, &link).unwrap();
    let r = run.display().to_string();
    let p = parent.display().to_string();
    let before = listing(&run);
    // (the spelling, the directory the command runs from, the refusal's name)
    let cases: Vec<(String, &Path, &str)> = vec![
        ("run".into(), parent.as_path(), "RootForm"),
        ("./run".into(), parent.as_path(), "RootForm"),
        (format!("{r}/"), d.path(), "RootForm"),
        (format!("{r}/."), d.path(), "RootForm"),
        (format!("{p}//run"), d.path(), "RootForm"),
        (format!("{p}/./run"), d.path(), "RootForm"),
        (format!("{r}/../run"), d.path(), "RootForm"),
        (link.display().to_string(), d.path(), "RootUnreadable"),
    ];
    let mut failed = Vec::new();
    for (root, cwd, name) in &cases {
        for (route, args) in routes(root) {
            let o = cli(&args, cwd);
            let err = String::from_utf8_lossy(&o.stderr);
            println!("{route} --run {root:?}: {:?} {}", o.status.code(), err.trim());
            if o.status.code() != Some(1) || !err.contains(&format!("REFUSED [{name}]")) || !o.stdout.is_empty() {
                failed.push(format!("{route} --run {root:?}: {:?} {err}", o.status.code()));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
    assert_eq!(listing(&run), before, "a refused root's run directory was written");
}

#[test]
fn a_root_under_a_search_only_parent_is_driven_and_opened_by_a_worker() {
    let d = tempfile::tempdir().unwrap();
    let parent = d.path().join("parent");
    let run = make_run(&parent.join("run"), &config("", "", ""));
    let root = run.display().to_string();
    std::fs::set_permissions(&parent, std::fs::Permissions::from_mode(0o111)).unwrap();
    let outs: Vec<(&str, Output)> = routes(&root).into_iter().map(|(route, args)| (route, cli(&args, d.path()))).collect();
    std::fs::set_permissions(&parent, std::fs::Permissions::from_mode(0o755)).unwrap();
    let (_, drive) = &outs[0];
    assert!(
        drive.status.success(),
        "drive: {:?} {}\n{}",
        drive.status,
        String::from_utf8_lossy(&drive.stdout),
        String::from_utf8_lossy(&drive.stderr)
    );
    assert!(String::from_utf8_lossy(&drive.stdout).contains("\"complete\""));
    let (_, worker) = &outs[1];
    let said = String::from_utf8_lossy(&worker.stdout);
    assert!(
        worker.status.success() && said.contains("\"ready\""),
        "worker: {:?} {said}\n{}",
        worker.status,
        String::from_utf8_lossy(&worker.stderr)
    );
}
