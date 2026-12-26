//! The minimal series for the direct runs: a failed start of a worker never records an environment value. A value
//! planted in the environment (a fake value, never the licence) must not appear in the error, the events, the
//! drive's output or any file of the run; a positive control shows that the check fires on a text that does hold
//! the value.
//!
//! The licence never enters a child of these tests: each child's environment is set here, every `SYMBOLICA_*`
//! variable of this process taken out and the licence variable set to a made-up value, which the checks also look
//! for. No diagnostic prints an error text, an output or a value: only the expected prefix and executable, and
//! the NAMES of what was found. No `Debug` of a `Command`, an environment or a spawn error.

mod common;

use std::ffi::OsString;
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::*;

/// A planted value (fake), passed to the worker by name as a licence would be.
const SECRET: &str = "planted-fake-value-31c7e9a0";

/// The made-up value of the licence variable in every child of these tests: never the inherited licence.
const NOT_A_LICENCE: &str = "not-a-licence";

/// A planted PARENT marker (fake): the value of the licence variable, and of another `SYMBOLICA_*` variable, in the
/// environment of the process that starts the planner. It must never reach the planner.
const PARENT_MARKER: &str = "planted-parent-marker-8e41c2d7";

/// The values the checks look for, by the name a diagnostic gives them (a diagnostic prints the name only).
const PLANTED: [(&str, &str); 3] = [
    ("the planted value", SECRET),
    ("the made-up licence value", NOT_A_LICENCE),
    ("the parent marker", PARENT_MARKER),
];

/// The variables whose explicit assignment (`NAME=`) must not appear in an error: the driver's own, the planted ones,
/// and the `SYMBOLICA_*` variables the driver forwards to its workers.
const FORBIDDEN_NAMES: [&str; 7] = [
    "GAMMALOOP_RENORM_OOM_SCORE_ADJ",
    "GAMMALOOP_RENORM_DRIVER_PID",
    "GAMMALOOP_SCHEMA_PATH",
    "GAMMALOOP_TEST_SECRET",
    "SYMBOLICA_LICENSE",
    "SYMBOLICA_HIDE_BANNER",
    "SYMBOLICA_G5_PARENT_MARKER",
];

/// The names of the planted values that `text` holds (empty: none).
fn leaked(text: &str) -> Vec<&'static str> {
    PLANTED.iter().filter(|(_, v)| text.contains(v)).map(|(n, _)| *n).collect()
}

/// The forbidden names that occur in `text` as an explicit assignment `NAME=`.
fn assigned(text: &str) -> Vec<&'static str> {
    FORBIDDEN_NAMES.iter().copied().filter(|n| text.contains(&format!("{n}="))).collect()
}

/// Every file under `root` (links not followed) whose bytes hold a planted value.
fn files_holding(root: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(d) = stack.pop() {
        let Ok(rd) = std::fs::read_dir(&d) else { continue };
        for e in rd.flatten() {
            let Ok(t) = e.file_type() else { continue };
            if t.is_dir() {
                stack.push(e.path());
            } else if t.is_file()
                && std::fs::read(e.path()).is_ok_and(|b| {
                    PLANTED.iter().any(|(_, v)| b.windows(v.len()).any(|w| w == v.as_bytes()))
                })
            {
                out.push(e.path());
            }
        }
    }
    out
}

/// The `SYMBOLICA_*` variables of this process (by name): each is taken out of every child's environment.
fn symbolica_names() -> Vec<OsString> {
    std::env::vars_os().map(|(k, _)| k).filter(|k| k.as_bytes().starts_with(b"SYMBOLICA_")).collect()
}

/// A child's environment as these tests set it: the `SYMBOLICA_*` variables of this process taken out, then the
/// licence variable set to the made-up value and the banner hidden.
fn scope(c: &mut Command) -> &mut Command {
    for k in symbolica_names() {
        c.env_remove(k);
    }
    c.env("SYMBOLICA_LICENSE", NOT_A_LICENCE).env("SYMBOLICA_HIDE_BANNER", "1")
}

/// The reason of the drive's last output line when that line is a failed status (`None` otherwise); nothing is
/// printed (`common::failed_reason` prints the line and the drive's error output when it fails).
fn failed_reason_quiet(o: &std::process::Output) -> Option<String> {
    let out = String::from_utf8_lossy(&o.stdout);
    let v: serde_json::Value = serde_json::from_str(out.lines().last()?).ok()?;
    (v["status"] == "failed").then(|| v["reason"].as_str().unwrap_or("").to_owned())
}

/// The positive control: the checks fire on texts that hold a planted value or an assignment, and stay silent on a
/// clean error; the file walk finds a file that holds a value; a child's environment as set by [`scope`] holds the
/// made-up licence value and none of this process's `SYMBOLICA_*` values.
#[test]
fn the_check_fires_on_a_text_that_holds_the_planted_value() {
    let dirty = format!(
        "spawning [\"/bin/true\"] GAMMALOOP_TEST_SECRET=\"{SECRET}\" SYMBOLICA_LICENSE=\"{NOT_A_LICENCE}\" SYMBOLICA_G5_PARENT_MARKER=\"{PARENT_MARKER}\""
    );
    assert_eq!(leaked(&dirty), vec!["the planted value", "the made-up licence value", "the parent marker"]);
    assert_eq!(assigned(&dirty), vec!["GAMMALOOP_TEST_SECRET", "SYMBOLICA_LICENSE", "SYMBOLICA_G5_PARENT_MARKER"]);
    let clean = "spawning [\"/bin/true\"]: No such file or directory (os error 2)";
    assert!(leaked(clean).is_empty() && assigned(clean).is_empty());
    let d = tempfile::tempdir().unwrap();
    std::fs::create_dir_all(d.path().join("a/b")).unwrap();
    std::fs::write(d.path().join("a/b/f"), format!("x {SECRET} y")).unwrap();
    std::fs::write(d.path().join("a/g"), format!("x {NOT_A_LICENCE} y")).unwrap();
    std::fs::write(d.path().join("a/h"), format!("x {PARENT_MARKER} y")).unwrap();
    let mut found = files_holding(d.path());
    found.sort();
    assert_eq!(found, vec![d.path().join("a/b/f"), d.path().join("a/g"), d.path().join("a/h")]);
    let mut c = Command::new("/bin/true");
    scope(&mut c);
    let envs: Vec<(OsString, Option<OsString>)> =
        c.get_envs().map(|(k, v)| (k.to_owned(), v.map(|v| v.to_owned()))).collect();
    let value = |name: &str| envs.iter().find(|(k, _)| k == name).map(|(_, v)| v.clone());
    assert!(value("SYMBOLICA_LICENSE") == Some(Some(NOT_A_LICENCE.into())), "the child's licence variable is not the made-up value");
    for k in symbolica_names() {
        let set = envs.iter().find(|(n, _)| *n == k).map(|(_, v)| v.clone());
        let named = k.to_string_lossy();
        assert!(
            set == Some(None) || named == "SYMBOLICA_LICENSE" || named == "SYMBOLICA_HIDE_BANNER",
            "{named} of this process is not taken out of the child's environment"
        );
    }
    // the abort marker is found in either stream of a child's output, and only there
    use std::os::unix::process::ExitStatusExt;
    let output = |out: &str, err: &str| std::process::Output {
        status: std::process::ExitStatus::from_raw(0),
        stdout: out.as_bytes().to_vec(),
        stderr: err.as_bytes().to_vec(),
    };
    assert!(holds_abort(&output(&format!("x {RESTRICTED_ABORT} y"), "")));
    assert!(holds_abort(&output("", &format!("x\n{RESTRICTED_ABORT}\n"))));
    assert!(!holds_abort(&output("Cannot start another thread", "restricted Symbolica thread")));
}

/// The worker spawn of the driver (its error `spawning {argv:?}: {os error}`): a worker program that cannot be
/// executed, the planted value passed to it by name (`workers.pass_env`); `workers.memory = "none"` so that the
/// program is the spawn's own (under the default slice, `systemd-run --scope` is spawned and fails later). The
/// driver's environment is set by [`scope`]: it forwards the made-up licence value to its worker. So is the
/// planner's, which makes the run (`make_run_with`): its failure prints its status only, and its output may hold no
/// planted value either.
#[test]
fn a_failed_worker_spawn_holds_no_environment_value() {
    use std::os::unix::fs::PermissionsExt;
    let d = tempfile::tempdir().unwrap();
    let w = d.path().join("worker-copy");
    std::fs::copy(bin(), &w).unwrap();
    std::fs::set_permissions(&w, std::fs::Permissions::from_mode(0o644)).unwrap();
    let c = config("", "", "").replace(
        "[workers]\n",
        &format!(
            "[workers]\nmemory = \"none\"\ncommand = [\"{}\", \"worker\"]\npass_env = [\"GAMMALOOP_TEST_SECRET\"]\n",
            w.display()
        ),
    );
    let (run, plan) = make_run_with(&d.path().join("run"), &c, |p| {
        scope(p);
    });
    assert_eq!(leaked(&String::from_utf8_lossy(&plan.stdout)), Vec::<&str>::new(), "in the planner's output (not printed)");
    assert_eq!(leaked(&String::from_utf8_lossy(&plan.stderr)), Vec::<&str>::new(), "in the planner's error output (not printed)");
    let o = spawn_drive_with(&run, 0, |c| {
        scope(c).env("GAMMALOOP_TEST_SECRET", SECRET);
    })
    .wait_with_output()
    .unwrap();
    abort_marker_only(&o);
    assert!(!o.status.success(), "the drive succeeded with a worker that cannot be executed");
    let why = failed_reason_quiet(&o).expect("the drive's last output line is not a failed status (not printed)");
    // the error path was taken, its prefix and executable pinned; no explicit assignment (a Command's Debug prints
    // its variables as NAME="value"); no planted value
    let prefix = format!("spawning [{:?}", w.display().to_string());
    assert!(why.contains(&prefix), "the reason does not hold the expected prefix and executable {prefix} (reason not printed)");
    assert_eq!(assigned(&why), Vec::<&str>::new(), "explicit assignments of these names in the reason (reason not printed)");
    assert_eq!(leaked(&why), Vec::<&str>::new(), "in the reason (reason not printed)");
    assert!(!events(&run, "worker_failure").is_empty(), "no worker_failure event");
    assert_eq!(leaked(&String::from_utf8_lossy(&o.stdout)), Vec::<&str>::new(), "in the drive's output (not printed)");
    assert_eq!(leaked(&String::from_utf8_lossy(&o.stderr)), Vec::<&str>::new(), "in the drive's error output (not printed)");
    assert_eq!(files_holding(&run), Vec::<PathBuf>::new(), "a planted value in a file of the run");
}

/// The driver's search of the worker command (`resolve_exe`), in a CHILD process of this test binary whose `PATH`
/// is a directory whose name holds the planted value (a controlled search path) and whose environment is set by
/// [`scope`]: the error names the command and nothing of the search path.
#[test]
fn a_worker_command_not_found_holds_no_environment_value() {
    let d = tempfile::tempdir().unwrap();
    let marked = d.path().join(SECRET);
    std::fs::create_dir_all(&marked).unwrap();
    let mut c = Command::new(std::env::current_exe().unwrap());
    c.args(["--exact", "inner_worker_command_lookup", "--ignored", "--nocapture", "--test-threads", "1"]);
    let o = scope(&mut c)
        .env("PATH", &marked)
        .output()
        .unwrap_or_else(|e| panic!("starting the child failed: {}", e.kind()));
    abort_marker_only(&o);
    assert!(o.status.success(), "the child failed ({}; its output is not printed)", o.status);
    let out = String::from_utf8_lossy(&o.stdout).into_owned();
    let a = out.find("<<<ERROR-TEXT>>>").expect("no error text in the child's output (not printed)") + "<<<ERROR-TEXT>>>".len();
    let b = out[a..].find("<<<END>>>").expect("no end of the error text (not printed)") + a;
    let text = &out[a..b];
    let prefix = "worker command \"gamma5-no-such-worker-command\" not found";
    assert!(text.starts_with(prefix), "the error does not start with {prefix} (error not printed)");
    assert_eq!(leaked(text), Vec::<&str>::new(), "the search path in the error (error not printed)");
}

#[test]
#[ignore = "run by a_worker_command_not_found_holds_no_environment_value in a child process"]
fn inner_worker_command_lookup() {
    let e = gammaloop_renorm::driver::resolve_exe("gamma5-no-such-worker-command").unwrap_err();
    println!("<<<ERROR-TEXT>>>{e:#}<<<END>>>");
}

/// The planner of the worker test (`make_run_with` with [`scope`]), started from a CHILD process of this test binary
/// whose own environment holds a planted PARENT marker, as the licence variable and as another `SYMBOLICA_*` variable
/// (a fake value; no process-wide `set_var`). The child reports a verdict of names and booleans, never a value: the
/// planner's environment as set (the made-up licence value, the marker variable taken out), a real child with that
/// environment (no marker; the made-up value) beside an unscoped one (the marker: the check fires), and the plan's
/// output and files (no planted value).
#[test]
fn the_planner_gets_the_scoped_environment_not_the_parents() {
    let d = tempfile::tempdir().unwrap();
    let mut c = Command::new(std::env::current_exe().unwrap());
    c.args(["--exact", "inner_planner_environment", "--ignored", "--nocapture", "--test-threads", "1"]);
    let o = scope(&mut c)
        .env("SYMBOLICA_LICENSE", PARENT_MARKER)
        .env("SYMBOLICA_G5_PARENT_MARKER", PARENT_MARKER)
        .env("GAMMALOOP_TEST_DIR", d.path())
        .output()
        .unwrap_or_else(|e| panic!("starting the child failed: {}", e.kind()));
    abort_marker_only(&o);
    assert!(o.status.success(), "the child failed ({}; its output is not printed)", o.status);
    let out = String::from_utf8_lossy(&o.stdout);
    let a = out.find("<<<VERDICT>>>").expect("no verdict in the child's output (not printed)") + "<<<VERDICT>>>".len();
    let b = out[a..].find("<<<END>>>").expect("no end of the verdict (not printed)") + a;
    let verdict = out[a..b].trim();
    let want = "planted=true scoped=true real=true control=true clean=true";
    assert_eq!(verdict, want, "the child's verdict (names and booleans only)");
}

#[test]
#[ignore = "run by the_planner_gets_the_scoped_environment_not_the_parents in a child process"]
fn inner_planner_environment() {
    let dir = std::path::PathBuf::from(std::env::var_os("GAMMALOOP_TEST_DIR").expect("run by its outer test"));
    let marker = |name: &str| std::env::var_os(name).is_some_and(|v| v == PARENT_MARKER);
    let planted = marker("SYMBOLICA_LICENSE") && marker("SYMBOLICA_G5_PARENT_MARKER");
    let mut envs: Vec<(OsString, Option<OsString>)> = Vec::new();
    let (run, plan) = make_run_with(&dir.join("run"), &config("", "", ""), |p| {
        scope(p);
        envs = p.get_envs().map(|(k, v)| (k.to_owned(), v.map(|v| v.to_owned()))).collect();
    });
    let value = |name: &str| envs.iter().find(|(k, _)| k == name).map(|(_, v)| v.clone());
    let scoped = value("SYMBOLICA_LICENSE") == Some(Some(NOT_A_LICENCE.into()))
        && value("SYMBOLICA_G5_PARENT_MARKER") == Some(None);
    let holds = |b: &[u8], v: &str| b.windows(v.len()).any(|w| w == v.as_bytes());
    let env_of = |scoped: bool| {
        let mut c = Command::new("/usr/bin/env");
        if scoped {
            scope(&mut c);
        }
        c.output().unwrap_or_else(|e| panic!("starting env failed: {}", e.kind())).stdout
    };
    let (child, unscoped) = (env_of(true), env_of(false));
    let real = !holds(&child, PARENT_MARKER) && holds(&child, &format!("SYMBOLICA_LICENSE={NOT_A_LICENCE}\n"));
    let control = holds(&unscoped, PARENT_MARKER);
    let clean = leaked(&String::from_utf8_lossy(&plan.stdout)).is_empty()
        && leaked(&String::from_utf8_lossy(&plan.stderr)).is_empty()
        && files_holding(&run).is_empty();
    println!("<<<VERDICT>>> planted={planted} scoped={scoped} real={real} control={control} clean={clean} <<<END>>>");
}
