//! The minimal series for the direct runs, with the corrections of the same day: a failed start of the engine
//! (`groups::EngineRun::run`) or of a tool (`multiplet::run_tool`) names its prefix and its executable and nothing
//! of the environment. Both inherit the worker's environment (the licence reaches the engine that way) and set four
//! constants explicitly (a `Command`'s `Debug` prints those as `NAME="value"`). Each check runs in a CHILD process
//! of this test binary whose own environment holds the planted value (a fake value, never the licence): no
//! process-wide `set_var`. The positive control shows the check fires on a text that holds it.
//!
//! The licence never enters a child of these tests: each child's environment is set here, every `SYMBOLICA_*`
//! variable of this process taken out and the licence variable set to a made-up value, which the checks also look
//! for. No diagnostic prints an error text, an output or a value: only the expected prefix and executable, and the
//! NAMES of what was found. No `Debug` of a `Command`, an environment or a spawn error.

use std::ffi::OsString;
use std::os::unix::ffi::OsStrExt;
use std::path::Path;
use std::process::Command;

const SECRET: &str = "planted-fake-value-5d2b8f14";
/// The made-up value of the licence variable in every child of these tests: never the inherited licence.
const NOT_A_LICENCE: &str = "not-a-licence";
/// The constants the production commands set explicitly, the licence variable the engine inherits, and the planted
/// variable: none of them may appear as an assignment in an error.
const EXPLICIT: [&str; 6] = [
    "SYMBOLICA_HIDE_BANNER",
    "RAYON_NUM_THREADS",
    "MALLOC_MMAP_THRESHOLD_",
    "MALLOC_TRIM_THRESHOLD_",
    "SYMBOLICA_LICENSE",
    "GAMMALOOP_TEST_SECRET",
];
const BEGIN: &str = "<<<ERROR-TEXT>>>";
/// Symbolica's fixed abort when a process cannot start another restricted thread (an attempt that shows it has NO
/// RESULT).
const RESTRICTED_ABORT: &str = "Cannot start another restricted Symbolica thread";
const END: &str = "<<<END>>>";

/// The problems of an error text, by name (never a value): a planted value, an explicit assignment, another prefix
/// or executable.
fn problems(text: &str, prefix: &str) -> Vec<String> {
    let mut out = Vec::new();
    if text.contains(SECRET) {
        out.push("the planted value".to_owned());
    }
    if text.contains(NOT_A_LICENCE) {
        out.push("the made-up licence value".to_owned());
    }
    for name in EXPLICIT {
        if text.contains(&format!("{name}=")) {
            out.push(format!("an explicit assignment {name}="));
        }
    }
    if !text.starts_with(prefix) {
        out.push(format!("not the prefix {prefix:?}"));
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

/// Runs the ignored test `inner` of this binary in a child process whose environment is set by [`scope`] and holds
/// the planted value and `GAMMALOOP_TEST_DIR = dir`; its error text, between the markers it prints. A failure
/// prints the child's status only, never its output.
fn child_error_text(inner: &str, dir: &Path) -> String {
    let mut c = Command::new(std::env::current_exe().unwrap());
    c.args(["--exact", inner, "--ignored", "--nocapture", "--test-threads", "1"]);
    let o = scope(&mut c)
        .env("GAMMALOOP_TEST_SECRET", SECRET)
        .env("GAMMALOOP_TEST_DIR", dir)
        .output()
        .unwrap_or_else(|e| panic!("starting the child failed: {}", e.kind()));
    // before any ordinary assertion: an abort ends the test with the marker alone, so that the gate's classifier
    // sees an abort, never a failed (killed) test; nothing else of the output is printed
    if holds_abort(&o) {
        panic!("{RESTRICTED_ABORT}");
    }
    assert!(o.status.success(), "the child failed ({}; its output is not printed)", o.status);
    let out = String::from_utf8_lossy(&o.stdout).into_owned();
    let a = out.find(BEGIN).expect("no error text in the child's output (not printed)") + BEGIN.len();
    let b = out[a..].find(END).expect("no end of the error text (not printed)") + a;
    out[a..b].to_owned()
}

/// Whether a child's captured output (either stream) holds Symbolica's restricted-thread abort marker.
fn holds_abort(o: &std::process::Output) -> bool {
    let m = RESTRICTED_ABORT.as_bytes();
    [&o.stdout, &o.stderr].iter().any(|b| b.windows(m.len()).any(|w| w == m))
}

fn child_dir() -> std::path::PathBuf {
    std::path::PathBuf::from(std::env::var_os("GAMMALOOP_TEST_DIR").expect("run by its outer test"))
}

/// The positive control: the check names a planted value, the made-up licence value, an explicit assignment and
/// another prefix in a text that holds them (a text in the form a `Command`'s `Debug` takes, written out here), and
/// nothing in a clean error; a child's environment as set by [`scope`] holds the made-up licence value and none of
/// this process's `SYMBOLICA_*` values.
#[test]
fn the_check_fires_on_a_text_that_holds_the_planted_value() {
    let dirty = format!(
        "starting the engine MALLOC_TRIM_THRESHOLD_=\"68719476736\" GAMMALOOP_TEST_SECRET=\"{SECRET}\" SYMBOLICA_LICENSE=\"{NOT_A_LICENCE}\" \"/bin/true\""
    );
    let p = problems(&dirty, "starting the engine /bin/true");
    assert!(p.iter().any(|x| x == "the planted value"), "{p:?}");
    assert!(p.iter().any(|x| x == "the made-up licence value"), "{p:?}");
    assert!(p.iter().any(|x| x.contains("MALLOC_TRIM_THRESHOLD_=")), "{p:?}");
    assert!(p.iter().any(|x| x.contains("SYMBOLICA_LICENSE=")), "{p:?}");
    assert!(p.iter().any(|x| x.contains("not the prefix")), "{p:?}");
    assert!(problems("starting the engine /bin/true: No such file or directory (os error 2)", "starting the engine /bin/true:").is_empty());
    // with the colon, a longer executable that shares the expected path as a prefix is another executable
    let longer = problems("starting the engine /bin/true2: No such file or directory (os error 2)", "starting the engine /bin/true:");
    assert!(longer.iter().any(|x| x.contains("not the prefix")), "{longer:?}");
    let mut c = Command::new("/bin/true");
    scope(&mut c);
    let envs: Vec<(OsString, Option<OsString>)> =
        c.get_envs().map(|(k, v)| (k.to_owned(), v.map(|v| v.to_owned()))).collect();
    let set = |name: &OsString| envs.iter().find(|(k, _)| k == name).map(|(_, v)| v.clone());
    assert!(
        set(&"SYMBOLICA_LICENSE".into()) == Some(Some(NOT_A_LICENCE.into())),
        "the child's licence variable is not the made-up value"
    );
    for k in symbolica_names() {
        let named = k.to_string_lossy().into_owned();
        assert!(
            set(&k) == Some(None) || named == "SYMBOLICA_LICENSE" || named == "SYMBOLICA_HIDE_BANNER",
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

/// The engine spawn (`groups.rs`, `EngineRun::run`: `starting the engine {argv[0]}`).
#[test]
fn a_failed_engine_spawn_holds_no_environment_value() {
    let d = tempfile::tempdir().unwrap();
    let text = child_error_text("inner_engine_spawn", d.path());
    // the executable exactly: its path and the colon that follows it
    let prefix = format!("starting the engine {}:", d.path().join("no-such-engine").display());
    let p = problems(&text, &prefix);
    assert!(p.is_empty(), "{p:?} (the error is not printed)");
}

#[test]
#[ignore = "run by a_failed_engine_spawn_holds_no_environment_value in a child process"]
fn inner_engine_spawn() {
    let d = child_dir();
    let p = |s: &str| d.join(s);
    let (engine, model, settings, work, dots) = (p("no-such-engine"), p("model"), p("settings"), p("work"), p("dots"));
    let run = gammaloop_renorm_forest::groups::EngineRun {
        run_dir: &d,
        engine: &engine,
        model: &model,
        settings: &settings,
        options: &[],
        wall_limit_s: 60.0,
        work: &work,
        dots: &dots,
        order: 2,
        unit: "G#0",
        group: "G",
        chunk: 0,
        chunks: 1,
        graphs: 1,
        role: "test",
        ledger: p("ledger.jsonl"),
        rss_guard_bytes: None,
        prefix: Vec::new(),
        group_record: true,
    };
    let e = run.run().unwrap_err();
    println!("{BEGIN}{e:#}{END}");
}

/// The tool spawn (`multiplet.rs`, `run_tool`: `starting {argv[0]}`).
#[test]
fn a_failed_tool_spawn_holds_no_environment_value() {
    let d = tempfile::tempdir().unwrap();
    let text = child_error_text("inner_tool_spawn", d.path());
    // the executable exactly: its path and the colon that follows it
    let prefix = format!("starting {}:", d.path().join("no-such-tool").display());
    let p = problems(&text, &prefix);
    assert!(p.is_empty(), "{p:?} (the error is not printed)");
}

#[test]
#[ignore = "run by a_failed_tool_spawn_holds_no_environment_value in a child process"]
fn inner_tool_spawn() {
    let d = child_dir();
    let e = gammaloop_renorm_forest::multiplet::run_tool(&[], &d.join("no-such-tool"), &[], &d.join("tool.log"))
        .unwrap_err();
    println!("{BEGIN}{e:#}{END}");
}
