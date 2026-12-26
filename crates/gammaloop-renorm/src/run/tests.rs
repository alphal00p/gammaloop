//! The tests of `run::dir`: each fails without its rule.
//!
//! A child is this test binary run again in a role (an ignored test of `roles`, which does nothing unless a
//! parent started it), with the run directory as its working directory and a pipe on its descriptor 3: parent
//! and child meet by a line on the pipe; end of file is the child's death. The tests marked `strace` run the
//! child under strace (the gates run them with `--run-ignored`).

use std::cell::Cell;
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, Write};
use std::os::fd::{AsFd, AsRawFd, FromRawFd};
use std::os::unix::fs::symlink;
use std::os::unix::process::{CommandExt, ExitStatusExt};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitStatus, Stdio};
use std::rc::Rc;
use std::sync::mpsc;
use std::time::Duration;

use super::dir::{Dir, Line, LineCounts, Lock, LockState, Read};
use super::fault::{Do, at, at_name, at_run, plan};

const BYTES: &[u8] = b"{\"a\":1}\n";
const CREATE_AT: &str = "a/b/c/r.json";
const LINES_AT: &str = "a/b/c/l.jsonl";
const CHILD: &str = "GAMMALOOP_RENORM_RUN_TESTS_CHILD";

fn tmp() -> tempfile::TempDir {
    tempfile::tempdir().unwrap()
}

fn open(p: &Path) -> Dir {
    match Dir::open(p) {
        Read::Valid(d) => d,
        other => panic!("{other:?}"),
    }
}

/// Every name in `p`, dot names included (std, not the code under test); none when it is not there.
fn names(p: &Path) -> Vec<String> {
    let mut v: Vec<String> = match fs::read_dir(p) {
        Ok(rd) => rd
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect(),
        Err(_) => vec![],
    };
    v.sort();
    v
}

fn errno(e: &eyre::Report) -> Option<i32> {
    e.chain()
        .find_map(|c| c.downcast_ref::<std::io::Error>())
        .and_then(|e| e.raw_os_error())
}

fn stamp() -> super::record::Stamp {
    super::record::Stamp {
        run_id: "r".into(),
        attempt: None,
        slot: None,
        session: None,
    }
}

fn payload(i: u32) -> String {
    format!("{{\"i\":{i}}}")
}

fn lines(d: &Dir, at: &str) -> (Vec<String>, LineCounts) {
    let mut v = Vec::new();
    match d.lines(at, 1 << 20, |l| {
        if let Line::Valid(p) = l {
            v.push(p.to_owned());
        }
    }) {
        Read::Valid(c) => (v, c),
        other => panic!("{other:?}"),
    }
}

fn mkfifo(p: &Path) {
    let c = std::ffi::CString::new(p.as_os_str().as_encoded_bytes()).unwrap();
    // SAFETY: a NUL-terminated path.
    assert_eq!(unsafe { libc::mkfifo(c.as_ptr(), 0o644) }, 0);
}

// ---------------------------------------------------------------------------------------------------- children

/// A child of a test: the test binary in a role.
struct Child {
    proc: std::process::Child,
    out: BufReader<File>,
}

/// Starts the role `role` in the directory `run`, under `wrap` (a command and its arguments) when given.
fn spawn(role: &str, run: &Path, wrap: &[String]) -> Child {
    let mut fds = [0; 2];
    // SAFETY: two descriptors written into `fds`.
    assert_eq!(unsafe { libc::pipe2(fds.as_mut_ptr(), libc::O_CLOEXEC) }, 0);
    let (r, w) = (fds[0], fds[1]);
    let exe = std::env::current_exe().unwrap();
    let mut cmd = match wrap.split_first() {
        None => Command::new(&exe),
        Some((first, rest)) => {
            let mut c = Command::new(first);
            c.args(rest).arg(&exe);
            c
        }
    };
    cmd.args([
        "--exact",
        &format!("run::tests::roles::{role}"),
        "--ignored",
        "--nocapture",
        "--test-threads",
        "1",
    ])
    .current_dir(run)
    .env(CHILD, "1")
    .stdin(Stdio::piped())
    .stdout(Stdio::null());
    // SAFETY: only dup2 and fcntl between fork and exec.
    unsafe {
        cmd.pre_exec(move || {
            let rc = if w == 3 {
                libc::fcntl(3, libc::F_SETFD, 0)
            } else {
                libc::dup2(w, 3)
            };
            if rc < 0 {
                Err(std::io::Error::last_os_error())
            } else {
                Ok(())
            }
        })
    };
    let proc = cmd.spawn().unwrap();
    // SAFETY: the write end is the parent's to close; the read end becomes a File.
    unsafe { libc::close(w) };
    Child {
        proc,
        out: BufReader::new(unsafe { File::from_raw_fd(r) }),
    }
}

impl Child {
    /// The next line of the child; None once it is dead.
    fn line(&mut self) -> Option<String> {
        let mut s = String::new();
        (self.out.read_line(&mut s).unwrap() > 0).then(|| s.trim_end().to_owned())
    }

    fn go(&mut self) {
        let stdin = self.proc.stdin.as_mut().unwrap();
        stdin.write_all(b"go\n").unwrap();
    }

    fn kill(&mut self) {
        self.proc.kill().unwrap();
    }

    /// Every line up to the child's death, and how it ended.
    fn finish(mut self) -> (Vec<String>, ExitStatus) {
        drop(self.proc.stdin.take());
        let mut v = Vec::new();
        while let Some(l) = self.line() {
            v.push(l);
        }
        (v, self.proc.wait().unwrap())
    }
}

/// The pipe to the parent, in a child only.
fn parent() -> Option<File> {
    // SAFETY: a parent started this process with the pipe on descriptor 3.
    std::env::var_os(CHILD).map(|_| unsafe { File::from_raw_fd(3) })
}

fn say(out: &mut File, line: &str) {
    writeln!(out, "{line}").unwrap();
}

/// Waits for the parent's word on stdin (or for its end).
fn wait_go() {
    let mut s = String::new();
    let _ = std::io::stdin().read_line(&mut s);
}

fn here() -> Dir {
    open(Path::new("."))
}

fn outcome<T>(r: eyre::Result<T>) -> &'static str {
    if r.is_ok() { "ok" } else { "err" }
}

/// A create into three new directories with the plan `step` armed before it.
fn create_role(out: &mut File, step: super::fault::Step) {
    let d = here();
    plan(vec![step]);
    let r = d.create(CREATE_AT, BYTES);
    plan(vec![]);
    say(out, outcome(r));
}

/// Three appends; the plan `step` armed before the second.
fn append_role(out: &mut File, step: super::fault::Step) {
    let d = here();
    d.append(LINES_AT, &payload(0)).unwrap();
    say(out, "0");
    plan(vec![step]);
    d.append(LINES_AT, &payload(1)).unwrap();
    plan(vec![]);
    say(out, "1");
    d.append(LINES_AT, &payload(2)).unwrap();
    say(out, "2");
}

macro_rules! roles {
    ($($role:ident: $body:expr;)*) => {
        mod roles {
            use super::*;
            /// The names of the roles.
            pub(super) const ROLES: &[&str] = &[$(stringify!($role)),*];
            $(
                #[test]
                #[ignore = "a child role: it acts only when a parent test starts it"]
                fn $role() {
                    if let Some(mut out) = parent() {
                        let body: fn(&mut File) = $body;
                        body(&mut out);
                    }
                }
            )*
        }
    };
}

roles! {
    kill_create_openat_1: |o| create_role(o, at("openat", 1, Do::Kill));
    kill_create_openat_2: |o| create_role(o, at("openat", 2, Do::Kill));
    kill_create_openat_3: |o| create_role(o, at("openat", 3, Do::Kill));
    kill_create_openat_4: |o| create_role(o, at("openat", 4, Do::Kill));
    kill_create_openat_5: |o| create_role(o, at("openat", 5, Do::Kill));
    kill_create_openat_6: |o| create_role(o, at("openat", 6, Do::Kill));
    kill_create_openat_7: |o| create_role(o, at("openat", 7, Do::Kill));
    kill_create_mkdirat_1: |o| create_role(o, at("mkdirat", 1, Do::Kill));
    kill_create_mkdirat_2: |o| create_role(o, at("mkdirat", 2, Do::Kill));
    kill_create_mkdirat_3: |o| create_role(o, at("mkdirat", 3, Do::Kill));
    kill_create_write_1: |o| create_role(o, at("write", 1, Do::Kill));
    kill_create_fsync_1: |o| create_role(o, at("fsync", 1, Do::Kill));
    kill_create_fsync_2: |o| create_role(o, at("fsync", 2, Do::Kill));
    kill_create_fsync_3: |o| create_role(o, at("fsync", 3, Do::Kill));
    kill_create_fsync_4: |o| create_role(o, at("fsync", 4, Do::Kill));
    kill_create_fsync_5: |o| create_role(o, at("fsync", 5, Do::Kill));
    kill_create_renameat2_1: |o| create_role(o, at("renameat2", 1, Do::Kill));
    kill_append_openat_1: |o| append_role(o, at("openat", 1, Do::Kill));
    kill_append_openat_2: |o| append_role(o, at("openat", 2, Do::Kill));
    kill_append_openat_3: |o| append_role(o, at("openat", 3, Do::Kill));
    kill_append_openat_4: |o| append_role(o, at("openat", 4, Do::Kill));
    kill_append_write_1: |o| append_role(o, at("write", 1, Do::Kill));
    kill_append_write_half: |o| append_role(o, at("write", 1, Do::HalfKill));
    kill_append_fdatasync_1: |o| append_role(o, at("fdatasync", 1, Do::Kill));
    kill_append_fsync_1: |o| append_role(o, at("fsync", 1, Do::Kill));
    kill_append_fsync_2: |o| append_role(o, at("fsync", 2, Do::Kill));
    kill_append_fsync_3: |o| append_role(o, at("fsync", 3, Do::Kill));
    kill_append_fsync_4: |o| append_role(o, at("fsync", 4, Do::Kill));
    race_create: |o| {
        let d = here();
        say(o, "ready");
        wait_go();
        let r = d.create(CREATE_AT, std::process::id().to_string().as_bytes());
        say(o, match r { Ok(Some(_)) => "some", Ok(None) => "none", Err(_) => "err" });
    };
    append_1000: |o| {
        let d = here();
        say(o, "ready");
        wait_go();
        for i in 0..1000 {
            d.append("l.jsonl", &format!("{{\"p\":{},\"i\":{i}}}", std::process::id())).unwrap();
        }
        say(o, "done");
    };
    hold_lock: |o| {
        match here().lock("control", Duration::ZERO).unwrap() {
            Lock::Held(_l) => {
                say(o, "held");
                wait_go();
            }
            Lock::Busy => say(o, "busy"),
        }
    };
    idle: |o| {
        say(o, "idle");
        wait_go();
    };
    lock_run_hand_down: |o| {
        let d = here();
        let Lock::Held(l) = d.lock("", Duration::ZERO).unwrap() else {
            panic!("the run directory's lock is busy");
        };
        // a copy of the lock's descriptor without O_CLOEXEC (F_DUPFD), which the child keeps across its exec
        // SAFETY: F_DUPFD on a valid descriptor.
        let copy = unsafe { libc::fcntl(l.as_fd().as_raw_fd(), libc::F_DUPFD, 10) };
        assert!(copy >= 10);
        // the child (role `idle`) keeps this process's stdin (the test's pipe) and its descriptor 3 (the pipe to
        // the test, whose end of file then says that both are gone)
        // this process ends at once and its child outlives it (reparented): it is not waited for here, on purpose
        #[allow(clippy::zombie_processes)]
        let _child = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "run::tests::roles::idle", "--ignored", "--nocapture", "--test-threads", "1"])
            .env(CHILD, "1")
            .stdout(Stdio::null())
            .spawn()
            .unwrap();
        say(o, "handed");
    };
    lock_child_drop: |o| {
        let d = here();
        let l = d.lock("control", Duration::ZERO).unwrap();
        assert!(matches!(l, Lock::Held(_)));
        let mut c = spawn("idle", Path::new("."), &[]);
        assert_eq!(c.line().as_deref(), Some("idle"));
        drop(l);
        assert_eq!(d.lock_state("control"), Read::Valid(LockState::Free));
        assert!(matches!(d.lock("control", Duration::ZERO).unwrap(), Lock::Held(_)));
        c.go();
        assert!(c.finish().1.success());
        say(o, "ok");
    };
    create_once: |o| say(o, outcome(here().create(CREATE_AT, BYTES)));
    append_once: |o| say(o, outcome(here().append(LINES_AT, &payload(0))));
    settle_once: |o| say(o, outcome(here().settle()));
    observed: |o| {
        let d = here();
        assert!(d.create(CREATE_AT, BYTES).unwrap().is_some());
        assert!(d.create(CREATE_AT, BYTES).unwrap().is_none());
        d.append(LINES_AT, &payload(0)).unwrap();
        d.append(LINES_AT, &payload(1)).unwrap();
        assert!(matches!(d.lines(LINES_AT, 1024, |_| {}), Read::Valid(c) if c.valid == 2));
        d.create("control/binding.json", BYTES).unwrap();
        assert!(matches!(d.list(""), Read::Valid(v) if v.len() == 2));
        assert!(matches!(d.list("a/b"), Read::Valid(v) if v.len() == 1));
        d.settle().unwrap();
        let l = d.lock("control", Duration::ZERO).unwrap();
        assert!(matches!(l, Lock::Held(_)));
        assert_eq!(d.lock_state("control"), Read::Valid(LockState::Held));
        drop(l);
        say(o, "ok");
    };
}

/// After a killed or failed create: nothing, a dot name, or the whole file; the same create again succeeds.
fn check_created(run: &Path, why: &str) {
    let c = run.join("a/b/c");
    let n = names(&c);
    let whole = n.iter().any(|x| x == "r.json");
    let dots = n.iter().filter(|x| x.starts_with(".r.json.new-")).count();
    assert!(
        dots <= 1 && n.len() == usize::from(whole) + dots,
        "{why}: {n:?}"
    );
    if whole {
        assert_eq!(fs::read(c.join("r.json")).unwrap(), BYTES, "{why}");
    }
    assert_eq!(
        open(run).create(CREATE_AT, BYTES).unwrap().is_some(),
        !whole,
        "{why}"
    );
    assert_eq!(fs::read(c.join("r.json")).unwrap(), BYTES, "{why}");
}

/// After a killed or failed first append: no line, or the line whole; the same append again succeeds.
fn check_appended(run: &Path, why: &str) {
    let d = open(run);
    let before = match d.file(LINES_AT) {
        Read::Valid(_) => lines(&d, LINES_AT),
        Read::Missing => (vec![], LineCounts::default()),
        other => panic!("{why}: {other:?}"),
    };
    assert!(
        before.0.len() <= 1 && before.1.bad == 0,
        "{why}: {before:?}"
    );
    d.append(LINES_AT, &payload(3)).unwrap();
    let (after, c) = lines(&d, LINES_AT);
    assert_eq!(
        (after.last().cloned(), c.valid, c.bad),
        (Some(payload(3)), before.1.valid + 1, 0),
        "{why}"
    );
}

// ---------------------------------------------------------------------------------------------------- K1

#[test]
fn k1_paths_that_are_not_plain_relative_names_are_refused_before_any_system_call() {
    let t = tmp();
    let d = open(t.path());
    for bad in [
        "", "..", "/abs", "/", ".x", "a/../b", "a/.b/c", "a//b", "a/", "./a", "a\0b",
    ] {
        let every = [
            "openat",
            "mkdirat",
            "write",
            "fsync",
            "fdatasync",
            "renameat2",
            "read",
            "flock",
            "syncfs",
        ];
        plan(
            every
                .into_iter()
                .map(|c| at(c, 1, Do::Errno(libc::EIO)))
                .collect(),
        );
        match d.file(bad) {
            Read::Indeterminate(f) => assert_eq!(f.errno, None, "{bad:?}"),
            other => panic!("{bad:?}: {other:?}"),
        }
        assert_eq!(errno(&d.create(bad, BYTES).unwrap_err()), None, "{bad:?}");
        assert_eq!(errno(&d.append(bad, "x").unwrap_err()), None, "{bad:?}");
        if !bad.is_empty() {
            assert!(
                matches!(d.list(bad), Read::Indeterminate(f) if f.errno.is_none()),
                "{bad:?}"
            );
        }
        plan(vec![]);
    }
    assert!(names(t.path()).is_empty());
}

#[test]
fn k1_a_link_as_a_component_or_as_the_name_is_never_followed() {
    let t = tmp();
    let (run, real) = (t.path().join("run"), t.path().join("real"));
    fs::create_dir_all(&run).unwrap();
    fs::create_dir_all(&real).unwrap();
    fs::write(real.join("f"), b"orig").unwrap();
    symlink(&real, run.join("lnk")).unwrap();
    symlink(t.path().join("nowhere"), run.join("dang")).unwrap();
    symlink(real.join("f"), run.join("lf")).unwrap();
    symlink(real.join("none"), run.join("ld")).unwrap();
    let d = open(&run);
    for comp in ["lnk", "dang"] {
        let at = format!("{comp}/x");
        assert!(matches!(d.file(&at), Read::Indeterminate(_)), "{at}");
        assert!(matches!(d.list(comp), Read::Indeterminate(_)), "{comp}");
        assert!(d.create(&at, BYTES).is_err(), "{at}");
        assert!(d.append(&at, "x").is_err(), "{at}");
    }
    for name in ["lf", "ld"] {
        assert!(matches!(d.file(name), Read::Indeterminate(_)), "{name}");
        assert!(d.append(name, "x").is_err(), "{name}");
        assert_eq!(d.create(name, BYTES).unwrap(), None, "{name}");
    }
    assert_eq!(names(&real), ["f"]);
    assert_eq!(fs::read(real.join("f")).unwrap(), b"orig");
    assert!(!t.path().join("nowhere").exists());
    assert_eq!(names(&run), ["dang", "ld", "lf", "lnk"]);
}

#[test]
fn k1_the_handle_follows_a_renamed_run_directory() {
    let t = tmp();
    fs::create_dir(t.path().join("run")).unwrap();
    let d = open(&t.path().join("run"));
    fs::rename(t.path().join("run"), t.path().join("moved")).unwrap();
    assert!(d.create("x", BYTES).unwrap().is_some());
    assert_eq!(fs::read(t.path().join("moved/x")).unwrap(), BYTES);
    assert_eq!(names(t.path()), ["moved"]);
}

// ---------------------------------------------------------------------------------------------------- K2

#[test]
fn k2_a_name_is_created_once_and_its_first_bytes_stay() {
    let t = tmp();
    let d = open(t.path());
    let dg = d.create(CREATE_AT, BYTES).unwrap().unwrap();
    assert_eq!(
        (dg.sha256.as_str(), dg.len),
        (
            crate::fsutil::sha256_hex(BYTES).as_str(),
            BYTES.len() as u64
        )
    );
    assert_eq!(d.create(CREATE_AT, &b"other"[..]).unwrap(), None);
    assert_eq!(fs::read(t.path().join(CREATE_AT)).unwrap(), BYTES);
    assert_eq!(names(&t.path().join("a/b/c")), ["r.json"]);
}

#[test]
fn k2_a_directory_a_fifo_or_a_dangling_link_takes_the_name() {
    let t = tmp();
    fs::create_dir(t.path().join("d")).unwrap();
    mkfifo(&t.path().join("f"));
    symlink(t.path().join("nowhere"), t.path().join("l")).unwrap();
    let d = open(t.path());
    for name in ["d", "f", "l"] {
        assert_eq!(d.create(name, BYTES).unwrap(), None, "{name}");
    }
    assert!(t.path().join("d").is_dir() && fs::read_link(t.path().join("l")).is_ok());
    assert!(!t.path().join("nowhere").exists());
    assert_eq!(names(t.path()), ["d", "f", "l"]);
}

#[test]
fn k2_eight_processes_race_for_one_name_and_one_creates_it() {
    let t = tmp();
    let mut kids: Vec<Child> = (0..8)
        .map(|_| spawn("race_create", t.path(), &[]))
        .collect();
    for k in &mut kids {
        assert_eq!(k.line().as_deref(), Some("ready"));
    }
    for k in &mut kids {
        k.go();
    }
    let mut winners = vec![];
    for k in kids {
        let pid = k.proc.id();
        let (lines, status) = k.finish();
        assert!(status.success(), "{lines:?}");
        match lines.as_slice() {
            [s] if s == "some" => winners.push(pid),
            [s] if s == "none" => {}
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(winners.len(), 1);
    assert_eq!(
        fs::read_to_string(t.path().join(CREATE_AT)).unwrap(),
        winners[0].to_string()
    );
    assert_eq!(names(&t.path().join("a/b/c")), ["r.json"]);
}

#[test]
fn k2_a_failed_sync_of_the_file_or_of_each_directory_is_returned() {
    for k in 1..=5 {
        let t = tmp();
        let d = open(t.path());
        plan(vec![at("fsync", k, Do::Errno(libc::EIO))]);
        let e = d.create(CREATE_AT, BYTES).unwrap_err();
        plan(vec![]);
        assert_eq!(errno(&e), Some(libc::EIO), "fsync {k}: {e:#}");
        // the file's own sync failed: nothing published; a directory's: the name is there, whole
        let expect: &[&str] = if k == 1 { &[] } else { &["r.json"] };
        assert_eq!(names(&t.path().join("a/b/c")), expect, "fsync {k}");
    }
}

#[test]
fn k2_a_create_that_finds_the_name_taken_syncs_every_directory() {
    let t = tmp();
    let d = open(t.path());
    plan(vec![at("fsync", 2, Do::Errno(libc::EIO))]);
    assert!(d.create(CREATE_AT, BYTES).is_err());
    // the next create finds the name taken: the syncs of the temporary, then of c, b, a and the run directory
    for k in 2..=5 {
        plan(vec![at("fsync", k, Do::Errno(libc::EIO))]);
        let r = d.create(CREATE_AT, BYTES);
        plan(vec![]);
        assert_eq!(errno(&r.unwrap_err()), Some(libc::EIO), "fsync {k}");
    }
    assert_eq!(d.create(CREATE_AT, BYTES).unwrap(), None);
    assert_eq!(names(&t.path().join("a/b/c")), ["r.json"]);
}

#[test]
fn k2_enospc_in_the_middle_of_the_source_leaves_neither_the_name_nor_a_dot_name() {
    let t = tmp();
    let d = open(t.path());
    let big = vec![7u8; 3 << 16];
    plan(vec![at("write", 2, Do::Errno(libc::ENOSPC))]);
    let e = d.create(CREATE_AT, big.as_slice()).unwrap_err();
    plan(vec![]);
    assert_eq!(errno(&e), Some(libc::ENOSPC), "{e:#}");
    assert!(names(&t.path().join("a/b/c")).is_empty());
}

#[test]
fn k2_a_source_that_fails_to_read_publishes_nothing() {
    struct Failing(u32);
    impl std::io::Read for Failing {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            self.0 += 1;
            if self.0 > 2 {
                return Err(std::io::Error::other("the source broke"));
            }
            buf[..4].copy_from_slice(b"abcd");
            Ok(4)
        }
    }
    let t = tmp();
    let d = open(t.path());
    assert!(d.create(CREATE_AT, Failing(0)).is_err());
    assert!(names(&t.path().join("a/b/c")).is_empty());
}

#[test]
fn k2_k4_children_killed_before_each_system_call() {
    fn kills(of: &'static str) -> impl Iterator<Item = &'static str> {
        roles::ROLES
            .iter()
            .copied()
            .filter(move |r| r.starts_with(of))
    }
    assert_eq!(
        (kills("kill_create_").count(), kills("kill_append_").count()),
        (17, 11)
    );
    for role in kills("kill_create_") {
        let t = tmp();
        let (lines, status) = spawn(role, t.path(), &[]).finish();
        assert_eq!(status.signal(), Some(libc::SIGKILL), "{role}: {lines:?}");
        check_created(t.path(), role);
    }
    for role in kills("kill_append_") {
        let t = tmp();
        let (said, status) = spawn(role, t.path(), &[]).finish();
        assert_eq!(
            (said.as_slice(), status.signal()),
            (&["0".to_owned()][..], Some(libc::SIGKILL)),
            "{role}"
        );
        let d = open(t.path());
        let (before, c) = lines(&d, LINES_AT);
        assert_eq!(before.first(), Some(&payload(0)), "{role}");
        assert_eq!(c.bad, u64::from(role == "kill_append_write_half"), "{role}");
        d.append(LINES_AT, &payload(3)).unwrap();
        let (after, c2) = lines(&d, LINES_AT);
        assert_eq!(
            (after.len(), after.last(), c2.bad),
            (before.len() + 1, Some(&payload(3)), c.bad),
            "{role}"
        );
    }
}

// ---------------------------------------------------------------------------------------------------- K4

#[test]
fn k4_a_half_line_harms_neither_the_line_before_nor_the_line_after() {
    let t = tmp();
    let d = open(t.path());
    d.append(LINES_AT, &payload(1)).unwrap();
    OpenOptions::new()
        .append(true)
        .open(t.path().join(LINES_AT))
        .unwrap()
        .write_all(b"5e4f00 {\"i\":")
        .unwrap();
    d.append(LINES_AT, &payload(2)).unwrap();
    let (v, c) = lines(&d, LINES_AT);
    assert_eq!((v, c.valid, c.bad), (vec![payload(1), payload(2)], 2, 1));
}

#[test]
fn k4_two_processes_append_a_thousand_lines_each() {
    let t = tmp();
    let mut kids = [
        spawn("append_1000", t.path(), &[]),
        spawn("append_1000", t.path(), &[]),
    ];
    for k in &mut kids {
        assert_eq!(k.line().as_deref(), Some("ready"));
    }
    for k in &mut kids {
        k.go();
    }
    for k in kids {
        let (said, status) = k.finish();
        assert!(status.success() && said == ["done"], "{said:?}");
    }
    let (v, c) = lines(&open(t.path()), "l.jsonl");
    assert_eq!((c.valid, c.bad, c.too_long), (2000, 0, 0));
    assert_eq!(
        v.iter().collect::<std::collections::BTreeSet<_>>().len(),
        2000
    );
}

/// The kind and errno of the io::Error that `e` carries as its source.
fn io_source(e: &eyre::Report) -> Option<(std::io::ErrorKind, Option<i32>)> {
    e.chain()
        .find_map(|c| c.downcast_ref::<std::io::Error>())
        .map(|e| (e.kind(), e.raw_os_error()))
}

/// A short write, for one writer of lines: `append(dir, name, payload)`, and `read(dir, name)` giving the valid
/// payloads and the number of bad lines. A short write is a failed line, never completed by a second write.
fn short_writes(
    dir: &Path,
    append: fn(&Path, &str, &str) -> eyre::Result<()>,
    read: fn(&Path, &str) -> (Vec<String>, u64),
) {
    // A's write is short, then B appends a whole line, then A must write nothing more
    let b_done = Rc::new(Cell::new(false));
    let (d, done) = (dir.to_owned(), b_done.clone());
    let b = move || {
        append(&d, "a", &payload(2)).unwrap();
        done.set(true);
    };
    plan(vec![
        at("write", 1, Do::Half),
        at_run("write", 2, Box::new(b)),
    ]);
    let a = append(dir, "a", &payload(1));
    plan(vec![]);
    if !b_done.get() {
        append(dir, "a", &payload(2)).unwrap();
    }
    let e = a.expect_err("a short write reported success");
    assert_eq!(
        io_source(&e).map(|s| s.0),
        Some(std::io::ErrorKind::WriteZero),
        "{e:#}"
    );
    assert_eq!(read(dir, "a"), (vec![payload(2)], 1));
    // a short write alone, a write of nothing, EINTR: each an error with its io::Error; the next line reads
    let cases = [
        ("half", Do::Half, std::io::ErrorKind::WriteZero, 1),
        ("nothing", Do::Nothing, std::io::ErrorKind::WriteZero, 0),
        (
            "eintr",
            Do::Errno(libc::EINTR),
            std::io::ErrorKind::Interrupted,
            0,
        ),
    ];
    for (name, step, kind, bad) in cases {
        plan(vec![at("write", 1, step)]);
        let e = append(dir, name, &payload(1)).expect_err(name);
        plan(vec![]);
        assert_eq!(io_source(&e).map(|s| s.0), Some(kind), "{name}: {e:#}");
        append(dir, name, &payload(3)).unwrap();
        assert_eq!(read(dir, name), (vec![payload(3)], bad), "{name}");
    }
}

#[test]
fn k4_a_short_write_is_a_failed_line_for_the_work_file_helper_and_for_append() {
    let t = tmp();
    let work = t.path().join("work");
    short_writes(
        &work,
        |d, name, p| crate::fsutil::append_line(&d.join(name), p),
        |d, name| {
            let (v, bad) = crate::fsutil::read_checked_lines(&d.join(name)).unwrap();
            (v, bad as u64)
        },
    );
    let run = t.path().join("run");
    fs::create_dir(&run).unwrap();
    short_writes(
        &run,
        |d, name, p| open(d).append(name, p),
        |d, name| {
            let (v, c) = lines(&open(d), name);
            (v, c.bad)
        },
    );
}

/// A short count, for one writer: a short count that omits only the final newline, then a later append of a
/// different line. The contract: after an append returns an error the file may hold zero or one valid copy of
/// that line.
fn failed_append_then_another(
    dir: &Path,
    append: fn(&Path, &str, &str) -> eyre::Result<()>,
    read: fn(&Path, &str) -> (Vec<String>, u64),
) {
    plan(vec![at("write", 1, Do::AllButLast)]);
    let e = append(dir, "c", &payload(1)).expect_err("a short count reported success");
    plan(vec![]);
    assert_eq!(
        io_source(&e).map(|s| s.0),
        Some(std::io::ErrorKind::WriteZero),
        "{e:#}"
    );
    append(dir, "c", &payload(2)).unwrap();
    let (v, _) = read(dir, "c");
    let copies = |p: String| v.iter().filter(|x| **x == p).count();
    // at most once; in this schedule exactly once (the next line's leading newline ends the frame): an error does
    // not say that the line is absent
    assert_eq!((copies(payload(1)), copies(payload(2))), (1, 1), "{v:?}");
}

#[test]
fn k4_after_a_failed_append_its_line_is_there_at_most_once() {
    let t = tmp();
    failed_append_then_another(
        &t.path().join("work"),
        |d, name, p| crate::fsutil::append_line(&d.join(name), p),
        |d, name| {
            let (v, bad) = crate::fsutil::read_checked_lines(&d.join(name)).unwrap();
            (v, bad as u64)
        },
    );
    let run = t.path().join("run");
    fs::create_dir(&run).unwrap();
    failed_append_then_another(
        &run,
        |d, name, p| open(d).append(name, p),
        |d, name| {
            let (v, c) = lines(&open(d), name);
            (v, c.bad)
        },
    );
}

/// The caller of release 1: an append that fails ends the attempt, whose state is Indeterminate; nothing
/// appends that line again to the same file.
fn release_1_append(d: &Dir, at: &str, line: &str) -> Result<(), &'static str> {
    d.append(at, line)
        .map_err(|_| "Indeterminate: the attempt ends")
}

#[test]
fn k4_the_caller_ends_the_attempt_after_a_failed_append() {
    let t = tmp();
    let d = open(t.path());
    let want = [payload(1), payload(2), payload(3)];
    plan(vec![at("write", 2, Do::AllButLast)]);
    let mut ended = None;
    for line in &want {
        if let Err(state) = release_1_append(&d, LINES_AT, line) {
            ended = Some((line.clone(), state));
            break;
        }
    }
    plan(vec![]);
    assert_eq!(ended, Some((payload(2), "Indeterminate: the attempt ends")));
    let (v, _) = lines(&d, LINES_AT);
    let copies = |p: &String| v.iter().filter(|x| *x == p).count();
    // the line before: once; the failed one: zero or one time, never twice; the one after: never written
    assert_eq!(copies(&want[0]), 1);
    assert!(copies(&want[1]) <= 1, "{v:?}");
    assert_eq!(copies(&want[2]), 0);
}

#[test]
fn k4_a_payload_with_a_newline_is_refused_first() {
    let t = tmp();
    let d = open(t.path());
    assert!(d.append(LINES_AT, "{}\n{}").is_err());
    assert!(names(t.path()).is_empty());
}

// ---------------------------------------------------------------------------------------------------- K5

#[test]
fn k5_what_fails_is_indeterminate_and_only_absence_is_missing() {
    let t = tmp();
    let d = open(t.path());
    fs::write(t.path().join("f"), b"x").unwrap();
    fs::create_dir(t.path().join("dir")).unwrap();
    let errno_of = |r: Read<File>| match r {
        Read::Indeterminate(f) => f.errno,
        other => panic!("{other:?}"),
    };
    assert_eq!(errno_of(d.file("f/x")), Some(libc::ENOTDIR));
    assert_eq!(errno_of(d.file("dir")), None);
    // a FIFO: k5_a_fifo_never_blocks_a_read_or_an_append (with a deadline, so that a blocking open fails)
    plan(vec![at_name("openat", "f", 1, Do::Errno(libc::EIO))]);
    assert_eq!(errno_of(d.file("f")), Some(libc::EIO));
    plan(vec![]);
    assert!(matches!(d.file("none"), Read::Missing));
    assert!(matches!(d.file("none/x"), Read::Missing));
    assert!(matches!(d.list("none"), Read::Missing));
    assert!(matches!(d.file("f"), Read::Valid(_)));
    // EACCES on a directory of the walk (not for root, who is never refused)
    // SAFETY: getuid has no preconditions.
    if unsafe { libc::getuid() } != 0 {
        use std::os::unix::fs::PermissionsExt;
        fs::create_dir(t.path().join("shut")).unwrap();
        fs::write(t.path().join("shut/x"), b"x").unwrap();
        fs::set_permissions(t.path().join("shut"), fs::Permissions::from_mode(0o0)).unwrap();
        let r = d.file("shut/x");
        fs::set_permissions(t.path().join("shut"), fs::Permissions::from_mode(0o755)).unwrap();
        assert_eq!(errno_of(r), Some(libc::EACCES));
    }
}

#[test]
fn k5_an_error_after_the_open_is_indeterminate() {
    let t = tmp();
    let d = open(t.path());
    d.append("l", &payload(1)).unwrap();
    plan(vec![at("read", 1, Do::Errno(libc::EIO))]);
    assert!(
        matches!(d.lines("l", 1024, |_| {}), Read::Indeterminate(f) if f.errno == Some(libc::EIO))
    );
    plan(vec![at("read", 1, Do::Errno(libc::EIO))]);
    assert!(matches!(d.list(""), Read::Indeterminate(f) if f.errno == Some(libc::EIO)));
    plan(vec![]);
    assert!(matches!(d.lines("l", 1024, |_| {}), Read::Valid(c) if c.valid == 1));
}

#[test]
fn k5_a_fifo_never_blocks_a_read_or_an_append() {
    let t = tmp();
    mkfifo(&t.path().join("fifo"));
    let (tx, rx) = mpsc::channel();
    let p = t.path().to_owned();
    std::thread::spawn(move || {
        let d = open(&p);
        let read = matches!(d.file("fifo"), Read::Indeterminate(_));
        let lines = matches!(d.lines("fifo", 16, |_| {}), Read::Indeterminate(_));
        let appended = d.append("fifo", "x").is_err();
        tx.send((read, lines, appended)).unwrap();
    });
    match rx.recv_timeout(Duration::from_secs(20)) {
        Ok(r) => assert_eq!(r, (true, true, true)),
        Err(_) => {
            // free the blocked open (a reader and a writer at once), then fail
            let _ = OpenOptions::new()
                .read(true)
                .write(true)
                .open(t.path().join("fifo"));
            panic!("an open of a FIFO blocked");
        }
    }
}

#[test]
fn k5_a_line_above_the_bound_is_skipped_and_never_held() {
    let t = tmp();
    let d = open(t.path());
    d.append("l", &payload(1)).unwrap();
    d.append("l", &format!("{{\"x\":\"{}\"}}", "y".repeat(100_000)))
        .unwrap();
    d.append("l", &payload(2)).unwrap();
    let mut seen = vec![];
    let c = d.lines("l", 1024, |l| seen.push(format!("{l:?}")));
    assert_eq!(
        c,
        Read::Valid(LineCounts {
            valid: 2,
            bad: 0,
            too_long: 1
        })
    );
    assert_eq!(
        seen.iter().map(String::len).max(),
        Some(format!("{:?}", Line::Valid(&payload(1))).len())
    );
}

#[test]
fn k5_a_link_is_indeterminate_to_a_decisive_read_never_missing() {
    // a dangling link, a link to a regular file, a link to a directory, a path through a link in a parent (to a
    // directory, and dangling)
    let t = tmp();
    let run = t.path().join("run");
    fs::create_dir(&run).unwrap();
    fs::create_dir(t.path().join("tdir")).unwrap();
    let record = super::record::encode("k", &stamp(), &1u8).unwrap();
    fs::write(t.path().join("target"), &record).unwrap();
    fs::write(t.path().join("tdir/x"), &record).unwrap();
    symlink(t.path().join("nowhere"), run.join("dangling")).unwrap();
    symlink(t.path().join("target"), run.join("to_file")).unwrap();
    symlink(t.path().join("tdir"), run.join("to_dir")).unwrap();
    let d = open(&run);
    for at in ["dangling", "to_file", "to_dir", "to_dir/x", "dangling/x"] {
        assert!(matches!(d.file(at), Read::Indeterminate(_)), "{at}");
        assert!(
            matches!(d.lines(at, 1024, |_| {}), Read::Indeterminate(_)),
            "{at}"
        );
        let r = super::record::read_record::<u8>(&d, at, "k");
        assert!(matches!(r, Read::Indeterminate(_)), "{at}: {r:?}");
    }
    // the control: the same bytes below the handle without a link read Valid
    fs::write(run.join("plain"), &record).unwrap();
    assert!(matches!(
        super::record::read_record::<u8>(&d, "plain", "k"),
        Read::Valid(_)
    ));
}

#[test]
fn k5_read_of_says_the_same_of_a_work_file() {
    let p = Path::new("w");
    let enoent = std::io::Error::from_raw_os_error(libc::ENOENT);
    let eio = std::io::Error::from_raw_os_error(libc::EIO);
    assert_eq!(Read::<()>::of("read", p, Err(enoent)), Read::Missing);
    assert!(
        matches!(Read::<()>::of("read", p, Err(eio)), Read::Indeterminate(f) if f.errno == Some(libc::EIO))
    );
    assert_eq!(Read::of("read", p, Ok(3)).map(|x| x + 1), Read::Valid(4));
}

#[test]
fn k5_a_listing_names_its_entries_sorted_without_dot_names() {
    let t = tmp();
    let d = open(t.path());
    d.create("b/x", BYTES).unwrap();
    d.create("a", BYTES).unwrap();
    fs::write(t.path().join(".hidden"), b"").unwrap();
    symlink(t.path().join("b"), t.path().join("c")).unwrap();
    let names: Vec<(String, bool)> = match d.list("") {
        Read::Valid(v) => v
            .into_iter()
            .map(|e| (e.name.to_string_lossy().into_owned(), e.dir))
            .collect(),
        other => panic!("{other:?}"),
    };
    assert_eq!(
        names,
        [("a".into(), false), ("b".into(), true), ("c".into(), false)]
    );
    assert!(matches!(d.list("b"), Read::Valid(v) if v.len() == 1 && v[0].name == "x"));
}

// ---------------------------------------------------------------------------------------------------- K8

fn run_with_control() -> (tempfile::TempDir, Dir) {
    let t = tmp();
    fs::create_dir(t.path().join("control")).unwrap();
    let d = open(t.path());
    (t, d)
}

#[test]
fn k8_busy_while_a_child_holds_the_lock_and_free_once_it_is_killed() {
    let (t, d) = run_with_control();
    let mut c = spawn("hold_lock", t.path(), &[]);
    assert_eq!(c.line().as_deref(), Some("held"));
    assert!(matches!(
        d.lock("control", Duration::from_millis(100)).unwrap(),
        Lock::Busy
    ));
    assert_eq!(d.lock_state("control"), Read::Valid(LockState::Held));
    c.kill();
    let (_, status) = c.finish();
    assert_eq!(status.signal(), Some(libc::SIGKILL));
    assert_eq!(d.lock_state("control"), Read::Valid(LockState::Free));
    assert!(matches!(
        d.lock("control", Duration::ZERO).unwrap(),
        Lock::Held(_)
    ));
}

#[test]
fn k8_a_child_started_under_the_lock_does_not_keep_it() {
    // the holder is a child of its own (role `lock_child_drop`): in this process another test's thread can fork,
    // and its child holds every descriptor of this process until it execs
    let (t, _d) = run_with_control();
    let (said, status) = spawn("lock_child_drop", t.path(), &[]).finish();
    assert_eq!((said, status.success()), (vec!["ok".to_owned()], true));
}

#[test]
fn k8_the_lock_on_control_and_the_lock_on_the_run_directory_are_two_locks() {
    // `at` names the directory; a fresh run for each, so that no probe follows a release in this process
    for (held, probed) in [("control", ""), ("", "control")] {
        let (_t, d) = run_with_control();
        let l = d.lock(held, Duration::ZERO).unwrap();
        assert!(matches!(l, Lock::Held(_)), "{held:?}");
        let other = d.lock_state(probed);
        assert_eq!(
            other,
            Read::Valid(LockState::Free),
            "{held:?} held, {probed:?} probed"
        );
        assert_eq!(d.lock_state(held), Read::Valid(LockState::Held), "{held:?}");
    }
    let (t, d) = run_with_control();
    assert_eq!(d.lock_state("absent"), Read::Missing);
    assert!(d.lock("absent", Duration::ZERO).is_err());
    symlink(t.path().join("control"), t.path().join("link")).unwrap();
    assert!(matches!(d.lock_state("link"), Read::Indeterminate(_)));
    assert!(d.lock("link", Duration::ZERO).is_err());
    assert_eq!(names(t.path()), ["control", "link"]);
}

#[test]
fn k8_a_child_keeps_a_copy_of_the_lock_after_its_parent_died() {
    // A parent takes lock(""), starts a child with a copy of its descriptor without O_CLOEXEC, dies
    let t = tmp();
    let d = open(t.path());
    let mut p = spawn("lock_run_hand_down", t.path(), &[]);
    let mut said = vec![p.line(), p.line()];
    said.sort();
    assert_eq!(said, [Some("handed".to_owned()), Some("idle".to_owned())]);
    let mut stdin = p.proc.stdin.take().unwrap();
    assert!(p.proc.wait().unwrap().success());
    // the parent is gone; its child lives and holds the copy
    assert_eq!(d.lock_state(""), Read::Valid(LockState::Held));
    // the child ends; the end of file of its pipe says it is gone, and the lock is free: taken here (the kernel's
    // release of the lock and of the pipe are separate steps of its exit, so the lock's own wait bounds the gap)
    stdin.write_all(b"go\n").unwrap();
    assert_eq!(p.line(), None);
    assert!(matches!(
        d.lock("", Duration::from_secs(10)).unwrap(),
        Lock::Held(_)
    ));
}

#[test]
fn k8_probes_beside_each_other_are_free_and_a_waiting_lock_is_taken_beside_one() {
    let (t, d) = run_with_control();
    // a probe in progress: a shared flock on another description of `control`
    let probe = File::open(t.path().join("control")).unwrap();
    // SAFETY: a valid descriptor.
    assert_eq!(
        unsafe { libc::flock(std::os::fd::AsRawFd::as_raw_fd(&probe), libc::LOCK_SH) },
        0
    );
    assert_eq!(d.lock_state("control"), Read::Valid(LockState::Free));
    assert!(matches!(
        d.lock("control", Duration::ZERO).unwrap(),
        Lock::Busy
    ));
    drop(probe);
    // a probe's flock at the moment of the first try: the waiting lock tries again and takes it
    plan(vec![at("flock", 1, Do::Errno(libc::EWOULDBLOCK))]);
    let l = d.lock("control", Duration::from_secs(10));
    plan(vec![]);
    assert!(matches!(l.unwrap(), Lock::Held(_)));
}

#[test]
fn k8_other_failures_are_errors_and_nothing_is_made() {
    let t = tmp();
    let d = open(t.path());
    assert!(d.lock("control", Duration::ZERO).is_err());
    assert_eq!(d.lock_state("control"), Read::Missing);
    assert!(names(t.path()).is_empty());
    symlink(t.path().join("elsewhere"), t.path().join("control")).unwrap();
    fs::create_dir(t.path().join("elsewhere")).unwrap();
    assert!(d.lock("control", Duration::ZERO).is_err());
    assert!(matches!(d.lock_state("control"), Read::Indeterminate(_)));
    fs::remove_file(t.path().join("control")).unwrap();
    fs::create_dir(t.path().join("control")).unwrap();
    plan(vec![at("flock", 1, Do::Errno(libc::ENOLCK))]);
    assert!(d.lock("control", Duration::from_secs(1)).is_err());
    plan(vec![at("flock", 1, Do::Errno(libc::ENOLCK))]);
    assert!(
        matches!(d.lock_state("control"), Read::Indeterminate(f) if f.errno == Some(libc::ENOLCK))
    );
    plan(vec![]);
}

// ---------------------------------------------------------------------------------------------------- strace

fn strace() -> String {
    ["strace", "/run/current-system/sw/bin/strace"]
        .into_iter()
        .find(|s| {
            Command::new(s)
                .arg("-V")
                .output()
                .is_ok_and(|o| o.status.success())
        })
        .expect("strace is needed by this test")
        .to_owned()
}

/// A fresh run directory by its canonical path (strace's `-P` compares paths as the kernel reports them), in a
/// scratch directory of its own.
fn fresh() -> (tempfile::TempDir, PathBuf) {
    let t = tmp();
    let run = fs::canonicalize(t.path()).unwrap().join("run");
    fs::create_dir(&run).unwrap();
    (t, run)
}

/// The role under `strace -D -f`, injecting `how` at the n-th call of `call` on the paths of `file` (the run
/// directory, each directory, the file), for n = 1, 2, … until the child survives: the number of calls hit.
fn sweep(role: &str, file: &str, call: &str, how: &str, check: fn(&Path, &str)) -> u32 {
    for n in 1.. {
        let (_t, run) = fresh();
        let mut wrap: Vec<String> = [strace().as_str(), "-D", "-f", "-qq", "-o", "/dev/null"]
            .map(String::from)
            .into();
        wrap.extend([
            "-e".into(),
            format!("trace={call}"),
            "-e".into(),
            format!("inject={call}:{how}:when={n}"),
        ]);
        let mut p = run.clone();
        wrap.extend(["-P".into(), p.display().to_string()]);
        for c in file.split('/') {
            p.push(c);
            wrap.extend(["-P".into(), p.display().to_string()]);
        }
        let (said, status) = spawn(role, &run, &wrap).finish();
        let why = format!("{role}: {call} {how} at call {n}");
        if said == ["ok"] && status.success() {
            return n - 1;
        }
        if how == "signal=KILL" {
            assert_eq!(
                (said.len(), status.signal()),
                (0, Some(libc::SIGKILL)),
                "{why}: {said:?}"
            );
        } else {
            assert_eq!(said, ["err"], "{why}: {status:?}");
        }
        check(&run, &why);
        assert!(n < 50, "{why}: never survives");
    }
    unreachable!()
}

#[test]
#[ignore = "strace: needs strace (the gates run it)"]
fn strace_kills_and_errors_at_every_call_of_create_and_append() {
    let create = [
        ("mkdirat", 3),
        ("openat", 7),
        ("renameat2", 1),
        ("fsync", 4),
    ];
    let append = [
        ("mkdirat", 3),
        ("openat", 7),
        ("write", 1),
        ("fdatasync", 1),
        ("fsync", 4),
    ];
    for how in ["signal=KILL", "error=EIO", "error=ENOSPC"] {
        for (call, n) in create {
            assert_eq!(
                sweep("create_once", CREATE_AT, call, how, check_created),
                n,
                "create: {call} {how}"
            );
        }
        for (call, n) in append {
            assert_eq!(
                sweep("append_once", LINES_AT, call, how, check_appended),
                n,
                "append: {call} {how}"
            );
        }
    }
}

#[test]
#[ignore = "strace: needs strace (the gates run it)"]
fn strace_k7_settle_is_one_syncfs_and_its_error_is_returned() {
    let none = |_: &Path, _: &str| {};
    assert_eq!(sweep("settle_once", "x", "syncfs", "error=EIO", none), 1);
}

/// The traced calls of the role `observed`, those that name the run directory, in order.
fn observed_calls() -> (Vec<String>, String) {
    let (t, run) = fresh();
    let log = t.path().join("strace.log");
    let set = "trace=openat,mkdirat,write,fsync,fdatasync,renameat2,unlinkat,syncfs,flock";
    let wrap: Vec<String> = [
        strace().as_str(),
        "-f",
        "-qq",
        "-y",
        "-s",
        "64",
        "-e",
        set,
        "-o",
    ]
    .map(String::from)
    .into_iter()
    .chain([log.display().to_string()])
    .collect();
    let (said, status) = spawn("observed", &run, &wrap).finish();
    assert!(status.success() && said == ["ok"], "{said:?} {status:?}");
    let r = format!("<{}", run.display());
    let calls = fs::read_to_string(&log)
        .unwrap()
        .lines()
        .filter(|l| l.contains(&r))
        .map(String::from)
        .collect();
    (calls, r)
}

#[test]
#[ignore = "strace: needs strace (the gates run it)"]
fn strace_the_system_calls_in_their_order_with_their_flags() {
    let (calls, r) = observed_calls();
    let dir = |p: &str| {
        if p.is_empty() {
            format!("{r}>")
        } else {
            format!("{r}/{p}>")
        }
    };
    let (a, b, c) = (dir("a"), dir("a/b"), dir("a/b/c"));
    let tmp_fd = format!("{r}/a/b/c/.r.json.new-");
    let lines_fd = format!("{r}/a/b/c/l.jsonl>");
    let syncs_up = |v: &mut Vec<Vec<String>>| {
        for d in [&c, &b, &a, &dir("")] {
            v.push(vec!["fsync(".into(), format!("{d})")]);
        }
    };
    let mut expect: Vec<Vec<String>> = vec![];
    for (parent, name) in [(dir(""), "a"), (a.clone(), "b"), (b.clone(), "c")] {
        expect.push(vec!["mkdirat(".into(), format!("{parent}, \"{name}\"")]);
        expect.push(vec![
            "openat(".into(),
            format!("{parent}, \"{name}\""),
            "O_DIRECTORY".into(),
            "= ".into(),
        ]);
    }
    for taken in [false, true] {
        let flags = ["O_WRONLY", "O_CREAT", "O_EXCL", "O_NOFOLLOW", "O_CLOEXEC"].map(String::from);
        expect.push(
            [
                vec!["openat(".into(), format!("{c}, \".r.json.new-")],
                flags.to_vec(),
            ]
            .concat(),
        );
        expect.push(vec!["write(".into(), tmp_fd.clone()]);
        expect.push(vec!["fsync(".into(), tmp_fd.clone()]);
        let end = if taken { "= -1 EEXIST" } else { "= 0" };
        expect.push(vec![
            "renameat2(".into(),
            format!("{c}, \"r.json\", RENAME_NOREPLACE) {end}"),
        ]);
        if taken {
            expect.push(vec!["unlinkat(".into(), format!("{c}, \".r.json.new-")]);
        }
        syncs_up(&mut expect);
    }
    for _ in 0..2 {
        let flags = [
            "O_WRONLY",
            "O_CREAT",
            "O_APPEND",
            "O_NONBLOCK",
            "O_NOFOLLOW",
            "O_CLOEXEC",
        ]
        .map(String::from);
        expect.push(
            [
                vec!["openat(".into(), format!("{c}, \"l.jsonl\"")],
                flags.to_vec(),
            ]
            .concat(),
        );
        expect.push(vec!["write(".into(), format!("{lines_fd}, \"\\n")]);
        expect.push(vec!["fdatasync(".into(), lines_fd.clone()]);
        syncs_up(&mut expect);
    }
    let read = ["O_RDONLY", "O_NONBLOCK", "O_NOFOLLOW", "O_CLOEXEC"].map(String::from);
    expect.push(
        [
            vec!["openat(".into(), format!("{c}, \"l.jsonl\"")],
            read.to_vec(),
        ]
        .concat(),
    );
    expect.push(vec!["syncfs(".into(), format!("{})", dir(""))]);
    expect.push(vec![
        "openat(".into(),
        format!("{}, \"control\"", dir("")),
        "O_DIRECTORY".into(),
    ]);
    expect.push(vec![
        "flock(".into(),
        format!("{r}/control>, LOCK_EX|LOCK_NB) = 0"),
    ]);
    expect.push(vec![
        "flock(".into(),
        format!("{r}/control>, LOCK_SH|LOCK_NB) = -1 EAGAIN"),
    ]);
    let mut at = 0;
    for e in &expect {
        let found = calls[at..]
            .iter()
            .position(|l| e.iter().all(|s| l.contains(s.as_str())));
        let i = found.unwrap_or_else(|| {
            panic!(
                "not found after call {at}: {e:?}\n{}",
                calls[at..].join("\n")
            )
        });
        at += i + 1;
    }
    // every open below the run directory refuses links and is closed on exec; exactly one syncfs
    for l in calls
        .iter()
        .filter(|l| l.contains("openat(") && !l.contains("AT_FDCWD"))
    {
        assert!(l.contains("O_NOFOLLOW") && l.contains("O_CLOEXEC"), "{l}");
    }
    assert_eq!(calls.iter().filter(|l| l.contains("syncfs(")).count(), 1);
}
