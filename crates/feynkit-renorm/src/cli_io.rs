//! THE output helpers of the crate's command-line entries, beside [`crate::cli_args`]: a report's sealed text, a
//! direct entry's output-directory check, its test, the ONE file writer and a report's JSON text. Moved VERBATIM from
//! `bin/feynkit-mu-ladder.rs` (the pure-move commit); the one change is that the command's [`Scope`] is a PARAMETER of
//! [`sealed_report_text`] (it was the binary's process-wide `SCOPE`). No model logic; no `{:?}` of a `Command`, an
//! environment or a spawn error.
//!
//! A step's SIDE file (`order-step --breaking-out FILE`) is checked against the step's output directory before any
//! input is opened ([`side_file_why_not`]) and written by the EXCLUSIVE writer [`write_new_file`] (a new staging file,
//! published by a hard link that never replaces), first of the outputs of [`write_outputs`], which removes it again
//! when the store or the report cannot be written.
//!
//! A side file's path never ends in a separator or `/.`; the check BINDS the side file's directory ([`SideDir`]: the
//! path and its identity `(dev, ino)`) and the side file is published only into that same directory; beside a side
//! file the step's store and report are written exclusively as well, so that a late collision fails and never
//! replaces; and a file this invocation made is removed (its staging name, or its published name on a later failure)
//! only while that name is still the same file in the same directory ([`withdraw_new_file`]), otherwise it is
//! preserved and the conflict reported.
//!
//! THE CONTRACT of these checks is a SINGLE WRITER with STABLE invocation directories. The command assumes that, while
//! it runs, no other process changes its side or output directory or any ancestor of them (symbolic links included),
//! writes or replaces names in them, or recycles the identities (inode numbers) of the files and directories it made.
//! Under that contract the refusals above are decisions; outside it they are path-based snapshots (`(dev, ino)` read
//! by path, no held directory, a check and a removal in two steps) and guarantee nothing against a concurrent mutator,
//! which is out of scope for this command. Within the contract a failure of the file system itself is decided as
//! follows: an exclusive write is COMMITTED by its hard link, the last fallible step of the write; the removal of its
//! staging name afterwards is cleanup only and never an error (a name left there is a second name of the published
//! file, [`NewFile::staging_left`]). So the report's publication is the last fallible step of [`write_outputs`]: a
//! report once linked stays, with every other output.

use std::io::Write as _;
use std::os::unix::ffi::OsStrExt as _;
use std::os::unix::fs::MetadataExt as _;
use std::path::{Component, Path, PathBuf};

use serde_json::{Value, json};

use crate::mu_ladder::provenance::Outcome;

type Res<T> = Result<T, String>;

/// Which side of the boundary a command is on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scope {
    /// THE ENTRY of the solve: the contract (the hash chain, the three rules of order, the one rule for
    /// `final`) is about these commands.
    Entry,
    /// A DEVELOPMENT TOOL: outside the entry's contract; its output is never by itself evidence for an acceptance.
    /// Every report it writes carries `"development_tool": true` and [`DEVELOPMENT_TOOL`].
    DevelopmentTool,
}

/// The fixed sentence every report of a development tool carries (`development_tool_scope`).
pub const DEVELOPMENT_TOOL: &str =
    "a development tool outside the entry's contract: not reviewed; never evidence for an acceptance by itself";

/// A report's text, sealed by the one rule for `outcome`: every fallible step of a report before any of it is
/// written. `scope`: the command's side of the boundary.
///
/// # Errors
///
/// The seal's and [`report_text`]'s.
pub fn sealed_report_text(v: &Value, outcome: Outcome, scope: Scope) -> Res<String> {
    let mut sealed = v.clone();
    crate::mu_ladder::provenance::seal(&mut sealed, outcome)?;
    // the boundary: a development tool's report says so, with the fixed sentence
    if scope != Scope::Entry {
        sealed["development_tool"] = json!(true);
        sealed["development_tool_scope"] = json!(DEVELOPMENT_TOOL);
    }
    // Every report states the fields of its zero decisions and every decision whose fields disagreed
    // (`FieldsDisagree` among them; a construction keeps its object, a check refuses, both are listed here)
    sealed["zero_decision_fields"] = json!({
        "fields": crate::exact::decision_fields_text(),
        "rule": "the converted zero and equality decisions take these fields (feynkit_renorm::exact::decision_fields: the two standard primes and two primes outside the first eight of PrimeSequence::standard, which the engine's reconstruction cannot have used); a zero or an equality needs it in every field, a disagreement is refused by name; where a decision goes through exact::decide_in_fields, a non-zero in the first field is final (a value non-zero modulo a prime is non-zero); the converted sites are defence in depth, not an inventory of every decision (the decisions are certified at the boundary)",
        "refusals": crate::orders::fields_refusals(),
    });
    report_text(&sealed)
}

/// The direct entries' check of the output directory: [`fresh_output_dir`]'s test, refused by the module's
/// own name `OutputNotEmpty`, before any input is opened.
pub fn direct_output_dir(out: &Path) -> Res<()> {
    output_dir_why_not(out).map_err(|why| {
        crate::direct_closing::DirectClosingError::OutputNotEmpty(format!(
            "--out {}: {why}; a direct entry's output directory must not exist or must be empty, so that the report beside a store is the report of the invocation that wrote it: REFUSED before any input is opened (the options: --out DIR, a new or empty directory)",
            out.display()
        ))
        .to_string()
    })
}

/// `Ok` when `out` does not exist or is an empty directory; otherwise why not.
pub fn output_dir_why_not(out: &Path) -> Result<(), String> {
    match std::fs::read_dir(out) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(format!("not a readable directory ({e})")),
        Ok(mut entries) => match entries.next() {
            None => Ok(()),
            Some(e) => Err(format!(
                "not empty (it holds {})",
                e.map(|e| e.file_name().to_string_lossy().into_owned()).unwrap_or_else(|e| e.to_string())
            )),
        },
    }
}

/// The ONE function of the command-line entries that writes a file (a store, a report, a planted fixture). It refuses first when
/// an option given has not been read by now (rule 1's assertion, made BEFORE any output, so that the late check of
/// `run` can never refuse after an output exists), makes the file's directory, then writes the text to `PATH.tmp` and
/// renames it into place.
pub fn write_file(path: &Path, text: &str) -> Res<()> {
    refuse_unread_options()?;
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    let tmp = PathBuf::from(format!("{}.tmp", path.display()));
    std::fs::write(&tmp, text).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

/// Rule 1's assertion, shared by the two writers ([`write_file`], [`write_new_file`]): an option given and not read
/// by now is refused BEFORE any output, so that the late check of `run` can never refuse after an output exists.
fn refuse_unread_options() -> Res<()> {
    let unread = crate::cli_args::unread_options();
    if unread.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "option(s) {} given and never read: REFUSED before any output (a defect of the subcommand)",
            unread.join(", ")
        ))
    }
}

/// The staging name of a side file `PATH`: `PATH.tmp`, beside it.
#[must_use]
pub fn side_staging(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".tmp");
    PathBuf::from(s)
}

/// The identity `(dev, ino)` of a file or a directory.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FileId {
    /// The device.
    pub dev: u64,
    /// The inode.
    pub ino: u64,
}

impl FileId {
    fn of(m: &std::fs::Metadata) -> Self {
        Self { dev: m.dev(), ino: m.ino() }
    }
}

/// What [`side_file_why_not`] BINDS, the side file's directory as given and its identity at the check;
/// [`write_new_file`] publishes the side file only into that same directory.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SideDir {
    dir: PathBuf,
    id: FileId,
}

/// What [`write_new_file`] made, the identity of the file (its staging name and its published name are one file, a hard
/// link) and of its directory; [`withdraw_new_file`] removes a name only while it is still that file in that directory
/// (under the single-writer contract of the module).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NewFile {
    /// The file.
    pub file: FileId,
    /// Its directory.
    pub dir: FileId,
    /// The staging name could not be removed after the publication (cleanup only, never an error): it is left
    /// beside the file as a second name of it ([`side_staging`]).
    pub staging_left: bool,
}

/// The directory of a file's path (`.` for a bare name).
fn dir_of(path: &Path) -> &Path {
    path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."))
}

/// The identity of the directory `d` (symbolic links followed).
fn dir_id(d: &Path) -> Res<FileId> {
    std::fs::metadata(d).map(|m| FileId::of(&m)).map_err(|e| format!("{}: {e}", d.display()))
}

/// A step's SIDE file `side` against the step's output directory `out`, decided before any input is opened. `Ok` when
/// the side file and its staging name ([`side_staging`]) do not exist (a dangling symbolic link exists), the side
/// file's directory exists, and neither of the two paths is the output directory, inside it or an ancestor of it,
/// compared on the RESOLVED paths: the existing part by `canonicalize` (symbolic links followed, `.` and `..`
/// resolved), the part that does not exist yet name by name (a `..` or a dangling symbolic link there is refused). So
/// no output of the step (its store, its report, their `.tmp` names, anything below them) can be the side file, and
/// the side file is never in the way of the output directory. Named limit: two mounts of one directory (a bind mount)
/// are different paths here. Otherwise why not.
///
/// A path that ends in a separator or `/.` is refused (`components` drops both, and a trailing separator makes the
/// last name a directory's); `Ok` BINDS the side file's directory ([`SideDir`]), into which alone [`write_new_file`]
/// publishes it.
pub fn side_file_why_not(side: &Path, out: &Path) -> Result<SideDir, String> {
    let raw = side.as_os_str().as_bytes();
    if raw.ends_with(b"/") || raw.ends_with(b"/.") || raw == b"." {
        return Err("it ends in a separator or `/.`: not the path of a file".into());
    }
    let Some(Component::Normal(name)) = side.components().next_back() else {
        return Err("not the path of a file".into());
    };
    for p in [side.to_path_buf(), side_staging(side)] {
        match std::fs::symlink_metadata(&p) {
            Ok(_) => return Err(format!("{} exists", p.display())),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(format!("{}: {e}", p.display())),
        }
    }
    let parent = dir_of(side);
    let dir = std::fs::canonicalize(parent)
        .map_err(|e| format!("its directory {}: {e} (the directory of a side file must exist)", parent.display()))?;
    if !dir.is_dir() {
        return Err(format!("its directory {} is not a directory", parent.display()));
    }
    let out_r = resolved(out)?;
    let side_r = dir.join(name);
    for (what, given, p) in [
        ("the side file", side.to_path_buf(), side_r.clone()),
        ("its staging file", side_staging(side), side_staging(&side_r)),
    ] {
        if p.starts_with(&out_r) || out_r.starts_with(&p) {
            return Err(format!(
                "{what} {} and the step's output directory {} overlap (resolved: {} and {}): the store, the report and their temporary files are the step's own (the options: a side file outside --out)",
                given.display(),
                out.display(),
                p.display(),
                out_r.display()
            ));
        }
    }
    Ok(SideDir { dir: parent.to_path_buf(), id: dir_id(parent)? })
}

/// A path resolved for [`side_file_why_not`]: its longest existing prefix by `canonicalize`, then the rest name by
/// name; a `..` or a dangling symbolic link in the rest is refused. The path is taken by its names first (a
/// trailing separator and `.` dropped), so that every name not resolved is tested as itself (`L/` of a dangling
/// link `L` follows the link; `L` does not).
fn resolved(p: &Path) -> Result<PathBuf, String> {
    let mut rest: Vec<std::ffi::OsString> = Vec::new();
    let mut cur: PathBuf = p.components().collect();
    loop {
        if cur.as_os_str().is_empty() {
            cur = PathBuf::from(".");
        }
        match std::fs::canonicalize(&cur) {
            Ok(mut r) => {
                for n in rest.iter().rev() {
                    r.push(n);
                }
                return Ok(r);
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                if std::fs::symlink_metadata(&cur).is_ok() {
                    return Err(format!("{}: a dangling symbolic link", cur.display()));
                }
                let Some(Component::Normal(n)) = cur.components().next_back() else {
                    return Err(format!("{}: not resolvable name by name", cur.display()));
                };
                rest.push(n.to_owned());
                cur = cur.parent().map(Path::to_path_buf).unwrap_or_default();
            }
            Err(e) => return Err(format!("{}: {e}", cur.display())),
        }
    }
}

/// THE writer of a SIDE file, EXCLUSIVE. Rule 1's assertion first (as [`write_file`]); then the text goes to a NEW
/// staging file [`side_staging`] (`create_new`: an existing staging file is refused, never truncated), is synced, and
/// is published by a hard link to `path`, which never replaces (a `path` that exists by then is refused). No directory
/// is made for a side file (its directory exists, [`side_file_why_not`]). Under the single-writer contract of the
/// module: on `Err` nothing this call made remains, except a file that could not be removed, named in the error.
///
/// `bound` is the side file's [`SideDir`]: the file is written only when its directory is that path and, by its
/// identity read once here, that directory (otherwise nothing is written). `None`: a step output written exclusively
/// beside a side file ([`write_outputs`]); its directory is made, as [`write_file`] makes it. The staging file's
/// identity is read from the file this call created, and every removal is [`withdraw_new_file`]'s, of that file only.
/// These are path-based snapshots: decisions under the module's contract, not guarantees against a concurrent mutator
/// of the directories or their ancestors.
///
/// The hard link COMMITS the write; it is the last fallible step. A failure before it (the staging file made, written
/// or synced; `path` occupied) is an `Err`, the staging file withdrawn. Once linked, `path` is the published file: the
/// removal of the staging name is cleanup only, never an error, and never touches `path` (a name it cannot remove is
/// left, [`NewFile::staging_left`]). `Ok`: the identity of the file published ([`NewFile`]).
pub fn write_new_file(path: &Path, text: &str, bound: Option<&SideDir>) -> Res<NewFile> {
    refuse_unread_options()?;
    let dir = dir_of(path);
    let not_bound = |b: &SideDir| {
        format!(
            "{}: the side file's directory is not the one its check bound ({} then, its identity or the path changed since): REFUSED, nothing written",
            path.display(),
            b.dir.display()
        )
    };
    match bound {
        Some(b) if b.dir.as_path() != dir => return Err(not_bound(b)),
        Some(_) => {}
        None => std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?,
    }
    // the directory's identity read ONCE: compared with the bound one, then the identity of what this call makes
    let dir_now = dir_id(dir)?;
    if let Some(b) = bound
        && dir_now != b.id
    {
        return Err(not_bound(b));
    }
    let tmp = side_staging(path);
    let mut f = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&tmp)
        .map_err(|e| format!("{}: {e} (the staging file of an exclusive write is made new, never reused)", tmp.display()))?;
    let own = match f.metadata() {
        Ok(m) => NewFile { file: FileId::of(&m), dir: dir_now, staging_left: false },
        Err(e) => {
            return Err(format!(
                "{}: {e}: its identity cannot be read, so the staging file this call made is left, not removed",
                tmp.display()
            ));
        }
    };
    let staged = f.write_all(text.as_bytes()).and_then(|()| f.sync_all()).map_err(|e| format!("{}: {e}", tmp.display()));
    drop(f);
    // THE COMMIT: the hard link, which never replaces; the last fallible step of the write
    let published = staged.and_then(|()| {
        std::fs::hard_link(&tmp, path)
            .map_err(|e| format!("{}: {e} (an exclusive write never replaces a file)", path.display()))
    });
    if let Err(e) = published {
        return Err(match withdraw_new_file(&tmp, own) {
            Ok(()) => e,
            Err(c) => format!("{e}; its staging file: {c}"),
        });
    }
    // committed: `path` is the published file; the staging name's removal is cleanup only, never an error
    let left = !staging_removed(&tmp, own);
    Ok(NewFile { staging_left: left, ..own })
}

/// The CLEANUP after an exclusive write's commit, the removal of its staging name `tmp` ([`withdraw_new_file`]);
/// `false` when the name is left. In the crate's own unit-test build only (`cfg(test)`), the test of the commit
/// boundary makes it fail on its thread without removing anything; no other build contains that.
fn staging_removed(tmp: &Path, own: NewFile) -> bool {
    #[cfg(test)]
    if tests::CLEANUP_FAILS.with(std::cell::Cell::get) {
        return false;
    }
    withdraw_new_file(tmp, own).is_ok()
}

/// The rollback of a side file goes on to its staging name when that was left after its commit
/// ([`NewFile::staging_left`]): withdrawn as well ([`withdraw_new_file`]); empty when there is none or it is removed,
/// otherwise why not (`; ...`).
fn staging_withdrawn(path: &Path, own: NewFile) -> String {
    if !own.staging_left {
        return String::new();
    }
    match withdraw_new_file(&side_staging(path), own) {
        Ok(()) => String::new(),
        Err(w) => format!("; {w}"),
    }
}

/// Removes a file THIS invocation made by [`write_new_file`] (its staging name, or its published name when a later
/// write of the invocation fails): only while `path` is still that file (`own.file`, by `symlink_metadata`) in that
/// directory (`own.dir`); a name that is another file by now is a CONFLICT: preserved, not removed, and named in the
/// error. A decision under the single-writer contract of the module: identities read by path, the check and the
/// removal two steps; a recycled inode number is outside it.
pub fn withdraw_new_file(path: &Path, own: NewFile) -> Res<()> {
    let now = dir_id(dir_of(path))
        .and_then(|d| std::fs::symlink_metadata(path).map(|m| (d, FileId::of(&m))).map_err(|e| format!("{}: {e}", path.display())));
    match now {
        Ok((d, f)) if d == own.dir && f == own.file => std::fs::remove_file(path).map_err(|e| {
            format!("{} could not be removed ({e}): it is unfinished, without its report", path.display())
        }),
        Ok(_) => Err(format!(
            "{} is no longer the file this invocation made (its directory or its identity changed): a CONFLICT, it is preserved, not removed",
            path.display()
        )),
        Err(e) => Err(format!("{e}: not identified as the file this invocation made, so not removed")),
    }
}

/// RULE 2's writes in ONE place, called by the binary's `publish` once the report is SEALED (its text formed; nothing
/// is written before): the side file when there is one ([`write_new_file`]), then the store when there is one, then
/// the report, LAST (both [`write_file`]). A failed write of the store or of the report removes the side file this
/// call published; a store without its report keeps the step's reading rule (`header.store_validity`: an unfinished
/// invocation).
///
/// The side file is published into its BOUND directory ([`SideDir`]); beside a side file the store and the report are
/// written EXCLUSIVELY too ([`write_new_file`], `None`), so that a late collision with the side file (its directory
/// changed during the solve) fails and never replaces it; its withdrawal removes it only while it is the file this
/// call made ([`withdraw_new_file`]). Without a side file the writes are [`write_file`]'s, as before.
///
/// The report's publication is the LAST fallible step: an exclusive write fails only before its hard link
/// ([`write_new_file`]), so a report once linked is never followed by an `Err`, the side file is withdrawn only after
/// a store or report that was NOT published (with its staging name, when that was left after its commit), and the
/// command's exit is the published report's `pass`.
pub fn write_outputs(side: Option<(&Path, &str, &SideDir)>, store: Option<(&Path, &str)>, report: (&Path, &str)) -> Res<()> {
    let own = match side {
        Some((p, t, d)) => Some((p, write_new_file(p, t, Some(d))?)),
        None => None,
    };
    let write = |p: &Path, t: &str| if own.is_some() { write_new_file(p, t, None).map(drop) } else { write_file(p, t) };
    let written = match store {
        Some((p, t)) => write(p, t),
        None => Ok(()),
    }
    .and_then(|()| write(report.0, report.1));
    match (written, own) {
        (Err(e), Some((p, own))) => Err(match withdraw_new_file(p, own) {
            Ok(()) => format!("{e}; the side file {} of this invocation is removed", p.display()),
            Err(w) => format!("{e}; {w}"),
        } + staging_withdrawn(p, own).as_str()),
        (written, _) => written,
    }
}

/// A report's JSON text with its `provenance` (what its result rests on) as the FIRST field, so that it stands on
/// the first lines of the file; the other fields follow as `serde_json` writes them. Every report has a provenance:
/// [`sealed_report_text`] seals it.
pub fn report_text(v: &Value) -> Res<String> {
    let mut rest = v.clone();
    let Some(p) = rest.as_object_mut().and_then(|o| o.remove("provenance")) else {
        return serde_json::to_string_pretty(v).map_err(|e| e.to_string());
    };
    let p_text = serde_json::to_string_pretty(&p).map_err(|e| e.to_string())?.replace('\n', "\n  ");
    let body = serde_json::to_string_pretty(&rest).map_err(|e| e.to_string())?;
    let text = match body.strip_prefix("{\n") {
        Some(inner) => format!("{{\n  \"provenance\": {p_text},\n{inner}"),
        None => format!("{{\n  \"provenance\": {p_text}\n}}"),
    };
    // the text is JSON and says what the value says
    let back: Value = serde_json::from_str(&text).map_err(|e| format!("report_text: {e}"))?;
    if back != *v {
        return Err("report_text: the written report differs from the report (refused)".into());
    }
    Ok(text)
}

#[cfg(test)]
mod tests {
    //! THE COMMIT BOUNDARY of an exclusive write. The one fault planted here, [`CLEANUP_FAILS`], exists in this
    //! unit-test build only (`cfg(test)`; no library or binary build has it): on the test's thread the removal of a
    //! staging name AFTER its file is linked fails, as on a file system that turns read-only between the link and the
    //! removal. The outputs stay committed (`Ok`, nothing withdrawn, the staging names left as second names); a failure
    //! BEFORE a commit still fails, with its rollback.

    use std::path::{Path, PathBuf};

    use super::{side_file_why_not, side_staging, write_new_file, write_outputs};

    thread_local! {
        /// On this thread, [`super::staging_removed`] fails without removing anything.
        pub(super) static CLEANUP_FAILS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }

    /// `f` with the staging cleanup failing on this thread; the plant is off again after it.
    fn with_cleanup_failing<T>(f: impl FnOnce() -> T) -> T {
        CLEANUP_FAILS.with(|p| p.set(true));
        let r = f();
        CLEANUP_FAILS.with(|p| p.set(false));
        r
    }

    fn fresh(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("cli_io_commit_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn read(p: &Path) -> String {
        std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
    }

    #[test]
    fn a_linked_report_is_committed_and_a_failed_staging_cleanup_never_fails_the_outputs() {
        let d = fresh("outputs");
        let out = d.join("out");
        let (x, store, report) = (d.join("x.json"), out.join("store_o1_T2.json"), out.join("order1_T2_step.json"));
        let b = side_file_why_not(&x, &out).unwrap();
        let r = with_cleanup_failing(|| write_outputs(Some((&x, "X_L", &b)), Some((&store, "STORE")), (&report, "REPORT")));
        assert_eq!(r, Ok(()), "committed outputs: no Err after the report's link");
        for (p, t) in [(&x, "X_L"), (&store, "STORE"), (&report, "REPORT")] {
            assert_eq!(read(p), t, "{}: published, never withdrawn", p.display());
            assert_eq!(read(&side_staging(p)), t, "{}: the staging name left is a second name of it", p.display());
        }
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn the_exclusive_writer_states_a_staging_name_left_after_its_commit() {
        let d = fresh("writer");
        let out = d.join("out");
        // a side file (bound) and a step output beside it (`None`): committed, `Ok`, the name left stated
        let y = d.join("y.json");
        let by = side_file_why_not(&y, &out).unwrap();
        let own = with_cleanup_failing(|| write_new_file(&y, "Y", Some(&by))).unwrap();
        assert!(own.staging_left && read(&y) == "Y" && read(&side_staging(&y)) == "Y");
        let s = out.join("store.json");
        let own = with_cleanup_failing(|| write_new_file(&s, "S", None)).unwrap();
        assert!(own.staging_left && read(&s) == "S" && read(&side_staging(&s)) == "S");
        // the control: without the plant the staging name is removed and none is stated
        let z = d.join("z.json");
        let own = write_new_file(&z, "Z", Some(&side_file_why_not(&z, &out).unwrap())).unwrap();
        assert!(!own.staging_left && read(&z) == "Z" && !side_staging(&z).exists());
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn a_failure_before_the_report_is_linked_still_fails_and_rolls_the_side_file_back_whole() {
        // the side file committed with its staging name left (planted), then the report's name occupied: `Err`, the
        // report never replaced, the side file withdrawn under BOTH its names; the report's own staging file removed
        let d = fresh("before");
        let out = d.join("out");
        let (x, report) = (d.join("x.json"), out.join("order1_T2_step.json"));
        let b = side_file_why_not(&x, &out).unwrap();
        std::fs::create_dir_all(&out).unwrap();
        std::fs::write(&report, "theirs").unwrap();
        let e = with_cleanup_failing(|| write_outputs(Some((&x, "X_L", &b)), None, (&report, "REPORT"))).unwrap_err();
        assert!(e.contains("never replaces") && e.contains("of this invocation is removed"), "{e}");
        assert!(!x.exists() && !side_staging(&x).exists() && !side_staging(&report).exists(), "{e}");
        assert_eq!(read(&report), "theirs");
        let _ = std::fs::remove_dir_all(d);
    }
}
