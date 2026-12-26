//! File-system primitives of the run directory: atomic writes, exclusive
//! creation, checksummed lines, hashing.
//!
//! Every file another process may read is either written whole into a
//! temporary name in the same directory, synced and renamed into place
//! ([`write_atomic`]), or created exclusively with `O_EXCL`
//! ([`create_exclusive`]), or appended line by line with a checksum per
//! line ([`append_line`], [`read_checked_lines`]) so that a torn last line is
//! recognised and dropped.
//!
//! These are the helpers of work files; record files are written through
//! [`crate::run::dir`]. A publication syncs its directory and returns that
//! sync's error; every error keeps its `io::Error` as its source (a caller can
//! tell ENOSPC from EIO); a failed write removes its temporary; an appended
//! line begins with a newline.

use std::fs::{self, File, OpenOptions};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use eyre::{Result, WrapErr, eyre};
use sha2::{Digest, Sha256};

/// `bytes` in lower-case hexadecimal.
pub fn hex(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(2 * bytes.len());
    for b in bytes {
        out.push_str(&format!("{b:02x}"));
    }
    out
}

/// Lower-case hexadecimal sha256 of `bytes`.
pub fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

/// The buffer of [`sha256_file`]'s streaming read, bytes.
pub const SHA256_FILE_BUFFER: usize = 1 << 20;

/// sha256 of a file's content: the digest [`sha256_hex`] gives of the whole content, read in pieces of
/// [`SHA256_FILE_BUFFER`] bytes, so the memory is the buffer's, not the file's (CL-1: a run's inputs include
/// gigabyte binaries). Every error is `reading <path>` with the `io::Error` as its source.
pub fn sha256_file(path: &Path) -> Result<String> {
    let what = || format!("reading {}", path.display());
    let mut f = File::open(path).wrap_err_with(what)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; SHA256_FILE_BUFFER];
    loop {
        match f.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => h.update(&buf[..n]),
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e).wrap_err_with(what),
        }
    }
    Ok(hex(&h.finalize()))
}

/// The identity of an executable: `blake3:` and the BLAKE3 digest of its
/// bytes (BLAKE3 rather than sha256 because a debug build of sha256 needs
/// seconds per hundred MB, and every worker hashes its own executable).
pub fn exe_digest(path: &Path) -> Result<String> {
    let mut f = File::open(path).wrap_err_with(|| format!("opening {}", path.display()))?;
    let mut h = blake3::Hasher::new();
    std::io::copy(&mut f, &mut h)?;
    Ok(format!("blake3:{}", h.finalize().to_hex()))
}

/// sha256 of a list of strings, each terminated by a NUL byte (no ambiguity
/// between `["ab", "c"]` and `["a", "bc"]`).
pub fn sha256_parts<S: AsRef<str>>(parts: &[S]) -> String {
    let mut h = Sha256::new();
    for p in parts {
        h.update(p.as_ref().as_bytes());
        h.update([0u8]);
    }
    hex(&h.finalize())
}

/// The refusal of a run root given in another spelling than its one form (run control's checks split, rule C):
/// the units' reader refuses it, and so do `drive --run` and `worker --run` before anything else ([`run_root`]).
pub const ROOT_FORM: &str = "REFUSED [RootForm] the run's root must be given as an absolute, normalised path: it \
                             starts with '/', has no empty, '.' or '..' component and no trailing '/'";

/// Whether `bytes` is a path of plain components: no empty, `.` or `..` component, no trailing `/`; absolute (it
/// starts with `/`) or relative (it does not), as `absolute` says.
///
/// ```
/// use gammaloop_renorm::fsutil::plain_path;
/// assert!(plain_path(b"/runs/a", true) && plain_path(b"work/G", false));
/// assert!(!plain_path(b"/runs/a/", true) && !plain_path(b"/runs/./a", true) && !plain_path(b"runs/a", true));
/// ```
pub fn plain_path(bytes: &[u8], absolute: bool) -> bool {
    let rest = if absolute {
        bytes.strip_prefix(b"/")
    } else {
        (!bytes.starts_with(b"/")).then_some(bytes)
    };
    rest.is_some_and(|r| r.split(|c| *c == b'/').all(|c| !c.is_empty() && c != b"." && c != b".."))
}

/// THE RUN'S ROOT at the command line's boundary (`drive --run`, `worker --run`): the root in its one spelling
/// ([`ROOT_FORM`]), text that a worker's argument carries unchanged (UTF-8), and a directory that is not a link at its
/// own name (the components above it are the operator's: searched, links followed). Anything else is refused BY NAME
/// before any run data is opened or any work dispatched, so that an invalid root never first appears as a unit's
/// failure; the driver, its layout, the workers' argument and the units then use these very bytes. A relative root is
/// refused, not anchored; a root longer than one operating-system pathname is refused as unreadable.
///
/// ```
/// use gammaloop_renorm::fsutil::run_root;
/// let dir = tempfile::tempdir().unwrap();
/// let root = dir.path().join("run");
/// std::fs::create_dir(&root).unwrap();
/// assert_eq!(run_root(&root).unwrap(), root);
/// let refused = |p: &std::path::Path| format!("{:#}", run_root(p).unwrap_err());
/// assert!(refused(std::path::Path::new("run")).contains("REFUSED [RootForm]"));
/// assert!(refused(&root.join(".")).contains("REFUSED [RootForm]"));
/// let link = dir.path().join("link");
/// std::os::unix::fs::symlink(&root, &link).unwrap();
/// assert!(refused(&link).contains("REFUSED [RootUnreadable]"));
/// ```
pub fn run_root(run: &Path) -> Result<PathBuf> {
    use std::os::unix::ffi::OsStrExt;
    let shown = run.display();
    if !plain_path(run.as_os_str().as_bytes(), true) {
        return Err(eyre!("{ROOT_FORM}: {shown}"));
    }
    if run.to_str().is_none() {
        return Err(eyre!(
            "REFUSED [RootForm] the run's root {shown} is not UTF-8: a worker's argument cannot carry it unchanged"
        ));
    }
    let meta = fs::symlink_metadata(run).map_err(|e| eyre!("REFUSED [RootUnreadable] the run's root {shown}: {e}"))?;
    if meta.file_type().is_symlink() {
        return Err(eyre!(
            "REFUSED [RootUnreadable] the run's root {shown} is a link: no link is followed at the root's name"
        ));
    }
    if !meta.is_dir() {
        return Err(eyre!("REFUSED [RootUnreadable] the run's root {shown} is not a directory"));
    }
    Ok(run.to_path_buf())
}

/// Seconds since the epoch, as a float.
pub fn now_s() -> f64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs_f64())
        .unwrap_or(0.0)
}

/// UTC time stamp `YYYY-MM-DDTHH:MM:SSZ` of `now_s()`.
pub fn utc_stamp() -> String {
    utc_stamp_of(now_s())
}

/// UTC time stamp of a number of seconds since the epoch.
pub fn utc_stamp_of(t: f64) -> String {
    let secs = t.max(0.0) as i64;
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    let (h, m, s) = (rem / 3600, (rem % 3600) / 60, rem % 60);
    // civil-from-days (H. Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let mo = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if mo <= 2 { y + 1 } else { y };
    format!("{y:04}-{mo:02}-{d:02}T{h:02}:{m:02}:{s:02}Z")
}

/// Creates the parent directory of `path`.
pub fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).wrap_err_with(|| format!("creating {}", parent.display()))?;
    }
    Ok(())
}

/// The space a process of the user can still write where `path` lies, GB (10^9 bytes).
pub fn free_gb(path: &Path) -> Result<f64> {
    use std::os::unix::ffi::OsStrExt;
    let c = std::ffi::CString::new(path.as_os_str().as_bytes())?;
    let mut s = std::mem::MaybeUninit::<libc::statvfs>::uninit();
    // SAFETY: a valid C string and a buffer of the call's type, read only when the call succeeded.
    if unsafe { libc::statvfs(c.as_ptr(), s.as_mut_ptr()) } != 0 {
        return Err(io::Error::last_os_error()).wrap_err_with(|| format!("statvfs {}", path.display()));
    }
    let s = unsafe { s.assume_init() };
    Ok(s.f_bavail as f64 * s.f_frsize as f64 / 1e9)
}

/// The load of the host over five minutes.
pub fn load_5min() -> Result<f64> {
    let text = fs::read_to_string("/proc/loadavg")?;
    let word = text.split_whitespace().nth(1).ok_or_else(|| eyre!("/proc/loadavg: {text:?}"))?;
    Ok(word.parse()?)
}

/// The memory a new process of the host can still have, GiB.
pub fn mem_available_gib() -> Result<f64> {
    let text = fs::read_to_string("/proc/meminfo")?;
    let line = text.lines().find_map(|l| l.strip_prefix("MemAvailable:")).ok_or_else(|| eyre!("/proc/meminfo has no MemAvailable"))?;
    let kib: f64 = line.trim().trim_end_matches("kB").trim_end().parse()?;
    Ok(kib / (1u64 << 20) as f64)
}

/// The host name as the system gives it.
fn raw_host_name() -> Option<String> {
    let mut buf = [0u8; 256];
    // SAFETY: gethostname writes at most buf.len() bytes into buf.
    let rc = unsafe { libc::gethostname(buf.as_mut_ptr() as *mut libc::c_char, buf.len()) };
    let n = buf.iter().position(|&b| b == 0).unwrap_or(buf.len());
    (rc == 0).then(|| String::from_utf8_lossy(&buf[..n]).into_owned())
}

/// The host name (for temporary file names).
pub fn host_name() -> String {
    raw_host_name().map_or_else(|| "host".into(), |h| h.chars().filter(|c| c.is_ascii_alphanumeric() || *c == '-').collect())
}

/// The node that a host name means: its first label in lower case, every other character kept. `None`: it names none.
#[must_use]
pub fn node_of(host: &str) -> Option<String> {
    let label = host.split('.').next().unwrap_or_default().to_ascii_lowercase();
    (!["", "?", "host", "localhost"].contains(&label.as_str())).then_some(label)
}

/// The node this program runs on, as [`node_of`] writes it; `?` if the system does not tell.
#[must_use]
pub fn node_name() -> String {
    raw_host_name().and_then(|h| node_of(&h)).unwrap_or_else(|| "?".into())
}

/// The temporary file of [`write_atomic`] and [`create_exclusive`] for
/// `path`: `.<file name>.tmp.<host>.<pid>.<nanoseconds>` in the same
/// directory.
pub fn tmp_name(path: &Path) -> PathBuf {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let unique = format!(
        ".{name}.tmp.{}.{}.{}",
        host_name(),
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    );
    path.with_file_name(unique)
}

/// `bytes` written into a new file `tmp` and synced.
fn write_synced(tmp: &Path, bytes: &[u8]) -> Result<()> {
    File::create(tmp)
        .and_then(|mut f| {
            f.write_all(bytes)?;
            f.sync_all()
        })
        .wrap_err_with(|| format!("writing {}", tmp.display()))
}

/// Syncs the directory that holds `path` (`.` for a bare name).
fn sync_dir_of(path: &Path) -> Result<()> {
    let dir = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    File::open(dir)
        .and_then(|d| d.sync_all())
        .wrap_err_with(|| format!("syncing the directory {}", dir.display()))
}

/// Writes `bytes` to `path` atomically: a temporary file in the same
/// directory, `fsync`, rename, `fsync` of the directory (its error returned).
/// A failure removes the temporary.
pub fn write_atomic(path: &Path, bytes: &[u8]) -> Result<()> {
    ensure_parent(path)?;
    let tmp = tmp_name(path);
    let r = write_synced(&tmp, bytes).and_then(|()| {
        fs::rename(&tmp, path).wrap_err_with(|| format!("renaming into {}", path.display()))
    });
    if r.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    r?;
    sync_dir_of(path)
}

/// Removes, below `root`, the temporary files of [`write_atomic`] left by
/// processes of this host that no longer run (a process killed between its
/// write and its rename). Returns how many were removed. A link is not followed: what lies behind it may have writers
/// elsewhere, with this host's name in another container too.
pub fn remove_dead_temps(root: &Path) -> usize {
    let host = host_name();
    let mut n = 0;
    let mut stack = vec![root.to_path_buf()];
    while let Some(d) = stack.pop() {
        let Ok(rd) = fs::read_dir(&d) else { continue };
        for e in rd.flatten() {
            let p = e.path();
            if e.file_type().is_ok_and(|t| t.is_dir()) {
                stack.push(p);
                continue;
            }
            let name = e.file_name().to_string_lossy().into_owned();
            let Some(i) = name.find(".tmp.") else {
                continue;
            };
            let mut parts = name[i + 5..].split('.');
            let (Some(h), Some(pid)) = (
                parts.next(),
                parts.next().and_then(|x| x.parse::<i32>().ok()),
            ) else {
                continue;
            };
            // SAFETY: kill with signal 0 only checks that the process exists.
            let alive = unsafe { libc::kill(pid, 0) } == 0;
            if h == host && !alive && fs::remove_file(&p).is_ok() {
                n += 1;
            }
        }
    }
    n
}

/// Creates `path` exclusively with the content `bytes`, atomically: the
/// content is written to a temporary file first and then hard-linked to
/// `path` (`link` fails if `path` exists), so `path` never exists empty or
/// half-written (a writer killed between creation and write would leave a
/// claim nobody can attribute). `Ok(false)` when `path` exists already.
/// After the link the directory is synced and its error returned; the
/// temporary is removed in every case.
pub fn create_exclusive(path: &Path, bytes: &[u8]) -> Result<bool> {
    ensure_parent(path)?;
    let tmp = tmp_name(path);
    let r = write_synced(&tmp, bytes).map(|()| fs::hard_link(&tmp, path));
    let _ = fs::remove_file(&tmp);
    match r? {
        Ok(()) => sync_dir_of(path).map(|()| true),
        Err(e) if e.kind() == io::ErrorKind::AlreadyExists => Ok(false),
        Err(e) => Err(e).wrap_err_with(|| format!("creating {} exclusively", path.display())),
    }
}

/// Sets the modification time of `path` to now (the heartbeat of a claim).
pub fn touch(path: &Path) -> Result<()> {
    let f = OpenOptions::new()
        .write(true)
        .open(path)
        .wrap_err_with(|| format!("opening {} for a heartbeat", path.display()))?;
    f.set_modified(SystemTime::now())?;
    Ok(())
}

/// Age in seconds of a file's modification time; `None` if it is missing.
pub fn age_s(path: &Path) -> Option<f64> {
    let m = fs::metadata(path).ok()?.modified().ok()?;
    Some(
        SystemTime::now()
            .duration_since(m)
            .map(|d| d.as_secs_f64())
            .unwrap_or(0.0),
    )
}

/// One checksummed line: `<sha256 of payload> <payload>\n` (the payload a
/// single-line JSON text).
pub fn checked_line(payload: &str) -> String {
    debug_assert!(!payload.contains('\n'));
    format!("{} {payload}\n", sha256_hex(payload.as_bytes()))
}

/// Appends one checksummed line to `path` in ONE write and syncs it. The line begins with a newline: a line
/// torn by an earlier kill never glues to it; readers skip empty lines. A short count is an error (an
/// `io::Error` of kind `WriteZero`), never completed by a second write.
///
/// After an append returns an error (a short count, a write error or a sync error) the file may hold zero or
/// one valid copy of that line; this module never retries; the caller must not append that line again to the
/// same file; a caller that cannot tolerate either outcome propagates the failure, and in release 1 that ends
/// the attempt (the state is Indeterminate).
pub fn append_line(path: &Path, payload: &str) -> Result<()> {
    ensure_parent(path)?;
    let f = OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .wrap_err_with(|| format!("opening {} for append", path.display()))?;
    let line = format!("\n{}", checked_line(payload));
    let what = || format!("appending to {}", path.display());
    let buf = line.as_bytes();
    #[cfg(test)]
    let buf = crate::run::fault::cut(crate::run::fault::hook("write", "")?, buf);
    let n = (&f).write(buf).wrap_err_with(what)?;
    if n < line.len() {
        let short = format!("a short write: {n} of {} bytes", line.len());
        return Err(io::Error::new(io::ErrorKind::WriteZero, short)).wrap_err_with(what);
    }
    f.sync_data().wrap_err_with(what)
}

/// One line of a checksummed-line file: `None` for an empty line, `Some(Ok(payload))` for a valid one,
/// `Some(Err(()))` for one whose checksum (or UTF-8) fails.
fn checked_payload(line: Vec<u8>) -> Option<std::result::Result<String, ()>> {
    let Ok(text) = String::from_utf8(line) else {
        return Some(Err(()));
    };
    if text.is_empty() {
        return None;
    }
    Some(match text.split_once(' ') {
        Some((sum, payload)) if sum == sha256_hex(payload.as_bytes()) => Ok(payload.to_owned()),
        _ => Err(()),
    })
}

/// The payloads of the valid checksummed lines of `path` (empty if missing).
/// A line whose checksum fails (a torn or corrupted line) is skipped and
/// counted in the second value.
pub fn read_checked_lines(path: &Path) -> Result<(Vec<String>, usize)> {
    let f = match File::open(path) {
        Ok(f) => f,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok((Vec::new(), 0)),
        Err(e) => return Err(eyre!("opening {}: {e}", path.display())),
    };
    let mut good = Vec::new();
    let mut bad = 0;
    for line in BufReader::new(f).split(b'\n') {
        match checked_payload(line?) {
            None => {}
            Some(Ok(payload)) => good.push(payload),
            Some(Err(())) => bad += 1,
        }
    }
    Ok((good, bad))
}

/// [`read_checked_lines`] of bytes already read (one read of a file serves its digest and its lines).
pub fn checked_lines_in(bytes: &[u8]) -> (Vec<String>, usize) {
    let mut good = Vec::new();
    let mut bad = 0;
    for line in bytes.split(|b| *b == b'\n') {
        match checked_payload(line.to_vec()) {
            None => {}
            Some(Ok(payload)) => good.push(payload),
            Some(Err(())) => bad += 1,
        }
    }
    (good, bad)
}

/// An advisory exclusive lock (`flock`) held while the value lives.
pub struct FileLock {
    _file: File,
    path: PathBuf,
}

impl FileLock {
    /// Tries to take the lock without waiting; `Ok(None)` if another process
    /// holds it.
    pub fn try_lock(path: &Path) -> Result<Option<FileLock>> {
        ensure_parent(path)?;
        let file = OpenOptions::new()
            .create(true)
            .truncate(false)
            .write(true)
            .read(true)
            .open(path)
            .wrap_err_with(|| format!("opening lock {}", path.display()))?;
        use std::os::fd::AsRawFd;
        // SAFETY: flock on a valid descriptor owned by `file`.
        let rc = unsafe { libc::flock(file.as_raw_fd(), libc::LOCK_EX | libc::LOCK_NB) };
        if rc != 0 {
            let err = io::Error::last_os_error();
            if err.raw_os_error() == Some(libc::EWOULDBLOCK) {
                return Ok(None);
            }
            return Err(eyre!("flock {}: {err}", path.display()));
        }
        Ok(Some(FileLock {
            _file: file,
            path: path.to_owned(),
        }))
    }

    /// The path of the lock file.
    pub fn path(&self) -> &Path {
        &self.path
    }
}

/// Serialises `value` as one line of JSON.
pub fn json_line<T: serde::Serialize>(value: &T) -> Result<String> {
    Ok(serde_json::to_string(value)?)
}

/// Reads a JSON file.
pub fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T> {
    let bytes = fs::read(path).wrap_err_with(|| format!("reading {}", path.display()))?;
    serde_json::from_slice(&bytes).wrap_err_with(|| format!("parsing {}", path.display()))
}

/// Writes a JSON file atomically (pretty, with a final newline).
pub fn write_json_atomic<T: serde::Serialize>(path: &Path, value: &T) -> Result<()> {
    let mut text = serde_json::to_string_pretty(value)?;
    text.push('\n');
    write_atomic(path, text.as_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checked_lines_drop_torn_and_corrupted_lines() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.jsonl");
        append_line(&p, "{\"a\":1}").unwrap();
        append_line(&p, "{\"a\":2}").unwrap();
        // a torn line and a corrupted line
        let mut f = OpenOptions::new().append(true).open(&p).unwrap();
        f.write_all(b"0000 {\"a\":3}\n").unwrap();
        f.write_all(b"deadbeef {\"a\":").unwrap();
        let (good, bad) = read_checked_lines(&p).unwrap();
        assert_eq!(good, vec!["{\"a\":1}", "{\"a\":2}"]);
        assert_eq!(bad, 2);
    }

    #[test]
    fn a_line_appended_after_a_torn_one_reads() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.jsonl");
        append_line(&p, "{\"a\":1}").unwrap();
        OpenOptions::new()
            .append(true)
            .open(&p)
            .unwrap()
            .write_all(b"deadbeef {\"a\":")
            .unwrap();
        append_line(&p, "{\"a\":2}").unwrap();
        let (good, bad) = read_checked_lines(&p).unwrap();
        assert_eq!(
            (good, bad),
            (vec!["{\"a\":1}".to_owned(), "{\"a\":2}".to_owned()], 1)
        );
    }

    #[test]
    fn a_failed_atomic_write_keeps_its_errno_and_removes_its_temporary() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("d");
        fs::create_dir(&p).unwrap();
        fs::write(p.join("x"), b"x").unwrap();
        let e = write_atomic(&p, b"y").unwrap_err();
        let errno = e
            .chain()
            .find_map(|c| c.downcast_ref::<io::Error>())
            .and_then(|e| e.raw_os_error());
        assert!(
            matches!(
                errno,
                Some(libc::EISDIR) | Some(libc::ENOTEMPTY) | Some(libc::EEXIST)
            ),
            "{e:#}"
        );
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn temporary_files_of_dead_processes_of_this_host_are_removed() {
        let dir = tempfile::tempdir().unwrap();
        let h = host_name();
        let dead = dir.path().join(format!(".r.jsonl.tmp.{h}.999999999.1"));
        let alive = dir
            .path()
            .join(format!(".r.jsonl.tmp.{h}.{}.1", std::process::id()));
        let other = dir.path().join(".r.jsonl.tmp.otherhost.999999999.1");
        for p in [&dead, &alive, &other] {
            std::fs::write(p, b"x").unwrap();
        }
        assert_eq!(remove_dead_temps(dir.path()), 1);
        assert!(!dead.exists() && alive.exists() && other.exists());
        write_atomic(&dir.path().join("f"), b"y").unwrap();
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 3);
    }

    #[test]
    fn exclusive_creation_happens_once() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("c");
        assert!(create_exclusive(&p, b"1").unwrap());
        assert!(!create_exclusive(&p, b"2").unwrap());
        assert_eq!(fs::read(&p).unwrap(), b"1");
    }

    #[test]
    fn utc_stamp_of_known_instants() {
        assert_eq!(utc_stamp_of(0.0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_stamp_of(1_796_212_800.0), "2026-12-02T12:00:00Z");
    }

    #[test]
    fn lock_is_exclusive_between_descriptors() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("l");
        let a = FileLock::try_lock(&p).unwrap();
        assert!(a.is_some());
        assert!(FileLock::try_lock(&p).unwrap().is_none());
        drop(a);
        assert!(FileLock::try_lock(&p).unwrap().is_some());
    }

    /// The streaming [`sha256_file`] equals [`sha256_hex`] of the whole content for sizes around its buffer
    /// (pseudo-random bytes), and the two known vectors (the empty file, "abc"); a missing file is the error
    /// `reading <path>` with its `NotFound` source.
    #[test]
    fn streaming_sha256_file_equals_the_whole_content_digest() {
        let dir = tempfile::tempdir().unwrap();
        let b = SHA256_FILE_BUFFER;
        // a fixed linear congruential sequence: reproducible, no dependency
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        for size in [0, 1, b - 1, b, b + 1, 3 * b + 17] {
            let bytes: Vec<u8> = (0..size)
                .map(|_| {
                    x = x
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1_442_695_040_888_963_407);
                    x.to_be_bytes()[0]
                })
                .collect();
            let p = dir.path().join(format!("f{size}"));
            fs::write(&p, &bytes).unwrap();
            assert_eq!(
                sha256_file(&p).unwrap(),
                sha256_hex(&fs::read(&p).unwrap()),
                "{size} B"
            );
        }
        let empty = dir.path().join("empty");
        fs::write(&empty, b"").unwrap();
        assert_eq!(
            sha256_file(&empty).unwrap(),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        let abc = dir.path().join("abc");
        fs::write(&abc, b"abc").unwrap();
        assert_eq!(
            sha256_file(&abc).unwrap(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        let missing = dir.path().join("missing");
        let e = sha256_file(&missing).unwrap_err();
        assert!(
            format!("{e:#}").starts_with(&format!("reading {}", missing.display())),
            "{e:#}"
        );
        let kind = e
            .chain()
            .find_map(|c| c.downcast_ref::<io::Error>())
            .map(io::Error::kind);
        assert_eq!(kind, Some(io::ErrorKind::NotFound), "{e:#}");
    }
}
