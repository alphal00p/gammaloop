//! The run directory and its record files.
//!
//! **K1.** [`Dir::open`] opens the run directory once, by the path the operator gave. Every other call takes a
//! relative path of plain names (no `..`, no name that begins with a dot, nothing absolute; refused before any
//! system call), opens its directories one after another from that descriptor with `O_NOFOLLOW`, and works in
//! those descriptors only. Nothing is remembered between calls. **K2.** [`Dir::create`] streams its source into
//! a new dot name, syncs it, renames it with `RENAME_NOREPLACE` and syncs every directory up to the run
//! directory, the deepest first, also when the name was taken: `None`. **K4.** [`Dir::append`] writes one
//! checksummed line between two newlines in ONE write; [`Dir::lines`] skips empty lines and hands out a line
//! that fails its checksum as [`Line::Bad`]. **K5.** A read has four outcomes ([`Read`]): below the handle
//! ENOENT is Missing, everything else that fails is Indeterminate; a file is opened without blocking and must
//! be a regular file. **K7.** [`Dir::settle`] is one `syncfs`. **K8.** The run lock is the `flock` on the
//! directory `control`; [`Dir::lock`] and [`Dir::lock_state`] take the directory (the session's lock is on the
//! run directory itself). **K9.** The fault hooks of the tests exist only under `cfg(test)` (`super::fault`).

use std::ffi::{CStr, CString, OsStr, OsString};
use std::fmt;
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, Read as _};
use std::os::fd::{AsFd, AsRawFd, BorrowedFd, FromRawFd, IntoRawFd};
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::OpenOptionsExt;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, eyre};
use sha2::{Digest as _, Sha256};

use crate::fsutil::sha256_hex;

/// The fault hook of the tests before a system call (K9: nothing at all without `cfg(test)`).
macro_rules! hook {
    ($call:literal, $name:expr) => {
        #[cfg(test)]
        let _ = super::fault::hook($call, $name)?;
    };
}

/// How often [`Dir::lock`] tries again while it waits.
const TRY_EVERY: Duration = Duration::from_millis(20);

/// A read that failed: nothing is known of what was to be read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IoFault {
    pub path: PathBuf,
    pub op: &'static str,
    pub errno: Option<i32>,
    pub message: String,
}

impl IoFault {
    fn new(op: &'static str, path: &Path, e: &io::Error) -> IoFault {
        IoFault {
            path: path.to_owned(),
            op,
            errno: e.raw_os_error(),
            message: e.to_string(),
        }
    }
}

impl fmt::Display for IoFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "could not {} {}: {}",
            self.op,
            self.path.display(),
            self.message
        )
    }
}

impl std::error::Error for IoFault {}

/// The outcome of a read: match all four.
#[derive(Debug, Clone, PartialEq, Eq)]
#[must_use]
pub enum Read<T> {
    /// Read (and verified, where the reader verifies).
    Valid(T),
    /// The name, or a directory above it below the run directory, does not exist.
    Missing,
    /// Bytes were read and their check failed: why.
    Corrupt(String),
    /// The read itself failed (EIO, EACCES, ESTALE, a link, a FIFO, a directory or file where the other is due).
    Indeterminate(IoFault),
}

impl<T> Read<T> {
    /// The outcome of an operation whose ENOENT can only mean absence: ENOENT is Missing, every other error
    /// Indeterminate. A read by path follows links, and through a dangling one it answers ENOENT: so a DECISIVE
    /// read (a record, or a work file whose absence and unreadability decide different things) goes through
    /// [`Dir::file`], [`Dir::lines`] or `read_record` below the run's handle, which never follow a link.
    pub fn of(op: &'static str, path: &Path, r: io::Result<T>) -> Read<T> {
        match r {
            Ok(v) => Read::Valid(v),
            Err(e) if e.kind() == io::ErrorKind::NotFound => Read::Missing,
            Err(e) => Read::Indeterminate(IoFault::new(op, path, &e)),
        }
    }

    /// The value mapped; the other outcomes kept.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Read<U> {
        self.and_then(|v| Read::Valid(f(v)))
    }

    /// The value checked further; the other outcomes kept.
    pub fn and_then<U>(self, f: impl FnOnce(T) -> Read<U>) -> Read<U> {
        match self {
            Read::Valid(v) => f(v),
            Read::Missing => Read::Missing,
            Read::Corrupt(why) => Read::Corrupt(why),
            Read::Indeterminate(fault) => Read::Indeterminate(fault),
        }
    }
}

/// The run directory: one descriptor, and the path it was opened by (for messages only).
#[derive(Debug)]
pub struct Dir {
    fd: File,
    path: PathBuf,
}

/// A name in a listed directory, and whether it is itself a directory (no link followed).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Entry {
    pub name: OsString,
    pub dir: bool,
}

/// What [`Dir::create`] published: the sha256 and the length of the bytes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Digest {
    pub sha256: String,
    pub len: u64,
}

/// One non-empty line of a line file, as [`Dir::lines`] hands it out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Line<'a> {
    /// Its checksum verifies: the payload.
    Valid(&'a str),
    /// Torn, damaged or not UTF-8: skipped as if it had never been written.
    Bad,
    /// Longer than the bound: skipped, never held.
    TooLong,
}

/// The counts of a [`Dir::lines`] read.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct LineCounts {
    pub valid: u64,
    pub bad: u64,
    pub too_long: u64,
}

/// A lock, held until dropped: the kernel frees it at the last close of its open file description, so also when its
/// holder dies. Its descriptor is close-on-exec; `as_fd` gives it (the session hands a copy to its children).
#[derive(Debug)]
pub struct RunLock {
    dir: File,
}

impl AsFd for RunLock {
    fn as_fd(&self) -> BorrowedFd<'_> {
        self.dir.as_fd()
    }
}

/// The answer of [`Dir::lock`]: held, or busy after the wait (an outcome, not an error).
#[derive(Debug)]
pub enum Lock {
    Held(RunLock),
    Busy,
}

/// The answer of [`Dir::lock_state`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LockState {
    Free,
    Held,
}

/// The directories of one call: the run's descriptor, then each one opened below it.
struct Walk<'a> {
    run: &'a File,
    dirs: Vec<(File, &'a str)>,
}

impl Walk<'_> {
    fn last(&self) -> &File {
        self.dirs.last().map_or(self.run, |(f, _)| f)
    }

    /// `fsync` of every directory of the walk, the deepest first, the run directory last.
    fn sync(&self) -> io::Result<()> {
        for (f, name) in self.dirs.iter().rev() {
            fsync(f, name)?;
        }
        fsync(self.run, "")
    }
}

/// The components of a relative path of plain names; refused before any system call.
fn parts(at: &str) -> Result<Vec<&str>> {
    let parts: Vec<&str> = at.split('/').collect();
    if parts
        .iter()
        .any(|p| p.is_empty() || p.starts_with('.') || p.contains('\0'))
    {
        return Err(eyre!(
            "{at:?} is not a relative path of plain names (empty, absolute, dot or NUL component)"
        ));
    }
    Ok(parts)
}

/// The directories and the name of the file `at` (see [`parts`]).
fn split(at: &str) -> Result<(Vec<&str>, &str)> {
    let mut dirs = parts(at)?;
    let name = dirs.pop().ok_or_else(|| eyre!("an empty path"))?;
    Ok((dirs, name))
}

fn c_name(name: &str) -> io::Result<CString> {
    CString::new(name).map_err(|_| io::Error::from(io::ErrorKind::InvalidInput))
}

fn cvt(rc: libc::c_int) -> io::Result<libc::c_int> {
    if rc < 0 {
        Err(io::Error::last_os_error())
    } else {
        Ok(rc)
    }
}

fn openat(dir: &File, name: &str, flags: libc::c_int) -> io::Result<File> {
    hook!("openat", name);
    let c = c_name(name)?;
    // SAFETY: a valid directory descriptor and a NUL-terminated name.
    let fd =
        cvt(unsafe { libc::openat(dir.as_raw_fd(), c.as_ptr(), flags, 0o666 as libc::c_uint) })?;
    // SAFETY: a new descriptor that nothing else owns.
    Ok(unsafe { File::from_raw_fd(fd) })
}

fn mkdirat(dir: &File, name: &str) -> io::Result<()> {
    hook!("mkdirat", name);
    let c = c_name(name)?;
    // SAFETY: a valid directory descriptor and a NUL-terminated name.
    cvt(unsafe { libc::mkdirat(dir.as_raw_fd(), c.as_ptr(), 0o777) }).map(drop)
}

#[cfg_attr(not(test), allow(unused_variables))]
fn fsync(f: &File, name: &str) -> io::Result<()> {
    hook!("fsync", name);
    // SAFETY: a valid descriptor.
    cvt(unsafe { libc::fsync(f.as_raw_fd()) }).map(drop)
}

#[cfg_attr(not(test), allow(unused_variables))]
fn fdatasync(f: &File, name: &str) -> io::Result<()> {
    hook!("fdatasync", name);
    // SAFETY: a valid descriptor.
    cvt(unsafe { libc::fdatasync(f.as_raw_fd()) }).map(drop)
}

/// One `write`: the count the kernel took.
#[cfg_attr(not(test), allow(unused_variables))]
fn write_once(f: &File, buf: &[u8], name: &str) -> io::Result<usize> {
    #[cfg(test)]
    let cut = super::fault::hook("write", name)?;
    #[cfg(test)]
    let buf = super::fault::cut(cut, buf);
    // SAFETY: a valid descriptor and a buffer of `buf.len()` bytes.
    let n = unsafe { libc::write(f.as_raw_fd(), buf.as_ptr().cast(), buf.len()) };
    #[cfg(test)]
    if cut == super::fault::Cut::HalfKill {
        // SAFETY: kills this process.
        unsafe { libc::kill(libc::getpid(), libc::SIGKILL) };
    }
    if n < 0 {
        Err(io::Error::last_os_error())
    } else {
        Ok(n as usize)
    }
}

/// `flock(how | LOCK_NB)`: true taken, false held elsewhere.
#[cfg_attr(not(test), allow(unused_variables))]
fn flock_nb(f: &File, name: &str, how: libc::c_int) -> io::Result<bool> {
    let flock = || -> io::Result<libc::c_int> {
        hook!("flock", name);
        // SAFETY: a valid descriptor.
        cvt(unsafe { libc::flock(f.as_raw_fd(), how | libc::LOCK_NB) })
    };
    match flock() {
        Ok(_) => Ok(true),
        Err(e) if e.raw_os_error() == Some(libc::EWOULDBLOCK) => Ok(false),
        Err(e) => Err(e),
    }
}

/// A file read with the hook before each `read`.
struct Hooked<'a> {
    file: File,
    #[cfg_attr(not(test), allow(dead_code))]
    name: &'a str,
}

impl io::Read for Hooked<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        hook!("read", self.name);
        self.file.read(buf)
    }
}

/// The last component of `at` (the file name the hooks see).
fn last_name(at: &str) -> &str {
    at.rsplit('/').next().unwrap_or(at)
}

/// Lower-case hexadecimal of `bytes`.
fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// The checksum check of one line (without its newlines).
fn check_line(line: &[u8]) -> Line<'_> {
    let Ok(text) = std::str::from_utf8(line) else {
        return Line::Bad;
    };
    match text.split_once(' ') {
        Some((sum, payload)) if sum == sha256_hex(payload.as_bytes()) => Line::Valid(payload),
        _ => Line::Bad,
    }
}

/// Counts a line (a too-long one, else its check; an empty one is skipped) and hands it to `f`.
fn emit_line(line: &[u8], too_long: bool, counts: &mut LineCounts, f: &mut dyn FnMut(Line<'_>)) {
    let l = if too_long {
        Line::TooLong
    } else if line.is_empty() {
        return;
    } else {
        check_line(line)
    };
    match l {
        Line::Valid(_) => counts.valid += 1,
        Line::Bad => counts.bad += 1,
        Line::TooLong => counts.too_long += 1,
    }
    f(l);
}

/// Streams the lines of `r`, each held up to `max_line` bytes (a longer one is skipped to its newline).
fn scan_lines(
    mut r: impl BufRead,
    max_line: usize,
    mut f: impl FnMut(Line<'_>),
) -> io::Result<LineCounts> {
    let mut counts = LineCounts::default();
    let mut line: Vec<u8> = Vec::new();
    let mut too_long = false;
    loop {
        let buf = match r.fill_buf() {
            Ok(b) => b,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if buf.is_empty() {
            break;
        }
        let (chunk, end) = match buf.iter().position(|&b| b == b'\n') {
            Some(i) => (&buf[..i], Some(i + 1)),
            None => (buf, None),
        };
        if !too_long {
            if line.len() + chunk.len() > max_line {
                too_long = true;
                line.clear();
            } else {
                line.extend_from_slice(chunk);
            }
        }
        let used = end.unwrap_or(buf.len());
        r.consume(used);
        if end.is_some() {
            emit_line(&line, too_long, &mut counts, &mut f);
            line.clear();
            too_long = false;
        }
    }
    emit_line(&line, too_long, &mut counts, &mut f);
    Ok(counts)
}

/// The entries of the directory `dir` (consumed), dot names left out, sorted by name.
#[cfg_attr(not(test), allow(unused_variables))]
fn entries(dir: File, name: &str) -> io::Result<Vec<Entry>> {
    hook!("read", name);
    let fd = dir.into_raw_fd();
    // SAFETY: `fd` is an open directory descriptor; on success the stream owns it.
    let stream = unsafe { libc::fdopendir(fd) };
    if stream.is_null() {
        let e = io::Error::last_os_error();
        // SAFETY: fdopendir failed, so `fd` is still ours.
        unsafe { libc::close(fd) };
        return Err(e);
    }
    struct Stream(*mut libc::DIR);
    impl Drop for Stream {
        fn drop(&mut self) {
            // SAFETY: a stream from fdopendir, closed once.
            unsafe { libc::closedir(self.0) };
        }
    }
    let stream = Stream(stream);
    let mut out = Vec::new();
    loop {
        // SAFETY: errno is thread-local; readdir sets it on error only.
        unsafe { *libc::__errno_location() = 0 };
        // SAFETY: a valid stream; the entry stays valid until the next readdir on it.
        let e = unsafe { libc::readdir(stream.0) };
        if e.is_null() {
            let err = io::Error::last_os_error();
            if err.raw_os_error() == Some(0) {
                break;
            }
            return Err(err);
        }
        // SAFETY: d_name is NUL-terminated.
        let (d_name, d_type) = unsafe { (CStr::from_ptr((*e).d_name.as_ptr()), (*e).d_type) };
        let n = d_name.to_bytes();
        if n.first() == Some(&b'.') {
            continue;
        }
        let dir = match d_type {
            libc::DT_DIR => true,
            libc::DT_UNKNOWN => {
                // SAFETY: a zeroed stat filled by fstatat on the stream's descriptor, no link followed.
                let mut st: libc::stat = unsafe { std::mem::zeroed() };
                cvt(unsafe {
                    libc::fstatat(
                        libc::dirfd(stream.0),
                        d_name.as_ptr(),
                        &mut st,
                        libc::AT_SYMLINK_NOFOLLOW,
                    )
                })?;
                st.st_mode & libc::S_IFMT == libc::S_IFDIR
            }
            _ => false,
        };
        out.push(Entry {
            name: OsStr::from_bytes(n).to_owned(),
            dir,
        });
    }
    out.sort_by(|a, b| a.name.cmp(&b.name));
    Ok(out)
}

impl Dir {
    /// Opens the run directory by the operator's path (links above and at it are the kernel's to resolve).
    pub fn open(run: &Path) -> Read<Dir> {
        let open = || -> io::Result<File> {
            hook!("openat", &run.to_string_lossy());
            OpenOptions::new()
                .read(true)
                .custom_flags(libc::O_DIRECTORY) // std opens every file with O_CLOEXEC
                .open(run)
        };
        Read::of("open", run, open()).map(|fd| Dir {
            fd,
            path: run.to_owned(),
        })
    }

    /// The directories `dirs` opened one after another from the run's descriptor; with `make`, a missing one
    /// is made (EEXIST is success) and opened.
    fn walk<'a>(&'a self, dirs: &[&'a str], make: bool) -> io::Result<Walk<'a>> {
        let flags = libc::O_RDONLY | libc::O_DIRECTORY | libc::O_NOFOLLOW | libc::O_CLOEXEC;
        let mut w = Walk {
            run: &self.fd,
            dirs: Vec::with_capacity(dirs.len()),
        };
        for &name in dirs {
            let f = match openat(w.last(), name, flags) {
                Err(e) if make && e.kind() == io::ErrorKind::NotFound => {
                    match mkdirat(w.last(), name) {
                        Err(e) if e.kind() != io::ErrorKind::AlreadyExists => return Err(e),
                        _ => openat(w.last(), name, flags)?,
                    }
                }
                r => r?,
            };
            w.dirs.push((f, name));
        }
        Ok(w)
    }

    fn fault(&self, op: &'static str, at: &str, e: &io::Error) -> IoFault {
        IoFault::new(op, &self.path.join(at), e)
    }

    fn refused(&self, at: &str, why: eyre::Report) -> IoFault {
        IoFault {
            path: self.path.join(at),
            op: "open",
            errno: None,
            message: format!("{why}"),
        }
    }

    /// The regular file at `at`, opened without blocking: Missing when it or a directory above it does not
    /// exist; Indeterminate for every other failure (a link, a FIFO, a directory, EIO, EACCES, ...).
    pub fn file(&self, at: &str) -> Read<File> {
        let (dirs, name) = match split(at) {
            Ok(p) => p,
            Err(why) => return Read::Indeterminate(self.refused(at, why)),
        };
        let flags = libc::O_RDONLY | libc::O_NOFOLLOW | libc::O_NONBLOCK | libc::O_CLOEXEC;
        let opened = self
            .walk(&dirs, false)
            .and_then(|w| openat(w.last(), name, flags));
        Read::of("open", &self.path.join(at), opened).and_then(|f| match f.metadata() {
            Ok(m) if m.file_type().is_file() => Read::Valid(f),
            Ok(m) => Read::Indeterminate(IoFault {
                path: self.path.join(at),
                op: "open",
                errno: None,
                message: format!("not a regular file ({:?})", m.file_type()),
            }),
            Err(e) => Read::Indeterminate(self.fault("stat", at, &e)),
        })
    }

    /// The names in the directory `at` (`""`: the run directory), sorted, dot names left out.
    pub fn list(&self, at: &str) -> Read<Vec<Entry>> {
        let opened = match self.dir_at(at) {
            Ok(o) => o,
            Err(why) => return Read::Indeterminate(self.refused(at, why)),
        };
        Read::of("open", &self.path.join(at), opened).and_then(|d| {
            entries(d, at).map_or_else(
                |e| Read::Indeterminate(self.fault("list", at, &e)),
                Read::Valid,
            )
        })
    }

    /// Streams the lines of the line file `at` to `f`, each held up to `max_line` bytes. After Indeterminate,
    /// discard what was handed out.
    pub fn lines(&self, at: &str, max_line: usize, f: impl FnMut(Line<'_>)) -> Read<LineCounts> {
        self.file(at).and_then(|file| {
            match scan_lines(
                BufReader::new(Hooked {
                    file,
                    name: last_name(at),
                }),
                max_line,
                f,
            ) {
                Ok(c) => Read::Valid(c),
                Err(e) => Read::Indeterminate(self.fault("read", at, &e)),
            }
        })
    }

    /// The bytes of the regular file `at`, or its length when that is above `max` (then nothing is read).
    pub(super) fn bytes(&self, at: &str, max: u64) -> Read<std::result::Result<Vec<u8>, u64>> {
        self.file(at).and_then(|file| {
            let len = match file.metadata() {
                Ok(m) => m.len(),
                Err(e) => return Read::Indeterminate(self.fault("stat", at, &e)),
            };
            if len > max {
                return Read::Valid(Err(len));
            }
            let mut out = Vec::new();
            match (Hooked {
                file,
                name: last_name(at),
            })
            .take(max + 1)
            .read_to_end(&mut out)
            {
                Ok(_) => Read::Valid(Ok(out)),
                Err(e) => Read::Indeterminate(self.fault("read", at, &e)),
            }
        })
    }

    /// Publishes the bytes of `from` at `at` once: `Some` with their digest, or `None` when the name is
    /// taken (then read what is there). After an error, rest nothing on the name.
    pub fn create(&self, at: &str, mut from: impl io::Read) -> Result<Option<Digest>> {
        let (dirs, name) = split(at)?;
        let path = self.path.join(at);
        let walk = self
            .walk(&dirs, true)
            .wrap_err_with(|| format!("opening the directories of {}", path.display()))?;
        let dir = walk.last();
        let (file, tmp) = dot_file(dir, name)
            .wrap_err_with(|| format!("creating a temporary for {}", path.display()))?;
        let published = copy(&mut from, &file, &tmp)
            .and_then(|digest| {
                fsync(&file, &tmp).wrap_err("syncing the temporary")?;
                match renameat2_noreplace(dir, &tmp, name) {
                    Ok(()) => Ok(Some(digest)),
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => Ok(None),
                    Err(e) => Err(e).wrap_err("renaming the temporary"),
                }
            })
            .wrap_err_with(|| format!("creating {}", path.display()));
        if !matches!(published, Ok(Some(_)))
            && let Ok(c) = c_name(&tmp)
        {
            // SAFETY: a valid directory descriptor and a NUL-terminated name; best effort.
            unsafe { libc::unlinkat(dir.as_raw_fd(), c.as_ptr(), 0) };
        }
        let published = published?;
        walk.sync()
            .wrap_err_with(|| format!("syncing the directories of {}", path.display()))?;
        Ok(published)
    }

    /// Appends one checksummed line in one write that begins and ends with a newline, then syncs it and every
    /// directory up to the run directory. A payload with a newline is refused. A short count is an error (an
    /// `io::Error` of kind `WriteZero`), never completed by a second write.
    ///
    /// After an append returns an error (a short count, a write error or a sync error) the file may hold zero or
    /// one valid copy of that line; this module never retries; the caller must not append that line again to the
    /// same file; a caller that cannot tolerate either outcome propagates the failure, and in release 1 that ends
    /// the attempt (the state is Indeterminate).
    pub fn append(&self, at: &str, payload: &str) -> Result<()> {
        if payload.contains('\n') {
            return Err(eyre!("a line for {at} with a newline in it"));
        }
        let (dirs, name) = split(at)?;
        let path = self.path.join(at);
        let walk = self
            .walk(&dirs, true)
            .wrap_err_with(|| format!("opening the directories of {}", path.display()))?;
        let flags = libc::O_WRONLY
            | libc::O_APPEND
            | libc::O_CREAT
            | libc::O_NOFOLLOW
            | libc::O_NONBLOCK
            | libc::O_CLOEXEC;
        let file = openat(walk.last(), name, flags)
            .wrap_err_with(|| format!("opening {}", path.display()))?;
        let m = file
            .metadata()
            .wrap_err_with(|| format!("stat of {}", path.display()))?;
        if !m.file_type().is_file() {
            return Err(eyre!(
                "{} is not a regular file ({:?})",
                path.display(),
                m.file_type()
            ));
        }
        let line = format!("\n{} {payload}\n", sha256_hex(payload.as_bytes()));
        let n = write_once(&file, line.as_bytes(), name)
            .wrap_err_with(|| format!("appending to {}", path.display()))?;
        if n < line.len() {
            let short = format!("a short write: {n} of {} bytes", line.len());
            return Err(io::Error::new(io::ErrorKind::WriteZero, short))
                .wrap_err_with(|| format!("appending to {}", path.display()));
        }
        fdatasync(&file, name).wrap_err_with(|| format!("syncing {}", path.display()))?;
        walk.sync()
            .wrap_err_with(|| format!("syncing the directories of {}", path.display()))
    }

    /// One `syncfs` of the run's file system.
    pub fn settle(&self) -> Result<()> {
        let synced = || -> io::Result<()> {
            hook!("syncfs", "");
            // SAFETY: a valid descriptor.
            cvt(unsafe { libc::syncfs(self.fd.as_raw_fd()) }).map(drop)
        };
        synced().wrap_err_with(|| format!("syncfs of the file system of {}", self.path.display()))
    }

    /// The directory `at` opened anew, as a component is (`""`: the run directory itself): the outer error is a
    /// refused path, the inner one that of the open.
    fn dir_at(&self, at: &str) -> Result<io::Result<File>> {
        let flags = libc::O_RDONLY | libc::O_DIRECTORY | libc::O_NOFOLLOW | libc::O_CLOEXEC;
        if at.is_empty() {
            return Ok(openat(&self.fd, ".", flags));
        }
        let parts = parts(at)?;
        let last = |mut w: Walk<'_>| w.dirs.pop().map(|(f, _)| f);
        Ok(self
            .walk(&parts, false)
            .and_then(|w| last(w).ok_or_else(|| io::ErrorKind::InvalidInput.into())))
    }

    /// A lock: the exclusive `flock` on the directory `at` (`"control"`: the run lock; `""`: the run directory
    /// itself, the session's), tried again every 20 ms until `wait` is over. Busy is an outcome; any other failure,
    /// the directory missing included, is an error. Nothing is created.
    pub fn lock(&self, at: &str, wait: Duration) -> Result<Lock> {
        let path = self.path.join(at);
        let deadline = Instant::now()
            .checked_add(wait)
            .ok_or_else(|| eyre!("a wait of {wait:?} has no deadline"))?;
        let dir = self
            .dir_at(at)?
            .wrap_err_with(|| format!("opening {}", path.display()))?;
        loop {
            if flock_nb(&dir, last_name(at), libc::LOCK_EX)
                .wrap_err_with(|| format!("flock of {}", path.display()))?
            {
                return Ok(Lock::Held(RunLock { dir }));
            }
            let now = Instant::now();
            if now >= deadline {
                return Ok(Lock::Busy);
            }
            std::thread::sleep(TRY_EVERY.min(deadline - now));
        }
    }

    /// Whether the lock on the directory `at` is held now: a shared `flock`, tried once and let go at once.
    pub fn lock_state(&self, at: &str) -> Read<LockState> {
        let opened = match self.dir_at(at) {
            Ok(o) => o,
            Err(why) => return Read::Indeterminate(self.refused(at, why)),
        };
        Read::of("open", &self.path.join(at), opened).and_then(|dir| {
            match flock_nb(&dir, last_name(at), libc::LOCK_SH) {
                Ok(true) => Read::Valid(LockState::Free),
                Ok(false) => Read::Valid(LockState::Held),
                Err(e) => Read::Indeterminate(self.fault("flock", at, &e)),
            }
        })
    }
}

/// A new dot name `.<name>.new-<16 random hex>` beside `name`, created exclusively (drawn again on EEXIST).
fn dot_file(dir: &File, name: &str) -> io::Result<(File, String)> {
    let flags = libc::O_WRONLY | libc::O_CREAT | libc::O_EXCL | libc::O_NOFOLLOW | libc::O_CLOEXEC;
    let mut taken = io::Error::from(io::ErrorKind::AlreadyExists);
    for _ in 0..8 {
        let mut r = [0u8; 8];
        // SAFETY: a buffer of 8 bytes.
        if unsafe { libc::getrandom(r.as_mut_ptr().cast(), r.len(), 0) } != r.len() as isize {
            return Err(io::Error::last_os_error());
        }
        let tmp = format!(".{name}.new-{}", hex(&r));
        match openat(dir, &tmp, flags) {
            Ok(f) => return Ok((f, tmp)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => taken = e,
            Err(e) => return Err(e),
        }
    }
    Err(taken)
}

/// The source copied into `to` while hashed.
fn copy(from: &mut impl io::Read, to: &File, name: &str) -> Result<Digest> {
    let mut h = Sha256::new();
    let mut len = 0u64;
    let mut buf = vec![0u8; 1 << 16];
    loop {
        let n = match from.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e).wrap_err("reading the source"),
        };
        h.update(&buf[..n]);
        len += n as u64;
        let mut rest = &buf[..n];
        while !rest.is_empty() {
            match write_once(to, rest, name).wrap_err("writing the temporary")? {
                0 => {
                    return Err(io::Error::from(io::ErrorKind::WriteZero))
                        .wrap_err("writing the temporary");
                }
                k => rest = &rest[k..],
            }
        }
    }
    Ok(Digest {
        sha256: hex(&h.finalize()),
        len,
    })
}

fn renameat2_noreplace(dir: &File, from: &str, to: &str) -> io::Result<()> {
    hook!("renameat2", to);
    let (f, t) = (c_name(from)?, c_name(to)?);
    let d = dir.as_raw_fd();
    // SAFETY: valid descriptors and NUL-terminated names.
    cvt(unsafe { libc::renameat2(d, f.as_ptr(), d, t.as_ptr(), libc::RENAME_NOREPLACE) }).map(drop)
}
