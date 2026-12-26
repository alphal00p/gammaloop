//! A repeated set-aside of a work directory never loses or overwrites earlier work. The stamp is injected
//! ([`super::set_aside_as`]): no clock, no sleep, no environment variable, and each test in its own temporary
//! directory.

use std::path::{Path, PathBuf};

use super::{SET_ASIDE_CANDIDATES, SetAsideNamesTaken, set_aside_as};

/// A work directory `c0-x` under `parent`, holding one file `marker` with `bytes`.
fn work_with(parent: &Path, bytes: &[u8]) -> PathBuf {
    let work = parent.join("c0-x");
    std::fs::create_dir(&work).unwrap();
    std::fs::write(work.join("marker"), bytes).unwrap();
    work
}

/// What is at `p`, by kind and contents: a directory's files (name, bytes) in name order, a file's bytes, a link's
/// target.
fn state(p: &Path) -> (&'static str, Vec<(String, Vec<u8>)>) {
    use std::os::unix::ffi::OsStrExt;
    let t = std::fs::symlink_metadata(p).unwrap().file_type();
    if t.is_symlink() {
        ("link", vec![(String::new(), std::fs::read_link(p).unwrap().as_os_str().as_bytes().to_vec())])
    } else if t.is_dir() {
        let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(p)
            .unwrap()
            .map(|e| e.unwrap().path())
            .map(|f| (f.file_name().unwrap().to_string_lossy().into_owned(), std::fs::read(&f).unwrap()))
            .collect();
        files.sort();
        ("dir", files)
    } else {
        ("file", vec![(String::new(), std::fs::read(p).unwrap())])
    }
}

/// The names in `dir`, sorted.
fn names(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> =
        std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    v.sort();
    v
}

fn gone(p: &Path) -> bool {
    std::fs::symlink_metadata(p).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
}

/// The same stamp twice. Two distinct destinations, `…earlier-S` and `…earlier-S.1`, hold A and B byte for byte; the
/// work directory is gone after each call.
#[test]
fn the_same_stamp_twice_keeps_both_set_asides() {
    let d = tempfile::tempdir().unwrap();
    let work = work_with(d.path(), b"A: the first evaluation\n");
    let a = set_aside_as(&work, "S", SET_ASIDE_CANDIDATES).unwrap();
    assert_eq!(a, d.path().join("c0-x.earlier-S"));
    assert!(gone(&work), "the work directory is gone after the first call");
    let work = work_with(d.path(), b"B: the second evaluation\n");
    let b = set_aside_as(&work, "S", SET_ASIDE_CANDIDATES).unwrap();
    assert_eq!(b, d.path().join("c0-x.earlier-S.1"));
    assert!(gone(&work), "the work directory is gone after the second call");
    assert_eq!(state(&a), ("dir", vec![("marker".to_string(), b"A: the first evaluation\n".to_vec())]));
    assert_eq!(state(&b), ("dir", vec![("marker".to_string(), b"B: the second evaluation\n".to_vec())]));
    assert_eq!(names(d.path()), ["c0-x.earlier-S", "c0-x.earlier-S.1"]);
}

/// An occupied first name. Whatever is at `…earlier-S` before the call (made by `occupy`) stays untouched: still
/// present, the same kind, the same contents; the work goes to `…earlier-S.1` with its contents intact.
fn occupied_first_name_stays_untouched(occupy: impl Fn(&Path), kind: &str) {
    let d = tempfile::tempdir().unwrap();
    let work = work_with(d.path(), b"W: this evaluation\n");
    let base = d.path().join("c0-x.earlier-S");
    occupy(&base);
    let before = state(&base);
    assert_eq!(before.0, kind);
    let to = set_aside_as(&work, "S", SET_ASIDE_CANDIDATES).unwrap();
    assert_eq!(to, d.path().join("c0-x.earlier-S.1"), "{kind}");
    assert_eq!(state(&base), before, "the occupant ({kind}) is untouched");
    assert_eq!(state(&to), ("dir", vec![("marker".to_string(), b"W: this evaluation\n".to_vec())]), "{kind}");
    assert!(gone(&work), "{kind}");
    assert_eq!(names(d.path()), ["c0-x.earlier-S", "c0-x.earlier-S.1"], "{kind}");
}

/// An EMPTY directory at the first name (a plain rename would replace it).
#[test]
fn an_empty_directory_at_the_first_name_is_never_replaced() {
    occupied_first_name_stays_untouched(|b| std::fs::create_dir(b).unwrap(), "dir");
}

/// A NON-EMPTY directory at the first name.
#[test]
fn a_non_empty_directory_at_the_first_name_is_never_replaced() {
    occupied_first_name_stays_untouched(
        |b| {
            std::fs::create_dir(b).unwrap();
            std::fs::write(b.join("marker"), b"E: an earlier evaluation\n").unwrap();
        },
        "dir",
    );
}

/// A regular file at the first name.
#[test]
fn a_file_at_the_first_name_is_never_replaced() {
    occupied_first_name_stays_untouched(|b| std::fs::write(b, b"F: a file\n").unwrap(), "file");
}

/// D2 (d), beyond the order's three cases: a link (dangling) at the first name.
#[test]
fn a_link_at_the_first_name_is_never_replaced() {
    occupied_first_name_stays_untouched(|b| std::os::unix::fs::symlink("nowhere", b).unwrap(), "link");
}

/// An unrelated error (the work's parent directory without write permission, 0o500). The call fails with the
/// original message and its source error; the work directory and its contents stay in place and no candidate is
/// created. The mode is restored before any assertion. Run as root, the parent is writable: nothing is asserted.
#[test]
fn an_unrelated_error_keeps_the_original_failure_and_moves_nothing() {
    use std::os::unix::ffi::OsStrExt;
    use std::os::unix::fs::PermissionsExt;
    let d = tempfile::tempdir().unwrap();
    let parent = d.path().join("p");
    std::fs::create_dir(&parent).unwrap();
    let work = work_with(&parent, b"W: this evaluation\n");
    let restore = std::fs::metadata(&parent).unwrap().permissions();
    std::fs::set_permissions(&parent, std::fs::Permissions::from_mode(0o500)).unwrap();
    let c = std::ffi::CString::new(parent.as_os_str().as_bytes()).unwrap();
    let writable = unsafe { libc::access(c.as_ptr(), libc::W_OK) } == 0;
    let r = set_aside_as(&work, "S", SET_ASIDE_CANDIDATES);
    std::fs::set_permissions(&parent, restore).unwrap();
    if writable {
        return;
    }
    let e = r.unwrap_err();
    let text = format!("{e:#}");
    assert!(text.contains(&format!("setting the earlier work directory {} aside", work.display())), "{text}");
    assert!(e.downcast_ref::<SetAsideNamesTaken>().is_none(), "{text}");
    assert!(
        e.chain().any(|s| s
            .downcast_ref::<std::io::Error>()
            .is_some_and(|io| io.kind() == std::io::ErrorKind::PermissionDenied)),
        "the source error is kept: {text}"
    );
    assert_eq!(state(&work), ("dir", vec![("marker".to_string(), b"W: this evaluation\n".to_vec())]));
    assert_eq!(names(&parent), ["c0-x"], "no candidate is created");
}

/// The bound. With `max_candidates` 3 and all three names taken (an empty directory, a file, a non-empty
/// directory), the named error lists the base name and the bound; nothing is moved and nothing is changed.
#[test]
fn every_name_taken_is_the_named_error_and_moves_nothing() {
    let d = tempfile::tempdir().unwrap();
    let work = work_with(d.path(), b"W: this evaluation\n");
    let base = d.path().join("c0-x.earlier-S");
    std::fs::create_dir(&base).unwrap();
    std::fs::write(d.path().join("c0-x.earlier-S.1"), b"F: a file\n").unwrap();
    std::fs::create_dir(d.path().join("c0-x.earlier-S.2")).unwrap();
    std::fs::write(d.path().join("c0-x.earlier-S.2").join("marker"), b"E: an earlier evaluation\n").unwrap();
    let all = [work.clone(), base.clone(), d.path().join("c0-x.earlier-S.1"), d.path().join("c0-x.earlier-S.2")];
    let before: Vec<_> = all.iter().map(|p| state(p)).collect();
    let e = set_aside_as(&work, "S", 3).unwrap_err();
    let taken = e.downcast_ref::<SetAsideNamesTaken>().expect("the named error");
    assert_eq!((&taken.work, &taken.base, taken.bound), (&work, &base, 3));
    let text = format!("{e:#}");
    assert!(text.contains("SetAsideNamesTaken") && text.contains(&base.display().to_string()), "{text}");
    assert!(text.contains("all 3 candidate names"), "{text}");
    assert_eq!(all.iter().map(|p| state(p)).collect::<Vec<_>>(), before, "nothing is moved or changed");
    assert_eq!(names(d.path()), ["c0-x", "c0-x.earlier-S", "c0-x.earlier-S.1", "c0-x.earlier-S.2"]);
}
