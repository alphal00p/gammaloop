//! A corrupted chunk file is detected by its checksum and recomputed; an unreadable one stops the drive.

mod common;
use common::*;

#[test]
fn a_corrupted_chunk_file_is_detected_and_recomputed() {
    let refd = tempfile::tempdir().unwrap();
    let reference = make_run(refd.path(), &config("", "", ""));
    drive_ok(&reference);

    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let n0 = evaluations(&run).len();
    // change one value inside one chunk file of order 1, keeping the file well formed
    let files = result_files(&run);
    let (path, bytes) = files
        .iter()
        .find(|(k, _)| k.starts_with("results/o1.A/A1/"))
        .unwrap();
    let text = String::from_utf8(bytes.clone()).unwrap();
    let pos = text.find("\"value\":\"").unwrap() + 9;
    let mut damaged = text.clone();
    let c = damaged.as_bytes()[pos];
    let repl = if c == b'1' { "2" } else { "1" };
    damaged.replace_range(pos..pos + 1, repl);
    assert_ne!(damaged, text);
    std::fs::write(run.join(path), damaged).unwrap();
    // `merge` sees it
    let v = gammaloop_renorm::merge::verify_run(
        &gammaloop_renorm::backend::Registry::with_builtin(),
        &run,
    )
    .unwrap();
    assert_eq!(v[0].corrupt_files.len(), 1, "{v:?}");
    assert!(!v[0].complete);
    // and the next drive recomputes exactly that chunk
    drive_ok(&run);
    let chunk_units = std::fs::read_to_string(run.join(path))
        .unwrap()
        .lines()
        .count()
        - 2;
    assert_eq!(evaluations(&run).len(), n0 + chunk_units);
    assert_same_files(&reference, &run);
}

/// A result file that exists and cannot be read (`mode`, on `target`) stops the drive naming its directory and the
/// error; nothing is deleted, overwritten or evaluated again. Run as root, nothing is unreadable.
fn an_unreadable_result_stops_the_drive(target_is_dir: bool, mode: u32) {
    use std::os::unix::fs::PermissionsExt;
    let d = tempfile::tempdir().unwrap();
    let run = make_run(d.path(), &config("", "", ""));
    drive_ok(&run);
    let n0 = evaluations(&run).len();
    let files = result_files(&run);
    let (path, bytes) = files.iter().find(|(k, _)| k.starts_with("results/o1.A/A1/")).unwrap();
    let p = run.join(path);
    let dir = p.parent().unwrap().to_path_buf();
    let target = if target_is_dir { dir.clone() } else { p.clone() };
    let restore = std::fs::metadata(&target).unwrap().permissions();
    std::fs::set_permissions(&target, std::fs::Permissions::from_mode(mode)).unwrap();
    let root = std::fs::read(&p).is_ok();
    let o = (!root).then(|| std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| drive_within(&run, 0, 120.0))));
    std::fs::set_permissions(&target, restore).unwrap();
    let Some(o) = o else { return };
    let o = o.unwrap_or_else(|_| panic!("the drive did not stop within 120 s"));
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(err.contains(&dir.display().to_string()) && err.contains("ermission denied"), "{err}");
    assert_eq!(&std::fs::read(&p).unwrap(), bytes);
    assert_eq!(evaluations(&run).len(), n0);
}

/// The file cannot be read (chunkfile::read_result, the scan's arms).
#[test]
fn an_unreadable_result_file_stops_the_drive_and_is_kept() {
    an_unreadable_result_stops_the_drive(false, 0o000);
}

/// Its directory cannot be searched (the scan's metadata read).
#[test]
fn a_result_whose_metadata_cannot_be_read_stops_the_drive() {
    an_unreadable_result_stops_the_drive(true, 0o600);
}
