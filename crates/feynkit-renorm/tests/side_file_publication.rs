//! A step's SIDE file (`order-step --breaking-out FILE`) on files, through the library functions the binary calls.
//!
//! - `cli_io::write_new_file`, the exclusive writer: a new staging file `FILE.tmp` (an existing one is refused and left
//!   as it was), published by a hard link that never replaces (a FILE made after the check is refused and left as it
//!   was); no staging file remains.
//! - `cli_io::write_outputs`, rule 2's writes in order (the side file, the store, the report LAST): all three on
//!   success; a refused side file writes nothing else; a LATE write failure (the report cannot be written) removes the
//!   side file this call published, and the store stays as the step's reading rule names it (unfinished without its
//!   report).
//! - `cli_io::side_file_why_not`, the check before any input is opened: a distinct side file passes.
//!
//!
//! - a side file's path that ends in a separator or `/.` is refused by the check;
//! - the check BINDS the side file's directory: a side file in another directory, or in a directory replaced after the
//!   check, is refused and nothing is written;
//! - beside a side file the store and the report are written exclusively: a late collision with the side file (the
//!   output directory turned into a link to the side file's directory after the check) fails, never replaces;
//! - a file this invocation made is removed only while it is still that file in that directory: a file REPLACED before
//!   the rollback (or a directory replaced) is a CONFLICT, preserved and named; the unchanged file is removed.

use std::path::{Path, PathBuf};

use feynkit_renorm::cli_io::{side_file_why_not, side_staging, withdraw_new_file, write_new_file, write_outputs};

fn fresh(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("side_file_publication_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn read(p: &Path) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

#[test]
fn the_exclusive_writer_never_reuses_a_staging_file_and_never_replaces() {
    let d = fresh("writer");
    let out = d.join("out");
    // a new side file: written whole, no staging file left
    let x = d.join("x.json");
    let bx = side_file_why_not(&x, &out).unwrap();
    write_new_file(&x, "X_L", Some(&bx)).unwrap();
    assert_eq!(read(&x), "X_L");
    assert!(!side_staging(&x).exists());
    // the side file exists by the time it is written (made after the check): refused, left as it was, no staging file
    let e = write_new_file(&x, "other", Some(&bx)).unwrap_err();
    assert!(e.contains("never replaces"), "{e}");
    assert_eq!(read(&x), "X_L");
    assert!(!side_staging(&x).exists());
    // a staging file that exists (made after the check): refused, never truncated, the side file not made
    let y = d.join("y.json");
    let by = side_file_why_not(&y, &out).unwrap();
    std::fs::write(side_staging(&y), "theirs").unwrap();
    let e = write_new_file(&y, "X_L", Some(&by)).unwrap_err();
    assert!(e.contains("never reused"), "{e}");
    assert_eq!(read(&side_staging(&y)), "theirs");
    assert!(!y.exists());
    // no directory is made for a side file: one whose directory does not exist is refused by the check, and a path
    // outside the directory the check bound by the writer
    let z = d.join("no_such_dir").join("z.json");
    let e = side_file_why_not(&z, &out).unwrap_err();
    assert!(e.contains("must exist"), "{e}");
    let e = write_new_file(&z, "X_L", Some(&bx)).unwrap_err();
    assert!(e.contains("not the one its check bound"), "{e}");
    assert!(!d.join("no_such_dir").exists());
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn a_side_file_path_ending_in_a_separator_is_refused_by_the_check() {
    let d = fresh("trailing");
    let out = d.join("out");
    for side in [format!("{}/x/", d.display()), format!("{}/x/.", d.display()), format!("{}/x//", d.display()), ".".into()]
    {
        let e = side_file_why_not(Path::new(&side), &out).unwrap_err();
        assert!(e.contains("ends in a separator"), "{side}: {e}");
    }
    // the control: the same name without the separator passes
    side_file_why_not(&d.join("x"), &out).unwrap();
    assert_eq!(std::fs::read_dir(&d).unwrap().count(), 0, "nothing written");
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn the_side_file_is_published_only_into_the_directory_its_check_bound() {
    let d = fresh("bound");
    let out = d.join("out");
    let sd = d.join("side");
    std::fs::create_dir(&sd).unwrap();
    let x = sd.join("x.json");
    let b = side_file_why_not(&x, &out).unwrap();
    // the side file's directory is replaced after the check (renamed away, another made at its path): refused,
    // nothing written, neither in the new directory nor in the old one
    std::fs::rename(&sd, d.join("side_then")).unwrap();
    std::fs::create_dir(&sd).unwrap();
    let (store, report) = (out.join("store_o1_T2.json"), out.join("order1_T2_step.json"));
    let e = write_outputs(Some((&x, "X_L", &b)), Some((&store, "STORE")), (&report, "REPORT")).unwrap_err();
    assert!(e.contains("not the one its check bound"), "{e}");
    assert!(!x.exists() && !side_staging(&x).exists());
    assert_eq!(std::fs::read_dir(d.join("side_then")).unwrap().count(), 0);
    assert!(!out.exists(), "no store, no report after a refused side file");
    // the control: a fresh check of the new directory binds it, and the outputs are written
    let b = side_file_why_not(&x, &out).unwrap();
    write_outputs(Some((&x, "X_L", &b)), Some((&store, "STORE")), (&report, "REPORT")).unwrap();
    assert_eq!((read(&x), read(&store), read(&report)), ("X_L".into(), "STORE".into(), "REPORT".into()));
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn a_late_collision_with_the_side_file_fails_and_never_replaces_it() {
    let d = fresh("collision");
    let sd = d.join("side");
    std::fs::create_dir(&sd).unwrap();
    let out = d.join("out");
    // the side file is named as the step's report; distinct from the output directory at the check
    let x = sd.join("order1_T2_step.json");
    let b = side_file_why_not(&x, &out).unwrap();
    // after the check the output directory is made a link to the side file's directory: the report's path is now the
    // side file's
    std::os::unix::fs::symlink(&sd, &out).unwrap();
    let (store, report) = (out.join("store_o1_T2.json"), out.join("order1_T2_step.json"));
    let e = write_outputs(Some((&x, "X_L", &b)), Some((&store, "STORE")), (&report, "REPORT")).unwrap_err();
    // the report's exclusive write fails (it would have replaced the side file); the side file of this invocation is
    // removed, no staging file is left, the store stays (unfinished without its report)
    assert!(e.contains("never replaces") && e.contains("of this invocation is removed"), "{e}");
    assert!(!x.exists() && !side_staging(&x).exists() && !side_staging(&store).exists());
    assert_eq!(read(&store), "STORE");
    // the same with the store's name: the store's write fails, no report
    let d2 = fresh("collision_store");
    let sd2 = d2.join("side");
    std::fs::create_dir(&sd2).unwrap();
    let out2 = d2.join("out");
    let x2 = sd2.join("store_o1_T2.json");
    let b2 = side_file_why_not(&x2, &out2).unwrap();
    std::os::unix::fs::symlink(&sd2, &out2).unwrap();
    let (store2, report2) = (out2.join("store_o1_T2.json"), out2.join("order1_T2_step.json"));
    let e = write_outputs(Some((&x2, "X_L", &b2)), Some((&store2, "STORE")), (&report2, "REPORT")).unwrap_err();
    assert!(e.contains("never replaces") && e.contains("of this invocation is removed"), "{e}");
    assert!(!x2.exists() && !side_staging(&x2).exists() && !report2.exists());
    assert_eq!(std::fs::read_dir(&sd2).unwrap().count(), 0);
    let _ = std::fs::remove_dir_all(d);
    let _ = std::fs::remove_dir_all(d2);
}

#[test]
fn a_file_replaced_before_the_rollback_is_preserved_as_a_conflict() {
    let d = fresh("rollback");
    let out = d.join("out");
    // the control: the file this call made, unchanged, is removed
    let w = d.join("w.json");
    let own = write_new_file(&w, "X_L", Some(&side_file_why_not(&w, &out).unwrap())).unwrap();
    withdraw_new_file(&w, own).unwrap();
    assert!(!w.exists());
    // the file is replaced (another file renamed to its name) before the rollback: a CONFLICT, the replacement preserved
    let x = d.join("x.json");
    let own = write_new_file(&x, "X_L", Some(&side_file_why_not(&x, &out).unwrap())).unwrap();
    std::fs::write(d.join("theirs.json"), "theirs").unwrap();
    std::fs::rename(d.join("theirs.json"), &x).unwrap();
    let e = withdraw_new_file(&x, own).unwrap_err();
    assert!(e.contains("CONFLICT") && e.contains("preserved") && e.contains(&x.display().to_string()), "{e}");
    assert_eq!(read(&x), "theirs");
    // its directory is replaced before the rollback (a file of the same name in a new directory at the same path): a
    // CONFLICT, both preserved
    let sd = d.join("side");
    std::fs::create_dir(&sd).unwrap();
    let y = sd.join("y.json");
    let own = write_new_file(&y, "X_L", Some(&side_file_why_not(&y, &out).unwrap())).unwrap();
    std::fs::rename(&sd, d.join("side_then")).unwrap();
    std::fs::create_dir(&sd).unwrap();
    std::fs::write(&y, "theirs").unwrap();
    let e = withdraw_new_file(&y, own).unwrap_err();
    assert!(e.contains("CONFLICT"), "{e}");
    assert_eq!((read(&y), read(&d.join("side_then").join("y.json"))), ("theirs".into(), "X_L".into()));
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn the_outputs_are_the_side_file_the_store_and_the_report_last() {
    let d = fresh("order");
    let out = d.join("out");
    let (x, store, report) = (d.join("x.json"), out.join("store_o1_T2.json"), out.join("order1_T2_step.json"));
    // the check before any input: a distinct side file passes
    let b = side_file_why_not(&x, &out).unwrap();
    write_outputs(Some((&x, "X_L", &b)), Some((&store, "STORE")), (&report, "REPORT")).unwrap();
    assert_eq!((read(&x), read(&store), read(&report)), ("X_L".into(), "STORE".into(), "REPORT".into()));
    assert!(!side_staging(&x).exists() && !side_staging(&store).exists() && !side_staging(&report).exists());
    // a refused side file (it exists now): nothing else is written
    let out2 = d.join("out2");
    let e = write_outputs(Some((&x, "again", &b)), Some((&out2.join("store.json"), "S")), (&out2.join("r.json"), "R"))
        .unwrap_err();
    assert!(e.contains("never replaces"), "{e}");
    assert!(!out2.exists(), "no store, no report after a refused side file");
    assert_eq!(read(&x), "X_L");
    // the control: without a side file the writes are write_file's, unchanged (it renames into place)
    write_outputs(None, None, (&report, "REPORT2")).unwrap();
    assert_eq!(read(&report), "REPORT2");
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn a_late_write_failure_removes_the_side_file_of_the_invocation() {
    let d = fresh("late");
    let out = d.join("out");
    let (x, store, report) = (d.join("x.json"), out.join("store_o1_T2.json"), out.join("order1_T2_step.json"));
    let b = side_file_why_not(&x, &out).unwrap();
    // the report cannot be written: a non-empty directory stands at its path (made after the checks)
    std::fs::create_dir_all(report.join("in_the_way")).unwrap();
    let e = write_outputs(Some((&x, "X_L", &b)), Some((&store, "STORE")), (&report, "REPORT")).unwrap_err();
    assert!(e.contains(&report.display().to_string()) && e.contains("of this invocation is removed"), "{e}");
    // the side file and its staging file are gone; what was in the way is untouched
    assert!(!x.exists() && !side_staging(&x).exists());
    assert!(report.join("in_the_way").is_dir());
    // the store stays: without its report it is an unfinished invocation (the step's header, store_validity)
    assert_eq!(read(&store), "STORE");
    // the store cannot be written: the side file is removed as well, no report
    let d2 = fresh("late_store");
    let out2 = d2.join("out");
    let (x2, store2, report2) = (d2.join("x.json"), out2.join("store_o1_T2.json"), out2.join("order1_T2_step.json"));
    let b2 = side_file_why_not(&x2, &out2).unwrap();
    std::fs::create_dir_all(store2.join("in_the_way")).unwrap();
    let e = write_outputs(Some((&x2, "X_L", &b2)), Some((&store2, "STORE")), (&report2, "REPORT")).unwrap_err();
    assert!(e.contains("of this invocation is removed"), "{e}");
    assert!(!x2.exists() && !side_staging(&x2).exists() && !report2.exists());
    let _ = std::fs::remove_dir_all(d);
    let _ = std::fs::remove_dir_all(d2);
}
