//! The reading of a records file through the scheme its journal declares: `feynkit_renorm::records_read` over
//! `feynkit_renorm::direct_completion::records_scheme`.
//!
//! - ONE test per form of "no readable `begin`", each for a file of the records of BOTH methods and through every
//!   reader of the module (`read_records_file`, `read_records_text`, `scheme_of_files` alone and in a load with a good
//!   file): no journal, a 0-byte journal, a torn first line, an unparseable first line, a first line that is not
//!   `begin`, a `begin` naming an unknown scheme, and an old file (records written before journals: no journal).
//! - A direct record under a tagged journal and a tagged record under a direct journal are
//!   `SchemeContradiction`; a direct file is checked BEFORE its lines are parsed (a line cut mid-way is
//!   `DirectRunNotFinished`); a load of records of both methods is `MixedSchemeLoad`.
//! - The old DIRECT file (a direct run's records under a `begin` written before the direct `begin` named its scheme)
//!   is read through its tagged-looking `begin` and refused `SchemeContradiction` by its first record.
//! - A journal without its records file is refused by name: `DirectRunNotFinished` (direct), `RecordsMissing`
//!   (tagged), `SchemeUndeclared` (a 0-byte journal).
//!
//! The runs are written here in the writers' forms (a journal whose first line is `begin`; a direct run's journal ends
//! with `finished` and the binding of its records file), the binding computed with `sha2` directly.

use std::fs;
use std::path::{Path, PathBuf};

use feynkit_renorm::direct_completion::{RecordsScheme, journal_path};
use feynkit_renorm::records_read::{RecordsRefusal, read_records_file, read_records_text, scheme_of_files};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

fn root(name: &str) -> PathBuf {
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("records_read_{name}"));
    if root.exists() {
        fs::remove_dir_all(&root).unwrap();
    }
    fs::create_dir_all(&root).unwrap();
    root
}

fn jsonl(lines: &[Value]) -> String {
    lines.iter().map(|line| serde_json::to_string(line).unwrap() + "\n").collect()
}

fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|byte| format!("{byte:02x}")).collect()
}

/// Two records of a tagged run.
fn tagged_records() -> String {
    jsonl(&[
        json!({"id": "g0", "lorentz_scheme": "bmhv", "key_form": "bmhv_blocks/2", "status": "ok", "keys": []}),
        json!({"id": "g1", "lorentz_scheme": "bmhv", "key_form": "bmhv_blocks/2", "status": "ok", "keys": []}),
    ])
}

/// Two records of a direct run.
fn direct_records() -> String {
    jsonl(&[
        json!({"id": "g0", "lorentz_scheme": "bmhv_direct", "key_form": "bmhv_direct/1", "status": "ok", "keys": []}),
        json!({"id": "g1", "lorentz_scheme": "bmhv_direct", "key_form": "bmhv_direct/1", "status": "ok", "keys": []}),
    ])
}

/// A tagged run's begin line (no `lorentz_scheme`, as the tagged writer writes it).
fn tagged_begin() -> Value {
    json!({"event": "begin", "graphs": 2, "resume": false})
}

/// A direct run's begin line (`lorentz_scheme` `bmhv_direct`).
fn direct_begin() -> Value {
    json!({"event": "begin", "graphs": 2, "lorentz_scheme": "bmhv_direct"})
}

/// A finished tagged run: its records and its journal.
fn tagged_run(dir: &Path, records: &str) -> PathBuf {
    fs::create_dir_all(dir).unwrap();
    let path = dir.join("records.jsonl");
    fs::write(&path, records).unwrap();
    fs::write(journal_path(&path), jsonl(&[tagged_begin(), json!({"event": "finished", "ok": 2, "failed": 0})])).unwrap();
    path
}

/// A finished direct run under the journal's first line `begin`: its records and its journal ending with `finished`
/// and the binding of the records.
fn direct_run_under(dir: &Path, begin: Value, records: &str) -> PathBuf {
    fs::create_dir_all(dir).unwrap();
    let path = dir.join("records.jsonl");
    fs::write(&path, records).unwrap();
    let finished = json!({"event": "finished", "ok": 2, "failed": 0,
        "records_sha256": sha256_hex(records.as_bytes()), "records_bytes": records.len()});
    fs::write(journal_path(&path), jsonl(&[begin, finished])).unwrap();
    path
}

fn direct_run(dir: &Path, records: &str) -> PathBuf {
    direct_run_under(dir, direct_begin(), records)
}

/// The refusal's name through each reader of the module, for one file, and of a load of a good file with it.
fn names(records: &Path, good: &Path) -> [String; 4] {
    [
        read_records_file(records).map(|_| "read".to_owned()).unwrap_or_else(|refusal| refusal.name().to_owned()),
        read_records_text(records).map(|_| "read".to_owned()).unwrap_or_else(|refusal| refusal.name().to_owned()),
        scheme_of_files(&[records.to_owned()])
            .map(|_| "read".to_owned())
            .unwrap_or_else(|refusal| refusal.name().to_owned()),
        scheme_of_files(&[good.to_owned(), records.to_owned()])
            .map(|_| "read".to_owned())
            .unwrap_or_else(|refusal| refusal.name().to_owned()),
    ]
}

/// One form of "no readable begin": the journal written by `journal` (or none), for a file of each method's records,
/// is refused `SchemeUndeclared` by every reader, and its text starts with the name.
fn refused_undeclared(form: &str, journal: Option<&[u8]>) {
    let root = root(form);
    let good = tagged_run(&root.join("good"), &tagged_records());
    for (scheme, records) in [("tagged", tagged_records()), ("direct", direct_records())] {
        let dir = root.join(scheme);
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("records.jsonl");
        fs::write(&path, &records).unwrap();
        if let Some(bytes) = journal {
            fs::write(journal_path(&path), bytes).unwrap();
        }
        assert_eq!(names(&path, &good), ["SchemeUndeclared"; 4].map(str::to_owned), "{form}, {scheme} records");
        let refusal = read_records_file(&path).unwrap_err();
        assert!(refusal.to_string().starts_with("SchemeUndeclared: "), "{form}: {refusal}");
        assert!(matches!(refusal, RecordsRefusal::SchemeUndeclared(_)), "{form}");
    }
}

#[test]
fn no_journal_is_scheme_undeclared() {
    refused_undeclared("no_journal", None);
}

#[test]
fn a_zero_byte_journal_is_scheme_undeclared() {
    refused_undeclared("zero_bytes", Some(b""));
}

#[test]
fn a_torn_first_line_is_scheme_undeclared() {
    refused_undeclared("torn", Some(br#"{"event":"begin","graphs":2,"lorentz_sch"#));
    refused_undeclared("begin_without_newline", Some(br#"{"event":"begin","graphs":2}"#));
}

#[test]
fn an_unparseable_first_line_is_scheme_undeclared() {
    refused_undeclared("unparseable", Some(b"not json\n{\"event\":\"begin\"}\n"));
    refused_undeclared("empty_first_line", Some(b"\n{\"event\":\"begin\"}\n"));
    refused_undeclared("not_an_object", Some(b"[\"begin\"]\n"));
}

#[test]
fn a_first_line_that_is_not_begin_is_scheme_undeclared() {
    refused_undeclared("not_begin", Some(b"{\"event\":\"started\",\"id\":\"g0\",\"attempt\":1}\n{\"event\":\"begin\"}\n"));
    refused_undeclared("no_event", Some(b"{\"graphs\":2}\n"));
}

#[test]
fn a_begin_naming_an_unknown_scheme_is_scheme_undeclared() {
    refused_undeclared("unknown_scheme", Some(b"{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv\"}\n"));
    refused_undeclared("null_scheme", Some(b"{\"event\":\"begin\",\"lorentz_scheme\":null}\n"));
}

/// An old file: records written before their journal existed, no journal at all. Its
/// records name their scheme; the reader reads NONE of them to decide (no fallback to content).
#[test]
fn an_old_file_without_a_journal_is_scheme_undeclared() {
    let root = root("old_file");
    let good = tagged_run(&root.join("good"), &tagged_records());
    let path = root.join("old/records.jsonl");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(&path, jsonl(&[json!({"id": "g0", "status": "ok", "keys": []})])).unwrap();
    assert_eq!(names(&path, &good), ["SchemeUndeclared"; 4].map(str::to_owned));
}

/// The tagged and the direct `begin` decide the scheme; each file is read with its records and line numbers.
#[test]
fn the_begin_line_decides_the_scheme() {
    let root = root("declared");
    let tagged = tagged_run(&root.join("tagged"), &tagged_records());
    let file = read_records_file(&tagged).unwrap();
    assert_eq!(file.scheme, RecordsScheme::Tagged);
    assert!(file.completion.is_none());
    assert_eq!(file.records.iter().map(|(n, r)| (*n, r["id"].clone())).collect::<Vec<_>>(), [(1, json!("g0")), (2, json!("g1"))]);
    let direct = direct_run(&root.join("direct"), &direct_records());
    let file = read_records_file(&direct).unwrap();
    assert_eq!(file.scheme, RecordsScheme::Direct);
    assert!(file.completion.is_some());
    assert_eq!(file.records.len(), 2);
    assert_eq!(read_records_text(&direct).unwrap(), (RecordsScheme::Direct, direct_records()));
    assert_eq!(scheme_of_files(&[direct.clone(), direct.clone()]).unwrap(), RecordsScheme::Direct);
    // a resumed tagged run: a second begin line changes nothing
    let resumed = tagged_run(&root.join("resumed"), &tagged_records());
    let mut journal = fs::read_to_string(journal_path(&resumed)).unwrap();
    journal.push_str("{\"event\":\"begin\",\"graphs\":2,\"resume\":true}\n");
    fs::write(journal_path(&resumed), journal).unwrap();
    assert_eq!(read_records_file(&resumed).unwrap().scheme, RecordsScheme::Tagged);
}

/// A record that contradicts its journal is refused by name.
#[test]
fn a_record_that_contradicts_its_journal_is_refused() {
    let root = root("contradiction");
    let direct_under_tagged = tagged_run(&root.join("a"), &direct_records());
    let tagged_under_direct = direct_run(&root.join("b"), &tagged_records());
    for path in [&direct_under_tagged, &tagged_under_direct] {
        for refusal in [read_records_file(path).unwrap_err(), read_records_text(path).unwrap_err()] {
            assert_eq!(refusal.name(), "SchemeContradiction", "{refusal}");
            assert!(refusal.to_string().contains("line 1"), "{refusal}");
        }
    }
    // a record of the direct KEY FORM without the run's scheme field, under a tagged journal
    let key_form_only = tagged_run(
        &root.join("c"),
        &jsonl(&[json!({"id": "g0", "key_form": "bmhv_direct/1", "status": "ok", "keys": []})]),
    );
    assert_eq!(read_records_file(&key_form_only).unwrap_err().name(), "SchemeContradiction");
}

/// An old DIRECT file: a direct run's records under a `begin` that does not name the scheme (an older direct
/// writer's `begin`). The `begin` reads tagged; the first record contradicts it.
#[test]
fn an_old_direct_file_is_refused_by_its_first_record() {
    let root = root("old_direct");
    let path = direct_run_under(&root.join("old"), json!({"event": "begin", "graphs": 2}), &direct_records());
    for refusal in [read_records_file(&path).unwrap_err(), read_records_text(&path).unwrap_err()] {
        assert_eq!(refusal.name(), "SchemeContradiction", "{refusal}");
    }
}

/// A direct file is checked BEFORE its lines are parsed: a line cut mid-way, a running run, a void run
/// and a file edited after the run are `DirectRunNotFinished`, never a JSON error.
#[test]
fn a_direct_file_is_checked_before_its_lines_are_parsed() {
    let root = root("completion");
    // cut mid-line
    let cut = direct_run(&root.join("cut"), &direct_records());
    let text = direct_records();
    fs::write(&cut, &text[..text.len() - 9]).unwrap();
    // a running run: begin only, 0-byte records
    let running = root.join("running/records.jsonl");
    fs::create_dir_all(running.parent().unwrap()).unwrap();
    fs::write(&running, "").unwrap();
    fs::write(journal_path(&running), jsonl(&[direct_begin()])).unwrap();
    // a void run: stopped, void, with a 0-byte records file
    let void = root.join("void/records.jsonl");
    fs::create_dir_all(void.parent().unwrap()).unwrap();
    fs::write(&void, "").unwrap();
    fs::write(journal_path(&void), jsonl(&[direct_begin(), json!({"event": "stopped", "void": true})])).unwrap();
    // a records file missing under a direct journal
    let missing = root.join("missing/records.jsonl");
    fs::create_dir_all(missing.parent().unwrap()).unwrap();
    fs::write(journal_path(&missing), jsonl(&[direct_begin()])).unwrap();
    for path in [&cut, &running, &void, &missing] {
        for refusal in [read_records_file(path).unwrap_err(), read_records_text(path).unwrap_err()] {
            assert_eq!(refusal.name(), "DirectRunNotFinished", "{}: {refusal}", path.display());
        }
    }
}

/// A load of records of both methods is refused, in either order, before any record is read; an empty load is
/// refused.
#[test]
fn a_load_of_both_schemes_is_refused() {
    let root = root("mixed");
    let tagged = tagged_run(&root.join("tagged"), &tagged_records());
    let direct = direct_run(&root.join("direct"), &direct_records());
    for files in [[tagged.clone(), direct.clone()], [direct.clone(), tagged.clone()]] {
        let refusal = scheme_of_files(&files).unwrap_err();
        assert_eq!(refusal.name(), "MixedSchemeLoad", "{refusal}");
        assert!(matches!(&refusal, RecordsRefusal::MixedSchemeLoad { tagged: t, direct: d } if *t == tagged && *d == direct));
    }
    assert_eq!(scheme_of_files(&[]).unwrap_err().name(), "RecordsUnreadable");
}

/// A journal that begins a TAGGED run and whose records file does not exist is refused `RecordsMissing`, naming both
/// files (`RecordsUnreadable`); a direct one stays `DirectRunNotFinished`
/// (above) and a 0-byte journal `SchemeUndeclared`; a records path that exists but cannot be read stays
/// `RecordsUnreadable`.
#[test]
fn a_tagged_journal_without_its_records_file_is_records_missing() {
    let root = root("tagged_missing");
    let missing = root.join("records.jsonl");
    fs::write(journal_path(&missing), jsonl(&[tagged_begin()])).unwrap();
    for refusal in [read_records_file(&missing).unwrap_err(), read_records_text(&missing).unwrap_err()] {
        assert_eq!(refusal.name(), "RecordsMissing", "{refusal}");
        assert!(
            matches!(&refusal, RecordsRefusal::RecordsMissing { records, journal }
                if *records == missing && *journal == journal_path(&missing)),
            "{refusal:?}"
        );
        assert!(refusal.to_string().starts_with("RecordsMissing: "), "{refusal}");
    }
    let killed = root.join("killed/records.jsonl");
    fs::create_dir_all(killed.parent().unwrap()).unwrap();
    fs::write(journal_path(&killed), "").unwrap();
    assert_eq!(read_records_file(&killed).unwrap_err().name(), "SchemeUndeclared");
    let not_a_file = root.join("not_a_file/records.jsonl");
    fs::create_dir_all(&not_a_file).unwrap();
    fs::write(journal_path(&not_a_file), jsonl(&[tagged_begin()])).unwrap();
    assert_eq!(read_records_file(&not_a_file).unwrap_err().name(), "RecordsUnreadable");
}
