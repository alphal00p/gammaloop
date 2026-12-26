//! The engine-side readers of records files decide a file's method from its journal's `begin` line ONLY: THE records
//! reader (`compare_records::read_records`, `load_records`), the group sum of a records file
//! (`renormalize::group_sum_of_records`), the contraction (`contract_networks::contract`), and the binary
//! `gammaloop-multiplet-guard` (`heads`, `plant`, `check-labels`, `admit`).
//!
//! - The method is never decided from the records' content: a 0-byte RUNNING direct run, a 0-byte VOID direct
//!   run (journal `stopped`, `void: true`) with a stale contracted file, a direct `records.jsonl` cut mid-line, and a
//!   directory of a finished direct chunk beside a 0-byte void direct chunk are each refused `DirectRunNotFinished` by
//!   `read_records`, `group_sum_of_records` and `contract` (a stale contracted file removed, none written).
//! - Each form of "no readable `begin`" (no journal, a 0-byte journal, a torn first line, an unparseable first
//!   line, a first line that is not `begin`, a `begin` naming an unknown method, an old file) is refused
//!   `SchemeUndeclared` by each reader, for a file of either method's records.
//! - `plant` refuses a direct input by name (`DirectInputRefused`) and writes a tagged `begin` line
//!   beside the records it plants.
//! - A chunk with a journal and no records file is refused in a directory as alone (`DirectRunNotFinished`,
//!   `SchemeUndeclared`, `RecordsMissing`), a stale contracted file removed; a first line that repeats a member name is
//!   one more form of it (`SchemeUndeclared`).
//!
//! The files are written here in the writers' forms, with one record of the engine at one loop: as it is for the direct
//! method, with the stamp of the tagged method for the other one. A refusal by the journal comes before any record is
//! contracted.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use feynkit_renorm::direct_completion::journal_path;
use gammaloop_api::commands::compare_records::{bmhv_settings, load_model, load_records, read_records};
use gammaloop_api::commands::contract_networks::{contract, ContractInputs};
use gammaloop_api::commands::renormalize::group_sum_of_records;
use serde_json::{json, Value};

mod sample_class;
use sample_class::{as_tagged, networks_of_dots, one_loop_file, one_loop_record, tagged_run};

const CLASS: &str = "W_W_gh_B";
const GUARD: &str = env!("CARGO_BIN_EXE_gammaloop-multiplet-guard");

/// The model file, written plain into `dir`.
fn model_file(dir: &Path) -> PathBuf {
    let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let text = feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap();
    let path = dir.join("model.json");
    fs::write(&path, text).unwrap();
    path
}

fn jsonl(lines: &[Value]) -> String {
    lines.iter().map(|line| line.to_string() + "\n").collect()
}

fn direct_begin() -> Value {
    json!({"event": "begin", "graphs": 1, "lorentz_scheme": "bmhv_direct", "resume": false})
}

fn tagged_begin() -> Value {
    json!({"event": "begin", "graphs": 1, "resume": false})
}

/// The engine's record with the stamp of the tagged method, and as it is.
fn records_of_both_schemes() -> (Value, Value) {
    let direct = one_loop_record();
    (as_tagged(&direct), direct)
}

/// A finished direct run of `records` at `path`: the records and a journal ending with `finished` and their binding.
fn finished_direct(path: &Path, records: &[&Value]) {
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    let text: String = records.iter().map(|record| record.to_string() + "\n").collect();
    fs::write(path, &text).unwrap();
    let finished = json!({"event": "finished", "ok": records.len(), "failed": 0,
        "records_sha256": feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()), "records_bytes": text.len()});
    fs::write(journal_path(path), jsonl(&[direct_begin(), finished])).unwrap();
}

/// A 0-byte direct run at `path` whose journal holds `events` after its direct `begin`.
fn empty_direct(path: &Path, events: &[Value]) {
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, "").unwrap();
    let mut lines = vec![direct_begin()];
    lines.extend_from_slice(events);
    fs::write(journal_path(path), jsonl(&lines)).unwrap();
}

fn void_line() -> Value {
    json!({"event": "stopped", "void": true,
        "direct_constants": {"no_flagged_group": 0, "flagged_all_resolved": 0, "unresolved": 0}})
}

/// The three readers on `records` (a file or a directory): the text of each refusal (`None`: read).
struct Readers {
    model: PathBuf,
    networks: PathBuf,
    root: PathBuf,
}

impl Readers {
    fn new(root: &Path) -> Self {
        gammalooprs::initialisation::test_initialise().unwrap();
        let model = model_file(root);
        let networks = networks_of_dots(&model, CLASS, &one_loop_file("dots"), root.join("networks"));
        Readers { model, networks, root: root.to_path_buf() }
    }

    /// `(reader, refusal)` per reader; `contract` writes to `out`, a stale one put there first: whether it is left.
    fn refusals(&self, records: &Path, out: &Path) -> Vec<(&'static str, Option<String>)> {
        let model = load_model(&self.model).unwrap();
        let mut found = vec![
            ("read_records", read_records(records).err().map(|error| format!("{error:#}"))),
            (
                "group_sum_of_records",
                group_sum_of_records(records, Some(2), &bmhv_settings(), &model).err().map(|error| format!("{error:#}")),
            ),
        ];
        fs::write(out, "stale\n").unwrap();
        fs::write(out.with_extension("jsonl.tmp"), "stale\n").unwrap();
        let contracted = contract(&ContractInputs {
            model: self.model.clone(),
            class: CLASS.into(),
            dots: one_loop_file("dots"),
            records: records.to_path_buf(),
            networks: self.networks.clone(),
            out: out.to_path_buf(),
            tool_commit: feynkit_renorm::build_identity::build_commit().to_owned(),
        });
        found.push(("contract", contracted.err().map(|error| format!("{error:#}"))));
        found
    }

    /// Every reader refuses `records` by `name` (never a JSON error); `contract` leaves no contracted file and no
    /// `.tmp`, a stale one removed.
    fn all_refuse(&self, what: &str, records: &Path, name: &str) {
        let out = self.root.join(format!("{}_contracted.jsonl", what.replace(' ', "_")));
        for (reader, refusal) in self.refusals(records, &out) {
            let text = refusal.unwrap_or_else(|| panic!("{what}: {reader} read it"));
            assert!(text.contains(&format!("REFUSED {name}")), "{what}: {reader}: not refused {name}: {text}");
            assert!(!text.contains("not JSON"), "{what}: {reader}: a JSON error: {text}");
        }
        assert!(!out.exists() && !out.with_extension("jsonl.tmp").exists(), "{what}: a contracted file is left");
    }
}

/// The four direct runs that are not done, each refused `DirectRunNotFinished` by `read_records`,
/// `group_sum_of_records` and `contract`, its stale contracted file removed.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn direct_runs_that_are_not_done_are_refused_by_every_reader() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let readers = Readers::new(root);
    let (_, direct) = records_of_both_schemes();
    // a 0-byte RUNNING direct run (its begin line only)
    let running = root.join("running/records.jsonl");
    empty_direct(&running, &[]);
    readers.all_refuse("running", &running, "DirectRunNotFinished");
    // a 0-byte VOID direct run (stopped, void), a stale contracted file beside it
    let void = root.join("void/records.jsonl");
    empty_direct(&void, &[void_line()]);
    readers.all_refuse("void", &void, "DirectRunNotFinished");
    // a direct records.jsonl cut mid-line (its journal finished and bound to the whole file)
    let cut = root.join("cut/records.jsonl");
    let mut other = direct.clone();
    other["id"] = json!("W_W_gh_B-0000000000000000");
    finished_direct(&cut, &[&direct, &other]);
    let bytes = fs::read(&cut).unwrap();
    fs::write(&cut, &bytes[..bytes.len() - 40]).unwrap();
    readers.all_refuse("cut mid-line", &cut, "DirectRunNotFinished");
    // a directory: a finished direct chunk beside a 0-byte void direct chunk
    let chunks = root.join("chunks");
    finished_direct(&chunks.join("c0/records.jsonl"), &[&direct]);
    empty_direct(&chunks.join("c1/records.jsonl"), &[void_line()]);
    read_records(&chunks.join("c0/records.jsonl")).expect("the finished chunk alone is read");
    readers.all_refuse("finished and void chunks", &chunks, "DirectRunNotFinished");
}

/// The forms of "no readable `begin`": the journal bytes, or `None` for no journal.
fn undeclared_forms() -> Vec<(&'static str, Option<&'static [u8]>)> {
    vec![
        ("no journal", None),
        ("a 0-byte journal", Some(b"")),
        ("a torn first line", Some(b"{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv_dir")),
        ("an unparseable first line", Some(b"not json\n{\"event\":\"begin\"}\n")),
        ("a first line that is not begin", Some(b"{\"event\":\"started\",\"id\":\"g\",\"attempt\":1}\n")),
        ("a begin naming an unknown scheme", Some(b"{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv\"}\n")),
        // A reader keeping the last of two names would read a tagged begin line
        ("a first line that repeats a member", Some(b"{\"event\":\"started\",\"event\":\"begin\",\"resume\":false}\n")),
    ]
}

/// Each form of "no readable `begin`" is refused `SchemeUndeclared` by `read_records`, `load_records`,
/// `group_sum_of_records` and `contract` (a stale contracted file removed), for a records file of either method's
/// records and in a directory beside a good tagged chunk; an old file (records, no journal)
/// is the first form.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn every_form_without_a_begin_line_is_scheme_undeclared_in_every_reader() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let readers = Readers::new(root);
    let (tagged, direct) = records_of_both_schemes();
    for (index, (form, journal)) in undeclared_forms().into_iter().enumerate() {
        for (scheme, record) in [("tagged", &tagged), ("direct", &direct)] {
            let dir = root.join(format!("form_{index}_{scheme}"));
            let path = dir.join("c1/records.jsonl");
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(&path, record.to_string() + "\n").unwrap();
            if let Some(bytes) = journal {
                fs::write(journal_path(&path), bytes).unwrap();
            }
            let what = format!("{form} ({scheme} records)");
            readers.all_refuse(&what, &path, "SchemeUndeclared");
            let error = load_records(&path).err().map(|error| format!("{error:#}")).unwrap_or_default();
            assert!(error.contains("REFUSED SchemeUndeclared"), "{what}: load_records: {error}");
            // beside a good tagged chunk in a directory
            let good = dir.join("c0/records.jsonl");
            fs::create_dir_all(good.parent().unwrap()).unwrap();
            tagged_run(&good, &tagged);
            readers.all_refuse(&format!("{what} in a directory"), &dir, "SchemeUndeclared");
        }
    }
}

/// Through THE records reader and the contraction: a direct record under a tagged journal is
/// `SchemeContradiction`; a directory of a tagged and a direct chunk is `MixedSchemeLoad`.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn a_contradiction_and_a_mixed_load_are_refused_by_name() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let readers = Readers::new(root);
    let (tagged, direct) = records_of_both_schemes();
    let contradiction = root.join("contradiction/records.jsonl");
    fs::create_dir_all(contradiction.parent().unwrap()).unwrap();
    fs::write(&contradiction, direct.to_string() + "\n").unwrap();
    fs::write(journal_path(&contradiction), jsonl(&[tagged_begin()])).unwrap();
    let out = root.join("contradiction_contracted.jsonl");
    for (reader, refusal) in readers.refusals(&contradiction, &out) {
        let text = refusal.unwrap_or_else(|| panic!("{reader} read it"));
        assert!(text.contains("REFUSED SchemeContradiction"), "{reader}: {text}");
    }
    let mixed = root.join("mixed");
    finished_direct(&mixed.join("c0/records.jsonl"), &[&direct]);
    fs::create_dir_all(mixed.join("c1")).unwrap();
    tagged_run(&mixed.join("c1/records.jsonl"), &tagged);
    readers.all_refuse("a tagged and a direct chunk", &mixed, "MixedSchemeLoad");
}

/// Two complete records of one graph in one folder of direct runs, in two files or in one, are refused with both places
/// by every reader, equal or not; a failed attempt beside the complete one, before or after it, is no second record.
/// Tagged files keep the last line of an id.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn two_complete_records_of_one_graph_are_refused() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let readers = Readers::new(root);
    let (_, direct) = records_of_both_schemes();
    assert_eq!(direct["status"], "ok");
    let mut other = direct.clone();
    other["wall_seconds"] = json!(1);
    let mut failed = direct.clone();
    failed["status"] = json!("error");
    let folder = |name: &str, files: &[&[&Value]]| {
        for (n, records) in files.iter().enumerate() {
            finished_direct(&root.join(format!("{name}/c{n}/records.jsonl")), records);
        }
        root.join(name)
    };
    for (what, records) in [
        ("equal in two files", folder("equal", &[&[&direct], &[&direct]])),
        ("different in two files", folder("different", &[&[&direct], &[&other]])),
        ("in one file", folder("one", &[&[&direct, &other]])),
    ] {
        let out = root.join("two_contracted.jsonl");
        for (reader, refusal) in readers.refusals(&records, &out) {
            let text = refusal.unwrap_or_else(|| panic!("{what}: {reader} read it"));
            let id = direct["id"].as_str().unwrap();
            assert!(text.contains("REFUSED TwoCompleteRecords") && text.contains(id), "{what}: {reader}: {text}");
            assert_eq!(text.matches("records.jsonl' line ").count(), 2, "{what}: {reader}: both places: {text}");
        }
        assert!(!out.exists(), "{what}: a contracted file is left");
    }
    // whichever is read first, in two files or in one: the complete record, with the digest of its own line
    let digest = feynkit_renorm::group_graphs::sha256_hex(direct.to_string().as_bytes());
    for (what, records) in [
        ("failed first", folder("repaired", &[&[&failed], &[&direct]])),
        ("failed last", folder("reversed", &[&[&direct], &[&failed]])),
        ("failed last in one file", folder("reversed_one", &[&[&direct, &failed]])),
    ] {
        let loaded = load_records(&records).unwrap_or_else(|error| panic!("{what}: {error:#}"));
        assert_eq!(loaded.records.into_values().collect::<Vec<_>>(), std::slice::from_ref(&direct), "{what}");
        assert_eq!(loaded.line_sha256.into_values().collect::<Vec<_>>(), std::slice::from_ref(&digest), "{what}");
    }
}

fn guard(arguments: &[&std::ffi::OsStr]) -> Output {
    Command::new(GUARD).args(arguments).output().unwrap_or_else(|error| panic!("spawning the guard: {error}"))
}

fn text(output: &Output) -> String {
    format!("{}{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr))
}

/// The binary `gammaloop-multiplet-guard`: `heads`, `plant`, `check-labels` and `admit` refuse each form of "no
/// readable `begin`" `SchemeUndeclared` (exit 2) and a direct run that is not done `DirectRunNotFinished`; `plant`
/// refuses a finished direct run by name (`DirectInputRefused`, nothing written) and writes ONE tagged `begin` line
/// beside the records it plants from a tagged run, which every reader then reads as tagged.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_guard_binary_reads_records_through_their_journal() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let model = model_file(root);
    let (tagged, direct) = records_of_both_schemes();
    let runs = |path: &Path| -> Vec<(&'static str, Output)> {
        let out = root.join("heads.json");
        let planted = root.join("planted.jsonl");
        let _ = fs::remove_file(&planted);
        vec![
            ("heads", guard(&["heads".as_ref(), "--model".as_ref(), model.as_os_str(), "--out".as_ref(), out.as_os_str(), path.as_os_str()])),
            ("plant", guard(&["plant".as_ref(), "--records".as_ref(), path.as_os_str(), "--out".as_ref(), planted.as_os_str(), "--mode".as_ref(), "unstamp".as_ref()])),
            ("check-labels", guard(&["check-labels".as_ref(), "--records".as_ref(), path.as_os_str()])),
            ("admit", guard(&["admit".as_ref(), "--model".as_ref(), model.as_os_str(), "--records".as_ref(), path.as_os_str()])),
        ]
    };
    let refused = |what: &str, path: &Path, name: &str| {
        for (command, output) in runs(path) {
            let all = text(&output);
            assert_eq!(output.status.code(), Some(2), "{what}: {command}: {all}");
            assert!(all.contains(&format!("REFUSED {name}")), "{what}: {command}: not refused {name}: {all}");
        }
        assert!(!root.join("planted.jsonl").exists(), "{what}: plant wrote its output");
    };
    for (index, (form, journal)) in undeclared_forms().into_iter().enumerate() {
        for (scheme, record) in [("tagged", &tagged), ("direct", &direct)] {
            let path = root.join(format!("form_{index}_{scheme}.jsonl"));
            fs::write(&path, record.to_string() + "\n").unwrap();
            if let Some(bytes) = journal {
                fs::write(journal_path(&path), bytes).unwrap();
            }
            refused(&format!("{form} ({scheme} records)"), &path, "SchemeUndeclared");
        }
    }
    let void = root.join("void.jsonl");
    empty_direct(&void, &[void_line()]);
    refused("a void direct run", &void, "DirectRunNotFinished");
    // plant: a finished direct run refused by name; a tagged run's planted copy journaled as tagged
    let finished = root.join("finished.jsonl");
    finished_direct(&finished, &[&direct]);
    let planted = root.join("planted.jsonl");
    let output = guard(&["plant".as_ref(), "--records".as_ref(), finished.as_os_str(), "--out".as_ref(), planted.as_os_str(), "--mode".as_ref(), "unstamp".as_ref()]);
    assert_eq!(output.status.code(), Some(2), "{}", text(&output));
    assert!(text(&output).contains("REFUSED DirectInputRefused"), "{}", text(&output));
    assert!(!planted.exists() && !journal_path(&planted).exists(), "a planted direct copy is written");
    let source = root.join("tagged.jsonl");
    tagged_run(&source, &tagged);
    let output = guard(&["plant".as_ref(), "--records".as_ref(), source.as_os_str(), "--out".as_ref(), planted.as_os_str(), "--mode".as_ref(), "unstamp".as_ref()]);
    assert_eq!(output.status.code(), Some(0), "{}", text(&output));
    assert_eq!(
        fs::read_to_string(journal_path(&planted)).unwrap(),
        "{\"event\":\"begin\",\"tool\":\"gammaloop-multiplet-guard plant\"}\n"
    );
    let planted_records = load_records(&planted).unwrap();
    assert_eq!(planted_records.scheme, feynkit_renorm::direct_completion::RecordsScheme::Tagged);
    let planted_record = planted_records.records.into_values().next().unwrap();
    assert_eq!(planted_record.get(gammalooprs::uv::multiplet_guard::STAMP_FIELD), None, "unstamped");
    assert_eq!(planted_record["id"], tagged["id"]);
}

/// A directory load lists the chunks' journals too. The direct writer creates and locks its journal before it creates
/// its records file: a kill between the two, a failed create or a deleted records file leaves a chunk with a journal
/// only. Beside a finished chunk in a directory, and alone, such a chunk is refused by every reader (its stale
/// contracted file removed): a direct journal `DirectRunNotFinished`, a 0-byte journal `SchemeUndeclared`, a tagged
/// journal `RecordsMissing`.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn a_journal_without_its_records_file_is_refused_in_a_directory_and_alone() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let readers = Readers::new(root);
    let (tagged_record, direct) = records_of_both_schemes();
    let started = json!({"attempt": 1, "event": "started", "id": direct["id"], "index": 0});
    let journal_only = |chunk: &Path, journal: &[u8]| {
        fs::create_dir_all(chunk.parent().unwrap()).unwrap();
        fs::write(journal_path(chunk), journal).unwrap();
        assert!(!chunk.exists());
    };
    // a finished direct chunk c0 beside c1: a direct journal (begin, started), no records file
    let killed = root.join("killed");
    finished_direct(&killed.join("c0/records.jsonl"), &[&direct]);
    journal_only(&killed.join("c1/records.jsonl"), jsonl(&[direct_begin(), started.clone()]).as_bytes());
    read_records(&killed.join("c0/records.jsonl")).expect("the finished chunk alone is read");
    readers.all_refuse("a direct journal without records, in a directory", &killed, "DirectRunNotFinished");
    readers.all_refuse("a direct journal without records, alone", &killed.join("c1/records.jsonl"), "DirectRunNotFinished");
    // the same with a 0-byte journal (killed before its begin line)
    let empty = root.join("empty");
    finished_direct(&empty.join("c0/records.jsonl"), &[&direct]);
    journal_only(&empty.join("c1/records.jsonl"), b"");
    readers.all_refuse("a 0-byte journal without records, in a directory", &empty, "SchemeUndeclared");
    readers.all_refuse("a 0-byte journal without records, alone", &empty.join("c1/records.jsonl"), "SchemeUndeclared");
    // a good tagged chunk c0 beside c1: a tagged journal, no records file
    let tagged = root.join("tagged");
    fs::create_dir_all(tagged.join("c0")).unwrap();
    tagged_run(&tagged.join("c0/records.jsonl"), &tagged_record);
    journal_only(&tagged.join("c1/records.jsonl"), jsonl(&[tagged_begin()]).as_bytes());
    read_records(&tagged.join("c0/records.jsonl")).expect("the tagged chunk alone is read");
    readers.all_refuse("a tagged journal without records, in a directory", &tagged, "RecordsMissing");
    readers.all_refuse("a tagged journal without records, alone", &tagged.join("c1/records.jsonl"), "RecordsMissing");
    // a directory with neither a records file nor a journal: an error, and a stale contracted file removed
    let none = root.join("none");
    fs::create_dir_all(&none).unwrap();
    let out = root.join("none_contracted.jsonl");
    for (reader, refusal) in readers.refusals(&none, &out) {
        let text = refusal.unwrap_or_else(|| panic!("an empty directory: {reader} read it"));
        assert!(text.contains("no records.jsonl or records.jsonl.journal"), "{reader}: {text}");
    }
    assert!(!out.exists() && !out.with_extension("jsonl.tmp").exists(), "an empty directory: a contracted file is left");
}
