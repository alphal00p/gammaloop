//! `feynkit-direct-completion`, the command-line entry of THE completion check of a direct run. A
//! complete run passes and prints the three bound values; a truncated records file, a journal without its `finished`
//! line, a `stopped` run and an edited record are each refused BY NAME (`DirectRunNotFinished`); usage and an
//! unreadable journal exit 2. The runs are written here in the writer's form (records appended, a journal whose LAST
//! line is `finished` with the sha256 and the byte count of the records file and the sha256 of the group file), the
//! binding recomputed with `sha2` independently of the crate's `Binding`. The binary runs with an EMPTY environment: it
//! reads none.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::{Value, json};
use sha2::{Digest, Sha256};

const BIN: &str = env!("CARGO_BIN_EXE_feynkit-direct-completion");

fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|byte| format!("{byte:02x}")).collect()
}

fn journal(records: &Path) -> PathBuf {
    PathBuf::from(format!("{}.journal", records.display()))
}

fn jsonl(lines: &[Value]) -> String {
    lines.iter().map(|line| serde_json::to_string(line).unwrap() + "\n").collect()
}

/// The journal's last line.
fn last_line(records: &Path) -> Value {
    let text = fs::read_to_string(journal(records)).unwrap();
    serde_json::from_str(text.lines().last().unwrap()).unwrap()
}

/// A run of two graphs as the writer leaves it: its records, its group file (if `group`) and its journal.
fn complete_run(root: &Path, name: &str, group: bool) -> PathBuf {
    let records = root.join(format!("{name}.jsonl"));
    let text = jsonl(&[
        json!({"id": "g0", "key_form": "bmhv_direct/1", "status": "ok", "keys": [{"value": "1"}]}),
        json!({"id": "g1", "key_form": "bmhv_direct/1", "status": "failed", "error": "not evaluated"}),
    ]);
    fs::write(&records, &text).unwrap();
    let mut finished = json!({
        "event": "finished", "ok": 1, "failed": 1,
        "direct_constants": {"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 0},
        "records_sha256": sha256_hex(text.as_bytes()), "records_bytes": text.len(),
    });
    if group {
        let path = fs::canonicalize(root).unwrap().join(format!("{name}.group.json"));
        fs::write(&path, "{\"group\": \"g\"}\n").unwrap();
        finished["group_sha256"] = sha256_hex(&fs::read(&path).unwrap()).into();
        finished["group_record"] = path.to_str().unwrap().into();
    }
    let events = [
        json!({"event": "begin", "graphs": 2}),
        json!({"event": "started", "id": "g0", "attempt": 1}),
        json!({"event": "done", "id": "g0", "status": "ok"}),
        json!({"event": "started", "id": "g1", "attempt": 1}),
        json!({"event": "done", "id": "g1", "status": "failed"}),
        finished,
    ];
    fs::write(journal(&records), jsonl(&events)).unwrap();
    records
}

fn run(arguments: &[&Path]) -> Output {
    Command::new(BIN)
        .env_clear()
        .args(arguments)
        .output()
        .unwrap_or_else(|error| panic!("the binary does not start: {error}"))
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8(bytes.to_vec()).expect("UTF-8")
}

/// A complete run passes: exit 0 and ONE stdout line with the three bound values.
#[test]
fn a_complete_run_passes_with_its_three_bound_values() {
    let root = tempfile_dir("complete");
    for group in [true, false] {
        let records = complete_run(&root, if group { "with_group" } else { "without_group" }, group);
        let finished = last_line(&records);
        let output = run(&[&records]);
        assert_eq!(output.status.code(), Some(0), "{}", text(&output.stderr));
        let group_sha256 = if group { finished["group_sha256"].as_str().unwrap() } else { "none" };
        assert_eq!(
            text(&output.stdout),
            format!(
                "complete records_sha256={} records_bytes={} group_sha256={group_sha256}\n",
                finished["records_sha256"].as_str().unwrap(),
                finished["records_bytes"]
            )
        );
        assert_eq!(text(&output.stderr), "");
    }
}

/// A truncated records file, a journal without its `finished` line, a `stopped` run, an edited record, an edited group
/// file and a bound group file that is missing: each is refused BY NAME, exit 1 and ONE stderr line
/// `refused DirectRunNotFinished: <reason>`, nothing on stdout (`group_sha256=none` is for a run that binds no
/// group only).
#[test]
fn each_unfinished_form_is_refused_by_name() {
    let root = tempfile_dir("refused");
    let cases: [(&str, &dyn Fn(&Path)); 6] = [
        ("a truncated records file", &|records| {
            let bytes = fs::read(records).unwrap();
            fs::write(records, &bytes[..bytes.len() - 7]).unwrap();
        }),
        ("a missing finished line", &|records| {
            let text = fs::read_to_string(journal(records)).unwrap();
            let kept: Vec<&str> = text.lines().collect();
            fs::write(journal(records), kept[..kept.len() - 1].join("\n") + "\n").unwrap();
        }),
        ("a stopped run", &|records| {
            let text = fs::read_to_string(journal(records)).unwrap();
            let mut lines: Vec<Value> = text.lines().map(|line| serde_json::from_str(line).unwrap()).collect();
            *lines.last_mut().unwrap() = json!({
                "event": "stopped", "void": true, "reason": "wall_limit",
                "direct_constants": {"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 0},
            });
            fs::write(journal(records), jsonl(&lines)).unwrap();
        }),
        ("an edited record", &|records| {
            let text = fs::read_to_string(records).unwrap().replacen("\"failed\"", "\"ok_ed\"", 1);
            fs::write(records, text).unwrap();
        }),
        ("an edited group file", &|records| {
            let finished = last_line(records);
            fs::write(finished["group_record"].as_str().unwrap(), "{\"group\": \"h\"}\n").unwrap();
        }),
        // `none` is printed ONLY when the `finished` line binds no group: a bound group file that is missing is the
        // refusal
        ("a bound group file that is missing", &|records| {
            fs::remove_file(last_line(records)["group_record"].as_str().unwrap()).unwrap();
        }),
    ];
    for (number, (what, edit)) in cases.iter().enumerate() {
        let records = complete_run(&root, &format!("case_{number}"), true);
        edit(&records);
        let output = run(&[&records]);
        let stderr = text(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{what}: {stderr}");
        assert!(stderr.starts_with("refused DirectRunNotFinished: "), "{what}: not refused by name: {stderr}");
        assert_eq!(stderr.lines().count(), 1, "{what}: one line: {stderr}");
        assert!(stderr.ends_with('\n'), "{what}: {stderr}");
        assert_eq!(text(&output.stdout), "", "{what}: no verdict line, `group_sha256=none` included");
    }
}

/// Usage (no argument, two arguments) and an I/O error (a journal that is a directory: it exists, it cannot be read)
/// exit 2 with ONE stderr line and nothing on stdout; a records file without a journal is the refusal, not I/O.
#[test]
fn usage_and_io_exit_2_and_a_missing_journal_is_refused() {
    let root = tempfile_dir("usage");
    let records = complete_run(&root, "run", false);
    for arguments in [vec![], vec![records.as_path(), records.as_path()]] {
        let output = run(&arguments);
        assert_eq!(output.status.code(), Some(2), "{} arguments", arguments.len());
        assert_eq!(text(&output.stderr).lines().count(), 1);
        assert_eq!(text(&output.stdout), "");
    }
    let unreadable = root.join("unreadable.jsonl");
    fs::write(&unreadable, "").unwrap();
    fs::create_dir(journal(&unreadable)).unwrap();
    let output = run(&[&unreadable]);
    let stderr = text(&output.stderr);
    assert_eq!(output.status.code(), Some(2), "{stderr}");
    assert!(stderr.starts_with("unreadable DirectCompletionUnreadable: "), "{stderr}");
    assert_eq!(stderr.lines().count(), 1, "{stderr}");
    let orphan = root.join("orphan.jsonl");
    fs::copy(&records, &orphan).unwrap();
    let output = run(&[&orphan]);
    let stderr = text(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert!(stderr.starts_with("refused DirectRunNotFinished: "), "{stderr}");
}

/// A fresh directory under the target's temporary directory (the crate has no `tempfile` dependency).
fn tempfile_dir(name: &str) -> PathBuf {
    let root = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("direct_completion_cli_{name}"));
    if root.exists() {
        fs::remove_dir_all(&root).unwrap();
    }
    fs::create_dir_all(&root).unwrap();
    root
}
