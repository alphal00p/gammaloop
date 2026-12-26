//! The streaming side file: the same bytes as the one-shot path, an existing output refused and kept, a failing
//! input leaving no output and no partial file of its run.

use std::fs;
use std::path::{Path, PathBuf};

use serde_json::json;
use zside::sha256::sha256_hex;
use zside::{decide_files, decider_sha256, records_of_file, verdicts_of_record, DECIDER, SCHEMA};

const VECTOR: &str = include_str!("vectors/record_zero.json");
const ZETA3_VECTOR: &str = include_str!("vectors/record_zeta3.json");

/// A new scratch directory of this test under the system temporary directory (the test removes it at its end).
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("zside_stream_{}_{name}", std::process::id()));
    fs::create_dir(&dir).expect("a new scratch directory");
    dir
}

fn text(path: &Path) -> String {
    path.to_str().expect("a UTF-8 path").to_owned()
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{}{suffix}", text(path)))
}

/// Neither `<out>`'s partial nor its body partial exists.
fn no_partial(out: &Path) -> bool {
    !with_suffix(out, ".partial").exists() && !with_suffix(out, ".body.partial").exists()
}

/// The side file as the one-shot path writes it: every input read whole, the header with every input's sha256
/// and record count, then the verdict lines of every record in input order.
fn one_shot(inputs: &[(String, Vec<u8>)]) -> String {
    let decider = decider_sha256();
    let mut header_inputs = Vec::new();
    let mut lines = String::new();
    for (path, bytes) in inputs {
        let records = records_of_file(path, std::str::from_utf8(bytes).unwrap()).unwrap();
        for record in &records {
            for v in verdicts_of_record(record).unwrap() {
                lines.push_str(&v.json(&decider).to_string());
                lines.push('\n');
            }
        }
        header_inputs.push(json!({"path": path, "sha256": sha256_hex(bytes), "records": records.len()}));
    }
    let header = json!({
        "schema": SCHEMA, "header": true, "tool": "zside", "tool_version": env!("CARGO_PKG_VERSION"),
        "decider": DECIDER, "decider_sha256": decider, "inputs": header_inputs,
    });
    format!("{header}\n{lines}")
}

#[test]
fn a_jsonl_of_several_records_gives_the_one_shot_bytes() {
    let dir = scratch("same");
    // a .jsonl of three records (an empty line and a CRLF line among them), then a .json of one
    let (zero, zeta3) = (VECTOR.trim_end(), ZETA3_VECTOR.trim_end());
    let jsonl = format!("{zero}\n\n{zeta3}\r\n{zero}\n").into_bytes();
    let jsonl_path = dir.join("records.jsonl");
    let json_path = dir.join("record.json");
    fs::write(&jsonl_path, &jsonl).unwrap();
    fs::write(&json_path, VECTOR).unwrap();
    let inputs = vec![text(&jsonl_path), text(&json_path)];
    let out = dir.join("verdicts.jsonl");
    let summary = decide_files(&text(&out), &inputs).expect("the side file is written");
    let written = fs::read_to_string(&out).unwrap();
    let expected = one_shot(&[(inputs[0].clone(), jsonl), (inputs[1].clone(), VECTOR.as_bytes().to_vec())]);
    assert_eq!(written, expected);
    assert_eq!(summary.out_sha256, sha256_hex(written.as_bytes()));
    assert_eq!(summary.decider_sha256, decider_sha256());
    assert_eq!((summary.records, summary.groups), (4, 6 + 3 + 6 + 6));
    assert_eq!((summary.zero, summary.nonzero, summary.refused), (18, 3, 0));
    assert!(no_partial(&out));
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn an_existing_output_is_refused_and_kept() {
    let dir = scratch("exists");
    let input = dir.join("record.json");
    fs::write(&input, VECTOR).unwrap();
    let out = dir.join("verdicts.jsonl");
    fs::write(&out, "kept\n").unwrap();
    let e = decide_files(&text(&out), &[text(&input)]).unwrap_err();
    assert!(e.contains("exists (refused: never overwritten)"), "{e}");
    assert_eq!(fs::read_to_string(&out).unwrap(), "kept\n");
    assert!(no_partial(&out));
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_failing_input_leaves_no_output_and_no_partial() {
    let dir = scratch("fails");
    let line = VECTOR.trim_end();
    let good = dir.join("good.jsonl");
    fs::write(&good, format!("{line}\n")).unwrap();
    let not_json = dir.join("not_json.jsonl");
    fs::write(&not_json, format!("{line}\n{{not json\n")).unwrap();
    let not_utf8 = dir.join("not_utf8.jsonl");
    let mut bytes = format!("{line}\n").into_bytes();
    bytes.extend_from_slice(&[0xff, 0xfe, b'\n']);
    fs::write(&not_utf8, bytes).unwrap();
    let not_direct = dir.join("not_direct.json");
    fs::write(&not_direct, "{\"id\": \"x\"}\n").unwrap();
    let missing = dir.join("missing.jsonl");
    let cases = [
        (vec![&good, &not_json], "not_json.jsonl line 2: "),
        (vec![&good, &not_utf8], "not_utf8.jsonl line 2: not UTF-8"),
        (vec![&good, &not_direct], "not a direct record"),
        (vec![&good, &missing], "missing.jsonl: "),
    ];
    for (i, (inputs, expected)) in cases.iter().enumerate() {
        let out = dir.join(format!("verdicts_{i}.jsonl"));
        let inputs: Vec<String> = inputs.iter().map(|p| text(p)).collect();
        let e = decide_files(&text(&out), &inputs).unwrap_err();
        assert!(e.contains(expected), "case {i}: {e}");
        assert!(!out.exists(), "case {i}: {e}");
        assert!(no_partial(&out), "case {i}: {e}");
    }
    // a partial this run did not create is never removed: the run fails at the end and keeps it
    let out = dir.join("verdicts_stale.jsonl");
    let stale = with_suffix(&out, ".partial");
    fs::write(&stale, "stale\n").unwrap();
    let e = decide_files(&text(&out), &[text(&good)]).unwrap_err();
    assert!(e.contains("verdicts_stale.jsonl.partial: "), "{e}");
    assert_eq!(fs::read_to_string(&stale).unwrap(), "stale\n");
    assert!(!out.exists() && !with_suffix(&out, ".body.partial").exists(), "{e}");
    fs::remove_dir_all(&dir).unwrap();
}
