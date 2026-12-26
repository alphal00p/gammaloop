//! The scheme test vectors: THE scheme reader (`direct_completion::records_scheme`) against every vector of
//! `tests/fixtures/scheme_vectors/EXPECTED.tsv`, the set the independent checkers read too. Every file of the
//! directory is listed (no vector unread), the listed absent journal is absent, and the outcome of each vector is
//! the expected one.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use feynkit_renorm::direct_completion::{RecordsScheme, SCHEME_UNDECLARED, records_scheme};

fn vectors() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/scheme_vectors")
}

#[test]
fn the_scheme_reader_gives_the_expected_outcome_of_every_vector() {
    let dir = vectors();
    let table = std::fs::read_to_string(dir.join("EXPECTED.tsv")).unwrap();
    let mut lines = table.lines();
    assert_eq!(lines.next(), Some("journal\texpected"), "the header of EXPECTED.tsv");
    let mut listed = BTreeSet::new();
    let mut outcomes = BTreeSet::new();
    for line in lines {
        let (journal, expected) = line.split_once('\t').unwrap_or_else(|| panic!("not two columns: {line:?}"));
        assert!(listed.insert(journal.to_owned()), "{journal} listed twice");
        let records = dir.join(journal.strip_suffix(".journal").unwrap_or_else(|| panic!("{journal}: not a journal")));
        let got = match records_scheme(&records) {
            Ok(RecordsScheme::Tagged) => "tagged".to_owned(),
            Ok(RecordsScheme::Direct) => "direct".to_owned(),
            Err(refusal) => {
                let text = refusal.to_string();
                assert!(text.starts_with(&format!("{SCHEME_UNDECLARED}: ")), "{journal}: {text}");
                SCHEME_UNDECLARED.to_owned()
            }
        };
        assert_eq!(got, expected, "{journal}");
        outcomes.insert(got);
    }
    assert_eq!(outcomes.len(), 3, "the vectors cover the three outcomes");
    let present: BTreeSet<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.ends_with(".journal"))
        .collect();
    let absent: Vec<&String> = listed.difference(&present).collect();
    assert_eq!(absent, ["absent.jsonl.journal"], "the one vector that is absent on purpose");
    assert!(present.is_subset(&listed), "a journal of the directory is not in EXPECTED.tsv: {:?}", present.difference(&listed));
}

/// The escapes hold the backslash and the `u` (0x5c 0x75) and their four hex digits; the two CR LF vectors end their
/// first line with 0x0d 0x0a and no other vector holds a CR; no vector starts with a BOM and every byte is ASCII; the
/// limit vectors are 1048576 and 1048577 bytes, their only LF the last byte; the old direct `begin` names a full
/// commit and no scheme.
#[test]
fn the_vectors_whose_spelling_is_the_point_hold_their_raw_bytes() {
    let dir = vectors();
    let raw = |name: &str| std::fs::read(dir.join(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    // `~` stands for the backslash in this source text; the check is on the bytes 0x5c 0x75
    let spelled = |text: &str| -> Vec<u8> { text.bytes().map(|byte| if byte == b'~' { 0x5c } else { byte }).collect() };
    let holds = |bytes: &[u8], needle: &[u8]| bytes.windows(needle.len()).any(|window| window == needle);
    for (name, needle) in [
        ("escaped_event.jsonl.journal", r#""event":"~u0062egin""#),
        ("escaped_scheme.jsonl.journal", r#""lorentz_scheme":"bmhv~u005fdirect""#),
        ("escaped_scheme_name.jsonl.journal", r#""lorentz~u005fscheme":"bmhv_direct""#),
        ("repeated_member_escaped.jsonl.journal", r#""lorentz_scheme":"bmhv_direct","lorentz~u005fscheme":"bmhv_direct""#),
    ] {
        let needle = spelled(needle);
        assert!(holds(&needle, &[0x5c, b'u']), "{name}: the needle holds no raw escape");
        assert!(holds(&raw(name), &needle), "{name}: the raw bytes do not hold {:?}", String::from_utf8_lossy(&needle));
    }
    for name in ["crlf_tagged_begin.jsonl.journal", "crlf_direct_begin.jsonl.journal"] {
        let bytes = raw(name);
        let newline = bytes.iter().position(|byte| *byte == b'\n').expect("a newline");
        assert_eq!(&bytes[newline - 2..=newline], b"}\r\n", "{name}: the first line does not end with CR LF");
    }
    for entry in std::fs::read_dir(&dir).unwrap() {
        let name = entry.unwrap().file_name().to_string_lossy().into_owned();
        if !name.ends_with(".journal") {
            continue;
        }
        let bytes = raw(&name);
        assert!(!bytes.starts_with(&[0xef, 0xbb, 0xbf]), "{name}: a BOM");
        assert!(bytes.iter().all(u8::is_ascii), "{name}: a byte that is not ASCII");
        let crs = bytes.iter().filter(|byte| **byte == b'\r').count();
        assert_eq!(crs, usize::from(name.starts_with("crlf_")), "{name}: CR bytes");
    }
    for (name, length) in [("begin_line_at_limit.jsonl.journal", 1 << 20), ("begin_line_over_limit.jsonl.journal", (1 << 20) + 1)] {
        let bytes = raw(name);
        assert_eq!(bytes.len(), length, "{name}: its length");
        assert_eq!(bytes.iter().position(|byte| *byte == b'\n'), Some(length - 1), "{name}: its only LF is the last byte");
        assert!(bytes.starts_with(b"{\"event\":\"begin\","), "{name}: a tagged begin line");
    }
    for name in ["old_direct_begin.jsonl.journal", "old_direct_void_run.jsonl.journal"] {
        let bytes = raw(name);
        let first = &bytes[..bytes.iter().position(|byte| *byte == b'\n').unwrap()];
        assert!(holds(first, b"\"gammaloop_id\":\"d81d245ddde50e09a70194126e85c634eb850847\""), "{name}: the writer");
        assert!(!holds(first, b"lorentz"), "{name}: the old begin names no scheme");
    }
}
