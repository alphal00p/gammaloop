//! Shared support of the tests of the B* remainders and their checks: the
//! fixtures of `tests/fixtures/bstar` and the comparison of an outcome with the
//! oracle's (accept / refuse, the error class, and every entry, key, class or
//! order the oracle's message names; never the text).
#![allow(dead_code)]

use std::{collections::BTreeSet, fs, io::Read, path::PathBuf};

use feynkit_renorm::remainders::BstarError;
use flate2::read::GzDecoder;
use serde_json::Value;

/// The fixture directory.
pub fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// A fixture as JSON (`.gz` decompressed).
pub fn json(rel: &str) -> Value {
    let raw = fs::read(fixtures().join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let bytes = if rel.ends_with(".gz") {
        let mut out = Vec::new();
        GzDecoder::new(raw.as_slice())
            .read_to_end(&mut out)
            .expect("gzip");
        out
    } else {
        raw
    };
    // every fixture is read as the stores are: a key given twice in one object is
    // refused (a parsed value would keep the last one silently)
    let text = std::str::from_utf8(&bytes).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let dup = feynkit_renorm::remainders::duplicate_json_keys(text);
    assert!(dup.is_empty(), "{rel}: JSON keys given twice: {dup:?}");
    serde_json::from_str(text).unwrap_or_else(|e| panic!("{rel}: {e}"))
}

fn take_until(s: &str, open: char, close: char) -> Option<&str> {
    let mut depth = 0;
    for (i, ch) in s.char_indices() {
        if ch == open {
            depth += 1;
        } else if ch == close {
            depth -= 1;
            if depth == 0 {
                return Some(&s[..=i]);
            }
        }
    }
    None
}

/// The items a message names: `entry 'X'`, `key (r, e)`, the keys of
/// `keys [(..), ..]`, `class (...)`, `order N`, `eps^N`.
pub fn named(msg: &str) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let mut rest = msg;
    while let Some(i) = rest.find("entry '") {
        let s = &rest[i + 7..];
        if let Some(j) = s.find('\'') {
            out.insert(format!("entry {}", &s[..j]));
        }
        rest = &rest[i + 7..];
    }
    for (pat, tag) in [("key (", "key"), ("class (", "class")] {
        let mut rest = msg;
        while let Some(i) = rest.find(pat) {
            let s = &rest[i + pat.len() - 1..];
            if let Some(t) = take_until(s, '(', ')') {
                out.insert(format!("{tag} {}", t.replace(' ', "")));
            }
            rest = &rest[i + pat.len()..];
        }
    }
    let mut rest = msg;
    while let Some(i) = rest.find("keys [") {
        let s = &rest[i + 5..];
        if let Some(t) = take_until(s, '[', ']') {
            let mut inner = &t[1..];
            while let Some(j) = inner.find('(') {
                if let Some(u) = take_until(&inner[j..], '(', ')') {
                    out.insert(format!("key {}", u.replace(' ', "")));
                }
                inner = &inner[j + 1..];
            }
        }
        rest = &rest[i + 6..];
    }
    let mut rest = msg;
    while let Some(i) = rest.find("order ") {
        let s = &rest[i + 6..];
        let d: String = s.chars().take_while(char::is_ascii_digit).collect();
        if !d.is_empty() {
            out.insert(format!("order {d}"));
        }
        rest = s;
    }
    let mut rest = msg;
    while let Some(i) = rest.find("eps^") {
        let s = &rest[i + 4..];
        let d: String = s
            .chars()
            .take_while(|c| c.is_ascii_digit() || *c == '-')
            .collect();
        if !d.is_empty() {
            out.insert(format!("eps^{d}"));
        }
        rest = s;
    }
    out
}

/// The outcome of a call equals the oracle's: both accept, or both refuse with
/// the same error class and every item the oracle names is named.
pub fn same_outcome(name: &str, oracle: &Value, got: Result<(), BstarError>) {
    match (oracle, got) {
        (Value::String(s), Ok(())) if s == "accept" => {}
        (Value::String(_), Err(e)) => panic!("{name}: the oracle accepts, refused here: {e}"),
        (o, Ok(())) => panic!("{name}: the oracle refuses ({o}), accepted here"),
        (o, Err(e)) => {
            let class = o["error"].as_str().unwrap_or("");
            assert_eq!(e.oracle_class(), class, "{name}: error class ({e})");
            let want = named(o["message"].as_str().unwrap_or(""));
            let have = named(&e.to_string());
            let missing: Vec<&String> = want.difference(&have).collect();
            assert!(
                missing.is_empty(),
                "{name}: the oracle names {missing:?}, not named here: {e}"
            );
        }
    }
}

/// The oracle drops a zero coefficient from its trees and states the depth they
/// were expanded to (its records are complete to the window); the formation
/// reads no absent coefficient as zero, so the oracle's zeros are given here
/// explicitly for `0 <= n <= upto`.
pub fn complete_tree(
    tree: &mut std::collections::BTreeMap<i32, feynkit_renorm::remainders::Coords>,
    upto: i32,
) {
    for n in 0..=upto {
        tree.entry(n).or_default();
    }
}
