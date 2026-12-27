//! The five tree-level models of a generic gauge theory (`fixtures/index_model/generic_A0*.json`). They were written
//! independently of the models that the other tests of the index model read: a second hand's use of the format. Beside
//! them stand five files with entries of these models under other names (`rewritten_*.json`, `fragment_generic.json`).

mod index_model_support;

use feynkit_renorm::index_model::{IndexModel, Network, RefusalKind, canonical_json_bytes};
use index_model_support::*;
use sha2::{Digest, Sha256};

/// The files, the fingerprint of each block, and whether a run admits the model: the two without a rule of two spinors
/// of one kind, which needs the charge conjugation matrix.
const FILES: [(&str, &str, bool); 5] = [
    (
        "generic_A0.json",
        "5f2872cde98bf83a33cab324cc40b7208c36388d3e830e613c8cae8b67e4652d",
        false,
    ),
    (
        "generic_A0_massless.json",
        "414ea04559548d85bca0114be8d52d727f6ae6374fb8a0203f7c7ac974665c5f",
        false,
    ),
    (
        "generic_A0_noC.json",
        "070ab799e29e0b9890b61aba13c0ce1df20aa653376e13c21a03793830057aae",
        true,
    ),
    (
        "generic_A0_massless_noC.json",
        "d4329f451b05b57919b139e446f9a99ce530ced92ed3b9d2356eb96656afe891",
        true,
    ),
    (
        "generic_A0_massless_ins.json",
        "5aebea527cfeaf345c0d63c84a2dfd8fa451aca1d69da4fcfe62b03e8affeca1",
        false,
    ),
];

/// The five other files, and the fingerprint of each block.
const MORE: [(&str, &str); 5] = [
    (
        "fragment_generic.json",
        "87b80da60bc0420af74e3d170514ffc953b7fe11c3e572f56bb3b38d9514ee39",
    ),
    (
        "rewritten_gauge_theory.json",
        "4a6542da4b3cb222614885f749c33dc476144dd0654119437be1d79b5da323e2",
    ),
    (
        "rewritten_massive_theory.json",
        "73d60aaf8b7131a788ca801df7449546c2b3d3ec667afc46e3081a3aef43fa51",
    ),
    (
        "rewritten_insertions.json",
        "1a46bf784031a1bca2f14b1ac08ad3206d8cbad6a0faa30aaf228b4f4ef8ec6e",
    ),
    (
        "rewritten_guard_block.json",
        "4a6542da4b3cb222614885f749c33dc476144dd0654119437be1d79b5da323e2",
    ),
];

/// The block of a file: a whole model, a block wrapped in `extensions`, or the block alone.
fn block_of(f: &str) -> serde_json::Value {
    let v = fixture(f);
    if v.get("extensions").is_some() {
        block(&v).clone()
    } else {
        v
    }
}

#[test]
fn the_files_are_those_of_their_list() {
    let list = String::from_utf8(fixture_bytes("MANIFEST.sha256")).unwrap();
    assert_eq!(list.lines().count(), FILES.len() + MORE.len());
    for f in FILES.iter().map(|x| x.0).chain(MORE.iter().map(|x| x.0)) {
        let sha: String = Sha256::digest(fixture_bytes(f))
            .iter()
            .map(|x| format!("{x:02x}"))
            .collect();
        assert!(list.contains(&format!("{sha}  {f}")), "{f}");
    }
}

#[test]
fn both_levels_of_the_check() {
    for (f, sha, run) in FILES {
        let m = fixture(f);
        assert_eq!(accepted(f, &m).fingerprint.as_deref(), Some(sha), "{f}");
        if run {
            admitted(f, &m);
        } else {
            let r = refused_run(f, &m);
            assert_eq!(r.kind, RefusalKind::NotRunnableC, "{f}: {}", r.context);
            assert!(r.context.contains("rule S0_Psi_Psi_phi"), "{}", r.context);
        }
    }
}

#[test]
fn the_blocks_of_the_five_other_files_are_the_stated_ones() {
    for (f, sha) in MORE {
        let b = canonical_json_bytes(&block_of(f));
        let is: String = Sha256::digest(b)
            .iter()
            .map(|x| format!("{x:02x}"))
            .collect();
        assert_eq!(is, sha, "{f}");
    }
}

#[test]
fn reading_and_writing_keep_the_block_and_its_networks() {
    for f in FILES.iter().map(|x| x.0).chain(MORE.iter().map(|x| x.0)) {
        let m = IndexModel::read(&block_of(f)).unwrap();
        let written = m.write();
        let again = IndexModel::read(&written).unwrap();
        assert_eq!(again, m, "{f}");
        assert_eq!(
            canonical_json_bytes(&again.write()),
            canonical_json_bytes(&written),
            "{f}"
        );
        for (rule, e) in &m.rules {
            for row in &e.rows {
                let text = row.network.to_text();
                assert_eq!(
                    Network::parse(&text).unwrap(),
                    row.network,
                    "{f} {rule}: {text}"
                );
            }
        }
    }
}
