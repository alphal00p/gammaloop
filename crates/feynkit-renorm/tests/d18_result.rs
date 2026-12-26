//! The reader of the result file `feynkit-renorm-d18-result/3` (`d18_result`). THE REAL CONTROL is the first `/3` file
//! (of an order-1 store), pinned by its sha256: its structure passes and it is refused ONLY `NotAccepted` (the const is
//! EMPTY). The first `/2` file and its real `/1` file are PLANTS: refused BY FORMAT. THE SYNTHETIC CONTROL, a `/3` file
//! for the order-1 store with six slot digests and six zero slots, stays. Every other plant, each refused by its name.

use feynkit_renorm::certificate::sha256_hex;
use feynkit_renorm::d18_result::{
    self, ADMITTED_RESULTS, FITS_UNSTATED_PRODUCERS, ResultRefusalName as R, Scheme, admit_result,
    agreed_entries, parse_result,
};
use feynkit_renorm::index_model::canonical_json_bytes;
use serde_json::{Value, json};

/// The real `/1` result file, the digests of its plan and verdict changed with these (`fixtures/ng_reader`).
const REAL_V1: &[u8] = include_bytes!("fixtures/d18_result_format1.json");
const REAL_V1_SHA256: &str = "4d1a54304a606576a7c18ff3845b8a776e9a1d4774ff3b9a8d4a7ef5d54c22c4";

/// The first real `/2` result file, changed in the same way.
const REAL_V2: &[u8] = include_bytes!("fixtures/d18_result_format2.json");
const REAL_V2_SHA256: &str = "586dbf07c07e4164b6ac35784e1401bf22d75d81c045ebbf6270e1c9ee268ecc";

/// The first real `/3` result file, changed in the same way.
const REAL_V3: &[u8] = include_bytes!("fixtures/d18_result_format3.json");
const REAL_V3_SHA256: &str = "4eaa2eca916fc7100a0242d0dbe5bbd3d7c85eee4adf6c723c6b216e7be40301";

/// The order-1 store.
const STORE: &str = "f31d869cad8194c4bb415e4bdd7f21ffa92dc6a8fba598bc25171dd4efb1e03f";

/// The page's six slot digests of the order-1 store, in the rows' order.
const SLOTS: [(&str, [i32; 2], &str); 6] = [
    (
        "deltaS1",
        [0, -1],
        "81be3fbeeea497557e45030020ee762a175b50b412e8025030c5dadb408aba82",
    ),
    (
        "DeltaS1",
        [0, 0],
        "3141597e97f3d31aa854969e43166a318df9ebe110fc9e8d63f6186b5f747f2b",
    ),
    (
        "deltaS1_eta",
        [0, -1],
        "ae1cc0db1709f949edc82e9df4257cf041da4cd826f733973e1fc2d10f4af033",
    ),
    (
        "hatDelta1",
        [0, 0],
        "b683941b2d3c52531293c46b09d3a7344957f5900e5c836b1e050f1e340621c7",
    ),
    (
        "Lambda1",
        [0, -1],
        "84166b2bdfbeb646659bbff89bba98668b92b40fac0902af868ea873cf246004",
    ),
    (
        "Lambda1",
        [1, -1],
        "b9ed9ecdfbbdc7f346f6479b6e7409a43fd10a08745654d7d4cb921af85cfe43",
    ),
];

/// The page's six zero slots of the order-1 store, in the rows' order.
const ZERO_SLOTS: [(&str, [i32; 2]); 6] = [
    ("E1", [0, 0]),
    ("E1", [1, 0]),
    ("deltaS1_eta", [1, -1]),
    ("deltaS1_eta", [2, -1]),
    ("hatDelta1", [1, 0]),
    ("Lambda1", [2, -1]),
];

/// A SYNTHETIC digest of `n` hex digits (not a digest of anything).
fn syn(c: char, n: usize) -> String {
    std::iter::repeat_n(c, n).collect()
}

fn bytes(v: &Value) -> Vec<u8> {
    let mut b = canonical_json_bytes(v);
    b.push(b'\n');
    b
}

/// THE WELL-FORMED CONTROL: a synthetic `/3` file for the order-1 store (order 1, target 2, tagged), its record
/// without `fit_verification` (stated = false) by the producer on the closed list, the page's six slots and six zero
/// slots.
fn control() -> Value {
    json!({
        "entries": ["deltaS1", "DeltaS1", "E1", "deltaS1_eta", "hatDelta1", "Lambda1"],
        "format": d18_result::FORMAT,
        "identity": {
            "fit_verification": {"fits": null, "stated": false, "unverified": null, "verified": null},
            "model": {"file_sha256": syn('1', 64), "name": "sm_ng"},
            "order": 1,
            "producer": {
                "build_commit": FITS_UNSTATED_PRODUCERS[0],
                "sums_sha256": syn('3', 64),
                "tool": "feynkit-mu-ladder order-step",
            },
            "scheme": "tagged",
            "scheme_stamp": "bmhv_blocks/2",
            "step_record_sha256": syn('4', 64),
            "store_sha256": STORE,
            "target": 2,
            "x_l": {
                "bases_sha256": {"breaking": syn('5', 64), "counterterm": syn('6', 64), "singular": syn('7', 64)},
                "binding_kind": "gate verdict",
                "component_model_sha256": null,
                "lower_store_sha256": null,
                "plan_sha256": syn('8', 64),
                "sha256": syn('9', 64),
            },
        },
        "limit": d18_result::LIMIT,
        "slots": SLOTS.iter().map(|(e, k, s)| json!({"entry": e, "key": k, "sha256": s})).collect::<Vec<_>>(),
        "writer": {"build_commit": syn('a', 40), "tool": "feynkit_renorm::ng_result::write_result"},
        "zero_slots": ZERO_SLOTS.iter().map(|(e, k)| json!({"entry": e, "key": k})).collect::<Vec<_>>(),
    })
}

/// The control with `f` applied, written canonically (so that only the plant can refuse it).
fn planted(f: impl FnOnce(&mut Value)) -> Vec<u8> {
    let mut v = control();
    f(&mut v);
    bytes(&v)
}

/// The refusal of `b` by the structure (checks 1 to 7), printed as a PLANT line.
fn refused(what: &str, b: &[u8], name: R) -> String {
    match parse_result(b) {
        Ok(_) => panic!("{what}: PASSED the structure"),
        Err(e) => {
            assert_eq!(e.name, name, "{what}: {e}");
            println!("PLANT\t{what}\t{e}");
            e.to_string()
        }
    }
}

fn entry(name: &str, keys: &[(u32, i32)]) -> (String, Vec<(u32, i32)>) {
    (name.to_owned(), keys.to_vec())
}

#[test]
fn the_const_of_admitted_results_is_empty() {
    assert!(
        ADMITTED_RESULTS.is_empty(),
        "no result is admitted: {ADMITTED_RESULTS:?}"
    );
    assert_eq!(d18_result::FORMAT, "feynkit-renorm-d18-result/3");
    assert_eq!(
        FITS_UNSTATED_PRODUCERS,
        ["19a90584279f403f2e2c32b08c1d402a84312fcf"]
    );
    assert_eq!(
        d18_result::TAGGED_STAMP,
        feynkit_renorm::networks::formats::VALUE_FORM
    );
}

/// THE WELL-FORMED CONTROL: its structure passes, and it is refused only `NotAccepted`. The same with its fit
/// verification stated (fits = verified, unverified = 0).
#[test]
fn the_synthetic_well_formed_file_passes_the_structure_and_is_refused_not_accepted() {
    let b = bytes(&control());
    let f = parse_result(&b).expect("the structure of the well-formed control");
    assert_eq!(
        (f.identity.order, f.identity.target, f.identity.scheme),
        (1, 2, Scheme::Tagged)
    );
    assert_eq!(f.identity.store_sha256, STORE);
    assert!(!f.identity.fit_verification.stated);
    assert_eq!(f.identity.x_l.lower_store_sha256, None);
    assert_eq!(
        f.entries,
        [
            "deltaS1",
            "DeltaS1",
            "E1",
            "deltaS1_eta",
            "hatDelta1",
            "Lambda1"
        ]
    );
    assert_eq!((f.slots.len(), f.zero_slots.len()), (6, 6));
    assert_eq!(f.sha256, sha256_hex(&b));
    let e = admit_result(&b).unwrap_err();
    assert_eq!(e.name, R::NotAccepted, "{e}");
    assert!(e.to_string().contains(&f.sha256), "{e}");
    println!("CONTROL\tsynthetic /3\t{e}");
    let stated = planted(|v| {
        v["identity"]["fit_verification"] =
            json!({"fits": 12, "stated": true, "unverified": 0, "verified": 12});
        v["identity"]["producer"]["build_commit"] = json!(syn('b', 40));
    });
    let f = parse_result(&stated).expect("the control with its fit verification stated");
    assert_eq!(f.identity.fit_verification.fits, Some(12));
    assert_eq!(admit_result(&stated).unwrap_err().name, R::NotAccepted);
}

/// THE REAL CONTROL: the first `/3` file, pinned by its sha256. Its structure passes (the order-1 store, order 1,
/// target 2, tagged, the producer without `binary_sha256`, the page's six slot digests and six zero slots, in the
/// page's order) and it is refused ONLY `NotAccepted`.
#[test]
fn a_real_format_3_file_passes_the_structure_and_is_refused_only_not_accepted() {
    assert_eq!(
        sha256_hex(REAL_V3),
        REAL_V3_SHA256,
        "the fixture is the recorded file"
    );
    let f = parse_result(REAL_V3)
        .unwrap_or_else(|e| panic!("the structure of the real /3 file: {e}"));
    assert_eq!(f.sha256, REAL_V3_SHA256);
    assert_eq!(
        (f.identity.order, f.identity.target, f.identity.scheme),
        (1, 2, Scheme::Tagged)
    );
    assert_eq!(f.identity.store_sha256, STORE);
    assert_eq!(
        f.writer.build_commit,
        "3426624a098091538b9b587e9f4fc0641677a09f"
    );
    let slots: Vec<(&str, [i64; 2], &str)> = f
        .slots
        .iter()
        .map(|s| {
            (
                s.entry.as_str(),
                [i64::from(s.key.0), i64::from(s.key.1)],
                s.sha256.as_str(),
            )
        })
        .collect();
    let want: Vec<(&str, [i64; 2], &str)> = SLOTS
        .iter()
        .map(|(n, k, d)| (*n, [i64::from(k[0]), i64::from(k[1])], *d))
        .collect();
    assert_eq!(slots, want, "the page's six slot digests");
    let zeros: Vec<(&str, [i64; 2])> = f
        .zero_slots
        .iter()
        .map(|(n, k)| (n.as_str(), [i64::from(k.0), i64::from(k.1)]))
        .collect();
    let want: Vec<(&str, [i64; 2])> = ZERO_SLOTS
        .iter()
        .map(|(n, k)| (*n, [i64::from(k[0]), i64::from(k[1])]))
        .collect();
    assert_eq!(zeros, want, "the page's six zero slots");
    let e = admit_result(REAL_V3).unwrap_err();
    assert_eq!(e.name, R::NotAccepted, "{e}");
    assert!(e.to_string().contains(REAL_V3_SHA256), "{e}");
    println!("CONTROL\treal /3\t{e}");
}

/// PLANT: the real `/2` file (pinned by its sha256) is refused BY FORMAT, never reaching the members.
#[test]
fn a_real_format_2_file_is_refused_by_format() {
    assert_eq!(
        sha256_hex(REAL_V2),
        REAL_V2_SHA256,
        "the fixture is the recorded file"
    );
    let d = refused("the real /2 file", REAL_V2, R::NotAResultFile);
    assert!(d.contains("feynkit-renorm-d18-result/2"), "{d}");
    assert_eq!(admit_result(REAL_V2).unwrap_err().name, R::NotAResultFile);
}

/// PLANT (new): the real `/1` file is refused BY FORMAT; it no longer reaches `NotAccepted`.
#[test]
fn a_real_format_1_file_is_refused_by_format() {
    assert_eq!(
        sha256_hex(REAL_V1),
        REAL_V1_SHA256,
        "the fixture is the recorded file"
    );
    let d = refused("the real /1 file", REAL_V1, R::NotAResultFile);
    assert!(d.contains("feynkit-renorm-d18-result/1"), "{d}");
    assert_eq!(admit_result(REAL_V1).unwrap_err().name, R::NotAResultFile);
}

#[test]
fn the_agreed_entries_are_derived_from_the_order_the_target_and_the_scheme() {
    let a = |l, t, s| agreed_entries(l, t, s).unwrap();
    assert_eq!(
        a(1, 2, Scheme::Tagged),
        [
            entry("deltaS1", &[(0, -1)]),
            entry("DeltaS1", &[(0, 0)]),
            entry("E1", &[(0, 0), (1, 0)]),
            entry("deltaS1_eta", &[(0, -1), (1, -1), (2, -1)]),
            entry("hatDelta1", &[(0, 0), (1, 0)]),
            entry("Lambda1", &[(0, -1), (1, -1), (2, -1)]),
        ]
    );
    // within one entry, ascending by key = [r, e] (r first): [0,-2] before [0,-1]
    assert_eq!(
        a(2, 2, Scheme::Tagged),
        [
            entry("deltaS2", &[(0, -2), (0, -1)]),
            entry("DeltaS2", &[(0, 0)])
        ]
    );
    assert_eq!(
        a(1, 2, Scheme::Direct),
        [
            entry("deltaS1", &[(0, -1)]),
            entry("DeltaS1", &[(0, 0)]),
            entry("a1", &[(0, 0), (0, 1)]),
        ]
    );
    for (l, t) in [(0, 2), (3, 2)] {
        assert_eq!(
            agreed_entries(l, t, Scheme::Tagged).unwrap_err().name,
            R::OrderOutOfRange
        );
    }
    // the page's twelve agreed (entry, key) of the order-1 store: its six slots and six zero slots
    let mut page: Vec<(String, (u32, i32))> = SLOTS
        .iter()
        .map(|(e, k, _)| ((*e).to_owned(), (k[0] as u32, k[1])))
        .chain(
            ZERO_SLOTS
                .iter()
                .map(|(e, k)| ((*e).to_owned(), (k[0] as u32, k[1]))),
        )
        .collect();
    page.sort();
    let mut derived: Vec<(String, (u32, i32))> = a(1, 2, Scheme::Tagged)
        .into_iter()
        .flat_map(|(n, ks)| ks.into_iter().map(move |k| (n.clone(), k)))
        .collect();
    derived.sort();
    assert_eq!(derived, page, "the derived keys are the page's twelve");
}

/// PLANTS: an entry outside the derived list (and a row of one); a slot moved to zero_slots; a duplicated (entry,
/// key); an agreed key missing from both lists; the scheme `direct` with the stamp `bmhv_blocks/2`; a
/// self-described envelope offered for admission.
#[test]
fn the_carried_over_plants_are_refused_by_name() {
    let d = refused(
        "an entry outside the derived list (a1)",
        &planted(|v| v["entries"].as_array_mut().unwrap().push(json!("a1"))),
        R::OutsideAgreedList,
    );
    assert!(d.contains("a1"), "{d}");
    refused(
        "an entry of another order (deltaS2)",
        &planted(|v| v["entries"][0] = json!("deltaS2")),
        R::OutsideAgreedList,
    );
    refused(
        "a slot of an entry outside the list",
        &planted(|v| {
            v["slots"]
                .as_array_mut()
                .unwrap()
                .push(json!({"entry": "a1", "key": [0, 0], "sha256": syn('c', 64)}));
        }),
        R::OutsideAgreedList,
    );
    refused(
        "a slot at a key outside the agreed keys (deltaS1 [0,-2] at order 1)",
        &planted(|v| v["slots"][0]["key"] = json!([0, -2])),
        R::OutsideAgreedList,
    );
    refused(
        "an agreed entry missing (Lambda1)",
        &planted(|v| {
            v["entries"]
                .as_array_mut()
                .unwrap()
                .retain(|e| e != "Lambda1");
        }),
        R::AgreedEntryMissing,
    );
    refused(
        "the entries out of order",
        &planted(|v| v["entries"].as_array_mut().unwrap().swap(0, 1)),
        R::EntryOrder,
    );
    // a slot moved to zero_slots: at its place in the order the structure passes (the store is NOT read, so the
    // slot's being stored and non-zero is not seen) and only the empty const refuses it; at another place, by the
    // order
    let moved = planted(|v| {
        let row = v["slots"].as_array_mut().unwrap().remove(1);
        v["zero_slots"]
            .as_array_mut()
            .unwrap()
            .insert(0, json!({"entry": row["entry"], "key": row["key"]}));
    });
    parse_result(&moved)
        .expect("a slot moved to its place among the zero slots passes the structure");
    let e = admit_result(&moved).unwrap_err();
    assert_eq!(e.name, R::NotAccepted, "{e}");
    println!("PLANT\ta slot (DeltaS1 [0,0]) moved to its place in zero_slots\t{e}");
    refused(
        "a slot (DeltaS1 [0,0]) moved to the end of zero_slots",
        &planted(|v| {
            let row = v["slots"].as_array_mut().unwrap().remove(1);
            v["zero_slots"]
                .as_array_mut()
                .unwrap()
                .push(json!({"entry": row["entry"], "key": row["key"]}));
        }),
        R::SlotOrder,
    );
    refused(
        "a duplicated (entry, key) in both lists",
        &planted(|v| {
            let row = v["slots"][0].clone();
            v["zero_slots"]
                .as_array_mut()
                .unwrap()
                .insert(0, json!({"entry": row["entry"], "key": row["key"]}));
        }),
        R::DuplicateSlot,
    );
    refused(
        "a duplicated (entry, key) in slots",
        &planted(|v| {
            let row = v["slots"][0].clone();
            v["slots"].as_array_mut().unwrap().insert(0, row);
        }),
        R::DuplicateSlot,
    );
    refused(
        "an agreed key missing from both lists (Lambda1 [2,-1])",
        &planted(|v| {
            v["zero_slots"].as_array_mut().unwrap().pop();
        }),
        R::AgreedSlotMissing,
    );
    let d = refused(
        "the method direct with the stamp bmhv_blocks/2",
        &planted(|v| v["identity"]["scheme"] = json!("direct")),
        R::SchemeMismatch,
    );
    assert!(d.contains("bmhv_blocks/2"), "{d}");
    refused(
        "the method tagged with the stamp bmhv_direct/1",
        &planted(|v| v["identity"]["scheme_stamp"] = json!(d18_result::DIRECT_STAMP)),
        R::SchemeMismatch,
    );
    refused(
        "the stamp bmhv_blocks/1",
        &planted(|v| v["identity"]["scheme_stamp"] = json!("bmhv_blocks/1")),
        R::SchemeUnknown,
    );
    refused(
        "the method Tagged",
        &planted(|v| v["identity"]["scheme"] = json!("Tagged")),
        R::SchemeUnknown,
    );
    // consistently direct: the tagged entries are outside the direct list
    let d = refused(
        "consistently direct, the tagged entries",
        &planted(|v| {
            v["identity"]["scheme_stamp"] = json!(d18_result::DIRECT_STAMP);
            v["identity"]["scheme"] = json!("direct");
        }),
        R::OutsideAgreedList,
    );
    assert!(d.contains("E1"), "{d}");
}

/// PLANT (carried over): a self-described envelope offered for admission is refused (there is no admission by
/// self-described JSON; the `N_g` envelope is a record only): by its format when written canonically, by its bytes
/// otherwise; stating this format beside its own members, by its members.
#[test]
fn a_self_described_envelope_offered_for_admission_is_refused() {
    let envelope = json!({
        "schema": feynkit_renorm::ng_envelope::ENVELOPE_SCHEMA,
        "order": 1,
        "graded_report": {"powers": [{"power": 0, "unique": true, "stages": [{"stage": "s", "consistent": true}]},
                                     {"power": 1, "unique": true, "stages": [{"stage": "s", "consistent": true}]}]},
        "covariance_verdicts": {},
        "solve_input_sha256": syn('0', 64),
        "slots": {},
        "zero_slots": [],
        "powers": [0, 1],
    });
    let e = admit_result(&bytes(&envelope)).unwrap_err();
    assert_eq!(e.name, R::NotAResultFile, "{e}");
    assert!(e.to_string().contains("gamma5-ng-envelope/2"), "{e}");
    println!("PLANT\ta self-described envelope (canonical)\t{e}");
    let e = admit_result(serde_json::to_string_pretty(&envelope).unwrap().as_bytes()).unwrap_err();
    assert_eq!(e.name, R::NotCanonical, "{e}");
    let mut stated = envelope.clone();
    stated["format"] = json!(d18_result::FORMAT);
    let e = admit_result(&bytes(&stated)).unwrap_err();
    assert_eq!(e.name, R::UnknownMember, "{e}");
    println!("PLANT\ta self-described envelope stating the format\t{e}");
}

/// PLANTS (new): an unknown member, a missing member, a value of another type, `bases_sha256` with a fourth key, a
/// short `writer.build_commit`, non-canonical bytes; every object of the page.
#[test]
fn every_member_is_typed_and_an_unknown_or_missing_member_is_refused_by_name() {
    let objects: [&[&str]; 8] = [
        &[],
        &["identity"],
        &["identity", "fit_verification"],
        &["identity", "model"],
        &["identity", "producer"],
        &["identity", "x_l"],
        &["identity", "x_l", "bases_sha256"],
        &["writer"],
    ];
    for path in objects {
        let d = refused(
            &format!("an unknown member multiplicity in {path:?}"),
            &planted(|v| {
                let o = path.iter().fold(v, |o, k| &mut o[*k]);
                o["multiplicity"] = json!(3);
            }),
            R::UnknownMember,
        );
        assert!(d.contains("multiplicity"), "{path:?}: {d}");
    }
    let d = refused(
        "bases_sha256 with a fourth key",
        &planted(|v| v["identity"]["x_l"]["bases_sha256"]["evanescent"] = json!(syn('d', 64))),
        R::UnknownMember,
    );
    assert!(d.contains("evanescent"), "{d}");
    // The deleted member is an unknown member
    let d = refused(
        "identity.producer.binary_sha256 (deleted in /3)",
        &planted(|v| v["identity"]["producer"]["binary_sha256"] = json!(syn('2', 64))),
        R::UnknownMember,
    );
    assert!(
        d.contains("identity.producer") && d.contains("binary_sha256"),
        "{d}"
    );
    let members: [(&[&str], &str); 10] = [
        (&[], "zero_slots"),
        (&[], "writer"),
        (&["identity"], "fit_verification"),
        (&["identity"], "store_sha256"),
        (&["identity", "fit_verification"], "unverified"),
        (&["identity", "model"], "name"),
        (&["identity", "producer"], "sums_sha256"),
        (&["identity", "x_l"], "lower_store_sha256"),
        (&["identity", "x_l", "bases_sha256"], "singular"),
        (&["writer"], "build_commit"),
    ];
    for (path, k) in members {
        let d = refused(
            &format!("a missing member {path:?}.{k}"),
            &planted(|v| {
                let o = path.iter().fold(v, |o, k| &mut o[*k]);
                o.as_object_mut().unwrap().remove(k);
            }),
            R::MissingMember,
        );
        assert!(d.contains(k), "{d}");
    }
    type Plant = (&'static str, fn(&mut Value));
    let wrong: [Plant; 12] = [
        ("order a string", |v| v["identity"]["order"] = json!("1")),
        ("target negative", |v| v["identity"]["target"] = json!(-2)),
        ("stated a string", |v| {
            v["identity"]["fit_verification"]["stated"] = json!("false");
        }),
        ("fits negative", |v| {
            v["identity"]["fit_verification"]["fits"] = json!(-1);
        }),
        ("the store digest short", |v| {
            v["identity"]["store_sha256"] = json!("f31d869c");
        }),
        ("the producer's build commit of 64 digits", |v| {
            v["identity"]["producer"]["build_commit"] = json!(syn('0', 64));
        }),
        ("a short writer.build_commit", |v| {
            v["writer"]["build_commit"] = json!("310d1697");
        }),
        ("an upper-case writer.build_commit", |v| {
            v["writer"]["build_commit"] = json!(syn('A', 40));
        }),
        ("an absent digest as \"\"", |v| {
            v["identity"]["x_l"]["component_model_sha256"] = json!("");
        }),
        ("a key of three", |v| {
            v["slots"][0]["key"] = json!([0, -1, 0]);
        }),
        ("an entry a number", |v| v["entries"][0] = json!(1)),
        ("the limit a list", |v| {
            v["limit"] = json!([d18_result::LIMIT]);
        }),
    ];
    for (what, f) in wrong {
        refused(what, &planted(f), R::WrongType);
    }
    // not canonical: without its newline; pretty-printed; keys out of byte order
    let b = bytes(&control());
    refused("without its newline", &b[..b.len() - 1], R::NotCanonical);
    refused(
        "pretty-printed",
        serde_json::to_string_pretty(&control()).unwrap().as_bytes(),
        R::NotCanonical,
    );
    let text = String::from_utf8(b.clone()).unwrap();
    let swapped = text.replacen("{\"entries\":", "{ \"entries\":", 1);
    refused(
        "a space after the first brace",
        swapped.as_bytes(),
        R::NotCanonical,
    );
    refused("not JSON", b"{", R::NotJson);
    // the format exact: /1, /2 (the form before the decision (B)), /4, absent
    for f in [
        json!("feynkit-renorm-d18-result/1"),
        json!("feynkit-renorm-d18-result/2"),
        json!("feynkit-renorm-d18-result/4"),
    ] {
        refused(
            &format!("the format {f}"),
            &planted(|v| v["format"] = f.clone()),
            R::NotAResultFile,
        );
    }
    refused(
        "no format",
        &planted(|v| {
            v.as_object_mut().unwrap().remove("format");
        }),
        R::NotAResultFile,
    );
}

/// PLANTS (new): the value rules: `unverified != 0`; `verified != fits`; `stated = false` with a commit that is not
/// on the list, or with a count; a non-null `lower_store_sha256` at order 1 (and a null one at order 2); the limit's
/// text.
#[test]
fn the_value_rules_are_checked() {
    refused(
        "unverified != 0",
        &planted(|v| {
            v["identity"]["fit_verification"] =
                json!({"fits": 12, "stated": true, "unverified": 1, "verified": 12});
        }),
        R::UnverifiedFits,
    );
    refused(
        "verified != fits",
        &planted(|v| {
            v["identity"]["fit_verification"] =
                json!({"fits": 12, "stated": true, "unverified": 0, "verified": 11});
        }),
        R::UnverifiedFits,
    );
    refused(
        "stated with a null count",
        &planted(|v| {
            v["identity"]["fit_verification"] =
                json!({"fits": null, "stated": true, "unverified": 0, "verified": null});
        }),
        R::UnverifiedFits,
    );
    let d = refused(
        "stated = false with a commit not on the list",
        &planted(|v| v["identity"]["producer"]["build_commit"] = json!(syn('b', 40))),
        R::FitsNotStated,
    );
    assert!(d.contains(&syn('b', 40)), "{d}");
    refused(
        "stated = false with a count",
        &planted(|v| v["identity"]["fit_verification"]["fits"] = json!(12)),
        R::FitsNotStated,
    );
    refused(
        "a non-null lower_store_sha256 at order 1",
        &planted(|v| v["identity"]["x_l"]["lower_store_sha256"] = json!(syn('e', 64))),
        R::LowerStore,
    );
    refused(
        "a null lower_store_sha256 at order 2",
        &planted(|v| {
            v["identity"]["order"] = json!(2);
        }),
        R::LowerStore,
    );
    refused(
        "the limit's text shortened",
        &planted(|v| v["limit"] = json!("pinned by acceptance")),
        R::LimitMismatch,
    );
}

/// PLANTS (new): two rows out of order (in slots, in zero_slots, and within one entry by key); a slot's sha256 not 64
/// lower-case hex.
#[test]
fn the_rows_run_by_the_entries_then_by_key_ascending() {
    refused(
        "two slots out of order (deltaS1, DeltaS1)",
        &planted(|v| v["slots"].as_array_mut().unwrap().swap(0, 1)),
        R::SlotOrder,
    );
    refused(
        "two slots of one entry out of key order (Lambda1 [1,-1] before [0,-1])",
        &planted(|v| v["slots"].as_array_mut().unwrap().swap(4, 5)),
        R::SlotOrder,
    );
    refused(
        "two zero slots of one entry out of key order (E1 [1,0] before [0,0])",
        &planted(|v| v["zero_slots"].as_array_mut().unwrap().swap(0, 1)),
        R::SlotOrder,
    );
    refused(
        "a slot's sha256 upper-case",
        &planted(|v| {
            v["slots"][0]["sha256"] = json!(SLOTS[0].2.to_uppercase());
        }),
        R::SlotDigest,
    );
    refused(
        "a slot's sha256 short",
        &planted(|v| v["slots"][0]["sha256"] = json!("81be3fbe")),
        R::SlotDigest,
    );
}

/// `writer` is evidence: typed only; its build commit is on no list (another full commit passes the structure).
#[test]
fn the_writer_is_typed_and_its_commit_on_no_list() {
    let f = parse_result(&planted(|v| {
        v["writer"]["build_commit"] = json!(syn('f', 40))
    }))
    .expect("another writer commit passes the structure");
    assert_eq!(f.writer.build_commit, syn('f', 40));
}

/// A result file with a DUPLICATED member is refused, and `NotCanonical` is what refuses it: `serde_json` keeps the
/// LAST value of a repeated key, so the document's canonical serialisation has the member once and differs from the
/// bytes. Two plants, each the control's canonical bytes with one member repeated in place: `format` at the top
/// level (first `/1`, then this reader's format), and `sha256` inside the first `slots` row, whose second value
/// turns the slot into a different row. The parsed document holds the SECOND value (checked beside each plant):
/// without the comparison of the bytes, both pass the structure.
#[test]
fn a_duplicated_member_is_refused_not_canonical() {
    let text = String::from_utf8(bytes(&control())).unwrap();
    let member = format!("\"format\":\"{}\"", d18_result::FORMAT);
    assert_eq!(text.matches(&member).count(), 1);
    let top = text.replacen(
        &member,
        &format!("\"format\":\"feynkit-renorm-d18-result/1\",{member}"),
        1,
    );
    let digest = format!("\"sha256\":\"{}\"", SLOTS[0].2);
    assert_eq!(text.matches(&digest).count(), 1);
    let second = syn('c', 64);
    let row = text.replacen(&digest, &format!("{digest},\"sha256\":\"{second}\""), 1);
    let mut missed: Vec<String> = Vec::new();
    for (what, planted, path, last) in [
        (
            "a duplicated member at the top level",
            top,
            "/format",
            d18_result::FORMAT.to_owned(),
        ),
        (
            "a duplicated member in a slots row",
            row,
            "/slots/0/sha256",
            second.clone(),
        ),
    ] {
        let v: Value = serde_json::from_str(&planted).unwrap();
        assert_eq!(
            v.pointer(path).and_then(Value::as_str),
            Some(last.as_str()),
            "{what}: the parsed document holds the second value"
        );
        match parse_result(planted.as_bytes()) {
            Err(e) if e.name == R::NotCanonical => println!("PLANT\t{what}\t{path}\t{e}"),
            Err(e) => missed.push(format!("{what} ({path}): refused, not NotCanonical: {e}")),
            Ok(_) => missed.push(format!("{what} ({path}): PASSED the structure")),
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}
