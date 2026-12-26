//! `N_g`'s card value 1.0 is accepted as the writer's placeholder ON ONE CONDITION, this PLACEHOLDER-INVARIANCE test.
//! The writer's `sm_ng` output (the rich fixture of `tests/m13ng_support`) with `N_g`'s card at 1.0 and at 7.0: the
//! two files differ in ONE byte range (the card's number), nothing else; then `feynkit-index-model check --level run`
//! (the binary), `ng-check` (`n_g_at_one_within` at scope 1 against the one-family model of the fixture store's
//! image, `Fixture::one_family_image`) and M13-ng give the SAME verdicts (all three accept) and the same digests of
//! their value outputs on both files. A consumer that reads the card is refused by name.
//!
//! `ng-check` is the two-point check (`multiplet_check::ng_check`) and its digest is of the ALIGNED NUMERICAL
//! OPERANDS (labels, sample coordinates, both sides' values: `NgReport::digest`); a card reader planted at EACH
//! consumer boundary (the index-model check, `ng-check`, M13-ng: the consumer handed the document as a card-reading
//! consumer sees it) is seen by this comparison.

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    group_graphs::sha256_hex,
    index_model::admit_for_run_text,
    multiplet_check::{n_g_at_one_within, ng_check, ng_n1_yukawas},
    ng_rules::{CARD, parameter_card},
    writer::{flavour_rows::{NG_CARD, write_loops_upto_with_card}, index_rules::layout_options},
};
use m13ng_support::*;
use serde_json::Value;

/// A consumer boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reader {
    IndexModel,
    NgCheck,
    M13,
}

/// One consumer's outcome on one file: accepted, and its verdict and digest line.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Outcome {
    accepted: bool,
    line: String,
}

/// THE PLANT: a consumer that reads `N_g`'s card RAW (not through `parameter_card`, which refuses it) and evaluates at
/// it: the index model's generation spaces of dimension the card (`values.<set>.dimensions.N_g`), the couplings' `N_g`
/// replaced by the card's number (ng-check, M13-ng).
fn as_read(text: &str, at: Reader) -> String {
    let mut d: Value = serde_json::from_str(text).unwrap();
    let card = d["parameters"].as_array().unwrap().iter().find(|p| p["name"] == "N_g").unwrap()["value"][0]
        .as_f64()
        .unwrap();
    #[allow(clippy::cast_possible_truncation)]
    let n = card.round() as i64;
    match at {
        Reader::IndexModel => {
            let sets = d
                .pointer_mut("/extensions/hepkit_renorm/index_model/values")
                .and_then(Value::as_object_mut)
                .expect("the value sets");
            for set in sets.values_mut() {
                set["dimensions"]["N_g"] = serde_json::json!(n);
            }
        }
        Reader::NgCheck | Reader::M13 => {
            let x = format!("({n})");
            for c in d["couplings"].as_array_mut().unwrap() {
                let e = c["expression"].as_str().unwrap().replace("N_g", &x);
                c["expression"] = Value::String(e);
                if let Some(t) = c.pointer_mut("/laurent/terms").and_then(Value::as_object_mut) {
                    for v in t.values_mut() {
                        *v = Value::String(v.as_str().unwrap().replace("N_g", &x));
                    }
                }
            }
        }
    }
    serde_json::to_string_pretty(&d).unwrap()
}

/// The consumer `at` on the model text (a card reader planted at its boundary: `planted`).
fn consumer(fx: &Fixture, one: &Value, text: &str, at: Reader, planted: bool) -> Outcome {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let text = if planted { as_read(text, at) } else { text.to_owned() };
    match at {
        Reader::IndexModel => {
            let k = CALLS.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            let dir = std::env::temp_dir().join(format!("p6a_card_{}_{k}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            let path = dir.join("sm_ng.json");
            std::fs::write(&path, &text).unwrap();
            let (ok, line) = cli(&path);
            std::fs::remove_dir_all(&dir).unwrap();
            Outcome { accepted: ok, line }
        }
        Reader::NgCheck => {
            let doc: Value = serde_json::from_str(&text).unwrap();
            match ng_check(&doc, one, Some(1)) {
                Ok(c) => {
                    let f = c.failures();
                    Outcome {
                        accepted: f.is_empty() && c.points.iter().all(|(_, r)| r.values > 0 && r.group_values > 0),
                        line: format!("failures {} digest {}", f.len(), c.digest()),
                    }
                }
                Err(e) => Outcome { accepted: false, line: format!("error {e}") },
            }
        }
        Reader::M13 => match fx.m13(&text) {
            Ok(a) => Outcome {
                accepted: true,
                line: format!(
                    "admitted values digest {} groups {}/{}",
                    a.values().digest,
                    a.expected_groups(),
                    a.written_groups()
                ),
            },
            Err(e) => Outcome { accepted: false, line: format!("{}: {}", e.name, e.detail.chars().take(300).collect::<String>()) },
        },
    }
}

fn cli(path: &std::path::Path) -> (bool, String) {
    // An unmutated suite's child runs with the inherited licence (this test's subject is the card, not the spawn); a
    // spawn error is named by its kind only (no `{:?}` of a spawn error)
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-index-model"))
        .arg("check")
        .arg(path)
        .args(["--level", "run"])
        .output()
        .unwrap_or_else(|e| panic!("feynkit-index-model not spawned: {}", e.kind()));
    let text = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    // the file name is part of the line; the verdict and its digests are what is compared
    (out.status.success(), text.replace(&path.display().to_string(), "<file>"))
}

#[test]
#[allow(clippy::too_many_lines)]
fn the_n_g_card_is_a_placeholder_that_no_check_reads() {
    let fx = rich();
    assert!((NG_CARD - 1.0).abs() < f64::EPSILON);
    let o = layout_options(&fx.one, "multiplet").unwrap();
    let b = base(&fx.one);
    let w1 = write_loops_upto_with_card(&fx.one, &fx.ng, &fx.store, &o, &b, 1, 1.0).unwrap_or_else(|e| panic!("{e}"));
    let w7 = write_loops_upto_with_card(&fx.one, &fx.ng, &fx.store, &o, &b, 1, 7.0).unwrap_or_else(|e| panic!("{e}"));
    let t1 = serde_json::to_string_pretty(&w1.document).unwrap();
    let t7 = serde_json::to_string_pretty(&w7.document).unwrap();
    assert_eq!(t1, fx.text(), "write_loops_upto is the card 1.0");
    // one byte range differs: the card's number
    let (a, c) = (t1.as_bytes(), t7.as_bytes());
    assert_eq!(a.len(), c.len());
    let first = a.iter().zip(c).position(|(x, y)| x != y).expect("the files differ");
    let last = a.len() - a.iter().rev().zip(c.iter().rev()).position(|(x, y)| x != y).unwrap();
    let ranges = {
        let mut n = 0;
        let mut inside = false;
        for (x, y) in a.iter().zip(c) {
            if x != y && !inside {
                n += 1;
            }
            inside = x != y;
        }
        n
    };
    println!(
        "card 1.0: sha256 {} ; card 7.0: sha256 {} ; differing bytes {first}..{last} ({} -> {}), ranges {ranges}",
        sha256_hex(a),
        sha256_hex(c),
        &t1[first..last],
        &t7[first..last]
    );
    assert_eq!(ranges, 1, "one byte range");
    assert_eq!((&t1[first..last], &t7[first..last]), ("1", "7"));
    let object = &t1[t1[..first].rfind('{').unwrap()..first];
    assert!(object.contains("\"name\": \"N_g\"") && object.contains("\"value\""), "the range is N_g's card: {object}");
    // the three consumers on both files as written: the same verdicts and digests, every one accepting
    let one_doc = fx.one_family_image();
    let readers = [Reader::IndexModel, Reader::NgCheck, Reader::M13];
    let clean1: Vec<Outcome> = readers.iter().map(|r| consumer(&fx, &one_doc, &t1, *r, false)).collect();
    let clean7: Vec<Outcome> = readers.iter().map(|r| consumer(&fx, &one_doc, &t7, *r, false)).collect();
    for ((r, a), b) in readers.iter().zip(&clean1).zip(&clean7) {
        println!("{r:?}: card 1.0 [{}] {}\n    card 7.0 [{}] {}", a.accepted, a.line, b.accepted, b.line);
    }
    assert_eq!(clean1, clean7, "the same verdicts and digests on both files");
    assert!(clean1.iter().all(|o| o.accepted), "every consumer accepts the fixture");
    let (v1, v7) = (admit_for_run_text(&t1).unwrap(), admit_for_run_text(&t7).unwrap());
    assert_eq!((&v1.fingerprint, v1.rule_legs.len(), v1.largest_tie_set), (&v7.fingerprint, v7.rule_legs.len(), v7.largest_tie_set));
    // a card reader planted at EACH consumer boundary is seen
    for r in readers {
        let (a, b) = (consumer(&fx, &one_doc, &t1, r, true), consumer(&fx, &one_doc, &t7, r, true));
        println!("card reader planted at {r:?}: card 1.0 [{}] {}\n    card 7.0 [{}] {}", a.accepted, a.line, b.accepted, b.line);
        assert!(a != b || !a.accepted, "a card reader at {r:?} is not seen");
    }
    // ng-check's digest is of the values: two Yukawa points at which the single-point check passes give the same
    // counts and failures but different digests (the point itself is not hashed: only the numbers compared)
    let y = ng_n1_yukawas();
    let mut y1 = y.clone();
    y1[0].1 = feynkit_renorm::index_model::Qi::one();
    let (a, b) = (
        n_g_at_one_within(&w1.document, &one_doc, &y, Some(1)).unwrap(),
        n_g_at_one_within(&w1.document, &one_doc, &y1, Some(1)).unwrap(),
    );
    let counts = |r: &feynkit_renorm::multiplet_check::NgReport| (r.rules, r.exact, r.values, r.groups, r.group_values, r.failures.clone());
    println!("ng-check at {y:?}: {:?} digest {}; at y_u = 1: {:?} digest {}", counts(&a), a.digest, counts(&b), b.digest);
    assert!(a.failures.is_empty() && b.failures.is_empty());
    assert_eq!(counts(&a), counts(&b), "the counts and failures alone do not tell the two points apart");
    assert_ne!(a.digest, b.digest, "the digest of the operands does");
    // the planted consumer: it evaluates at the card point and reads every external parameter's card
    let consumer = |doc: &Value| -> Result<Vec<(String, f64)>, String> {
        let mut out = Vec::new();
        for p in doc["parameters"].as_array().unwrap().iter().filter(|p| p["nature"] == "external") {
            let n = p["name"].as_str().unwrap();
            out.push((n.to_owned(), parameter_card(doc, n).map_err(|e| format!("{}: {}", e.name, e.detail))?));
        }
        Ok(out)
    };
    let e = consumer(&w7.document).expect_err("a consumer reading N_g's card is refused");
    println!("planted card reader: {e}");
    assert!(e.starts_with(&format!("{CARD}: ")), "{e}");
    // a card that is not N_g's reads
    assert!(parameter_card(&w7.document, "g_s").is_ok());
}
