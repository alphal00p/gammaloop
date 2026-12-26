//! The qualification tool's checks (`feynkit_renorm::direct_qual`) on SYNTHETIC data (key texts made here; chiral QED
//! functionals of the crate's own all-order bases for the stores; synthetic raw records), each planted defect refused
//! or failed by its own check, with its name:
//! - the per-graph gate on KEY TEXTS (step Qb-4): equal by bytes, by expansion and renaming, by both deciders; a
//!   converted graph that differs: `GraphGateFails` with the three counts; one decider only: `UndecidedOneDecider`;
//!   two prime fields disagreeing: `FieldsDisagree`; lines with different legs: `LegsDiffer`; an unreadable readout:
//!   `ReadoutRefused`; a graph without B\* partner that is not listed: `UnaccountedGraph`; a named graph without data:
//!   `GraphWithoutData`;
//! - the share identity on the class sums: `ShareIdentityFails`, `ShareUndecided`, `ShareNotComputed`;
//! - flagged constants (the fields): `UnresolvedFlaggedConstant` with the three counts, `FlaggedWithoutGroups`,
//!   `FlaggedStatusInconsistent`; `ColouredElementsNotClean`;
//! - B\*'s converted and the direct readouts of contracted lines; `ConstantNotCertified`;
//! - a stray file in a run's class directory: `UnexpectedEntry`;
//! - a one-sided store entry: `StoreEntryOneSided`; a missing `DeltaS2`: `MissingStoreEntry`; a differing `DeltaS2`:
//!   `StoresDiffer`;
//! - the census rule on raw records; the verdict's `not_applicable` checks and its gap. The function `P` itself is
//! tested against Idenso in `tests/direct_qual_projection.rs`.

mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::direct_qual::keytext::{self as kt, Inv, TextClassInput, TextDecider, TextReadouts, TextSide, Texts};
use feynkit_renorm::direct_qual::{self as q, Comparison, ConstantCounts, Decider, DeciderAnswer, FlaggedGroup, Kind, Outcome, QualError};
use feynkit_renorm::functional::LocalFunctional;
use feynkit_renorm::spec::Model;
use feynkit_renorm::store::{OrderStore, Role, StoreEntry};
use orders_support::{chiral_qed, pinned_g1, sum};
use serde_json::json;
use symbolica::atom::{Atom, AtomCore};

/// A dummy (summed) label of the canonical form.
fn d(n: usize) -> String {
    Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(n)).to_canonical_string()
}

fn parse(s: &str) -> Atom {
    feynkit_renorm::summed_labels::parse(s).unwrap()
}

const MU: &str = "spenso::mink(gammalooprs::dim,gammalooprs::hedge(0,1))";

/// `g^2 pbar_0^mu`.
fn x() -> Atom {
    parse(&format!("UFO::g^2*gammalooprs::pbar(0,{MU})"))
}

/// `gp^2 pbar_0^mu pbar_0.pbar_0`.
fn y() -> Atom {
    parse(&format!("UFO::gp^2*gammalooprs::pbar(0,{MU})*spenso::dot(gammalooprs::P(0,spenso::mink(4)),gammalooprs::P(0,spenso::mink(4)))"))
}

/// `g^2 levi_civita(mu, P0, x, y) P1_x P1_y`-like text with two summed labels `a`, `b` (dummies).
fn summed(a: usize, b: usize) -> Atom {
    parse(&format!(
        "UFO::g_s^2*gammalooprs::levi_civita({MU},gammalooprs::P(0,spenso::mink(4)),spenso::mink(4,{0}),spenso::mink(4,{1}))*gammalooprs::P(1,spenso::mink(4,{0}))*gammalooprs::P(0,spenso::mink(4,{1}))",
        d(a),
        d(b)
    ))
}

fn inv() -> Inv {
    (0, "{}".to_owned())
}

fn texts(a: &Atom) -> Texts {
    if a.is_zero() { Texts::new() } else { Texts::from([(inv(), a.clone())]) }
}

fn side(id: &str, constant: &Atom, pole: &Atom) -> TextSide {
    TextSide {
        id: id.to_owned(),
        loops: 2,
        legs: json!({"legs": [{"edge": 0}], "class_legs": []}),
        readouts: Ok(TextReadouts { constant: Some(texts(constant)), poles: BTreeMap::from([(1, texts(pole))]), ..Default::default() }),
        counted_as: Some("complete".into()),
    }
}

fn equal_share() -> Option<Result<Vec<Comparison>, String>> {
    Some(Ok(vec![Comparison { what: "constant".into(), outcome: Outcome::Equal, route: "bytes".into(), fields: vec![], operand: None }]))
}

/// A ghost-one class: an unchanged pair equal by bytes, an unchanged pair equal after the renaming of its summed labels,
/// a source pair, a flagged pair (not gated), one B*-only graph; the share equal.
fn class() -> TextClassInput {
    let (x, y) = (x(), y());
    let zero = Atom::Zero;
    let mut bstar = BTreeMap::new();
    let mut direct = BTreeMap::new();
    bstar.insert("b1".to_owned(), side("b1", &y, &x));
    direct.insert("d1".to_owned(), side("d1", &y, &x));
    bstar.insert("b2".to_owned(), side("b2", &summed(3, 7), &x));
    direct.insert("d2".to_owned(), side("d2", &summed(7, 3), &x));
    bstar.insert("bs".to_owned(), side("bs", &x, &y));
    direct.insert("ds".to_owned(), side("ds", &x, &y));
    bstar.insert("bf".to_owned(), side("bf", &y, &y));
    direct.insert("df".to_owned(), side("df", &(&y + &x), &y));
    bstar.insert("bo".to_owned(), side("bo", &x, &zero));
    TextClassInput {
        class: "C".into(),
        ghost_one: true,
        order: 1,
        pairs: vec![
            ("b1".into(), "d1".into(), Kind::Unchanged),
            ("b2".into(), "d2".into(), Kind::Unchanged),
            ("bs".into(), "ds".into(), Kind::SourcePair),
            ("bf".into(), "df".into(), Kind::Flagged),
        ],
        bstar_only: vec!["bo".into()],
        direct_only: Vec::new(),
        bstar,
        direct,
        writer: Some(q::WriterCheck::default()),
        share: equal_share(),
        ..Default::default()
    }
}

/// A planted text decider: fixed answers of its deciders and its prime fields.
struct PlantedText {
    deciders: Vec<Option<bool>>,
    fields: Vec<Option<bool>>,
}

impl TextDecider for PlantedText {
    fn answer_texts(&self, _: (&str, &str), _: &Texts, what: &str) -> DeciderAnswer {
        DeciderAnswer {
            deciders: self.deciders.iter().enumerate().map(|(k, z)| (format!("decider {k}"), *z)).collect(),
            fields: self.fields.iter().enumerate().map(|(k, z)| (format!("field {k}"), *z)).collect(),
            fields_refusal: None,
            record: format!("planted: {what}"),
        }
    }
    fn independent_fields(&self) -> bool {
        true
    }
    fn fields_gap(&self) -> Option<&'static str> {
        None
    }
}

/// A decider that must not be asked (bytes and renaming decide).
fn never() -> PlantedText {
    PlantedText { deciders: vec![None, None], fields: vec![None] }
}

#[test]
fn the_text_gate_and_the_class_share_pass_on_consistent_data_with_three_counts() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    assert!(r.gate_pass, "{}", r.json);
    assert_eq!(r.share_pass, Some(true), "{}", r.json);
    assert_eq!(r.json["gate"]["graphs_compared"], 3);
    assert_eq!(r.json["gate"]["graphs_equal"], 3);
    assert_eq!(r.json["gate"]["graphs_with_no_bstar_partner"], 0);
    assert_eq!(r.json["gate"]["no_bstar_partner"], json!([]));
    assert_eq!(r.json["gate"]["routes"]["bytes"], 5, "{}", r.json["gate"]["routes"]);
    assert_eq!(r.json["gate"]["routes"]["expansion and renaming"], 1, "{}", r.json["gate"]["routes"]);
    assert_eq!(r.constants, ConstantCounts { no_flagged_group: 4, all_resolved: 0, unresolved: 0, ..Default::default() });
    assert!(r.refusals.is_empty(), "{:?}", r.refusals);
}

#[test]
fn a_converted_graph_that_differs_fails_the_gate_by_name() {
    let mut c = class();
    c.direct.insert("d1".into(), side("d1", &(&y() + &y()), &x()));
    let different = PlantedText { deciders: vec![Some(false), Some(false)], fields: vec![Some(false)] };
    let r = kt::analyse_class_texts(&different, &c).unwrap();
    assert!(!r.gate_pass);
    assert_eq!(r.json["gate"]["graphs_compared"], 3);
    assert_eq!(r.json["gate"]["graphs_equal"], 2);
    assert!(r.refusals.iter().any(|s| s.starts_with("GraphGateFails")), "{:?}", r.refusals);
    assert_eq!(r.json["gate"]["failures"][0]["direct"], "d1");
    assert_eq!(r.json["gate"]["failures"][0]["comparisons"][0]["outcome"], "different");
}

#[test]
fn a_difference_both_deciders_call_zero_is_equal_one_decider_alone_is_undecided_and_fields_must_agree() {
    let (a, b) = (texts(&x()), texts(&y()));
    let both = PlantedText { deciders: vec![Some(true), Some(true)], fields: vec![Some(true), Some(true)] };
    let c = kt::compare_texts(&both, ("b", "d"), &a, &b, "planted").unwrap();
    assert_eq!(c.outcome, Outcome::Equal);
    assert!(c.route.starts_with("both deciders"), "{}", c.route);
    let one = PlantedText { deciders: vec![Some(true), None], fields: vec![Some(true)] };
    let c = kt::compare_texts(&one, ("b", "d"), &a, &b, "planted").unwrap();
    assert_eq!(c.outcome, Outcome::Undecided);
    assert!(c.route.starts_with("UndecidedOneDecider"), "{}", c.route);
    let mut cl = class();
    cl.direct.insert("d1".into(), side("d1", &x(), &x()));
    let r = kt::analyse_class_texts(&one, &cl).unwrap();
    assert!(!r.gate_pass);
    assert_eq!(r.json["gate"]["failures"][0]["comparisons"][0]["outcome"], "undecided");
    let split = PlantedText { deciders: vec![Some(true), Some(true)], fields: vec![Some(true), Some(false)] };
    assert_eq!(kt::compare_texts(&split, ("b", "d"), &a, &b, "planted").unwrap_err().name(), "FieldsDisagree");
    assert!(matches!(kt::analyse_class_texts(&split, &cl), Err(QualError::FieldsDisagree { .. })));
    // bytes and renaming never ask a decider; an absent invariant is zero
    assert_eq!(kt::compare_texts(&never(), ("b", "d"), &a, &a, "same").unwrap().route, "bytes");
    assert_eq!(kt::compare_texts(&never(), ("b", "d"), &Texts::new(), &texts(&Atom::Zero), "zero").unwrap().route, "bytes");
    let r = kt::compare_texts(&never(), ("b", "d"), &texts(&summed(1, 2)), &texts(&summed(2, 1)), "renamed").unwrap();
    assert_eq!(r.route, "expansion and renaming");
}

#[test]
fn a_graph_without_partner_that_is_not_listed_or_without_data_is_refused() {
    let mut c = class();
    c.direct.insert("dd".into(), side("dd", &Atom::Zero, &Atom::Zero));
    assert_eq!(kt::analyse_class_texts(&never(), &c).unwrap_err().name(), "UnaccountedGraph");
    let mut c = class();
    c.bstar_only.clear();
    assert_eq!(kt::analyse_class_texts(&never(), &c).unwrap_err().name(), "UnaccountedGraph");
    let mut c = class();
    c.direct.remove("d2");
    assert_eq!(kt::analyse_class_texts(&never(), &c).unwrap_err().name(), "GraphWithoutData");
    let mut c = class();
    c.bstar.remove("bo");
    assert_eq!(kt::analyse_class_texts(&never(), &c).unwrap_err().name(), "GraphWithoutData");
}

#[test]
fn lines_with_other_legs_or_an_unreadable_readout_are_undecided_and_fail_by_name() {
    let mut c = class();
    let mut other = side("d1", &y(), &x());
    other.legs = json!({"legs": [{"edge": 1}], "class_legs": []});
    c.direct.insert("d1".into(), other);
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(!r.gate_pass);
    assert!(r.json["gate"]["failures"][0]["comparisons"][0]["route"].as_str().unwrap().starts_with("LegsDiffer"), "{}", r.json["gate"]["failures"]);
    let mut c = class();
    c.direct.insert("d1".into(), TextSide { readouts: Err("ProjectionRefused: UnknownHead".into()), ..side("d1", &y(), &x()) });
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(!r.gate_pass);
    assert!(r.json["gate"]["failures"][0]["comparisons"][0]["route"].as_str().unwrap().starts_with("ReadoutRefused (direct)"));
    assert_eq!(r.json["gate"]["graphs_equal"], 2);
}

#[test]
fn the_share_identity_on_the_class_sums_fails_or_is_undecided_by_name() {
    let mut c = class();
    c.share = Some(Ok(vec![Comparison { what: "constant".into(), outcome: Outcome::Different, route: "both deciders".into(), fields: vec![], operand: Some("0".repeat(64)) }]));
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(r.gate_pass, "the gate does not read the class sums");
    assert_eq!(r.share_pass, Some(false));
    assert!(r.refusals.iter().any(|s| s.starts_with("ShareIdentityFails")), "{:?}", r.refusals);
    c.share = Some(Err("the fit refused".into()));
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(r.refusals.iter().any(|s| s.starts_with("ShareUndecided")), "{:?}", r.refusals);
    c.share = None;
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert_eq!(r.share_pass, Some(false));
    assert!(r.refusals.iter().any(|s| s.starts_with("ShareNotComputed")), "{:?}", r.refusals);
}

fn group(graph: &str, resolved: bool) -> FlaggedGroup {
    FlaggedGroup { graph: graph.into(), coordinate: json!({"r": 0, "k": 0, "factor": "log(mUV)"}), terms: json!("log(mUV)*x"), reader: json!("zero"), resolved }
}

#[test]
fn an_unresolved_flagged_constant_or_an_unclean_coloured_element_is_refused_and_counted() {
    let mut c = class();
    c.flagged_constants.insert("d1".into(), vec![group("d1", false), group("d1", true)]);
    c.flagged_constants.insert("d2".into(), vec![group("d2", true)]);
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(!r.gate_pass);
    assert!(r.refusals.iter().any(|s| s.starts_with("UnresolvedFlaggedConstant") && s.contains("d1")), "{:?}", r.refusals);
    assert_eq!(r.constants, ConstantCounts { no_flagged_group: 2, all_resolved: 1, unresolved: 1, ..Default::default() });
    let mut c = class();
    c.unclean_elements = vec!["d2".into()];
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(!r.gate_pass);
    assert!(r.refusals.iter().any(|s| s.starts_with("ColouredElementsNotClean") && s.contains("d2")), "{:?}", r.refusals);
}

#[test]
fn the_flagged_groups_of_a_raw_record_are_read_in_package_ks_spelling() {
    let flags = |raised: bool| json!({"auxiliary_mass": false, "float": false, "logarithm": raised, "master_constant": false});
    let rec = |raised: bool, status: &str, groups: serde_json::Value| {
        json!({"id": "g", "checks": flags(raised), q::CONSTANT_STATUS_FIELD: status, q::RETAINED_GROUPS_FIELD: groups})
    };
    let g = |reader: &str| json!({"graph": "g", "r": 0, "k": 0, "factor": "log(mUV^2)", "terms": "t", "reader_outcome": reader});
    assert!(q::flagged_constant_groups(&rec(false, "no_flagged_group", json!([]))).unwrap().is_empty());
    let got = q::flagged_constant_groups(&rec(true, "unresolved", json!([g("zero"), g("not_zero")]))).unwrap();
    assert_eq!(got.len(), 2);
    assert!(got.iter().all(|x| !x.resolved), "the reader's zero is one decider: never resolved here");
    assert_eq!(got[0].coordinate, json!({"r": 0, "k": 0, "factor": "log(mUV^2)"}));
    // the reader's 'all zero' is flagged_all_resolved, still not resolved for the gate
    let all = q::flagged_constant_groups(&rec(true, "flagged_all_resolved", json!([g("zero")]))).unwrap();
    assert!(!all[0].resolved);
    let mut cl = class();
    cl.flagged_constants.insert("d1".into(), all);
    assert!(kt::analyse_class_texts(&never(), &cl).unwrap().refusals.iter().any(|s| s.starts_with("UnresolvedFlaggedConstant")));
    // refusals by name
    assert_eq!(q::flagged_constant_groups(&rec(true, "no_flagged_group", json!([]))).unwrap_err().name(), "FlaggedWithoutGroups");
    let inconsistent = q::flagged_constant_groups(&rec(false, "no_flagged_group", json!([g("zero")]))).unwrap_err();
    assert!(inconsistent.to_string().contains("FlaggedStatusInconsistent"), "{inconsistent}");
    assert_eq!(q::flagged_constant_groups(&json!({"id": "g", "checks": flags(false)})).unwrap_err().name(), "RecordMalformed");
    assert_eq!(q::flagged_constant_groups(&rec(false, "maybe", json!([]))).unwrap_err().name(), "RecordMalformed");
    let pole = json!([{"graph": "g", "r": 0, "k": 1, "factor": "f", "terms": "t", "reader_outcome": "zero"}]);
    assert_eq!(q::flagged_constant_groups(&rec(true, "flagged_all_resolved", pole)).unwrap_err().name(), "RecordMalformed");
    let other = json!([{"graph": "h", "r": 0, "k": 0, "factor": "f", "terms": "t", "reader_outcome": "zero"}]);
    assert_eq!(q::flagged_constant_groups(&rec(true, "flagged_all_resolved", other)).unwrap_err().name(), "RecordMalformed");
}

/// A contracted line with keys `(r, k)` -> per invariant `0` the text (the other fields empty: the readers of the texts
/// read the keys only).
fn line(keys: &[((u32, u32), &str)]) -> feynkit_renorm::networks::formats::ContractedLine {
    use feynkit_renorm::networks::formats::{ContractedKey, ContractedLine, ContractedValue};
    ContractedLine {
        raw: serde_json::Map::new(),
        index_model_sha256: String::new(),
        class_legs: Vec::new(),
        decorations: Vec::new(),
        tool_commit: String::new(),
        basis_id: String::new(),
        basis_sha256: String::new(),
        removed_fields: Vec::new(),
        // Direct-run's line is of the /1 format (no flavour group)
        version: feynkit_renorm::networks::formats::FormatVersion::V1,
        keys: keys
            .iter()
            .map(|((r, k), v)| ContractedKey { r: *r, k: *k, by_invariant: vec![ContractedValue { j: 0, dimension_factor: BTreeMap::new(), flavour: None, value: (*v).to_owned() }] })
            .collect(),
    }
}

#[test]
fn bstars_converted_readouts_and_the_direct_ones_are_read_from_the_lines() {
    use feynkit_renorm::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    let xs = x().to_canonical_string();
    let ys = y().to_canonical_string();
    let hat = format!("UFO::g^2*gammalooprs::phat(0,{MU})");
    // order 2: pole 1 = c[0,1] + c[1,2], pole 2 = c[0,2], constant = P(c[1,1] + c[2,2]); c[2,1] (r > k) not read
    let tagged = line(&[((0, 1), &xs), ((1, 2), &ys), ((0, 2), &xs), ((1, 1), &format!("{xs}+{hat}")), ((2, 2), &ys), ((2, 1), &ys)]);
    let r = kt::bstar_text_readouts(&tagged, DataForm::Tagged, 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap();
    let one = |t: &Texts| t.get(&inv()).cloned().unwrap_or(Atom::Zero);
    let same = |a: Atom, b: Atom| assert!((&a - &b).expand().is_zero(), "{a} != {b}");
    same(one(&r.poles[&1]), &x() + &y());
    same(one(&r.poles[&2]), x());
    same(one(r.constant.as_ref().unwrap()), &x() + &y());
    assert_eq!(r.ignored, vec![(2, 1)]);
    assert_eq!(r.projection[0]["dropped"], 1);
    assert!(kt::bstar_text_readouts(&tagged, DataForm::Tagged, 2, false, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap().constant.is_none());
    assert_eq!(kt::bstar_text_readouts(&tagged, DataForm::Tagged, 1, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "RecordMalformed", "a key beyond the order");
    let direct = |c| DataForm::Direct { option: DirectOptionLabel::A, constant: c, space: None };
    let dl = line(&[((0, 0), &xs), ((0, 1), &ys)]);
    let r = kt::direct_text_readouts(&dl, direct(DirectCertificate::Complete), 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap();
    same(one(r.constant.as_ref().unwrap()), x());
    same(one(&r.poles[&1]), y());
    assert!(r.poles[&2].is_empty(), "an absent key is zero");
    assert_eq!(kt::direct_text_readouts(&dl, direct(DirectCertificate::NotRequested), 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "ConstantNotCertified");
    assert_eq!(kt::direct_text_readouts(&dl, direct(DirectCertificate::Complete), 2, false, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "ConstantNotCertified");
    assert_eq!(kt::direct_text_readouts(&dl, direct(DirectCertificate::NotRequested), 2, false, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "RecordMalformed", "(0, 0) on a ghost-zero graph");
    assert_eq!(kt::direct_text_readouts(&line(&[((1, 1), &xs)]), direct(DirectCertificate::Complete), 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "RecordMalformed");
    assert_eq!(kt::direct_text_readouts(&dl, DataForm::Tagged, 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "RecordMalformed");
    assert_eq!(kt::bstar_text_readouts(&dl, direct(DirectCertificate::Complete), 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err().name(), "RecordMalformed");
    // a key with a head P does not know: refused by name, never dropped
    let unknown = line(&[((1, 1), "UFO::g*gammalooprs::mystery(1)")]);
    let e = kt::bstar_text_readouts(&unknown, DataForm::Tagged, 1, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).unwrap_err();
    assert_eq!(e.name(), "ProjectionRefused");
    assert!(e.to_string().contains("UnknownHead"), "{e}");
}

#[test]
fn a_stray_file_in_a_runs_class_directory_is_refused_by_name() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb4_classes");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("B_gh_B")).unwrap();
    std::fs::create_dir_all(dir.join("W_gh_W")).unwrap();
    assert_eq!(q::admit_classes_dir(&dir).unwrap(), 2);
    std::fs::write(dir.join("time.txt"), "1.0\n").unwrap();
    let e = q::admit_classes_dir(&dir).unwrap_err();
    assert_eq!(e.name(), "UnexpectedEntry");
    assert!(e.to_string().contains("time.txt"), "{e}");
    assert_eq!(q::admit_classes_dir(&dir.join("absent")).unwrap_err().name(), "InputUnreadable");
}

/// Two independent non-zero ghost-number-1 functionals of chiral QED.
fn two(model: &Model) -> (LocalFunctional, LocalFunctional) {
    let (_, full) = pinned_g1(model);
    let nz: Vec<LocalFunctional> = full.iter().map(|e| e.functional.clone()).filter(|f| !f.is_zero()).collect();
    (nz[0].clone(), nz[1].clone())
}

/// A planted decider of functionals: fixed answers of its deciders and its prime fields.
struct Planted {
    deciders: Vec<Option<bool>>,
    fields: Vec<Option<bool>>,
}

impl Decider for Planted {
    fn answer(&self, _: &Model, _: &LocalFunctional, what: &str) -> DeciderAnswer {
        DeciderAnswer {
            deciders: self.deciders.iter().enumerate().map(|(k, z)| (format!("decider {k}"), *z)).collect(),
            fields: self.fields.iter().enumerate().map(|(k, z)| (format!("field {k}"), *z)).collect(),
            fields_refusal: None,
            record: format!("planted: {what}"),
        }
    }
    fn independent_fields(&self) -> bool {
        true
    }
    fn fields_gap(&self) -> Option<&'static str> {
        None
    }
}

#[test]
fn class_level_comparisons_of_functionals_need_both_deciders_and_agreeing_fields() {
    let model = chiral_qed();
    let (x, y) = two(&model);
    let one = Planted { deciders: vec![Some(true), None], fields: vec![Some(true), Some(true)] };
    let c = q::compare(&model, &one, &x, &y, "planted").unwrap();
    assert_eq!(c.outcome, Outcome::Undecided);
    assert!(c.route.starts_with("UndecidedOneDecider"), "{}", c.route);
    let both = Planted { deciders: vec![Some(true), Some(true)], fields: vec![Some(true), Some(true)] };
    assert_eq!(q::compare(&model, &both, &x, &y, "planted").unwrap().route, "both deciders");
    assert_eq!(q::compare(&model, &one, &x, &x, "same").unwrap().route, "bytes");
    let split = Planted { deciders: vec![Some(true), Some(true)], fields: vec![Some(true), Some(false)] };
    assert_eq!(q::compare(&model, &split, &x, &y, "planted").unwrap_err().name(), "FieldsDisagree");
    // the crate's decider on two different functionals: different by both deciders
    assert_eq!(q::compare(&model, &q::CrateDecider, &x, &sum(&[&x, &y]), "crate").unwrap().outcome, Outcome::Different);
}

#[test]
fn the_crate_deciders_take_the_four_decision_fields_and_refuse_a_residual_of_the_standard_primes_by_name() {
    assert!(q::CrateDecider.independent_fields());
    assert!(q::CrateDecider.fields_gap().is_none());
    // A difference that is p1 p2 times a non-zero functional vanishes in the standard pair only
    let model = chiral_qed();
    let (x, _) = two(&model);
    let (p1, p2) = (feynkit_renorm::exact::PrimeField::standard().p(), feynkit_renorm::exact::PrimeField::second().p());
    let residual = Atom::num(i64::try_from(p1).unwrap()) * Atom::num(i64::try_from(p2).unwrap());
    let shifted = LocalFunctional::integrate(x.density() + &x.density().scale(model.fields(), &residual).unwrap()).unwrap();
    let e = q::compare(&model, &q::CrateDecider, &shifted, &x, "x + p1 p2 x against x").unwrap_err();
    assert_eq!(e.name(), "FieldsDisagree", "{e}");
    assert!(e.to_string().contains("FieldsDisagree: the standard pair says zero and the independent pair non-zero"), "{e}");
    // and a true difference is non-zero in all four, a true equality zero in all four
    let c = q::compare(&model, &q::CrateDecider, &x, &sum(&[&x, &x]), "x against 2x").unwrap();
    assert_eq!(c.outcome, Outcome::Different);
    assert!(c.fields.iter().any(|f| f.0.contains("independent_1")), "{:?}", c.fields);
    assert_eq!(c.kind(), "modular");
    assert!(c.operand.as_ref().is_some_and(|o| o.len() == 64));
}

#[test]
fn a_planted_fields_refusal_of_a_text_decider_is_refused_by_name_and_every_decision_has_a_certificate() {
    struct Refusing;
    impl TextDecider for Refusing {
        fn answer_texts(&self, _: (&str, &str), _: &Texts, what: &str) -> DeciderAnswer {
            DeciderAnswer { deciders: vec![("a".into(), None), ("b".into(), None)], fields: vec![("f".into(), None)],
                fields_refusal: Some("FieldsDisagree: the standard pair says zero and the independent pair non-zero (planted)".into()),
                record: what.into() }
        }
        fn independent_fields(&self) -> bool { true }
        fn fields_gap(&self) -> Option<&'static str> { None }
    }
    let e = kt::compare_texts(&Refusing, ("b", "d"), &texts(&x()), &texts(&y()), "planted").unwrap_err();
    assert_eq!(e.name(), "FieldsDisagree");
    // certificates: one line per readout of every gated pair and per share readout
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    assert_eq!(r.certificates.len(), 3 * 2 + 1, "{:?}", r.certificates);
    let c = &r.certificates[0];
    assert_eq!(c["schema"], q::CERTIFICATE_SCHEMA);
    assert_eq!(c["boundary"], "direct_qual::gate");
    assert_eq!(c["kind"], "exact");
    assert_eq!(c["witness"], "bytes");
    assert_eq!(c["outcome"]["verdict"], "zero");
    assert!(c["refusal"].is_null());
    assert_eq!(c["identity"]["readout"], "constant");
    let both = PlantedText { deciders: vec![Some(false), Some(false)], fields: vec![Some(false)] };
    let m = kt::compare_texts(&both, ("b", "d"), &texts(&x()), &texts(&y()), "m").unwrap();
    let mc = m.certificate("direct_qual::gate", json!({"class": "C"}));
    assert_eq!(mc["kind"], "modular");
    assert_eq!(mc["outcome"]["verdict"], "non-zero");
    assert_eq!(mc["fields"]["independent_pair"].as_array().unwrap().len(), 2);
    assert_eq!(mc["operand"]["sha256"].as_str().unwrap().len(), 64);
    let one = PlantedText { deciders: vec![Some(true), None], fields: vec![Some(true)] };
    let u = kt::compare_texts(&one, ("b", "d"), &texts(&x()), &texts(&y()), "u").unwrap();
    assert_eq!(u.certificate("direct_qual::gate", json!({}))["refusal"], "Undecided");
}

#[test]
fn the_census_rule_flags_an_r_above_k_or_a_hatted_diagonal_key_of_a_source_child() {
    let rec = |child: serde_json::Value| json!({"id": "g", "elements": [child, {"loops": 2, "ghost_number": 1, "value": []}]});
    let child = |r: i64, k: i64, text: &str, ghost: i64| json!({"loops": 1, "ghost_number": ghost, "value": [{"r": r, "k": k, "value": text}]});
    assert!(q::census_flagged(&rec(child(2, 1, "x", 1))).unwrap());
    assert!(q::census_flagged(&rec(child(1, 1, "gammalooprs::PiHat(x)", 1))).unwrap());
    assert!(!q::census_flagged(&rec(child(1, 1, "pbar(x)", 1))).unwrap());
    assert!(!q::census_flagged(&rec(child(0, 1, "phat(x)", 1))).unwrap());
    assert!(!q::census_flagged(&rec(child(2, 1, "x", 0))).unwrap(), "an ordinary child is not a source child");
    assert_eq!(q::census_flagged(&json!({"id": "g"})).unwrap_err().name(), "RecordMalformed");
}

/// A store entry of `f` written with its loop factor (`tree_side::with_loop_factor`, as the loop writes it).
fn entry(model: &Model, name: &str, l: u32, f: &LocalFunctional) -> StoreEntry {
    let f = &feynkit_renorm::tree_side::with_loop_factor(model, f, l).unwrap();
    let (role, keys): (Role, Vec<(u32, i32)>) = if name.starts_with("deltaS") {
        (Role::CtSingular, (1..=l as i32).map(|j| (0, -j)).collect())
    } else {
        (Role::CtFinite, vec![(0, 0)])
    };
    StoreEntry::new(name, l, role, keys.into_iter().map(|k| (k, f.clone())), "synthetic").unwrap()
}

fn store(model: &Model, names: &[(&str, u32)], f: &LocalFunctional) -> OrderStore {
    let mut s = OrderStore::new(model.name(), 2).unwrap();
    for (n, l) in names {
        s.add(entry(model, n, *l, f)).unwrap();
    }
    s
}

#[test]
fn stores_compare_by_value_with_the_required_entries_on_both_sides() {
    let model = chiral_qed();
    let basis = feynkit_renorm::bases::all_order_basis(&model, 0).unwrap();
    let f = feynkit_renorm::orders::elements(&basis).iter().map(|e| e.functional.clone()).find(|f| !f.is_zero()).unwrap();
    let both = [("deltaS1", 1), ("DeltaS1", 1), ("deltaS2", 2), ("DeltaS2", 2)];
    let direct = store(&model, &both, &f);
    let mut with_bstar = both.to_vec();
    with_bstar.push(("E1", 1));
    let accepted = store(&model, &with_bstar, &f);
    let r = q::compare_order_store(&model, &direct, &accepted, 2).unwrap();
    assert_eq!(r["pass"], true, "{r}");
    assert_eq!(r["bstar_only_in_the_accepted_store"], json!(["E1"]));
    // a missing DeltaS2
    let short = store(&model, &both[..3], &f);
    let e = q::compare_order_store(&model, &short, &accepted, 2).unwrap_err();
    assert_eq!(e.name(), "MissingStoreEntry", "{e}");
    // a one-sided entry that is not B*-only
    let mut odd = with_bstar.clone();
    odd.push(("deltaS3", 2));
    let r = q::compare_order_store(&model, &direct, &store(&model, &odd, &f), 2).unwrap();
    assert_eq!(r["pass"], false);
    assert!(r["refusals"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("StoreEntryOneSided")), "{r}");
    // a differing DeltaS2
    let mut changed = store(&model, &both[..3], &f);
    changed.add(entry(&model, "DeltaS2", 2, &sum(&[&f, &f]))).unwrap();
    let r = q::compare_order_store(&model, &changed, &accepted, 2).unwrap();
    assert_eq!(r["pass"], false);
    assert!(r["refusals"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("StoresDiffer")), "{r}");
}

#[test]
fn the_verdict_names_the_tagged_checks_not_applicable_and_is_never_qualified_on_the_crate_decider() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let v = q::Verdict { classes: vec![r.json.clone()], required_classes: vec!["C".into(), "missing".into()], ..Default::default() };
    let j = v.to_json();
    let names: Vec<&str> = j["not_applicable"].as_array().unwrap().iter().map(|x| x["check"].as_str().unwrap()).collect();
    assert_eq!(names, ["C3", "C4", "C6", "C10", "C11"]);
    assert!(j["not_applicable"].as_array().unwrap().iter().all(|x| x["status"] == "not_applicable"));
    assert_eq!(j["checks_pass"], false, "a required class is missing");
    assert_eq!(j["qualified"], false);
    assert!(j["refusals"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("RequiredClassMissing")));
    let v = q::Verdict { classes: vec![r.json], required_classes: vec!["C".into()], ..Default::default() };
    let j = v.to_json();
    assert_eq!(j["checks_pass"], true, "{j}");
    assert_eq!(j["qualified"], false);
    assert!(j["not_qualified_because"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("D18FieldsNotIndependent")));
    // the named gap of a report outside the fields (the stores comparison) is carried by name
    let v = q::Verdict { classes: vec![], required_classes: vec![], fields_gaps: vec![q::STORES_GAP.to_owned()], ..Default::default() };
    let j = v.to_json();
    assert!(j["not_qualified_because"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("StoresInStandardPair")), "{j}");
}

fn plan_class(id: &str, status: &str, one: u64, two: u64) -> q::graphs::PlanClass {
    q::graphs::PlanClass {
        id: id.into(),
        fields: vec![id.into()],
        status: status.into(),
        graphs: BTreeMap::from([("1".into(), one), ("2".into(), two)]),
        ghost_number: 1,
        counted: true,
    }
}

#[test]
fn the_prerun_check_wants_the_direct_plan_to_be_bstars_minus_the_deleted_graphs() {
    let bstar = vec![plan_class("C", "generated", 10, 20), plan_class("E", "proved empty", 0, 0)];
    let deleted = BTreeMap::from([("C".to_owned(), BTreeMap::from([("1".to_owned(), 3u64)]))]);
    let good = vec![plan_class("C", "generated", 7, 20), plan_class("E", "proved empty", 0, 0)];
    let r = q::graphs::prerun_check(&bstar, &good, &deleted);
    assert_eq!(r["pass"], true, "{r}");
    assert_eq!(r["classes"]["equal_but_the_deleted_graphs"], 1);
    // a two-loop count changed, a status flipped, a class missing, a class added: each a problem
    for (what, direct) in [
        ("count", vec![plan_class("C", "generated", 7, 19), plan_class("E", "proved empty", 0, 0)]),
        ("status", vec![plan_class("C", "generated", 7, 20), plan_class("E", "generated", 0, 0)]),
        ("missing", vec![plan_class("C", "generated", 7, 20)]),
        ("added", vec![plan_class("C", "generated", 7, 20), plan_class("E", "proved empty", 0, 0), plan_class("X", "generated", 1, 0)]),
    ] {
        let r = q::graphs::prerun_check(&bstar, &direct, &deleted);
        assert_eq!(r["pass"], false, "{what}: {r}");
    }
    // deleted graphs not accounted for: B* != direct + deleted
    assert_eq!(q::graphs::prerun_check(&bstar, &good, &BTreeMap::new())["pass"], false);
}

#[test]
fn the_graph_set_summary_fails_on_a_direct_graph_without_partner_or_an_unpaired_bstar_graph() {
    let class = |direct_only: serde_json::Value, unpaired: serde_json::Value| {
        json!({"class": "C", "bstar_generated": 3, "direct_generated": 2, "pairs": 2, "ids_equal": 0, "source_pairs": 1,
               "flagged_pairs": 1, "bstar_without_partner_deleted": 1, "deleted_by_loops": {"1": 1},
               "bstar_without_partner_not_deleted": unpaired, "direct_without_partner": direct_only})
    };
    let ok = q::graphs::GraphSetSummary { classes: vec![class(json!([]), json!([]))] }.to_json();
    assert_eq!(ok["pass"], true, "{ok}");
    assert_eq!(ok["totals"]["source_pairs"], 1);
    assert_eq!(ok["deleted_by_class"]["C"], json!({"1": 1}));
    let d = q::graphs::GraphSetSummary { classes: vec![class(json!(["C-d"]), json!([]))] }.to_json();
    assert_eq!(d["pass"], false);
    assert_eq!(d["totals"]["direct_without_partner"], 1);
    assert_eq!(d["direct_without_partner"][0]["graphs"], json!(["C-d"]), "listed by id");
    let b = q::graphs::GraphSetSummary { classes: vec![class(json!([]), json!(["C-b"]))] }.to_json();
    assert_eq!(b["pass"], false);
}

/// A planted checker: every erased term ZERO by both deciders.
struct BothZero;

impl q::ErasureChecker for BothZero {
    fn verdict(&self, _: (i64, i64), _: &str) -> q::ErasureVerdict {
        q::ErasureVerdict::Zero
    }
}

/// Writes a receipts file (lines `body`, then the end line with its digest) and its seal into a new chunk directory.
fn receipts(name: &str, body: &[serde_json::Value], seal_rc: i64, break_seal: bool) -> std::path::PathBuf {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb_receipts").join(name);
    receipts_in(&dir, (q::WRITER_RECEIPTS_FILE, q::WRITER_RECEIPT_SEAL, q::ENGINE_OUTPUT), body, seal_rc, break_seal);
    dir
}

/// A receipts file (file, seal, the process's output) in `dir` as the writer and wrapper write them: the end
/// line, the seal with the file's and the output's sizes and digests.
fn receipts_in(dir: &std::path::Path, (file, seal, output): (&str, &str, &str), body: &[serde_json::Value], seal_rc: i64, break_seal: bool) {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let mut text = String::new();
    for l in body {
        text.push_str(&serde_json::to_string(l).unwrap());
        text.push('\n');
    }
    let calls = body.iter().filter(|l| l["event"] == "open").count();
    let erasures = body.iter().filter(|l| l["event"] == "erased").count();
    let before = text.len();
    let sha = feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
    text.push_str(&serde_json::to_string(&json!({"event": "end", "calls": calls, "erasures": erasures, "bytes_before": before, "sha256_before": sha})).unwrap());
    text.push('\n');
    std::fs::write(dir.join(file), &text).unwrap();
    let out = b"{\"id\":\"g1\"}\n";
    std::fs::write(dir.join(output), out).unwrap();
    let mut file_sha = feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
    if break_seal {
        file_sha = "0".repeat(64);
    }
    std::fs::write(dir.join(seal),
        serde_json::to_string(&json!({"rc": seal_rc, "bytes": text.len(), "sha256": file_sha, "calls": calls, "erasures": erasures,
            "binary_sha256": "b", "output_bytes": out.len(), "output_sha256": feynkit_renorm::group_graphs::sha256_hex(out)})).unwrap()).unwrap();
}

fn open(n: u64, graph: &str) -> serde_json::Value {
    json!({"v": q::WRITER_RECEIPT_FORMAT, "event": "open", "call": n, "site": "graph_keys", "graph": graph, "parent": graph, "keys_in": [[0, 0], [0, 1]]})
}

fn close(n: u64) -> serde_json::Value {
    json!({"event": "close", "call": n, "keys_written": [[0, 1]], "keys_erased": [[0, 0]]})
}

/// A close of a call that erased nothing (every key in written).
fn close_clean(n: u64) -> serde_json::Value {
    json!({"event": "close", "call": n, "keys_written": [[0, 0], [0, 1]], "keys_erased": []})
}

fn erased(n: u64) -> serde_json::Value {
    json!({"event": "erased", "call": n, "key": [0, 0], "test": "numeric", "input": "x-x", "canonical": "0", "colour_group": null})
}

#[test]
fn the_writer_receipts_are_checked_and_an_erased_constant_term_counts_only_when_both_deciders_say_zero() {
    let graphs: std::collections::BTreeSet<String> = ["d1".to_owned(), "d2".to_owned()].into();
    let good = receipts("good", &[open(0, "d1"), erased(0), close(0), open(1, "d2"), close_clean(1)], 0, false);
    let w = q::class_writer_check(&[good.clone()], &graphs, &BothZero);
    assert!(w.missing.is_empty(), "{:?}", w.missing);
    assert_eq!((w.calls, w.erasures.len()), (2, 1));
    assert_eq!(w.erasures[0].key, (0, 0));
    // without the checker the erased (0,0) term is undecided: the gate refuses the class by name
    let undecided = q::class_writer_check(&[good], &graphs, &q::NoErasureChecker);
    assert!(matches!(&undecided.erasures[0].verdict, q::ErasureVerdict::Undecided(r) if r.starts_with("WriterCheckerNotOnBase")));
    let mut c = class();
    c.writer = Some(undecided);
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(!r.gate_pass);
    assert!(r.refusals.iter().any(|s| s.starts_with("WriterErasureUndecided") && s.contains("1 at (0,0)")), "{:?}", r.refusals);
    c.writer = None;
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(!r.gate_pass && r.refusals.iter().any(|s| s.starts_with("WriterReceiptMissing")), "{:?}", r.refusals);
    // the planted broken receipts, each named
    let missing = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb_receipts").join("absent");
    let _ = std::fs::create_dir_all(&missing);
    for (what, dir, want) in [
        ("no file", missing, "no writer_receipts.jsonl"),
        ("broken seal", receipts("seal", &[open(0, "d1"), close(0), open(1, "d2"), close(1)], 0, true), "the seal's size or sha256"),
        ("rc", receipts("rc", &[open(0, "d1"), close(0), open(1, "d2"), close(1)], 86, false), "rc is 86"),
        ("gap", receipts("gap", &[open(0, "d1"), close(0), open(2, "d2"), close(2)], 0, false), "a gap"),
        ("unclosed", receipts("unclosed", &[open(0, "d1"), open(1, "d2"), close(1)], 0, false), "never closed"),
        ("no call of d2", receipts("nod2", &[open(0, "d1"), erased(0), close(0)], 0, false), "at the site graph_keys"),
    ] {
        let w = q::class_writer_check(&[dir], &graphs, &BothZero);
        assert!(w.missing.iter().any(|m| m.contains(want)), "{what}: {:?}", w.missing);
    }
    // a truncated file (the end line cut off)
    let t = receipts("truncated", &[open(0, "d1"), close(0), open(1, "d2"), close(1)], 0, false);
    let text = std::fs::read_to_string(t.join(q::WRITER_RECEIPTS_FILE)).unwrap();
    let cut: String = text.lines().take(4).map(|l| format!("{l}\n")).collect();
    std::fs::write(t.join(q::WRITER_RECEIPTS_FILE), cut).unwrap();
    let w = q::class_writer_check(&[t], &graphs, &BothZero);
    assert!(w.missing.iter().any(|m| m.contains("no end line")), "{:?}", w.missing);
}

// ============================================================================================ the verdict

/// A direct graph without a B* partner FAILS the gate by name; on a ghost-zero class a B*-only graph or a flagged
/// pair fails it too (the direct method has none there).
#[test]
fn a_direct_graph_without_partner_fails_the_gate_and_a_ghost_zero_class_has_no_one_sided_graph() {
    let mut with_dd = class();
    with_dd.direct_only.push("dd".into());
    with_dd.direct.insert("dd".into(), side("dd", &Atom::Zero, &Atom::Zero));
    let r = kt::analyse_class_texts(&never(), &with_dd).unwrap();
    assert!(!r.gate_pass, "direct-only dd must fail: {}", r.json["refusals"]);
    assert!(r.refusals.iter().any(|s| s.starts_with("DirectGraphWithoutPartner")), "{:?}", r.refusals);
    let c = class();
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert!(r.gate_pass, "{:?}", r.refusals);
    let mut z = c.clone();
    z.ghost_one = false;
    z.share = None;
    for s in z.bstar.values_mut().chain(z.direct.values_mut()) {
        if let Ok(ro) = s.readouts.as_mut() {
            ro.constant = None;
        }
    }
    let r = kt::analyse_class_texts(&never(), &z).unwrap();
    assert!(!r.gate_pass, "a ghost-zero class with a B*-only graph and a flagged pair must fail");
    assert!(r.refusals.iter().any(|s| s.starts_with("OneSidedAtGhostZero")), "{:?}", r.refusals);
}

/// An accepted-only Laurent coefficient of a shared entry fails the store comparison.
#[test]
fn a_store_entry_missing_an_accepted_coefficient_fails() {
    let model = chiral_qed();
    let basis = feynkit_renorm::bases::all_order_basis(&model, 0).unwrap();
    let f = feynkit_renorm::orders::elements(&basis).iter().map(|e| e.functional.clone()).find(|f| !f.is_zero()).unwrap();
    let both = [("deltaS1", 1), ("DeltaS1", 1), ("deltaS2", 2), ("DeltaS2", 2)];
    let accepted = store(&model, &both, &f);
    // deltaS2 with its simple pole only (the accepted one has the double pole too)
    let mut short = store(&model, &both[..2], &f);
    let ff = feynkit_renorm::tree_side::with_loop_factor(&model, &f, 2).unwrap();
    short.add(StoreEntry::new("deltaS2", 2, Role::CtSingular, [((0, -1), ff.clone())], "synthetic").unwrap()).unwrap();
    short.add(entry(&model, "DeltaS2", 2, &f)).unwrap();
    let r = q::compare_order_store(&model, &short, &accepted, 2).unwrap();
    assert_eq!(r["pass"], false, "a missing double pole must fail: {r}");
    assert!(r["refusals"].as_array().unwrap().iter().any(|x| x.as_str().unwrap().starts_with("StoreKeyMissing")), "{r}");
    // an empty DeltaS2 cannot even be stored (the store format refuses an entry without a coefficient); the comparison
    // refuses it too if one ever arrives (StoreKeyMissing: no coefficient at all)
    assert!(StoreEntry::new("DeltaS2", 2, Role::CtFinite, std::iter::empty::<((u32, i32), LocalFunctional)>(), "synthetic").is_err());
}

/// The verdict refuses a B*-only (dry-run) rows report, rows that do not cover the required classes, and a store
/// report of order 1 only.
#[test]
fn the_verdict_refuses_dry_rows_partial_rows_and_a_missing_store_order() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let rows = |direct: bool, classes: &[&str]| {
        json!({"kind": "rows", "order": 2, "direct": direct, "pass": true,
               "rows": classes.iter().map(|c| (c.to_string(), json!({"pass": true}))).collect::<serde_json::Map<_, _>>()})
    };
    let store = |order: u32| json!({"kind": "store", "order": order, "pass": true, "refusals": []});
    let refusals = |v: q::Verdict| -> Vec<String> {
        v.to_json()["refusals"].as_array().unwrap().iter().map(|s| s.as_str().unwrap().to_owned()).collect()
    };
    let base = q::Verdict { classes: vec![r.json.clone()], required_classes: vec!["C".into()], stores: vec![store(1), store(2)], order: 2, ..Default::default() };
    let ok = q::Verdict { rows: Some(rows(true, &["C"])), ..base.clone() };
    assert!(refusals(ok).iter().all(|s| !s.starts_with("RowsNotDirect") && !s.starts_with("RowsMissing") && !s.starts_with("StoreOrderMissing")));
    let dry = q::Verdict { rows: Some(rows(false, &["C"])), ..base.clone() };
    assert!(refusals(dry).iter().any(|s| s.starts_with("RowsNotDirect")));
    let partial = q::Verdict { rows: Some(rows(true, &[])), ..base.clone() };
    assert!(refusals(partial).iter().any(|s| s.starts_with("RowsMissing")));
    let o1 = q::Verdict { rows: Some(rows(true, &["C"])), stores: vec![store(1)], ..base };
    assert!(refusals(o1).iter().any(|s| s.starts_with("StoreOrderMissing")));
}

/// Every graph needs a closed call at the site `graph_keys`; a close whose key lists do not reconcile with its
/// `keys_in` and its erased events is refused.
#[test]
fn writer_receipts_require_the_graph_key_site_and_reconciled_key_lists() {
    let graphs: std::collections::BTreeSet<String> = ["d1".to_owned(), "d2".to_owned()].into();
    let mut element_only = open(1, "d2");
    element_only["site"] = json!("element_value");
    let dir = receipts("r1_site", &[open(0, "d1"), erased(0), close(0), element_only, json!({"event": "close", "call": 1, "keys_written": [[0, 0], [0, 1]], "keys_erased": []})], 0, false);
    let w = q::class_writer_check(&[dir], &graphs, &BothZero);
    assert!(w.missing.iter().any(|m| m.contains("graph_keys")), "{:?}", w.missing);
    // close says (0,0) erased, but no erased event: refused
    let dir = receipts("r1_counts", &[open(0, "d1"), close(0), open(1, "d2"), json!({"event": "close", "call": 1, "keys_written": [[0, 0], [0, 1]], "keys_erased": []})], 0, false);
    let w = q::class_writer_check(&[dir], &graphs, &BothZero);
    assert!(w.missing.iter().any(|m| m.contains("reconcile")), "{:?}", w.missing);
}

/// The graph-set summary counts unpaired B* GRAPHS, not classes.
#[test]
fn the_graph_set_summary_counts_unpaired_bstar_graphs() {
    let class = json!({"class": "C", "bstar_generated": 4, "direct_generated": 2, "pairs": 2, "ids_equal": 0, "source_pairs": 0,
        "flagged_pairs": 0, "bstar_without_partner_deleted": 0, "deleted_by_loops": {},
        "bstar_without_partner_not_deleted": ["C-b1", "C-b2"], "direct_without_partner": []});
    let s = q::graphs::GraphSetSummary { classes: vec![class] }.to_json();
    assert_eq!(s["totals"]["bstar_without_partner_not_deleted"], 2, "{s}");
}

/// A key under `zero_convergent_root` is refused (ZeroConvergentRootWithKey); a B* key (0, 0) is refused, never dropped
/// silently.
#[test]
fn a_key_under_zero_convergent_root_and_a_bstar_zero_zero_key_are_refused() {
    use feynkit_renorm::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    use feynkit_renorm::networks::formats::{ContractedKey, ContractedLine, ContractedValue};
    let line = |keys: &[(u32, u32)]| ContractedLine {
        raw: serde_json::Map::new(),
        index_model_sha256: String::new(),
        class_legs: Vec::new(),
        decorations: Vec::new(),
        tool_commit: String::new(),
        basis_id: String::new(),
        basis_sha256: String::new(),
        removed_fields: Vec::new(),
        // Direct-run's line is of the /1 format (no flavour group)
        version: feynkit_renorm::networks::formats::FormatVersion::V1,
        keys: keys.iter().map(|(r, k)| ContractedKey { r: *r, k: *k, by_invariant: vec![ContractedValue { j: 0, dimension_factor: BTreeMap::new(), flavour: None, value: "UFO::g".into() }] }).collect(),
    };
    let zcr = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::ZeroConvergentRoot, space: None };
    assert!(kt::direct_text_readouts(&line(&[(0, 1)]), zcr, 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).is_err(), "a key under zero_convergent_root");
    assert!(kt::direct_text_readouts(&line(&[]), zcr, 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).is_ok());
    assert!(kt::bstar_text_readouts(&line(&[(0, 0)]), DataForm::Tagged, 2, true, "g", &kt::Scalars::new(["g", "gp", "g_s"], None)).is_err(), "a B* key (0, 0)");
}

/// Every graph of the bound class record has exactly its raw record.
#[test]
fn raw_records_cover_exactly_the_bound_graphs() {
    let mut f = q::run::ClassFiles::default();
    f.raw.insert("g1".into(), json!({"id": "g1"}));
    let ids: std::collections::BTreeSet<String> = ["g1".to_owned(), "g2".to_owned()].into();
    let e = q::run::require_raw_coverage(&f, &ids, "C").unwrap_err();
    assert!(e.to_string().contains("RawRecordCoverage"), "{e}");
    f.raw.insert("g2".into(), json!({"id": "g2"}));
    q::run::require_raw_coverage(&f, &ids, "C").unwrap();
    f.raw.insert("g3".into(), json!({"id": "g3"}));
    assert!(q::run::require_raw_coverage(&f, &ids, "C").is_err(), "a raw record of no graph");
}

/// A pairing is a one-to-one partition of its class, with no direct-only graph.
#[test]
fn a_pairing_is_a_one_to_one_partition_of_its_class() {
    let p = |pairs: &[(&str, &str)], bo: &[&str], d_o: &[&str]| q::run::ClassPairing {
        class: "C".into(),
        pairs: pairs.iter().map(|(b, d)| (b.to_string(), d.to_string(), false)).collect(),
        bstar_only: bo.iter().map(|x| x.to_string()).collect(),
        direct_only: d_o.iter().map(|x| x.to_string()).collect(),
        ids_equal: 0,
    };
    p(&[("b1", "d1"), ("b2", "d2")], &["b3"], &[]).check_partition("C").unwrap();
    assert!(p(&[("b1", "d1")], &[], &[]).check_partition("D").is_err(), "another class");
    assert!(p(&[("b1", "d1"), ("b1", "d2")], &[], &[]).check_partition("C").unwrap_err().to_string().contains("PairingNotOneToOne"));
    assert!(p(&[("b1", "d1"), ("b2", "d1")], &[], &[]).check_partition("C").is_err());
    assert!(p(&[("b1", "d1")], &["b1"], &[]).check_partition("C").is_err());
    assert!(p(&[("b1", "d1")], &[], &["d9"]).check_partition("C").unwrap_err().to_string().contains("DirectGraphWithoutPartner"));
}

/// The class sum's receipts are required beside the class record.
#[test]
fn the_class_sum_receipts_are_required() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb_r1_classsum");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let w = q::class_sum_receipts(&dir, &BothZero);
    assert!(w.missing.iter().any(|m| m.contains(q::CLASS_SUM_RECEIPTS_FILE)), "{:?}", w.missing);
}

/// Duplicates are refused by name; a graph-set summary outside the qualification scope fails.
#[test]
fn the_verdict_refuses_duplicates_and_a_graph_set_outside_the_qualification_scope() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let v = q::Verdict { classes: vec![r.json.clone(), r.json.clone()], required_classes: vec!["C".into()], ..Default::default() };
    assert!(v.to_json()["refusals"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("DuplicateReport")));
    let v = q::Verdict { classes: vec![r.json.clone()], required_classes: vec!["C".into()], graph_set: Some(json!({"pass": true, "qualification_scope": false})), ..Default::default() };
    assert!(v.to_json()["refusals"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("GraphSetFails")));
    let v = q::Verdict { classes: vec![r.json], required_classes: vec!["C".into()], ..Default::default() };
    assert!(v.to_json()["not_qualified_because"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("GraphSetNotInVerdict")));
}

/// A duplicate class report is not counted twice; every generated ghost-one class of the graph set needs its report;
/// only a certified computed constant is counted (zero_convergent_root apart).
#[test]
fn duplicates_are_not_counted_coverage_is_complete_and_only_certified_constants_count() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let once = q::Verdict { classes: vec![r.json.clone()], ..Default::default() }.to_json();
    let twice = q::Verdict { classes: vec![r.json.clone(), r.json.clone()], ..Default::default() }.to_json();
    assert_eq!(once["flagged_constants"], twice["flagged_constants"], "a duplicate is refused and not counted");
    let g = json!({"pass": true, "qualification_scope": true, "ghost_one_classes": ["C", "X"]});
    let v = q::Verdict { classes: vec![r.json.clone()], graph_set: Some(g), ..Default::default() }.to_json();
    assert!(v["refusals"].as_array().unwrap().iter().any(|s| s.as_str().unwrap().starts_with("ClassMissingFromVerdict")), "{v}");
    let mut c = class();
    c.direct.get_mut("d1").unwrap().counted_as = Some("zero_convergent_root".into());
    c.direct.get_mut("d2").unwrap().counted_as = Some("status \"refused\"".into());
    let r = kt::analyse_class_texts(&never(), &c).unwrap();
    assert_eq!(r.constants.zero_convergent_root, 1);
    assert_eq!(r.constants.not_counted, 1);
    assert_eq!(r.constants.no_flagged_group, 2);
    // The graph not counted is refused by name
    assert!(!r.gate_pass);
    assert!(r.refusals.iter().any(|s| s.starts_with("ConstantNotCounted")), "{:?}", r.refusals);
}

/// A run directory bound as the driver binds it: the manifest of phase `o2.groups` with one chunk `x` of class `C`,
/// its result file `result`, the barrier record with the state hash of both, and the gate verdict's bytes naming the
/// barrier's sha256.
fn bound_run(run: &std::path::Path, result: &str) -> Vec<u8> {
    let chunk: gammaloop_renorm::manifest::Chunk = serde_json::from_value(json!({"id": "x", "phase": "o2.groups", "class": "C", "stratum": "s",
        "priority": 1, "predicted_s": 1.0, "predicted_rss_mb": 1.0, "inputs": [],
        "units": [{"id": "C#0", "class": "C", "stratum": "s", "loops": 2, "sort_key": "C#000000", "predicted_s": 1.0, "predicted_rss_mb": 1.0,
                   "sample": false, "last": false, "inputs": [], "payload": {}, "assumed": true, "alone": true, "rss_ceiling_mb": 1.0, "schedule": "00"}]}))
    .unwrap();
    let m = gammaloop_renorm::manifest::Manifest::build("o2.groups", "plan", vec!["C".into()], vec![chunk]).unwrap();
    std::fs::create_dir_all(run.join("phases/o2.groups")).unwrap();
    m.write(&run.join("phases/o2.groups/manifest.jsonl")).unwrap();
    let rp = run.join("results/o2.groups/C/x.jsonl");
    std::fs::create_dir_all(rp.parent().unwrap()).unwrap();
    std::fs::write(&rp, result).unwrap();
    let mut scan = gammaloop_renorm::phase::Scan::default();
    scan.verified.insert("x".into(), (rp, feynkit_renorm::group_graphs::sha256_hex(result.as_bytes())));
    let barrier = serde_json::to_vec(&json!({"phase": "o2.groups", "state_hash": gammaloop_renorm::phase::state_hash(&m, &scan)})).unwrap();
    std::fs::create_dir_all(run.join("merged/o2.groups")).unwrap();
    std::fs::write(run.join("merged/o2.groups/barrier.json"), &barrier).unwrap();
    serde_json::to_vec(&json!({"barrier_sha256": feynkit_renorm::group_graphs::sha256_hex(&barrier)})).unwrap()
}

/// Every chunk's `records.jsonl` and `contracted.jsonl` are bound to the digests of the run's result receipt, the
/// result file to the barrier's state hash and the barrier to the gate verdict; a replaced file (RecordsChanged), a
/// chunk without receipt (ReceiptMissing), an edited result file (StateHashMismatch), another barrier
/// (BarrierNotTheVerdicts) and a line that is not its record's (LineNotItsRecord) are refused by name.
#[test]
fn the_class_files_are_bound_to_the_runs_receipts() {
    let run = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb_r1_run");
    let _ = std::fs::remove_dir_all(&run);
    let chunk = run.join("work/C/c0-0");
    std::fs::create_dir_all(&chunk).unwrap();
    let records = "{\"id\": \"g1\", \"status\": \"ok\"}\n";
    let contracted = "{\"id\": \"g1\", \"status\": \"ok\"}\n";
    std::fs::write(chunk.join("records.jsonl"), records).unwrap();
    std::fs::write(chunk.join("contracted.jsonl"), contracted).unwrap();
    let sha = |t: &str| feynkit_renorm::group_graphs::sha256_hex(t.as_bytes());
    let receipt = format!("{}\n", json!({"outcome": {"record": {"work_dir": "work/C/c0-0", "records_sha256": sha(records), "contracted_sha256": sha(contracted)}}}));
    let verdict = bound_run(&run, &receipt);
    let binding = q::run::bind_run(&run, &verdict).unwrap();
    // The raw records are read through the records' reader, journal first: without one, refused by that reader's
    // name; the synthetic fixture's records file gets a tagged run's journal (a `begin` line)
    let e = q::run::read_class_files(&run, "C", &binding).unwrap_err();
    assert!(e.to_string().contains("SchemeUndeclared"), "{e}");
    std::fs::write(feynkit_renorm::direct_completion::journal_path(&chunk.join("records.jsonl")), "{\"event\": \"begin\"}\n").unwrap();
    let f = q::run::read_class_files(&run, "C", &binding).unwrap();
    assert_eq!(f.raw.len(), 1);
    std::fs::write(chunk.join("records.jsonl"), "{\"id\": \"g1\", \"status\": \"ok\", \"constant\": \"complete\"}\n").unwrap();
    let e = q::run::read_class_files(&run, "C", &binding).unwrap_err();
    assert!(e.to_string().contains("RecordsChanged"), "{e}");
    // a line whose status is not its record's
    let refused = "{\"id\": \"g1\", \"status\": \"refused\"}\n";
    std::fs::write(chunk.join("records.jsonl"), refused).unwrap();
    let r2 = format!("{}\n", json!({"outcome": {"record": {"work_dir": "work/C/c0-0", "records_sha256": sha(refused), "contracted_sha256": sha(contracted)}}}));
    let v2 = bound_run(&run, &r2);
    let e = q::run::read_class_files(&run, "C", &q::run::bind_run(&run, &v2).unwrap()).unwrap_err();
    assert!(e.to_string().contains("LineNotItsRecord"), "{e}");
    // the result file edited after the barrier (its digests replaced): the state hash refuses it
    std::fs::write(chunk.join("records.jsonl"), records).unwrap();
    let verdict = bound_run(&run, &receipt);
    std::fs::write(run.join("results/o2.groups/C/x.jsonl"), &r2).unwrap();
    assert!(q::run::bind_run(&run, &verdict).unwrap_err().to_string().contains("StateHashMismatch"));
    // ... and a result file the binding does not bind as it is
    let e = q::run::read_class_files(&run, "C", &binding).unwrap_err();
    assert!(e.to_string().contains("ResultNotBound"), "{e}");
    // another verdict's barrier
    let other = serde_json::to_vec(&json!({"barrier_sha256": "0".repeat(64)})).unwrap();
    assert!(q::run::bind_run(&run, &other).unwrap_err().to_string().contains("BarrierNotTheVerdicts"));
    // no receipt of the chunk
    let verdict = bound_run(&run, "");
    let e = q::run::read_class_files(&run, "C", &q::run::bind_run(&run, &verdict).unwrap()).unwrap_err();
    assert!(e.to_string().contains("ReceiptMissing"), "{e}");
}

/// A class twice in the plan is refused, never collapsed.
#[test]
fn a_class_twice_in_the_plan_is_refused() {
    let one = json!({"id": "A", "class_fields": ["x"], "status": "generated", "ghost_number": 1, "graphs": {"1": 1}});
    let ok = json!({"groups": [one.clone()]}).to_string();
    assert_eq!(q::graphs::plan_classes(&ok, "plan").unwrap().len(), 1);
    let twice = json!({"groups": [one.clone(), one]}).to_string();
    let e = q::graphs::plan_classes(&twice, "plan").unwrap_err();
    assert!(e.to_string().contains("twice in the plan"), "{e}");
}

/// A class enters the rows as zero data only when the plan proves it empty.
#[test]
fn only_a_proved_empty_class_is_zero_data_in_the_rows() {
    assert!(!q::graphs::rows_zero_data(&plan_class("C", "generated", 1, 1)).unwrap());
    assert!(q::graphs::rows_zero_data(&plan_class("E", "proved empty", 0, 0)).unwrap());
    for s in ["refused", "failed", "?"] {
        let e = q::graphs::rows_zero_data(&plan_class("R", s, 0, 0)).unwrap_err();
        assert!(e.to_string().contains("RowsClassNotGenerated"), "{s}: {e}");
    }
}

/// Every verdict is of the full form and names the physical-only gap.
#[test]
fn the_verdict_names_the_physical_only_gap() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let j = q::Verdict { classes: vec![r.json], required_classes: vec!["C".into()], ..Default::default() }.to_json();
    assert_eq!(j["form"], json!("full"));
    assert!(j["not_qualified_because"].as_array().unwrap().iter().any(|x| x.as_str().unwrap().starts_with("PhysicalOnlyFormNotOnBase")));
}

/// A ghost-one class whose graphs are all B*-only (no pair) still needs its class report.
#[test]
fn a_ghost_one_class_without_pairs_needs_its_report() {
    let s = q::graphs::GraphSetSummary {
        classes: vec![
            json!({"class": "P", "ghost_number": 1, "pairs": 2, "bstar_generated": 2, "direct_generated": 2, "flagged_pairs": 0}),
            json!({"class": "Bonly", "ghost_number": 1, "pairs": 0, "bstar_generated": 3, "direct_generated": 0, "flagged_pairs": null}),
            json!({"class": "E", "ghost_number": 1, "pairs": 0, "bstar_generated": 0, "direct_generated": 0, "flagged_pairs": null}),
        ],
    }
    .to_json();
    assert_eq!(s["ghost_one_classes"], json!(["P", "Bonly"]));
}

/// A graph's weight is `(-1)^(order - loops)`.
#[test]
fn the_weight_is_tied_to_the_loops() {
    assert_eq!(q::run::graph_weight(&json!({"id": "g", "loops": 2, "weight": 1}), 2).unwrap(), 1);
    assert_eq!(q::run::graph_weight(&json!({"id": "g", "loops": 1, "weight": -1}), 2).unwrap(), -1);
    let e = q::run::graph_weight(&json!({"id": "g", "loops": 1, "weight": 1}), 2).unwrap_err();
    assert!(e.to_string().contains("WeightNotOfTheLoops"), "{e}");
    assert!(q::run::graph_weight(&json!({"id": "g", "loops": 3, "weight": 1}), 2).is_err(), "beyond the order");
}

/// A term of a store entry in a class outside the model's fit list of its ghost number is refused by name
/// (`compare_stores` compares the listed classes only).
#[test]
fn a_store_term_outside_the_fit_list_is_refused() {
    let model = chiral_qed();
    let first = |g: i32| {
        let basis = feynkit_renorm::bases::all_order_basis(&model, g).unwrap();
        feynkit_renorm::orders::elements(&basis).iter().map(|e| e.functional.clone()).find(|f| !f.is_zero()).unwrap()
    };
    let (f0, f1) = (first(0), first(1));
    let both = [("deltaS1", 1), ("DeltaS1", 1), ("deltaS2", 2), ("DeltaS2", 2)];
    let accepted = store(&model, &both, &f0);
    assert!(q::classes_outside_fit_list(&model, &accepted, &accepted).unwrap().is_empty());
    // the direct DeltaS2 (ghost number 0) holds a ghost-one class's term
    let mut d = store(&model, &both[..3], &f0);
    d.add(entry(&model, "DeltaS2", 2, &f1)).unwrap();
    let out = q::classes_outside_fit_list(&model, &d, &accepted).unwrap();
    assert!(out.iter().any(|x| x.starts_with("direct DeltaS2")), "{out:?}");
    let r = q::compare_order_store(&model, &d, &accepted, 2).unwrap();
    assert!(r["refusals"].as_array().unwrap().iter().any(|x| x.as_str().unwrap().starts_with("StoreClassOutsideFitList")), "{r}");
}

/// The direct `(0, 0)` is the projected constant already: a hatted monomial in it is refused per graph by
/// name.
#[test]
fn a_hatted_monomial_in_the_direct_constant_is_refused() {
    use feynkit_renorm::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    let form = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::Complete, space: None };
    let sc = kt::Scalars::new(["g", "gp", "g_s"], None);
    let xs = x().to_canonical_string();
    assert!(kt::direct_text_readouts(&line(&[((0, 0), &xs)]), form, 2, true, "g", &sc).is_ok());
    let hat = format!("{xs}+UFO::g^2*gammalooprs::phat(0,{MU})");
    let e = kt::direct_text_readouts(&line(&[((0, 0), &hat)]), form, 2, true, "g", &sc).unwrap_err();
    assert!(e.to_string().contains("DirectConstantNotProjected"), "{e}");
}

/// The class-level share is read on the bound class records' KEY TEXTS (no fit of one class, which does not separate
/// basis elements shared at stages 4-5): B*'s record (`pole(j) = sum_{k-r=j} c[r,k]`, constant `P(sum c[k,k])`, its
/// hatted monomial projected away) against the direct record (`(0, j)`, `(0, 0)`); equal without the decider; a
/// differing pole decided by it; a refused record named.
#[test]
fn the_share_is_read_on_the_class_records_key_texts() {
    use feynkit_renorm::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    let (xs, ys) = (x().to_canonical_string(), y().to_canonical_string());
    let hat = format!("UFO::g^2*gammalooprs::phat(0,{MU})");
    let key = |r: u32, k: u32, v: &str| json!({"r": r, "k": k, "by_invariant": [{"j": 0, "dimension_factor": {}, "value": v, "terms": 1}]});
    let bstar = json!({"graphs": [{"id": "B1", "loops": 1}, {"id": "B2", "loops": 2}],
        "keys": [key(0, 1, &xs), key(1, 2, &ys), key(0, 2, &xs), key(1, 1, &format!("{xs}+{hat}")), key(2, 2, &ys)]});
    let direct = json!({"graphs": [{"id": "D1", "loops": 1}],
        "keys": [key(0, 0, &format!("{xs}+{ys}")), key(0, 1, &format!("{xs}+{ys}")), key(0, 2, &xs)]});
    let form = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::Complete, space: None };
    let sc = kt::Scalars::new(["g", "gp", "g_s"], None);
    let cs = kt::class_text_share(&never(), (&bstar, DataForm::Tagged), (&direct, form), 2, true, &sc, "C").unwrap();
    assert_eq!(cs.len(), 3, "the constant and two poles");
    assert!(cs.iter().all(|c| matches!(c.outcome, Outcome::Equal)), "equal on the texts");
    let mut wrong = direct.clone();
    wrong["keys"][2] = key(0, 2, &ys);
    let no = PlantedText { deciders: vec![Some(false), Some(false)], fields: vec![Some(false)] };
    let cs = kt::class_text_share(&no, (&bstar, DataForm::Tagged), (&wrong, form), 2, true, &sc, "C").unwrap();
    assert_eq!(cs.iter().filter(|c| matches!(c.outcome, Outcome::Different)).count(), 1, "pole 2 differs");
    let mut bad = direct.clone();
    bad["keys"][0] = key(1, 1, &xs);
    let e = kt::class_text_share(&never(), (&bstar, DataForm::Tagged), (&bad, form), 2, true, &sc, "C").unwrap_err();
    assert!(e.contains("compared"), "{e}");
}

/// `--required` may not be empty; every report names one provenance (models, verdicts, bases, plan, graph set,
/// order); every generated class of the graph set (both ghost numbers) has its class report and its option
/// comparison; the graph set takes no zero decision; the direct store's producer provenance is a named gap.
#[test]
fn the_verdict_checks_coverage_and_one_provenance() {
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let mut c = r.json.clone();
    c["inputs"] = json!({"bstar": {"model": {"sha256": "bm"}, "verdict": {"sha256": "bv"}}, "direct": {"model": {"sha256": "dm"}, "verdict": {"sha256": "dv"}},
                         "bases": {"counterterm": "b1"}, "graph_set": {"sha256": "gs"}});
    let mut e0 = c.clone();
    e0["class"] = json!("E0");
    e0["ghost_number"] = json!(0);
    let gs = json!({"kind": "graph_set", "qualification_scope": true, "generated_classes": ["C", "E0"], "ghost_one_classes": ["C"],
                    "inputs": {"bstar_model": {"sha256": "bm"}, "direct_model": {"sha256": "dm"}, "plan": {"sha256": "pl"}}});
    let refusals = |v: &q::Verdict| -> Vec<String> { v.to_json()["refusals"].as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_owned()).collect() };
    let has = |v: &q::Verdict, n: &str| refusals(v).iter().any(|x| x.starts_with(n));
    let ok = q::Verdict { classes: vec![c.clone(), e0.clone()], required_classes: vec!["C".into()], graph_set: Some(gs.clone()), graph_set_sha256: Some("gs".into()), order: 1, ..Default::default() };
    assert!(refusals(&ok).is_empty(), "{:?}", refusals(&ok));
    // a generated ghost-zero class without its class report
    let v = q::Verdict { classes: vec![c.clone()], ..ok.clone() };
    assert!(has(&v, "ClassMissingFromVerdict"), "{:?}", refusals(&v));
    // no required class
    let v = q::Verdict { required_classes: vec![], ..ok.clone() };
    assert!(has(&v, "RequiredClassesEmpty"));
    // another model pin, another graph-set pin, another order
    let mut other = e0.clone();
    other["inputs"]["bstar"]["model"]["sha256"] = json!("bm2");
    let v = q::Verdict { classes: vec![c.clone(), other], ..ok.clone() };
    assert!(refusals(&v).iter().any(|x| x.starts_with("ProvenanceDiffers") && x.contains("bstar_model")), "{:?}", refusals(&v));
    let v = q::Verdict { graph_set_sha256: Some("gs2".into()), ..ok.clone() };
    assert!(refusals(&v).iter().any(|x| x.starts_with("ProvenanceDiffers") && x.contains("graph_set")));
    let v = q::Verdict { order: 3, ..ok.clone() };
    assert!(refusals(&v).iter().any(|x| x.starts_with("ProvenanceDiffers") && x.contains("order")), "{:?}", refusals(&v));
    // options over the required classes only: the generated class is missing
    let v = q::Verdict { options: Some(json!({"kind": "options", "pass": true, "classes": {"C": {"pass": true}}, "inputs": {"model_sha256": "dm", "bases": {"counterterm": "b1"}}, "order": 1})), ..ok.clone() };
    assert!(refusals(&v).iter().any(|x| x.starts_with("OptionsMissing") && x.contains("E0")), "{:?}", refusals(&v));
    // the graph set is no decider-bearing kind; a store report's provenance gap is named
    assert!(!q::DECIDER_KINDS.contains(&"graph_set"));
    let store = |o: u64| json!({"kind": "store", "order": o, "pass": true, "refusals": [], "provenance_gap": q::STORE_PROVENANCE_GAP});
    let v = q::Verdict { stores: vec![store(1)], ..ok };
    let j = v.to_json();
    assert!(j["refusals"].as_array().unwrap().is_empty(), "{}", j["refusals"]);
    assert!(j["not_qualified_because"].as_array().unwrap().iter().any(|x| x.as_str().unwrap().starts_with("DirectStoreProvenanceNotChecked")));
}

/// Option C against A reads the flagged-group rule on BOTH options' raw records (the flagged groups of both
/// together, `coloured_elements_clean` named by option); the difference document of a `zero_convergent_root`
/// record says `complete` (its key (0, 1) is then admitted); the verdict carries the option comparison's
/// refusals by name.
#[test]
fn options_read_the_erased_groups_on_both_options_and_the_difference_header() {
    let flags = |raised: bool| json!({"auxiliary_mass": false, "float": false, "logarithm": raised, "master_constant": false});
    let raw = |clean: bool, raised: bool, status: &str, groups: serde_json::Value| {
        json!({"id": "g1", "checks": flags(raised), "coloured_elements_clean": clean, q::CONSTANT_STATUS_FIELD: status, q::RETAINED_GROUPS_FIELD: groups})
    };
    let g = json!({"graph": "g1", "r": 0, "k": 0, "factor": "log(mUV^2)", "terms": "t", "reader_outcome": "not_zero"});
    let a = BTreeMap::from([("g1".to_owned(), raw(true, true, "unresolved", json!([g])))]);
    let c = BTreeMap::from([("g1".to_owned(), raw(false, false, "no_flagged_group", json!([])))]);
    let (flagged, unclean) = q::run::options_d21(&a, &c, true).unwrap();
    assert_eq!(flagged["g1"].len(), 1, "option A's group");
    assert!(!flagged["g1"][0].resolved);
    assert_eq!(unclean, vec!["C g1".to_owned()]);
    let (f0, u0) = q::run::options_d21(&a, &c, false).unwrap();
    assert!(f0.is_empty(), "no constant at ghost number 0");
    assert_eq!(u0, vec!["C g1".to_owned()]);
    // the difference document of a zero_convergent_root record
    let rec = json!({"header": {"constant": "zero_convergent_root"}, "graphs": [{"id": "G", "loops": 1}], "keys": []});
    let diff = Texts::from([(inv(), x())]);
    let d: serde_json::Value = serde_json::from_str(&kt::difference_document(&rec, "G", &diff).unwrap()).unwrap();
    assert_eq!(d["header"]["constant"], json!("complete"));
    assert_eq!(d["keys"][0]["k"], json!(1));
    // the verdict names the option comparison's refusals
    let r = kt::analyse_class_texts(&never(), &class()).unwrap();
    let v = q::Verdict {
        classes: vec![r.json],
        required_classes: vec!["C".into()],
        options: Some(json!({"kind": "options", "pass": false, "classes": {"C": {"pass": false, "refusals": ["ColouredElementsNotClean: class C: C g1"]}}})),
        ..Default::default()
    };
    let j = v.to_json();
    assert!(j["refusals"].as_array().unwrap().iter().any(|x| x.as_str().unwrap().starts_with("options, class C: ColouredElementsNotClean")), "{}", j["refusals"]);
}

/// Against the writer: a key whose display value is zero is erased by TWO events (`symbolic`, then `numeric`) and
/// listed once; a decoration-qualified graph's call counts for its `parent`; the key lists are explicit; an untagged
/// call is refused; the seal binds the output; a class sum needs a closed call of its own class.
#[test]
fn receipts_read_the_forest_writers_form() {
    let graphs: std::collections::BTreeSet<String> = ["d1".to_owned(), "d2".to_owned()].into();
    let sym = json!({"event": "erased", "call": 0, "key": [0, 0], "test": "symbolic", "input": "x-x", "canonical": "0", "colour_group": null});
    let mut deco = open(1, "d2/decoration-1");
    deco["parent"] = json!("d2");
    let good = receipts("r2_dual", &[open(0, "d1"), sym.clone(), erased(0), close(0), deco.clone(), close_clean(1)], 0, false);
    let w = q::class_writer_check(&[good.clone()], &graphs, &BothZero);
    assert!(w.missing.is_empty(), "{:?}", w.missing);
    assert_eq!(w.erasures.len(), 2, "both tests' events");
    let named = |name: &str, body: &[serde_json::Value], want: &str| {
        let w = q::class_writer_check(&[receipts(name, body, 0, false)], &graphs, &BothZero);
        assert!(w.missing.iter().any(|m| m.contains(want)), "{name}: want {want}: {:?}", w.missing);
    };
    named("r2_twice", &[open(0, "d1"), erased(0), erased(0), close(0), deco.clone(), close_clean(1)], "two events of one test");
    named("r2_order", &[open(0, "d1"), erased(0), sym.clone(), close(0), deco.clone(), close_clean(1)], "numeric before symbolic");
    let mut stray = deco.clone();
    stray["parent"] = json!("d9");
    named("r2_parent", &[open(0, "d1"), sym.clone(), erased(0), close(0), stray, close_clean(1)], "no parent");
    let mut untagged = open(1, "d2");
    untagged["site"] = json!("untagged");
    named("r2_untagged", &[open(0, "d1"), erased(0), close(0), untagged, close_clean(1)], "untagged");
    let mut no_in = open(1, "d2");
    no_in.as_object_mut().unwrap().remove("keys_in");
    named("r2_keys_in", &[open(0, "d1"), erased(0), close(0), no_in, close_clean(1)], "no explicit keys_in");
    named("r2_lists", &[open(0, "d1"), erased(0), close(0), open(1, "d2"), json!({"event": "close", "call": 1, "keys_written": [[0, 0], [0, 1]]})], "no explicit keys_written and keys_erased");
    // the seal binds the output: another records.jsonl beside the same receipts
    std::fs::write(good.join(q::ENGINE_OUTPUT), b"{\"id\":\"other\"}\n").unwrap();
    let w = q::class_writer_check(&[good], &graphs, &BothZero);
    assert!(w.missing.iter().any(|m| m.contains("output_sha256")), "{:?}", w.missing);
    // the class sum: a closed call of its own class; an empty sealed file or another class's call does not pass
    let root = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb_r2_classsum");
    let cs = |graph: &str| json!({"v": q::WRITER_RECEIPT_FORMAT, "event": "open", "call": 0, "site": "class_sum", "graph": graph, "parent": graph, "keys_in": [[0, 1]]});
    let cs_close = json!({"event": "close", "call": 0, "keys_written": [[0, 1]], "keys_erased": []});
    let files = (q::CLASS_SUM_RECEIPTS_FILE, q::CLASS_SUM_RECEIPT_SEAL, q::CLASS_SUM_OUTPUT);
    let dir = root.join("Cls");
    receipts_in(&dir, files, &[cs("Cls"), cs_close.clone()], 0, false);
    assert!(q::class_sum_receipts(&dir, &BothZero).missing.is_empty(), "{:?}", q::class_sum_receipts(&dir, &BothZero).missing);
    receipts_in(&dir, files, &[], 0, false);
    assert!(q::class_sum_receipts(&dir, &BothZero).missing.iter().any(|m| m.contains("no closed call of the class sum")));
    receipts_in(&dir, files, &[cs("Other"), cs_close], 0, false);
    assert!(q::class_sum_receipts(&dir, &BothZero).missing.iter().any(|m| m.contains("no closed call of the class sum")));
}
