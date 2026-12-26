//! `gammaloop-compare-records same-graph` through [`compare_same_graphs`] itself, on records files with their journals
//! and a model file with an index-model block: what it admits, what it refuses by name, and its verdicts.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use feynkit_renorm::direct_completion::journal_path;
use feynkit_renorm::record_admission::{STAMP_FIELD, STATE_CONTRACTED, STATE_RAW, stamp};
use gammaloop_api::commands::compare_records::load_model;
use gammaloop_api::commands::compare_records::same_graph::{Inputs, compare_into, compare_same_graphs};
use gammalooprs::uv::multiplet_guard::index_model_fingerprint;
use serde_json::{Value, json};

/// The names as a record writes them.
const MINK: &str = "spenso::{spenso::representation,spenso::self_dual}::mink";
const BIS: &str = "spenso::{spenso::representation,spenso::self_dual}::bis";
const DIM: &str = "gammalooprs::{}::dim";

/// The slot of external leg `leg`.
fn leg(leg: usize) -> String {
    format!("gammalooprs::{{spenso::index}}::hedge({leg},1)")
}

/// A raw direct record of graph `id`, with the fields the engine writes and the admission of the direct form reads. The
/// element's value holds an occurrence label, as a graph with a labelled vertex does.
fn raw(sha256: &str, id: &str) -> Value {
    json!({
        "schema": "gammaloop.renormalize.record/1", "gammaloop_id": "ab12", "id": id, "status": "ok", "loops": 1,
        "lorentz_scheme": "bmhv_direct", "key_form": "bmhv_direct/1", "direct_option": "A", "record_level": "elements",
        "constant": "not_requested", "constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [],
        "coloured_elements_clean": true, "insertion_roles": ["breaking"], "symbols": null,
        "regularization_sha256": "5".repeat(64), "max_split_gammas": 1000, "loop_momentum_rule": true,
        "alias_loop_coefficients": true, "open_slot_threshold": 5, "loop_ratio": "-1",
        "loop_normalisation": {"additional_normalization": "-1", "loop_ratio": "-1", "normalization": "MSbar"},
        "index_model": stamp(sha256, STATE_RAW),
        "keys": [{"k": 1, "r": 0, "value": "3*UFO::gp^2"}],
        "elements": [{"support": [1, 2], "dod": 0, "loops": 1, "ghost_number": 0, "prescription": "PolePart",
            "value": [{"k": 1, "r": 0, "value": "2*UFO::gp^2*UFO::lab(3,0)+5*UFO::g^2"}]}],
    })
}

struct Case {
    dir: tempfile::TempDir,
    model: PathBuf,
    sha256: String,
}

impl Case {
    /// The fixture's model file, which has an index-model block.
    fn new() -> Self {
        gammalooprs::initialisation::test_initialise().unwrap();
        let dir = tempfile::tempdir().unwrap();
        let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
        let model = dir.path().join("model.json");
        fs::write(&model, feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap()).unwrap();
        let sha256 = index_model_fingerprint(&load_model(&model).unwrap()).expect("the model has the block");
        Case { dir, model, sha256 }
    }

    fn raw(&self, id: &str) -> Value {
        raw(&self.sha256, id)
    }

    /// The records of a side as a finished direct run leaves them.
    fn side(&self, name: &str, records: &[Value]) -> PathBuf {
        let path = self.dir.path().join(name).join("records.jsonl");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        let text: String = records.iter().map(|r| r.to_string() + "\n").collect();
        fs::write(&path, &text).unwrap();
        let begin = json!({"event": "begin", "lorentz_scheme": "bmhv_direct"});
        let finished = json!({"event": "finished", "records_bytes": text.len(),
            "records_sha256": feynkit_renorm::group_graphs::sha256_hex(text.as_bytes())});
        fs::write(journal_path(&path), format!("{begin}\n{finished}\n")).unwrap();
        path
    }

    /// The comparison of the two sides, all their graphs planned: the verdict and the document, or the refusal's text.
    fn compare(&self, reference: &[Value], own: &[Value]) -> Result<(bool, Value), String> {
        self.compare_but(&[], reference, own)
    }

    /// The same with new fields of the own side.
    fn compare_but(&self, new_fields: &[&str], reference: &[Value], own: &[Value]) -> Result<(bool, Value), String> {
        let ids: BTreeSet<&str> = reference.iter().chain(own).map(|r| r["id"].as_str().unwrap()).collect();
        let planned: String = ids.iter().map(|id| format!("{id}\n")).collect();
        self.compare_planned(&planned, new_fields, reference, own)
    }

    fn compare_planned(&self, planned: &str, new_fields: &[&str], reference: &[Value], own: &[Value]) -> Result<(bool, Value), String> {
        compare_same_graphs(&self.inputs(planned, new_fields, reference, own)).map(|o| (o.pass, o.document)).map_err(|e| format!("{e:#}"))
    }

    fn inputs(&self, planned: &str, new_fields: &[&str], reference: &[Value], own: &[Value]) -> Inputs {
        let list = self.dir.path().join("planned.txt");
        fs::write(&list, planned).unwrap();
        Inputs {
            reference: self.side("reference", reference),
            own: self.side("own", own),
            planned: list,
            model: self.model.clone(),
            tool_commit: feynkit_renorm::build_identity::build_commit().into(),
            new_fields: new_fields.iter().map(|f| (*f).to_owned()).collect(),
        }
    }

    fn refused(&self, reference: &[Value], own: &[Value]) -> String {
        self.compare(reference, own).expect_err("refused")
    }
}

/// A graph the engine did not compute, by name.
fn without_value(sha256: &str, id: &str, status: &str) -> Value {
    json!({"schema": "gammaloop.renormalize.record/1", "gammaloop_id": "ab12", "id": id, "status": status, "loops": 1,
        "lorentz_scheme": "bmhv_direct", "direct_option": "A", "refusal": "MissingIntegral", "error": "planted", "symbols": null,
        "regularization_sha256": "5".repeat(64), "index_model": stamp(sha256, STATE_RAW)})
}

/// The counts of a document, the zeros of the results not named among them.
fn has(document: &Value, counts: &[(&str, usize)]) -> bool {
    let of = |r: &str| counts.iter().find(|(name, _)| *name == r).map_or(0, |(_, n)| *n);
    let all = document["counts"].as_object().unwrap();
    all.len() == 6 && all.iter().all(|(r, n)| n.as_u64() == Some(of(r) as u64))
}

fn result(document: &Value, graph: usize) -> &str {
    document["graphs"][graph]["result"].as_str().unwrap()
}

#[test]
fn a_zero_that_one_side_keeps_is_decided_and_named() {
    let c = Case::new();
    let good = [c.raw("a"), c.raw("b")];
    // a sum that is zero, in no text of the other side
    let with = |list: &str, value: &str| {
        let mut own = good.clone();
        own[1].pointer_mut(list).unwrap().as_array_mut().unwrap().push(json!({"r": 0, "k": 3, "value": value}));
        own
    };
    let (zero, not) = ("(UFO::g+UFO::gp)^2-UFO::g^2-2*UFO::g*UFO::gp-UFO::gp^2", "(UFO::g+UFO::gp)^2-UFO::g^2-UFO::gp^2");
    let (pass, d) = c.compare(&good, &with("/elements/0/value", zero)).unwrap();
    assert!(pass && has(&d, &[("equal_bytes", 1), ("equal_by_value", 1)]), "{d}");
    // a final key: the values are equal, the keys are not the same text, and the graph is listed
    let (pass, d) = c.compare(&good, &with("/keys", zero)).unwrap();
    assert!(!pass && has(&d, &[("equal_bytes", 1), ("equal_values_other_account", 1)]), "{d}");
    assert_eq!((&d["account"], &d["keys_on_one_side"][0]["own_only"]), (&json!({"keys": 1}), &json!(["(0, 3)"])));
    for list in ["/elements/0/value", "/keys"] {
        let (pass, d) = c.compare(&with(list, not), &good).unwrap();
        assert!(!pass && has(&d, &[("equal_bytes", 1), ("different", 1)]), "{list}: {d}");
    }
}

#[test]
fn equal_raw_records_pass_by_bytes_and_by_value() {
    let c = Case::new();
    let both = [c.raw("a"), c.raw("b")];
    let (pass, d) = c.compare(&both, &both).unwrap();
    assert!(pass, "{d}");
    assert!(has(&d, &[("equal_bytes", 2)]) && d["compared"] == 2, "{d}");
    assert_eq!((&d["not_ok"], &d["keys_on_one_side"], &d["new_fields"]), (&json!([]), &json!([]), &json!({})));
    // another build, and an element's value written in another order
    let mut own = both.clone();
    own[0]["gammaloop_id"] = json!("cd34");
    own[1]["elements"][0]["value"][0]["value"] = json!("5*UFO::g^2+2*UFO::lab(3,0)*UFO::gp^2");
    let (pass, d) = c.compare(&both, &own).unwrap();
    assert!(pass, "{d}");
    assert!(has(&d, &[("equal_bytes", 1), ("equal_by_value", 1)]), "{d}");
    assert_eq!(d["graphs"][1]["by_value"][0]["rule"], "expanded_difference_zero");
}

#[test]
fn one_changed_coefficient_fails() {
    let c = Case::new();
    let both = [c.raw("a"), c.raw("b")];
    for (field, value) in [
        ("/keys/0/value", "4*UFO::gp^2"),
        ("/elements/0/value/0/value", "3*UFO::gp^2*UFO::lab(3,0)+5*UFO::g^2"),
        // the label is part of the value
        ("/elements/0/value/0/value", "2*UFO::gp^2*UFO::lab(4,0)+5*UFO::g^2"),
    ] {
        let mut own = both.clone();
        *own[1].pointer_mut(field).unwrap() = json!(value);
        for (reference, own) in [(&both, &own), (&own, &both)] {
            let (pass, d) = c.compare(reference, own).unwrap();
            assert!(!pass, "{value}: {d}");
            assert_eq!((result(&d, 0), result(&d, 1)), ("equal_bytes", "different"), "{value}: {d}");
        }
    }
}

#[test]
fn a_graph_missing_on_one_side_is_reported() {
    let c = Case::new();
    let (two, one) = ([c.raw("a"), c.raw("b")], [c.raw("a")]);
    for (reference, own, side) in [(&two[..], &one[..], "reference"), (&one, &two, "own")] {
        let (pass, d) = c.compare(reference, own).unwrap();
        assert!(!pass);
        assert!(has(&d, &[("equal_bytes", 1), ("unpaired", 1)]), "{d}");
        assert_eq!(d["not_ok"][0]["id"], "b");
        assert_eq!(d["graphs"][1], json!({"id": "b", "result": "unpaired", "side": side}));
    }
}

#[test]
fn a_foreign_fingerprint_is_refused_on_either_side() {
    let c = Case::new();
    let good = [c.raw("a"), c.raw("b")];
    let mut foreign = good.clone();
    foreign[1][STAMP_FIELD] = stamp(&"c".repeat(64), STATE_RAW);
    let refused = c.refused(&good, &foreign);
    assert!(refused.contains("the own records: graph b: ForeignIndexModel"), "{refused}");
    assert!(c.refused(&foreign, &good).contains("the reference records: graph b: ForeignIndexModel"));
    // the same foreign model on both sides
    assert!(c.refused(&foreign, &foreign).contains("ForeignIndexModel"));
}

/// Contracted records are not read here: refused by name on one side, among raw ones, and on both sides with the same
/// bytes.
#[test]
fn a_contracted_record_is_refused_by_name() {
    let c = Case::new();
    let raw = [c.raw("a"), c.raw("b")];
    // contracted records hold no label
    let contracted = raw.clone().map(|mut r| {
        r[STAMP_FIELD] = stamp(&c.sha256, STATE_CONTRACTED);
        r["elements"][0]["value"][0]["value"] = json!("2*UFO::gp^2+5*UFO::g^2");
        r
    });
    let mixed = [raw[0].clone(), contracted[1].clone()];
    for (reference, own) in [(&raw, &contracted), (&contracted, &raw), (&mixed, &mixed), (&contracted, &contracted)] {
        assert!(c.refused(reference, own).contains("ContractedRecord"));
    }
}

/// A record that is not whole is refused on every line before anything is cut out or paired: also where both sides hold
/// the same bytes, and where the graph stands on one side only.
#[test]
fn a_record_that_is_not_whole_is_refused_with_the_same_bytes_on_both_sides() {
    let c = Case::new();
    let good = [c.raw("a"), c.raw("b")];
    for (name, at, entry) in [
        ("EntryWithoutValue", "/elements/0/value", json!({"r": 0, "k": 3})),
        ("EntryWithoutValue", "/elements/0/value", json!({"r": -1, "k": 3, "value": "0"})),
        ("UnknownMember", "/elements/0/value", json!({"r": 0, "k": 3, "value": "0", "more": 1})),
        ("EntryTwice", "/elements/0/value", json!({"r": 0, "k": 1, "value": "0"})),
        ("EntryTwice", "/keys", json!({"r": 0, "k": 1, "value": "0"})),
    ] {
        let mut bad = good.clone();
        bad[1].pointer_mut(at).unwrap().as_array_mut().unwrap().push(entry.clone());
        for (reference, own) in [(&good[..], &bad[..]), (&bad, &good), (&bad, &bad), (&bad, &good[..1])] {
            let refused = c.refused(reference, own);
            assert!(refused.contains(name), "{name} {at}: {refused}");
        }
    }
    // a list that is none, the same on both sides
    for (at, list) in [("/keys", json!(42)), ("/elements/0/value", json!({})), ("/elements", json!("none"))] {
        let mut bad = good.clone();
        *bad[1].pointer_mut(at).unwrap() = list;
        c.refused(&bad, &bad);
    }
    // a repeated member name, which the writer of the test cannot make from a value
    let inputs = c.inputs("a\n", &[], &good[..1], &good[..1]);
    for path in [&inputs.reference, &inputs.own] {
        let text = fs::read_to_string(path).unwrap();
        let twice = text.replacen("\"value\":\"3*UFO::gp^2\"", "\"value\":\"0\",\"value\":\"3*UFO::gp^2\"", 1);
        assert_ne!(text, twice);
        fs::write(path, &twice).unwrap();
        let finished = json!({"event": "finished", "records_bytes": twice.len(),
            "records_sha256": feynkit_renorm::group_graphs::sha256_hex(twice.as_bytes())});
        fs::write(journal_path(path), format!("{}\n{finished}\n", json!({"event": "begin", "lorentz_scheme": "bmhv_direct"}))).unwrap();
    }
    assert!(format!("{:#}", compare_same_graphs(&inputs).unwrap_err()).contains("duplicate_member"));
}

#[test]
fn the_other_refusals_stand() {
    let c = Case::new();
    let good = [c.raw("a")];
    let with = |change: &dyn Fn(&mut Value)| {
        let mut r = good.clone();
        change(&mut r[0]);
        r
    };
    let unstamped = with(&|r| {
        r.as_object_mut().unwrap().remove(STAMP_FIELD);
    });
    assert!(c.refused(&good, &unstamped).contains("UnstampedRecord"));
    assert!(c.refused(&good, &with(&|r| r[STAMP_FIELD]["state"] = json!("cooked"))).contains("MalformedStamp"));
    // the admission of the direct form
    let incomplete = with(&|r| r["constant"] = json!("incomplete"));
    assert!(c.refused(&good, &incomplete).contains("the own records: graph a: IncompleteConstant"));
    let no_digest = with(&|r| {
        r.as_object_mut().unwrap().remove("regularization_sha256");
    });
    assert!(c.refused(&good, &no_digest).contains("MissingDirectField"));
    // two complete records of a graph on one side
    assert!(c.refused(&good, &[c.raw("a"), c.raw("a")]).contains("TwoCompleteRecords: graph a"));
    // records edited after the run
    let inputs = c.inputs("a\n", &[], &good, &good);
    fs::write(&inputs.own, fs::read_to_string(&inputs.own).unwrap().replace("3*UFO", "4*UFO")).unwrap();
    assert!(format!("{:#}", compare_same_graphs(&inputs).unwrap_err()).contains("DirectRunNotFinished"));
}

/// A graph one side has no value of is a difference, not an error of the whole comparison.
#[test]
fn a_failed_graph_is_different_from_one_with_a_value() {
    let c = Case::new();
    let good = [c.raw("a"), c.raw("b")];
    let mut own = good.clone();
    own[1] = without_value(&c.sha256, "b", "failed");
    let (pass, d) = c.compare(&good, &own).unwrap();
    assert!(!pass);
    assert_eq!((result(&d, 0), result(&d, 1)), ("equal_bytes", "different"));
    assert_eq!(d["not_ok"], json!([{"id": "b", "reference": "ok", "own": "failed"}]));
    assert_eq!(d["keys_on_one_side"], json!([{"id": "b", "list": "keys", "reference_only": ["(0, 1)"], "own_only": []}]));
}

/// A field only the newer build writes is left out where it is named, and nowhere else.
#[test]
fn a_new_field_of_the_own_side_is_left_out_only_when_it_is_named() {
    let c = Case::new();
    let old = [c.raw("a"), c.raw("b")];
    let mut new = old.clone().map(|mut r| {
        r["gammaloop_id"] = json!("cd34");
        r
    });
    new[1]["open_contractions"] = json!({"finished": 0, "harmless": 15});
    let field = ["open_contractions"];
    // not named: a difference by name
    let (pass, d) = c.compare(&old, &new).unwrap();
    assert!(!pass && has(&d, &[("equal_bytes", 1), ("different", 1)]), "{d}");
    assert_eq!(d["graphs"][1]["differences"], json!(["open_contractions"]));
    // named: left out, and told
    let (pass, d) = c.compare_but(&field, &old, &new).unwrap();
    assert!(pass && has(&d, &[("equal_bytes", 2)]), "{d}");
    assert_eq!(d["new_fields"]["open_contractions"], json!({"graphs": 1, "values": {"{\"finished\":0,\"harmless\":15}": 1}}));
    // it hides nothing else
    let mut other = new.clone();
    other[1]["keys"] = json!([]);
    let (pass, d) = c.compare_but(&field, &old, &other).unwrap();
    assert!(!pass && has(&d, &[("equal_bytes", 1), ("different", 1)]), "{d}");
    assert!(d["graphs"][1]["differences"][0].as_str().unwrap().starts_with("keys (0, 1), of the reference only"), "{d}");
    assert_eq!(d["keys_on_one_side"][0]["reference_only"], json!(["(0, 1)"]));
    // a field the reference has is compared, and one that nobody has is not asked for
    assert!(c.compare_but(&field, &new, &old).unwrap_err().contains("NewFieldOfBothSides"));
    assert!(c.compare_but(&field, &old, &old.clone().map(|mut r| {
        r["gammaloop_id"] = json!("cd34");
        r
    })).unwrap_err().contains("NewFieldNowhere"));
    // no other field can be left out, a setting that a record may lack least of all
    for name in ["alias_loop_coefficients", "keys", "open"] {
        assert!(c.compare_but(&[name], &old, &new).unwrap_err().contains("NewFieldNotOnTheList"), "{name}");
    }
    // one build that writes the field in one run and not in the other: a difference, also where only one record is of it
    let mut mixed = old.clone();
    mixed[0]["gammaloop_id"] = json!("cd34");
    assert!(c.compare_but(&field, &mixed, &new).unwrap_err().contains("NewFieldOfOneBuild"));
}

/// The graphs of the two sides together are exactly the planned ones, and the document names the list.
#[test]
fn a_planned_graph_that_both_sides_lack_is_not_passed_over() {
    let c = Case::new();
    let both = [c.raw("a"), c.raw("b")];
    let (pass, d) = c.compare_planned("b\na\n", &[], &both, &both).unwrap();
    assert!(pass, "{d}");
    assert_eq!(d["planned"], json!({"graphs": 2, "sha256": feynkit_renorm::group_graphs::sha256_hex(b"b\na\n")}));
    let refused = |planned: &str, reference: &[Value], own: &[Value]| c.compare_planned(planned, &[], reference, own).expect_err("refused");
    let lacks = refused("a\nb\nh\n", &both, &both);
    assert!(lacks.contains("NotThePlannedGraphs: 1 planned graphs on neither side [\"h\"], 0 graphs"), "{lacks}");
    let more = refused("a\n", &both, &both[..1]);
    assert!(more.contains("0 planned graphs on neither side [], 1 graphs that are not planned [\"b\"]"), "{more}");
    for list in ["", "\n", "a\n\nb\n", "a\nb\na\n", "a\nb \n"] {
        assert!(refused(list, &both, &both).contains("PlannedListMalformed"), "{list:?}");
    }
}

/// The document is a new file: neither the document of an earlier call nor an input is written over.
#[test]
fn an_output_that_is_there_is_refused_and_stays() {
    let c = Case::new();
    let inputs = c.inputs("a\n", &[], &[c.raw("a")], &[c.raw("a")]);
    let out = c.dir.path().join("out.json");
    assert!(compare_into(&inputs, &out).unwrap().pass);
    let written = fs::read(&out).unwrap();
    assert_eq!(serde_json::from_slice::<Value>(&written).unwrap()["pass"], true);
    for there in [&out, &inputs.own] {
        let before = fs::read(there).unwrap();
        assert!(format!("{:#}", compare_into(&inputs, there).unwrap_err()).contains("OutputExists"));
        assert_eq!(fs::read(there).unwrap(), before);
    }
}

/// Two equal refusals are equal records without a value: named, and no pass. The same pair with values passes.
#[test]
fn a_matching_pair_of_refusals_does_not_pass() {
    let c = Case::new();
    for status in ["refused", "failed"] {
        let both = [c.raw("a"), without_value(&c.sha256, "b", status)];
        let (pass, d) = c.compare(&both, &both).unwrap();
        assert!(!pass && has(&d, &[("equal_bytes", 2)]), "{d}");
        assert_eq!((&d["pass"], &d["not_ok"]), (&json!(false), &json!([{"id": "b", "reference": status, "own": status}])));
        let (pass, d) = c.compare(&both[1..], &both[1..]).unwrap();
        assert!(!pass && d["compared"] == 1, "{d}");
    }
    let ok = [c.raw("a"), c.raw("b")];
    let (pass, d) = c.compare(&ok, &ok).unwrap();
    assert!(pass && has(&d, &[("equal_bytes", 2)]), "{d}");
}

/// The hatted part of an external object is a part of the value at ghost number 0 (no external space is named) and at
/// ghost number 1 (four-dimensional): a term with it on one side only is a difference, on both sides it may be written
/// in another order.
#[test]
fn a_term_in_the_hatted_directions_is_compared_at_both_ghost_numbers() {
    let c = Case::new();
    let of = |part: &str, i: usize| format!("gammalooprs::{{spenso::tensor}}::{part}({i},{MINK}({DIM},{}))", leg(i));
    let (hat, bar) = (|i: usize| of("phat", i), |i: usize| of("pbar", i));
    let (barred, hatted) = (format!("{}*{}", bar(0), bar(1)), format!("{}*{}", hat(0), hat(1)));
    for ghost in [0, 1] {
        let with = |value: String| {
            let mut r = c.raw("a");
            if ghost == 1 {
                r["external_space"] = json!("four_dimensional");
                r["elements"][0]["ghost_number"] = json!(1);
            }
            r["elements"][0]["value"][0]["value"] = json!(value);
            [r]
        };
        let full = with(format!("2*UFO::g^2*{barred}+3*UFO::g^2*{hatted}"));
        let (pass, d) = c.compare(&full, &with(format!("UFO::g^2*(3*{hatted}+2*{barred})"))).unwrap();
        assert!(pass && has(&d, &[("equal_by_value", 1)]), "ghost number {ghost}: {d}");
        for other in [format!("2*UFO::g^2*{barred}"), format!("2*UFO::g^2*{barred}+4*UFO::g^2*{hatted}")] {
            let (pass, d) = c.compare(&full, &with(other)).unwrap();
            assert!(!pass && has(&d, &[("different", 1)]), "ghost number {ghost}: {d}");
        }
    }
}

/// A value that can be read and not decided is neither equal nor different: an object with a Lorentz slot that the exact
/// reduction does not know, and a difference whose terms have other open spinor ends, which has no canonical form.
#[test]
fn a_value_the_exact_reduction_cannot_decide_is_undecided() {
    let c = Case::new();
    let slot = format!("{MINK}(4,{})", leg(0));
    let gamma = |i: usize, j: usize| {
        format!("spenso::{{linear,spenso::tensor}}::gamma({BIS}(4,{}),{BIS}(4,{}),{slot})", leg(i), leg(j))
    };
    let with = |list: &str, value: &str| {
        let mut r = c.raw("a");
        *r.pointer_mut(list).unwrap() = json!(value);
        [r]
    };
    let planted = format!("UFO::g^2*UFO::{{spenso::tensor}}::planted({slot})");
    for (a, b, wanted) in [
        (planted.clone(), format!("2*{planted}"), "the exact reduction refuses: "),
        (format!("UFO::g^2*{}", gamma(1, 2)), format!("UFO::g^2*{}", gamma(3, 4)), "the canonical form of a key: "),
    ] {
        for list in ["/elements/0/value/0/value", "/keys/0/value"] {
            let (pass, d) = c.compare(&with(list, &a), &with(list, &b)).unwrap();
            assert!(!pass && has(&d, &[("undecided", 1)]), "{list}: {d}");
            let why = d["graphs"][0]["undecided"][0].as_str().unwrap();
            assert!(why.contains(wanted), "{why}");
            // the same text on both sides is equal without a decision
            assert!(c.compare(&with(list, &a), &with(list, &a)).unwrap().0);
        }
    }
}

/// Graphs with different results in one call: each has its own, all are counted, and one that is not equal keeps the
/// whole from passing.
#[test]
fn every_graph_of_a_call_has_its_own_result() {
    let c = Case::new();
    let ids = ["a", "b", "c", "d", "e", "f"];
    let reference = ids.map(|id| c.raw(id));
    let mut own = reference.clone();
    let element = "/elements/0/value/0/value";
    *own[1].pointer_mut(element).unwrap() = json!("5*UFO::g^2+2*UFO::lab(3,0)*UFO::gp^2");
    own[2]["elements"][0]["dod"] = json!(1);
    *own[3].pointer_mut(element).unwrap() = json!("2*((");
    *own[4].pointer_mut(element).unwrap() = json!("2*UFO::gp^2*UFO::lab(3,0)+6*UFO::g^2");
    let wanted = ["equal_bytes", "equal_by_value", "equal_values_other_account", "undecided", "different", "unpaired"];
    // the last graph on the reference side only
    let (pass, d) = c.compare(&reference, &own[..5]).unwrap();
    assert!(!pass && has(&d, &wanted.map(|r| (r, 1))), "{d}");
    for (i, (id, result)) in ids.iter().zip(wanted).enumerate() {
        assert_eq!((&d["graphs"][i]["id"], &d["graphs"][i]["result"]), (&json!(id), &json!(result)), "{d}");
    }
    assert_eq!(d["account"], json!({"elements.dod": 1}));
    // the first two alone pass; each of the others beside them does not
    assert!(c.compare(&reference[..2], &own[..2]).unwrap().0);
    for i in 2..5 {
        let (r, o) = ([reference[0].clone(), reference[i].clone()], [own[0].clone(), own[i].clone()]);
        assert!(!c.compare(&r, &o).unwrap().0, "{}", wanted[i]);
    }
}
