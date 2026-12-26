//! The drawn sample of two campaigns by value (`gammaloop_api::commands::compare_records::join_sample`): what two model
//! files may write differently for one value is equal, a planted coefficient or a planted field is not, and a side
//! without a value is undecided, never equal.
//!
//! The records are one raw direct record of the engine at one loop with plants, under the SM one-family model of the
//! repository (as `retained_erasure.rs`).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use feynkit_renorm::build_identity::{build_commit, program_sha256};
use feynkit_renorm::campaign_join::computation::{Computation, ComputedGraph, GraphFile, SAMPLE_COMPUTATION_FORMAT};
use feynkit_renorm::campaign_join::sample::{EQUALITY_RULES, EXACT_REDUCTION, OtherCount, PairOutcome, SAMPLE_COMPARISON_FORMAT, SampleComparison};
use feynkit_renorm::direct_completion::journal_path;
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::index_model::model_fingerprint;
use gammaloop_api::commands::compare_records::join_sample::{Inputs, compare_direct_pair, compare_sample};
use gammaloop_api::commands::compare_records::{Verdict, compare_group_records, load_model, records_files};
use serde_json::{Value, json};

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

fn model_path() -> PathBuf {
    root().join("../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json")
}

/// The record of a graph of B_gh_B_E_Ebar with a planted numerator, with one more element in front of its own: that of a
/// graph of W_W, which has no source and no flag.
fn record() -> Value {
    let read = |path: &str| serde_json::from_slice::<Value>(&std::fs::read(root().join("..").join(path)).unwrap()).unwrap();
    let mut r = read("zside/tests/vectors/record_zero.json");
    let other = read("gammaloop-renorm-forest/tests/fixtures/raw_direct_W_W.jsonl")["elements"][0].take();
    r["elements"].as_array_mut().unwrap().insert(0, other);
    // the tests of the counter set it, see `counted`
    r.as_object_mut().unwrap().remove("open_contractions").unwrap();
    r
}

/// The groups that a record retains, its own and those of its elements.
fn groups_mut(r: &mut Value) -> Vec<&mut Value> {
    const GROUPS: &str = "retained_constant_groups";
    let mut out = Vec::new();
    let (mut own, mut elements) = (None, None);
    for (name, v) in r.as_object_mut().unwrap() {
        match name.as_str() {
            GROUPS => own = v.as_array_mut(),
            "elements" => elements = v.as_array_mut(),
            _ => {}
        }
    }
    out.extend(own.unwrap());
    out.extend(elements.unwrap().iter_mut().filter_map(|e| e.get_mut(GROUPS)?.as_array_mut()).flatten());
    out
}

/// The same graph's record as another model file gives it: another ID, also in the groups it retains, another digest,
/// another clock.
fn on_the_final_model() -> Value {
    let mut r = record();
    r["id"] = json!("B_gh_B_E_Ebar-0000000000000001");
    let id = r["id"].clone();
    groups_mut(&mut r).into_iter().for_each(|g| g["graph"] = id.clone());
    r["index_model"]["sha256"] = json!("f".repeat(64));
    r["exact_reduction"]["seconds"] = json!(123.0);
    r
}

fn pair(a: &Value, b: &Value) -> (PairOutcome, Value) {
    let model = load_model(&model_path()).unwrap();
    let there = compare_direct_pair(&model, a, b).unwrap();
    let back = compare_direct_pair(&model, b, a).unwrap();
    assert_eq!(there.0, back.0, "the outcome does not depend on the order");
    there
}

/// The keys of the list `name` whose status is not "equal".
fn unequal(evidence: &Value, name: &str) -> usize {
    evidence[name].as_array().unwrap().iter().filter(|k| k["status"] != "equal").count()
}

#[test]
fn what_names_the_graph_the_model_the_engine_or_the_clock_is_not_compared() {
    let (a, mut b) = (record(), on_the_final_model());
    assert_ne!(a, b);
    assert_eq!(pair(&a, &b).0, PairOutcome::Equal);
    b["gammaloop_id"] = json!("1".repeat(40));
    assert_eq!(pair(&a, &b).0, PairOutcome::Equal, "the engine is the join's check (e)");
    // every other field is compared
    for (field, value) in [
        ("loops", json!(3)),
        ("direct_option", json!("C")),
        ("external_space", json!("four_dimensional")),
        ("parameter_monomial", json!("1")),
        ("keys_before_mass_identification", Value::Null),
        ("constant_flagged_groups", json!("no_flagged_group")),
    ] {
        let mut c = on_the_final_model();
        c[field] = value;
        let (outcome, evidence) = pair(&a, &c);
        assert_eq!((outcome, &evidence["fields"]), (PairOutcome::Different, &json!([field])));
    }
    let mut c = on_the_final_model();
    c["elements"][0]["dod"] = json!(7);
    assert_eq!(pair(&a, &c).1["fields"], json!(["elements"]));
    let mut c = on_the_final_model();
    c["elements"].as_array_mut().unwrap().pop().unwrap();
    assert_eq!(pair(&a, &c).0, PairOutcome::Different, "an element that one side lacks");
}

/// A retained group names the graph of its own record, on each side by the ID there. Another name is an error, and
/// everything else of the group is compared.
#[test]
fn a_retained_group_names_its_own_record_and_is_compared_apart_from_the_name() {
    let (a, b) = (record(), on_the_final_model());
    assert_ne!(a["id"], b["id"]);
    // two groups of the graph and four of its second element
    assert_eq!(groups_mut(&mut b.clone()).len(), 6);
    let (outcome, evidence) = pair(&a, &b);
    assert_eq!(outcome, PairOutcome::Equal, "{}", evidence["fields"]);
    let mut accepted = Vec::new();
    for n in 0..6 {
        // the name of campaign A's record, of another graph, none
        for name in [Some(a["id"].clone()), Some(json!("B_gh_B_E_Ebar-0000000000000002")), Some(Value::Null), None] {
            let mut c = b.clone();
            let group = groups_mut(&mut c).swap_remove(n).as_object_mut().unwrap();
            match &name {
                Some(v) => group.insert("graph".into(), v.clone()),
                None => group.remove("graph"),
            };
            let model = load_model(&model_path()).unwrap();
            match (compare_direct_pair(&model, &a, &c), compare_direct_pair(&model, &c, &a)) {
                (Err(e), Err(_)) => assert!(format!("{e:#}").contains("retained_constant_groups"), "{e:#}"),
                other => accepted.push(format!("group {n}, {name:?}: {:?}", other.0.map(|(o, _)| o))),
            }
        }
        // what the group says of its value
        for (member, value) in [("factor", json!("2")), ("terms", json!(77)), ("mass_state", json!("another")), ("k", json!(9))] {
            let mut c = b.clone();
            let group = groups_mut(&mut c).swap_remove(n);
            assert!(group.get(member).is_some_and(|v| *v != value), "{member}");
            group[member] = value;
            let field = if n < 2 { "retained_constant_groups" } else { "elements" };
            assert_eq!(pair(&a, &c), (PairOutcome::Different, json!({"fields": [field]})), "group {n}: {member}");
        }
    }
    assert!(accepted.is_empty(), "no error: {accepted:#?}");
    // both records with the name of the other one
    let (mut x, mut y) = (a.clone(), b.clone());
    groups_mut(&mut x).into_iter().for_each(|g| g["graph"] = b["id"].clone());
    groups_mut(&mut y).into_iter().for_each(|g| g["graph"] = a["id"].clone());
    assert!(no_outcome(&x, &y).contains("retained_constant_groups"));
}

/// In every value of the record in turn the first term is doubled, or the whole value, or the value is left out on one
/// side. The first is always a difference; the others are one exactly where the value is not zero.
///
/// The poles of the graph and of its element 1 are zero by hand, though no engine run saw it. With `Y = eps^{abcm} g_a g_b
/// g_c = -6i g^m`, `W = eps^{abcd} g_a g_b g_c g_d g^m = -24i g^m` and `V`, the same with `g^m` in the middle, zero, the
/// graph's pole is a multiple of `-15i/8 g^m - 11/24 W - 31/48 V + 73/48 Y = (-15 + 88 - 73) i/8 g^m`. The constants keep
/// a multiple of `g^m`, and the values of element 0 have independent tensors.
#[test]
fn a_changed_coefficient_is_found_in_every_kind_of_list() {
    // the engine identified no mass in the graph's own keys
    let before = |mut r: Value| {
        r["keys_before_mass_identification"] = r["keys"].clone();
        r
    };
    let (a, b) = (before(record()), before(on_the_final_model()));
    let mut seen = 0;
    for (at, name, zero_pole) in [
        ("/keys", "keys", true),
        ("/keys_before_mass_identification", "keys_before_mass_identification", true),
        ("/elements/0/value", "elements[0]/value", false),
        ("/elements/0/value_before_mass_identification", "elements[0]/value_before_mass_identification", false),
        ("/elements/1/value", "elements[1]/value", true),
        ("/elements/1/value_before_mass_identification", "elements[1]/value_before_mass_identification", true),
    ] {
        let of = |same: bool| if same { (PairOutcome::Equal, 0) } else { (PairOutcome::Different, 1) };
        for n in 0..a.pointer(at).unwrap().as_array().unwrap().len() {
            let zero = zero_pole && a.pointer(at).unwrap()[n]["k"] == 1;
            for (member, list) in [("value", name.to_owned()), ("value_symbolic_colour", format!("{name}/value_symbolic_colour"))] {
                let place = format!("{at}/{n}/{member}");
                let Some(text) = a.pointer(&place).map(|t| t.as_str().unwrap()) else { continue };
                assert!(text.starts_with('('), "{place}: a sum whose first term begins with its coefficient");
                for (planted, same) in [(format!("2*{text}"), false), (format!("2*({text})"), zero)] {
                    let mut c = b.clone();
                    *c.pointer_mut(&place).unwrap() = json!(planted);
                    let (outcome, evidence) = pair(&a, &c);
                    assert_eq!((outcome, unequal(&evidence, &list)), of(same), "{place}: {}", evidence[&list]);
                    seen += 1;
                }
            }
            let mut c = b.clone();
            c.pointer_mut(at).unwrap().as_array_mut().unwrap().remove(n);
            let (outcome, evidence) = pair(&a, &c);
            assert_eq!((outcome, unequal(&evidence, name)), of(zero), "{at}/{n} left out: {}", evidence[name]);
        }
    }
    // ten values, seven of them also with the colours unreduced
    assert_eq!(seen, 34);
}

/// One zero that no engine run recognised, written with opposite signs: the pole of the graph and that of its element 1.
/// The bytes differ, the value does not; one changed coefficient makes it a value.
#[test]
fn a_zero_written_with_two_signs_is_equal_by_value() {
    let text = |at: &str| record().pointer(at).unwrap().as_str().unwrap().to_owned();
    let (x, y) = (text("/keys/1/value"), text("/elements/1/value/1/value"));
    assert!(x.starts_with("(-15𝑖/8)*") && y.starts_with("(15𝑖/8)*"), "{x}\n{y}");
    let with = |mut r: Value, text: &str| {
        r["elements"][0]["value"] = json!([{"k": 1, "r": 0, "value": text}]);
        r
    };
    let a = with(record(), &x);
    let (outcome, evidence) = pair(&a, &with(on_the_final_model(), &y));
    assert_eq!(outcome, PairOutcome::Equal, "{evidence}");
    let mut none = on_the_final_model();
    none["elements"][0]["value"] = json!([]);
    assert_eq!(pair(&a, &none).0, PairOutcome::Equal, "a side that recognised the zero has no key");
    let planted = y.replacen("11/24", "11/25", 1);
    assert_ne!(planted, y);
    assert_eq!(pair(&a, &with(on_the_final_model(), &planted)).0, PairOutcome::Different);
}

#[test]
fn a_side_without_a_value_is_undecided_and_two_empty_records_are_equal_and_zero() {
    let (a, b) = (record(), on_the_final_model());
    let empty = |mut r: Value, status: &str| {
        r["status"] = json!(status);
        r["keys"] = json!([]);
        r
    };
    assert_eq!(pair(&empty(a.clone(), "ok"), &empty(b.clone(), "ok")).0, PairOutcome::EqualZero);
    for status in ["timed_out", "refused"] {
        let (x, y) = (empty(a.clone(), status), empty(b.clone(), status));
        assert_eq!(pair(&x, &y), (PairOutcome::Undecided, json!({"status": [status, status]})));
        assert_eq!(pair(&a, &y).0, PairOutcome::Undecided);
    }
}

/// A pair that is an error on both ways, never an outcome; the text of the error.
fn no_outcome(a: &Value, b: &Value) -> String {
    let model = load_model(&model_path()).unwrap();
    assert!(compare_direct_pair(&model, b, a).is_err());
    format!("{:#}", compare_direct_pair(&model, a, b).unwrap_err())
}

/// A record whose constant was not computed is `ok` for the engine and has no value.
#[test]
fn a_record_without_its_constant_has_no_value() {
    // the keys are those that a record with this constant can have
    let with = |mut r: Value, constant: &str, keys: bool| {
        r["constant"] = json!(constant);
        let can = |k: &Value| keys && constant != "zero_convergent_root" && !(constant == "not_requested" && k["k"] == 0);
        r["keys"].as_array_mut().unwrap().retain(can);
        r
    };
    // one plant for each accepted outcome: what the two records give with a constant, and without it
    for (counts, keys, outcome) in [
        ([18, 18], true, PairOutcome::Equal),
        ([18, 18], false, PairOutcome::EqualZero),
        ([18, 17], true, PairOutcome::EqualOtherCount),
        ([18, 17], false, PairOutcome::EqualOtherCount),
    ] {
        let of = |x: &str, y: &str| {
            pair(&with(counted(record(), 0, counts[0]), x, keys), &with(counted(on_the_final_model(), 0, counts[1]), y, keys))
        };
        for constant in ["complete", "not_requested", "zero_convergent_root"] {
            let zero = outcome == PairOutcome::Equal && constant == "zero_convergent_root";
            assert_eq!(of(constant, constant).0, if zero { PairOutcome::EqualZero } else { outcome }, "{constant}");
            assert_eq!(of(constant, "incomplete"), (PairOutcome::Undecided, json!({"constant": [constant, "incomplete"]})));
        }
        assert_eq!(of("incomplete", "incomplete"), (PairOutcome::Undecided, json!({"constant": ["incomplete", "incomplete"]})));
        assert_eq!(of("complete", "not_requested").0, PairOutcome::Different, "two certificates");
    }
    // no certificate of a record: missing, of a sum over one chunk, unknown, no text; also beside one without a constant
    for (constant, name) in [
        (None, "MissingDirectField"),
        (Some(json!("partial")), "PartialClassRecord"),
        (Some(json!("done")), "UnknownCertificate"),
        (Some(json!(1)), "MissingDirectField"),
    ] {
        let plant = |mut r: Value| {
            match &constant {
                Some(c) => r["constant"] = c.clone(),
                None => drop(r.as_object_mut().unwrap().remove("constant").unwrap()),
            }
            r
        };
        for other in [plant(on_the_final_model()), on_the_final_model(), with(on_the_final_model(), "incomplete", true)] {
            let e = no_outcome(&plant(record()), &other);
            assert!(e.contains(name), "{e}");
        }
    }
}

/// The constant of a record says which keys it can have; a key beyond them is an error also if its value is zero, and
/// so is a key of another coordinate `r`.
#[test]
fn a_key_that_the_constant_of_its_record_excludes_is_an_error() {
    let key = |r: u32, k: u32| json!([{"r": r, "k": k, "value": "0"}]);
    let with = |mut r: Value, constant: &str, keys: Value| {
        (r["constant"], r["keys"]) = (json!(constant), keys);
        r
    };
    let mut accepted = Vec::new();
    for (constant, keys, name) in [
        ("not_requested", key(0, 0), "ConstantWithoutCertificate"),
        ("zero_convergent_root", key(0, 0), "ZeroConvergentRootWithKey"),
        ("zero_convergent_root", key(0, 2), "ZeroConvergentRootWithKey"),
        ("complete", key(1, 0), "InvalidDirectKey"),
        ("complete", key(1, 1), "InvalidDirectKey"),
    ] {
        let model = load_model(&model_path()).unwrap();
        let (none, bad) = (with(record(), constant, json!([])), with(on_the_final_model(), constant, keys.clone()));
        for (x, y) in [(&none, &bad), (&bad, &none), (&bad, &bad)] {
            match compare_direct_pair(&model, x, y) {
                Err(e) => assert!(format!("{e:#}").contains(name), "{e:#}"),
                Ok((outcome, _)) => accepted.push(format!("{constant}, {keys}: {outcome:?}")),
            }
        }
    }
    assert!(accepted.is_empty(), "no error: {accepted:#?}");
    // what each constant allows
    for (constant, keys) in [("not_requested", key(0, 1)), ("complete", key(0, 0)), ("complete", key(0, 1)), ("zero_convergent_root", json!([]))] {
        let (none, some) = (with(record(), constant, json!([])), with(on_the_final_model(), constant, keys.clone()));
        let zero = if keys == json!([]) { PairOutcome::EqualZero } else { PairOutcome::Equal };
        assert_eq!(pair(&none, &some).0, zero, "{constant}, {keys}");
    }
}

/// A list of keys that both records lack, or write in another form, would be compared by nobody. An element says
/// by which prescription it is subtracted, or `null`.
#[test]
fn a_record_of_another_shape_is_an_error_also_on_both_sides() {
    let plants: [(&dyn Fn(&mut Value), &str); 13] = [
        (&|r| drop(r["elements"][0].as_object_mut().unwrap().remove("prescription").unwrap()), "prescription"),
        (&|r| drop(r["elements"][1].as_object_mut().unwrap().remove("prescription").unwrap()), "prescription"),
        (&|r| drop(r["elements"][0].as_object_mut().unwrap().remove("value_before_mass_identification").unwrap()), "value_before_mass_identification is None"),
        (&|r| drop(r["elements"][1].as_object_mut().unwrap().remove("value_before_mass_identification").unwrap()), "value_before_mass_identification is None"),
        (&|r| r["keys"] = Value::Null, "keys is"),
        (&|r| drop(r.as_object_mut().unwrap().remove("keys").unwrap()), "keys is None"),
        (&|r| drop(r.as_object_mut().unwrap().remove("keys_before_mass_identification").unwrap()), "keys_before_mass_identification is None"),
        (&|r| r["keys_before_mass_identification"] = json!("a list of keys"), "keys_before_mass_identification is"),
        (&|r| r["elements"] = Value::Null, "no elements"),
        (&|r| drop(r["elements"][0].as_object_mut().unwrap().remove("value").unwrap()), "value is None"),
        // an element that a prescription subtracts has a value
        (&|r| r["elements"][0]["value"] = Value::Null, "value is"),
        (&|r| r["elements"][0]["value"] = json!("a list of keys"), "value is"),
        (&|r| drop(r["elements"][0]["value"][0].as_object_mut().unwrap().remove("value").unwrap()), "without a coordinate"),
    ];
    for (plant, about) in plants {
        let (mut a, mut b) = (record(), on_the_final_model());
        plant(&mut a);
        plant(&mut b);
        for (x, y) in [(&a, &b), (&record(), &b)] {
            let e = no_outcome(x, y);
            assert!(e.contains(about), "{about}: {e}");
        }
    }
    // the forms the engine writes: no value where nothing is subtracted, and no state before the mass identification
    for prescription in [Value::Null, json!("Unsubtracted")] {
        let plant = |mut r: Value| {
            r["elements"][0]["prescription"] = prescription.clone();
            r["elements"][0]["value"] = Value::Null;
            r["elements"][0]["value_before_mass_identification"] = Value::Null;
            r["keys_before_mass_identification"] = Value::Null;
            r
        };
        assert_eq!(pair(&plant(record()), &plant(on_the_final_model())).0, PairOutcome::Equal, "{prescription}");
    }
}

/// The record with the counter of open contractions.
fn counted(mut r: Value, finished: u64, harmless: u64) -> Value {
    r["open_contractions"] = json!({"finished": finished, "harmless": harmless});
    r
}

/// The counter `open_contractions.harmless` alone may differ, and the pair then has a name of its own.
#[test]
fn another_count_alone_is_a_state_of_its_own_and_never_equal() {
    let (a, b) = (counted(record(), 0, 18), counted(on_the_final_model(), 0, 17));
    assert_eq!(pair(&counted(record(), 0, 17), &b).0, PairOutcome::Equal, "the same count");
    let (outcome, evidence) = pair(&a, &b);
    assert_eq!((outcome, &evidence["/open_contractions/harmless"]), (PairOutcome::EqualOtherCount, &json!([18, 17])));
    assert_eq!(evidence["keys"].as_array().map(Vec::len), a["keys"].as_array().map(Vec::len), "the values were compared");
    // a value beside it: doubled in an element whose value is not zero
    let text = b["elements"][0]["value"][0]["value"].as_str().unwrap();
    let mut value = b.clone();
    value["elements"][0]["value"][0]["value"] = json!(format!("2*({text})"));
    let (outcome, evidence) = pair(&a, &value);
    assert_eq!((outcome, unequal(&evidence, "elements[0]/value")), (PairOutcome::Different, 1));
    // the field `finished`, with the counter and alone
    for harmless in [17, 18] {
        let (outcome, evidence) = pair(&a, &counted(b.clone(), 1, harmless));
        assert_eq!((outcome, evidence), (PairOutcome::Different, json!({"fields": ["open_contractions"]})));
    }
    // A block that is not the two whole numbers is an error, on one side and on both alike
    for other in [
        json!({"finished": 0}),
        json!({"harmless": 17}),
        json!({"finished": 0, "harmless": null}),
        json!({"finished": 0, "harmless": "17"}),
        json!({"finished": 0, "harmless": 17.5}),
        json!({"finished": 0, "harmless": -17}),
        json!({"finished": "0", "harmless": 17}),
        json!({"finished": null, "harmless": 17}),
        json!({"finished": -1, "harmless": 17}),
        json!({"finished": 0, "harmless": 17, "kept": 0}),
        json!([0, 17]),
        json!(17),
        json!(null),
    ] {
        let with = |mut r: Value| {
            r["open_contractions"] = other.clone();
            r
        };
        for x in [a.clone(), record(), with(record())] {
            let e = no_outcome(&x, &with(on_the_final_model()));
            assert!(e.contains("open_contractions is"), "{other}: {e}");
        }
    }
    // the whole block on one side only
    assert_eq!(pair(&a, &on_the_final_model()), (PairOutcome::Different, json!({"fields": ["open_contractions"]})));
    // any other field beside the counter
    let mut field = b.clone();
    field["loops"] = json!(3);
    assert_eq!(pair(&a, &field), (PairOutcome::Different, json!({"fields": ["loops", "open_contractions"]})));
    // the counter of an element is not this counter
    let element = |mut r: Value, n: u64| {
        r["elements"][0]["open_contractions"] = json!({"finished": 0, "harmless": n});
        r
    };
    assert_eq!(pair(&element(record(), 18), &element(on_the_final_model(), 17)).1, json!({"fields": ["elements"]}));
    // a side without a value stays undecided, and a zero with another count is not `equal_zero`
    let mut out_of_time = b.clone();
    out_of_time["status"] = json!("timed_out");
    assert_eq!(pair(&a, &out_of_time).0, PairOutcome::Undecided);
    let zero = |mut r: Value| {
        r["keys"] = json!([]);
        r
    };
    let (outcome, evidence) = pair(&zero(a), &zero(b));
    assert_eq!((outcome, &evidence["keys"]), (PairOutcome::EqualOtherCount, &json!([])));
}

/// The join reads the rule of each key by its name.
#[test]
fn the_rules_that_the_join_accepts_are_those_of_the_comparison() {
    let equal = [Verdict::ExpandedDifferenceZero, Verdict::SummedLabels, Verdict::SchemeCanonicalDifferenceZero, Verdict::ExactReductionDifferenceZero];
    assert!(equal.iter().all(|v| v.is_equal()) && !Verdict::Different.is_equal());
    assert_eq!(equal.map(Verdict::as_str), EQUALITY_RULES);
    assert_eq!(Verdict::ExactReductionDifferenceZero.as_str(), EXACT_REDUCTION);
    assert!(!EQUALITY_RULES.contains(&Verdict::Different.as_str()));
}

/// A finished direct run of `records` below `dir`.
fn finished(dir: &Path, records: &[Value]) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let path = dir.join("records.jsonl");
    let text: String = records.iter().map(|r| r.to_string() + "\n").collect();
    std::fs::write(&path, &text).unwrap();
    let begin = json!({"event": "begin", "graphs": records.len(), "lorentz_scheme": "bmhv_direct", "resume": false});
    let failed = records.iter().filter(|r| r["status"] != "ok").count();
    let end = json!({"event": "finished", "ok": records.len() - failed, "failed": failed,
        "records_sha256": sha256_hex(text.as_bytes()), "records_bytes": text.len()});
    std::fs::write(journal_path(&path), format!("{begin}\n{end}\n")).unwrap();
    dir.to_owned()
}

/// The final model of the tests of [`compare_sample`]: the model of the records with an index block, which the engine only
/// hashes, and the digest of that block.
fn final_model() -> (String, String) {
    let mut m: Value = serde_json::from_str(&std::fs::read_to_string(model_path()).unwrap()).unwrap();
    m["extensions"]["hepkit_renorm"]["index_model"] = json!({"format": "gamma5-index-model/1"});
    (m.to_string(), model_fingerprint(&m).unwrap())
}

/// [`on_the_final_model`] with the stamp of [`final_model`].
fn stamped() -> Value {
    let mut r = on_the_final_model();
    r["index_model"] = json!({"sha256": final_model().1, "state": "raw"});
    r
}

/// Below `dir` the inputs of a comparison of `pairs`, as the draw and the computation write them; the records on the final
/// model have to be there. The files of the graphs are any text here.
fn inputs(dir: &Path, pairs: &str, records_a: PathBuf, records_final: PathBuf) -> Inputs {
    let new = |name: String, text: &str| {
        let path = dir.join(name);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, text).unwrap();
        path
    };
    let (mut table, mut dots) = (String::new(), BTreeMap::new());
    for line in pairs.lines() {
        let [class, _, id] = line.split('\t').collect::<Vec<_>>()[..] else { continue };
        let dot = format!("graph [feynkit_name=\"{id}\", num_interface=\"[\\\"b\\\",\\\"a\\\"]\"]");
        new(format!("dots/{class}/{id}.dot"), &dot);
        let file = GraphFile::of(class, id, &dot);
        table += &file.line();
        dots.insert(id.to_owned(), (class.to_owned(), file.sha256));
    }
    let mut graphs = Vec::new();
    for file in records_files(&records_final).unwrap() {
        let text = std::fs::read(&file).unwrap();
        for line in String::from_utf8(text.clone()).unwrap().lines() {
            let graph = serde_json::from_str::<Value>(line).unwrap()["id"].as_str().unwrap().to_owned();
            let (class, dot) = dots.get(&graph).cloned().unwrap_or_else(|| (String::new(), sha256_hex(b"no pair names this graph")));
            let (dot_sha256_before, records_sha256) = (dot.clone(), sha256_hex(&text));
            let records = format!("{graph}/records.jsonl");
            graphs.push(ComputedGraph { class, graph, dot_sha256_before, dot_sha256_after: dot, return_code: 0, taken_over: false, earlier_calls: Vec::new(), records, records_sha256 });
        }
    }
    graphs.sort_by(|x, y| x.graph.cmp(&y.graph));
    let model = final_model().0;
    let engine_commit = record()["gammaloop_id"].as_str().unwrap().to_owned();
    let of = |text: &str| sha256_hex(text.as_bytes());
    let computation = Computation {
        format: SAMPLE_COMPUTATION_FORMAT.into(),
        tool_commit: "d".repeat(40),
        program_sha256: "e".repeat(64),
        inputs: feynkit_renorm::campaign_join::computation::Inputs {
            pairs_sha256: of(pairs),
            dots_tsv_sha256: of(&table),
            model_final_sha256: of(&model),
            settings_sha256: "5".repeat(64),
            engine_commit,
            engine_sha256: "a".repeat(64),
        },
        graphs,
    };
    new("dots/dots.tsv".into(), &table);
    Inputs {
        pairs: new("pairs.tsv".into(), pairs),
        dots: dir.join("dots"),
        computation: new("computation.json".into(), &serde_json::to_string(&computation).unwrap()),
        records_a,
        records_final,
        model_final: new("model.json".into(), &model),
        tool_commit: build_commit().to_owned(),
    }
}

/// What the comparison reads is what was computed. Every input is changed alone, and where the document of the
/// computation states it, with that document too.
#[test]
fn an_input_that_is_not_that_of_the_computation_is_an_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = (record(), stamped());
    let (ia, ib) = (a["id"].as_str().unwrap().to_owned(), b["id"].as_str().unwrap().to_owned());
    let line = format!("B_gh_B_E_Ebar\t{ia}\t{ib}\n");
    let n = std::cell::Cell::new(0);
    let world = |on_final: &Value| {
        n.set(n.get() + 1);
        let dir = tmp.path().join(n.get().to_string());
        let (ra, rb) = (finished(&dir.join("a"), &[a.clone()]), finished(&dir.join("b"), &[on_final.clone()]));
        inputs(&dir, &line, ra, rb)
    };
    let change = |i: &Inputs, plant: &dyn Fn(&mut Value)| {
        let mut c: Value = serde_json::from_slice(&std::fs::read(&i.computation).unwrap()).unwrap();
        plant(&mut c);
        std::fs::write(&i.computation, c.to_string()).unwrap();
    };
    let error = |i: &Inputs, about: &str| {
        let e = format!("{:#}", compare_sample(i).unwrap_err());
        assert!(e.contains(about), "{about}: {e}");
    };
    let i = world(&b);
    let doc = compare_sample(&i).unwrap();
    let of = |path: &Path| sha256_hex(&std::fs::read(path).unwrap());
    assert_eq!((doc.program_sha256.clone(), doc.index_model_final.clone()), (program_sha256().unwrap(), final_model().1));
    assert_eq!((&doc.pairs_sha256, &doc.dots_tsv_sha256), (&of(&i.pairs), &of(&i.dots.join("dots.tsv"))));
    assert_eq!((&doc.computation_sha256, &doc.model_final_sha256), (&of(&i.computation), &of(&i.model_final)));
    assert_eq!((doc.settings_sha256.as_str(), doc.engine_final_sha256.as_str()), (&*"5".repeat(64), &*"a".repeat(64)));
    let dot = i.dots.join(format!("B_gh_B_E_Ebar/{ib}.dot"));
    let text = std::fs::read_to_string(&dot).unwrap();
    assert_eq!((&doc.pairs[0].dot_sha256, &doc.pairs[0].dot_canonical_sha256), (&of(&dot), &sha256_hex(text.replace("[\\\"b\\\",\\\"a\\\"]", "[\\\"a\\\",\\\"b\\\"]").as_bytes())));
    // the digest of a side as the format note says it
    assert_eq!(doc.records_final_sha256, sha256_hex(of(&i.records_final.join("records.jsonl")).as_bytes()));

    // the graph's file: one more space, then with its line of the table too
    std::fs::write(&dot, text.replace("graph [", "graph  [")).unwrap();
    error(&i, "dots.tsv has");
    let table = GraphFile::of("B_gh_B_E_Ebar", &ib, &text.replace("graph [", "graph  [")).line();
    std::fs::write(i.dots.join("dots.tsv"), &table).unwrap();
    error(&i, "the table of the graph files");
    change(&i, &|c| c["inputs"]["dots_tsv_sha256"] = json!(sha256_hex(table.as_bytes())));
    error(&i, "the graph files: ");
    // the list of the pairs: the same pair of another class
    let i = world(&b);
    std::fs::write(&i.pairs, line.clone() + "\n").unwrap();
    error(&i, "class, ID, ID");
    std::fs::write(&i.pairs, line.replace(&ia, "B_gh_B_E_Ebar-0000000000000009")).unwrap();
    error(&i, "the list of the pairs");
    // the final model; a model without a block
    let i = world(&b);
    std::fs::write(&i.model_final, final_model().0 + " ").unwrap();
    error(&i, "the final model: ");
    std::fs::copy(model_path(), &i.model_final).unwrap();
    error(&i, "no index block");
    // records on another model, as campaign A's own; the state of a contracted line; no stamp
    for stamp in [record()["index_model"].clone(), json!({"sha256": final_model().1, "state": "contracted"}), json!({"sha256": final_model().1}), Value::Null] {
        let mut r = b.clone();
        r["index_model"] = stamp;
        error(&world(&r), "is of the model");
    }
    // records that the computation does not have: finished again with another clock, a file more, a file less
    let i = world(&b);
    let mut again = b.clone();
    again["exact_reduction"]["seconds"] = json!(124.0);
    finished(&i.records_final, &[again]);
    error(&i, "the records files on the final model");
    let i = world(&b);
    let mut other = b.clone();
    other["id"] = json!("B_gh_B_E_Ebar-0000000000000002");
    let id = other["id"].clone();
    groups_mut(&mut other).into_iter().for_each(|g| g["graph"] = id.clone());
    finished(&i.records_final.join("more"), &[other]);
    error(&i, "the records files on the final model");
    let i = world(&b);
    change(&i, &|c| {
        let mut g = c["graphs"][0].clone();
        (g["final"], g["records_sha256"]) = (json!("B_gh_B_E_Ebar-0000000000000002"), json!("0".repeat(64)));
        g["records"] = json!("B_gh_B_E_Ebar-0000000000000002/records.jsonl");
        c["graphs"].as_array_mut().unwrap().push(g);
    });
    error(&i, "the graph files: ");
    // the engine that the computation names is not that of the records
    let i = world(&b);
    change(&i, &|c| c["inputs"]["engine_commit"] = json!("2".repeat(40)));
    error(&i, "the engine of the records");
    // a call that did not end with 0
    let i = world(&b);
    change(&i, &|c| c["graphs"][0]["return_code"] = json!(1));
    error(&i, "JoinSampleNotComputed");
}

#[test]
fn the_drawn_pairs_are_all_answered() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = (record(), stamped());
    let (ia, ib) = (a["id"].as_str().unwrap().to_owned(), b["id"].as_str().unwrap().to_owned());
    let run = |pairs: &str, records_a: PathBuf, records_final: PathBuf| compare_sample(&inputs(tmp.path(), pairs, records_a, records_final));
    let (ra, rb) = (finished(&tmp.path().join("a"), &[a.clone()]), finished(&tmp.path().join("b"), &[b.clone()]));
    let line = format!("B_gh_B_E_Ebar\t{ia}\t{ib}\n");
    let doc = run(&line, ra.clone(), rb.clone()).unwrap();
    assert_eq!((doc.format.as_str(), doc.pairs.len()), (SAMPLE_COMPARISON_FORMAT, 1));
    assert_eq!((doc.pairs[0].outcome, doc.pairs[0].a.as_str(), doc.pairs[0].final_model.as_str()), (PairOutcome::Equal, &*ia, &*ib));
    // the digest of A's record is that of its line, by which campaign A's own list names it
    assert_eq!(doc.pairs[0].a_record_sha256.as_deref(), Some(&*sha256_hex(a.to_string().as_bytes())));
    assert_eq!((doc.engine_a.as_str(), &doc.engine_final), (a["gammaloop_id"].as_str().unwrap(), &doc.engine_a));
    let text = serde_json::to_string(&doc).unwrap();
    assert_eq!(serde_json::from_str::<SampleComparison>(&text).unwrap(), doc);

    assert_eq!(doc.other_counts, []);
    doc.check().unwrap();

    // both counts of a pair that differs in nothing else, in the order of the pairs' sides
    let (ca, cb) = (counted(a.clone(), 0, 18), counted(b.clone(), 0, 17));
    let (ra_18, rb_17) = (finished(&tmp.path().join("a_18"), &[ca]), finished(&tmp.path().join("b_17"), &[cb]));
    let doc = run(&line, ra_18, rb_17).unwrap();
    let c = OtherCount { class: "B_gh_B_E_Ebar".into(), a: ia.clone(), final_model: ib.clone(), harmless_a: 18, harmless_final: 17 };
    assert_eq!((doc.pairs[0].outcome, &doc.other_counts), (PairOutcome::EqualOtherCount, &vec![c]));
    doc.check().unwrap();
    assert_eq!(serde_json::to_value(&doc).unwrap()["pairs"][0]["outcome"], "equal_other_count");

    // a drawn graph without a record of campaign A stays in the list, undecided; one without a record on the final model
    // is not computed
    let named = |id: &str| {
        let mut r = b.clone();
        r["id"] = json!(id);
        groups_mut(&mut r).into_iter().for_each(|g| g["graph"] = json!(id));
        r
    };
    let more = format!("{line}B_gh_B_E_Ebar\tB_gh_B_E_Ebar-0000000000000007\tB_gh_B_E_Ebar-0000000000000008\n");
    let e = format!("{:#}", run(&more, ra.clone(), rb.clone()).unwrap_err());
    assert!(e.contains("the graph files: "), "{e}");
    let both = finished(&tmp.path().join("b_8"), &[b.clone(), named("B_gh_B_E_Ebar-0000000000000008")]);
    let doc = run(&more, ra.clone(), both).unwrap();
    assert_eq!(doc.pairs.iter().filter(|p| p.outcome == PairOutcome::Undecided).count(), 1);
    assert_eq!(doc.pairs.iter().filter(|p| p.a_record_sha256.is_none()).count(), 1);
    assert_eq!(doc.pairs.len(), 2);

    for (pairs, about) in [(String::new(), "no pair"), (format!("{line}{line}"), "twice"), ("one column\n".into(), "class, ID, ID")] {
        let e = format!("{:#}", run(&pairs, ra.clone(), rb.clone()).unwrap_err());
        assert!(e.contains(about), "{e}");
    }
    // an earlier record of the graph, in the same file or in another one. Two complete ones are refused by the reader;
    // a failed one beside the complete one, before or after it, by the comparison
    let mut earlier = a.clone();
    earlier["gammaloop_id"] = json!("3".repeat(40));
    let mut failed = earlier.clone();
    failed["status"] = json!("error");
    for (name, first, last, refusal) in [
        ("complete", &earlier, &a, "TwoCompleteRecords"),
        ("failed_first", &failed, &a, "more than one record of the graph"),
        ("failed_last", &a, &failed, "more than one record of the graph"),
    ] {
        let same_file = finished(&tmp.path().join(name).join("same_file"), &[first.clone(), last.clone()]);
        let folder = tmp.path().join(name).join("two_files");
        finished(&folder.join("1"), std::slice::from_ref(first));
        finished(&folder.join("2"), std::slice::from_ref(last));
        for records in [same_file, folder] {
            let e = format!("{:#}", run(&line, records, rb.clone()).unwrap_err());
            assert!(e.contains(refusal) && e.contains(&ia), "{name}: {e}");
        }
    }
    // records of two engines on one side
    let mut other = named("B_gh_B_E_Ebar-0000000000000002");
    other["gammaloop_id"] = json!("2".repeat(40));
    let two = finished(&tmp.path().join("two"), &[b, other]);
    let both = format!("{line}B_gh_B_E_Ebar\tB_gh_B_E_Ebar-0000000000000007\tB_gh_B_E_Ebar-0000000000000002\n");
    let e = format!("{:#}", run(&both, ra.clone(), two).unwrap_err());
    assert!(e.contains("not of one engine"), "{e}");
    // records without a finished journal are no records
    std::fs::remove_file(journal_path(&rb.join("records.jsonl"))).unwrap();
    assert!(run(&line, ra, rb).is_err());
}

/// The comparison of two group records reads their status: two refused records have no keys and are not equal.
#[test]
fn two_group_records_without_a_value_are_refused_not_equal() {
    let group = |status: Option<&str>| {
        // without a stamp: the model has no block for one
        let mut g = json!({"id": "B_gh_B", "key_form": "bmhv_blocks/2", "legs": [], "keys": []});
        if let Some(s) = status {
            g["status"] = json!(s);
        }
        g
    };
    let run = |a: Option<&str>, b: Option<&str>| compare_group_records(&model_path(), &group(a), &group(b), build_commit());
    for s in [None, Some("ok")] {
        assert!(run(s, s).unwrap().1, "two complete records without keys are equal zeros");
    }
    for (a, b) in [(Some("timed_out"), Some("timed_out")), (Some("ok"), Some("refused")), (Some("refused"), None)] {
        let e = format!("{:#}", run(a, b).unwrap_err());
        assert!(e.contains("RecordNotOk"), "{e}");
    }
}
