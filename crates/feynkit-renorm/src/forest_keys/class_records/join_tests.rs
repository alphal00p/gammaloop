//! The exact sum of two records of one class ([`ClassRecordSource::add_joined`]) on REAL class records of the order-1
//! run of `sm_ng` (`tests/fixtures/ng_reader/`): a record taken apart into two and added again is the record.

use std::io::Read;

use serde_json::json;

use super::*;
use crate::functional::standard_legs;
use crate::group_plan::plan3::{ClassStatus, Plan3Class};
use crate::spec::SamplingSize;
use crate::store::OrderStore;
use crate::summed_labels::{Vocabulary, canonical};
use crate::writer::{generations, index_rules::layout_options};

fn gz(path: &str) -> String {
    let raw = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(path)).expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_string(&mut text).expect("gzip");
    text
}

/// The model file of the run, written again (`tests/ng_reader_support`).
fn model_text() -> String {
    let one = Model::builtin("sm_one_family").unwrap();
    let store = OrderStore::from_json(&one, &gz("multiplet/sm_one_family_store_T2_verified.json.gz")).unwrap();
    crate::certificate::set_producer_fields(&crate::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(&one, &store, &layout_options(&one, "multiplet").unwrap(), Some(0)).unwrap();
    w.document.dumps(Some(1), false)
}

fn port() -> Model {
    let probe = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 2, margin: 0 }).unwrap();
    let minimum = crate::classes::step_sampling_minimum(&probe, 1).unwrap().minimum;
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

/// Whether two class atoms are equal. Every reading gives its summed labels fresh numbers, so the difference is taken in
/// their canonical form.
fn equal(a: &Atom, b: &Atom) -> bool {
    canonical(&(a - b), Vocabulary::Port).unwrap_or_else(|e| panic!("{e}")).is_zero()
}

/// A fingerprinter in every field of [`crate::exact::decision_fields`]: values are compared in all of them.
fn in_all_fields(port: &Model) -> Vec<Fingerprinter<'_>> {
    let fields = crate::exact::decision_fields().iter();
    fields.map(|f| Fingerprinter::new(port, f.field.clone(), 6).unwrap()).collect()
}

/// `v` in two records: of every three values, one goes to both in the parts 1/3 and 2/3, one to the first record only
/// and one to the second only.
fn apart(v: &Value) -> [Value; 2] {
    [0, 1].map(|side| {
        let (mut v, mut n) = (v.clone(), 0);
        let keys = v["keys"].as_array_mut().unwrap();
        for k in keys.iter_mut() {
            k["by_invariant"].as_array_mut().unwrap().retain_mut(|x| {
                let to = n % 3;
                n += 1;
                if to == 0 {
                    x["value"] = Value::from(format!("({}/3)*({})", side + 1, x["value"].as_str().unwrap()));
                }
                to == 0 || to == side + 1
            });
        }
        keys.retain(|k| k["by_invariant"].as_array().is_some_and(|b| !b.is_empty()));
        v
    })
}

/// The class of `source`'s record in a plan with as many graphs, or, `graphs` 0, with a proof that there is none.
fn row(source: &ClassRecordSource<'_>, class: &[String], graphs: usize) -> Plan3Class {
    let proof = json!({"route": "no-loop-vertex", "proof": {"leg": 0}});
    Plan3Class {
        id: source.header(class).unwrap().class.clone(),
        class_fields: class.to_vec(),
        ghost_number: 0,
        field_kinds: BTreeMap::new(),
        stage: None,
        legs: Vec::new(),
        graphs: Some(BTreeMap::from([(1, graphs)])),
        basis: None,
        status: Some(if graphs == 0 { ClassStatus::ProvedEmpty } else { ClassStatus::Generated }),
        proof: (graphs == 0).then_some(proof),
        refusal: None,
        before: None,
    }
}

/// The joined class of `a` and `b`, planned as they are: the source that reads the sum, and the document.
fn joined<'m>(a: &ClassRecordSource<'m>, b: &ClassRecordSource<'m>, class: &[String]) -> Result<(ClassRecordSource<'m>, Value), String> {
    let known = if a.header(class).is_some() { a } else { b };
    let rows = [a, b].map(|s| row(known, class, s.graph_count(class).unwrap_or(0)));
    let mut sums = b.without_records();
    let halves = [Half { records: a, row: &rows[0], plan_sha256: "pa" }, Half { records: b, row: &rows[1], plan_sha256: "pb" }];
    let text = sums.add_joined(class, halves).map_err(|e| e.to_string())?;
    let read = sums.records.get(class).map(|r| r.sha256.clone());
    assert!(read.is_none_or(|sha| sha == crate::group_graphs::sha256_hex(text.as_bytes())), "the document's digest");
    Ok((sums, serde_json::from_str(&text).unwrap()))
}

#[test]
fn a_record_taken_apart_is_the_sum_of_its_parts() {
    let (text, port) = (model_text(), port());
    let empty = ClassRecordSource::new(&port, &text).unwrap();
    let read = |v: &Value| {
        let mut s = empty.without_records();
        s.add(&v.to_string()).unwrap();
        s
    };
    let names: Vec<String> = port.parameter_dimensions().iter().map(|(n, _)| n.clone()).collect();
    let fields_of_values = in_all_fields(&port);
    let mut only_one_side = 0;
    for class in ["B_B", "H_Hdag", "Q_Qbar", "Q_Ubar_H"] {
        let v: Value = serde_json::from_str(&gz(&format!("ng_reader/{class}.class_record.json.gz"))).unwrap();
        let [a, b] = apart(&v);
        let (whole, a, b) = (read(&v), read(&a), read(&b));
        let fields = whole.classes()[0].clone();
        let legs = standard_legs(port.fields(), &fields).unwrap();
        let (order, want) = whole.class_atoms(&fields, &legs).unwrap();
        let values_of = |s: &ClassRecordSource<'_>| -> Vec<_> {
            let one = |fp: &Fingerprinter<'_>| s.laurent_of(&fields, fp, &names, &fp.samples(&fields, 3, 7).unwrap()).unwrap();
            fields_of_values.iter().map(one).collect()
        };
        let values = values_of(&whole);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let (sums, _) = joined(x, y, &fields).unwrap();
            let (o, have) = sums.class_atoms(&fields, &legs).unwrap();
            assert_eq!((o, have.keys().collect::<Vec<_>>()), (order, want.keys().collect::<Vec<_>>()), "{class}");
            assert!(want.iter().all(|(k, w)| equal(w, &have[k])), "{class}");
            assert_eq!(values_of(&sums), values, "{class}");
        }
        // neither part is the record
        for part in [&a, &b] {
            let (_, alone) = part.class_atoms(&fields, &legs).unwrap();
            assert!(!want.iter().all(|(k, w)| alone.get(k).is_some_and(|x| equal(w, x))), "{class}");
            assert!(values_of(part).iter().zip(&values).all(|(x, y)| x != y), "{class}");
        }
        only_one_side += usize::from(v["keys"][0]["by_invariant"].as_array().unwrap().len() > 1);
    }
    assert!(only_one_side >= 2, "values that one record alone holds");
}

#[test]
fn records_of_different_bases_or_orders_are_never_added() {
    let (text, port) = (model_text(), port());
    let empty = ClassRecordSource::new(&port, &text).unwrap();
    let mut whole = empty.without_records();
    let v: Value = serde_json::from_str(&gz("ng_reader/B_B.class_record.json.gz")).unwrap();
    let class = whole.add(&v.to_string()).unwrap();
    // the same record with a word of it changed after the reading
    let changed = |change: fn(&mut ClassRecord)| {
        let mut s = empty.without_records();
        s.add(&v.to_string()).unwrap();
        change(&mut s.records.get_mut(&class).unwrap().rec);
        joined(&whole, &s, &class).map(|_| ())
    };
    assert_eq!(changed(|_| ()), Ok(()));
    let changes: [(fn(&mut ClassRecord), &str); 5] = [
        (|r| r.basis.elements[0].name.push('x'), "one basis: false"),
        (|r| r.basis.gram[0].clear(), "one basis: false"),
        (|r| r.header.order = 3, "orders 1 and 3"),
        (|r| r.header.legs[0].state.push('x'), "the same legs: false"),
        (|r| r.header.loop_ratio.push('x'), "one loop ratio: false"),
    ];
    for (change, says) in changes {
        let e = changed(change).unwrap_err();
        assert!(e.contains("JoinRecordsDiffer: class B B") && e.contains(says), "{e}");
    }
}

/// The document says what the sum is made of, and no half is a missing file: a campaign without a record must have a
/// proof of emptiness in its plan, and one with a record the graphs that its plan counts.
#[test]
fn the_document_of_a_joined_class_states_both_halves() {
    let (text, port) = (model_text(), port());
    let empty = ClassRecordSource::new(&port, &text).unwrap();
    let v: Value = serde_json::from_str(&gz("ng_reader/B_B.class_record.json.gz")).unwrap();
    let [a, b] = apart(&v).map(|v| {
        let mut s = empty.without_records();
        s.add(&v.to_string()).unwrap();
        s
    });
    let class = a.classes()[0].clone();
    let (graphs, sha) = (a.graph_count(&class).unwrap(), |s: &ClassRecordSource<'_>| s.records[&class].sha256.clone());
    let half = |plan: &str, record: &str| json!({"weight": 1, "plan_sha256": plan, "graphs": graphs,
        "model_sha256": empty.model_file_sha256, "class_record_sha256": record});
    let (sums, doc) = joined(&a, &b, &class).unwrap();
    assert_eq!(doc["schema"], JOINED_CLASS_SCHEMA);
    assert_eq!([&doc["campaign_a"], &doc["campaign_b"]], [&half("pa", &sha(&a)), &half("pb", &sha(&b))]);
    assert_eq!(sums.graph_count(&class), Some(2 * graphs));
    // every place of the whole record once, with the texts of the parts that have it
    let places = |keys: &Value| -> BTreeMap<String, String> {
        let keys = keys.as_array().unwrap().iter();
        let all = keys.flat_map(|k| k["by_invariant"].as_array().unwrap().iter().map(move |x| (k, x)));
        let mut places = BTreeMap::new();
        for (k, x) in all {
            let place = format!("{} {} {} {} {}", k["r"], k["k"], x["j"], x["dimension_factor"], x["flavour"]);
            assert!(places.insert(place, x["value"].as_str().unwrap().to_owned()).is_none(), "a place twice");
        }
        places
    };
    let [whole, sum, of_a, of_b] = [&v["keys"], &doc["keys"], &apart(&v)[0]["keys"], &apart(&v)[1]["keys"]].map(places);
    assert!(sum.keys().eq(whole.keys()));
    for (place, value) in &sum {
        let texts: Vec<&str> = [&of_a, &of_b].into_iter().filter_map(|p| p.get(place).map(String::as_str)).collect();
        assert_eq!(*value, texts.join("+"), "{place}");
    }
    assert_eq!(doc["keys_zero"].as_array().unwrap().len(), v["keys_zero_in_sum"].as_array().unwrap().len());
    // campaign B proves the class empty: its half is the proof, and the class is read from campaign A alone
    let (sums, doc) = joined(&a, &empty, &class).unwrap();
    let proof = row(&a, &class, 0).proof.unwrap();
    let digest = crate::group_graphs::sha256_hex(&crate::index_model::canonical_json_bytes(&proof));
    let want = json!({"weight": 1, "plan_sha256": "pb", "graphs": 0, "model_sha256": empty.model_file_sha256,
        "proved_empty": proof, "proof_sha256": digest});
    assert_eq!((&doc["campaign_a"], &doc["campaign_b"]), (&half("pa", &sha(&a)), &want));
    assert!(places(&doc["keys"]) == of_a && sums.classes().is_empty());
    // a record that the plan does not count, a planned class without its record, and an empty class without a proof
    let refused = |rows: [Plan3Class; 2], b: &ClassRecordSource<'_>| {
        let halves = [Half { records: &a, row: &rows[0], plan_sha256: "pa" }, Half { records: b, row: &rows[1], plan_sha256: "pb" }];
        let e = empty.without_records().add_joined(&class, halves).unwrap_err().to_string();
        assert!(e.contains("JoinRecordsDiffer: class B B: the plan of campaign"), "{e}");
    };
    let planned = |n| row(&a, &class, n);
    refused([planned(graphs + 1), planned(graphs)], &b);
    refused([planned(graphs), planned(0)], &b);
    refused([planned(graphs), planned(graphs)], &empty);
    refused([planned(graphs), Plan3Class { proof: None, ..planned(0) }], &empty);
    refused([planned(graphs), Plan3Class { id: "G_G".into(), ..planned(graphs) }], &b);
}

/// Campaign A's values are read on the final model's file: a name in them that the two files define otherwise refuses.
#[test]
fn values_that_two_model_files_read_otherwise_are_never_added() {
    let (text, port) = (model_text(), port());
    let mut source = ClassRecordSource::new(&port, &text).unwrap();
    let class = source.add(&gz("ng_reader/B_B.class_record.json.gz")).unwrap();
    let mut other = source.without_records();
    other.records.insert(class.clone(), {
        let r = &source.records[&class];
        ReadRecord { rec: r.rec.clone(), sha256: r.sha256.clone(), words: r.words.clone() }
    });
    assert!(joined(&source, &other, &class).is_ok());
    let unused = other.couplings.map.insert("not_in_a_value".into(), Atom::num(1));
    assert!(unused.is_none() && joined(&source, &other, &class).is_ok());
    let used = other.couplings.map.get_mut("gp").expect("the values of B B have gp");
    *used = used.clone() * Atom::num(2);
    let e = joined(&source, &other, &class).map(|_| ()).unwrap_err();
    assert!(e.contains("JoinRecordsDiffer") && e.contains(r#"names: ["gp"]"#), "{e}");
}

/// Until the closing has a channel for it, a constant in either record refuses the sum by name: never the rational part
/// alone, and no sum in which the constants of the two would cancel.
#[test]
fn a_record_with_a_constant_is_never_added() {
    let (text, port) = (model_text(), port());
    let empty = ClassRecordSource::new(&port, &text).unwrap();
    let v: Value = serde_json::from_str(&gz("ng_reader/B_B.class_record.json.gz")).unwrap();
    // the record of order one as one of order three, whose values have pi^-4 more, times `factor`
    let read = |factor: &str| {
        let mut s = empty.without_records();
        let class = s.add(&v.to_string()).unwrap();
        let rec = &mut s.records.get_mut(&class).unwrap().rec;
        rec.header.order = 3;
        for iv in rec.keys.iter_mut().flat_map(|k| k.by_invariant.iter_mut()) {
            iv.value = format!("𝜋^(-4)*({factor})*({})", iv.value);
        }
        s
    };
    let (plain, plus, minus) = (read("1"), read("1+symbolica::zeta(3)"), read("1-symbolica::zeta(3)"));
    let class = plain.classes()[0].clone();
    let legs = standard_legs(port.fields(), &class).unwrap();
    // the class rule admits the constant at this key of order three: alone the record is read with it
    let atoms = |s: &ClassRecordSource<'_>| s.class_atoms(&class, &legs).unwrap().1;
    let has = |s: &ClassRecordSource<'_>| atoms(s).values().any(|a| !crate::constants::in_store(a).is_empty());
    assert_eq!([&plain, &plus, &minus].map(has), [false, true, true]);
    // two flavour words of one key and invariant, `1` with the dimension factor `N_g` and `N_g^1`, are one port
    // coefficient: opposite constants of the two are gone in the sum over the words, and are refused before it
    let opposite = |value: &str| {
        let mut s = read("1");
        let values = &mut s.records.get_mut(&class).unwrap().rec.keys[0].by_invariant;
        let [one, word] = ["1", "N_g^1"].map(|text| values.iter().position(|v| v.flavour.as_deref() == Some(text)).unwrap());
        assert_eq!(values[one].j, values[word].j);
        values[one].dimension_factor = BTreeMap::from([("N_g".to_owned(), 1)]);
        values[one].value = format!("𝜋^(-4)*symbolica::zeta(3)*({value})");
        values[word].value = format!("-𝜋^(-4)*symbolica::zeta(3)*({value})");
        s
    };
    // the value of the word, and the metric of its first term alone. The reader gives a summed label a fresh number in
    // every value, for a scalar product and for a barred or hatted momentum (a projector times the momentum), so opposite
    // values with one are zero in the canonical form only; without any the atoms cancel as they are
    let value = v["keys"][0]["by_invariant"].as_array().unwrap().iter().find(|x| x["flavour"] == "N_g^1").unwrap()["value"].as_str().unwrap();
    let metric = format!("{}*𝜋^(-2)", value.split_once("*spenso::{symmetric,linear,scalar}::dot(").unwrap().0);
    let summed = |x: &str| ["::dot(", "::pbar(", "::phat("].iter().any(|head| x.contains(head));
    assert!(summed(value) && !summed(&metric) && metric.contains("::gbar("), "{metric}");
    let [contracted, cancelling] = [value, &metric].map(opposite);
    assert_eq!([&contracted, &cancelling].map(has), [true, false], "the constants cancel in the class atom");
    assert!(equal(&atoms(&contracted)[&(0, 1)], &Atom::Zero), "the opposite values with a contraction are zero");
    // a class of one campaign only is refused too
    assert!(joined(&plain, &plain, &class).is_ok() && joined(&plain, &empty, &class).is_ok());
    for (a, b) in [(&plus, &plain), (&plain, &plus), (&plus, &minus), (&plus, &empty), (&empty, &plus), (&cancelling, &plain), (&cancelling, &empty), (&contracted, &plain)] {
        let e = joined(a, b, &class).map(|_| ()).unwrap_err();
        assert!(e.contains("ConstantChannelClosingOwed: class B B, key (0, 1)") && e.contains("the constant zeta3"), "{e}");
    }
}

