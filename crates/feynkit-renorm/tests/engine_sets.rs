//! The reader of record sets as the engine writes them
//! ([`feynkit_renorm::engine_sets`]), on the frozen forest records of two
//! classes (`forest_records/records_sample.json.gz`) rewritten in the
//! engine's layout (`model_<digest>.json`, `sets/<hash>/records.jsonl`,
//! `sets/<hash>/dots/<id>.dot`): the class data equal the forest route's on
//! samples; graphs with an inserted vertex are read in the units of the order;
//! every record the reader cannot use is refused by its id, never skipped.

mod matching_support;

use std::{collections::BTreeMap, path::PathBuf};

use feynkit_renorm::{
    engine_sets::{EngineSets, read_engine_sets},
    exact::PrimeField,
    fingerprint::ISign,
    forest_keys::RecordSource,
    laurent_data::LaurentSource,
    matching::OrderContext,
    spec::Model,
};
use matching_support::{json, oracle_basis};

type Bundle = BTreeMap<String, BTreeMap<String, String>>;

const CLASSES: [&str; 2] = ["B_B", "G_Q_Qbar"];

fn sample() -> (String, Bundle) {
    let doc = json("forest_records/records_sample.json.gz");
    let model = doc["model_json"].as_str().unwrap().to_owned();
    let bundle = doc["classes"]
        .as_object()
        .unwrap()
        .iter()
        .filter(|(c, _)| CLASSES.contains(&c.as_str()))
        .map(|(c, files)| {
            (
                c.clone(),
                files
                    .as_object()
                    .unwrap()
                    .iter()
                    .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
                    .collect(),
            )
        })
        .collect();
    (model, bundle)
}

/// One forest record in the engine's layout: (id, record, dot). A leg the
/// forest record gives with flow `source` (the antiparticle leg of a fermion
/// pair: the edge's particle `Q1`, the class's `Q1~`) is written as the
/// engine writes it: an outgoing external edge `v0 -> ext<k>` (state
/// `outgoing`) of the edge's particle, the record's leg with that particle
/// and flow `source`.
fn engine_record(class: &str, file: &str, text: &str) -> (String, serde_json::Value, String) {
    let r: serde_json::Value = serde_json::from_str(text).unwrap();
    let id = format!("{class}-{}", file.trim_end_matches(".json"));
    let mut keys = Vec::new();
    for (k, v) in r["keys"].as_object().unwrap() {
        let (a, b) = k.split_once(',').unwrap();
        keys.push(serde_json::json!({"r": a.parse::<i64>().unwrap(), "k": b.parse::<i64>().unwrap(), "value": v}));
    }
    let mut legs = Vec::new();
    let mut dot = format!("digraph feynkit {{\n  graph [feynkit_name=\"{id}\"];\n");
    for l in r["legs"].as_array().unwrap() {
        let p = l["particle"].as_str().unwrap();
        let index = l["leg"].as_u64().unwrap();
        let incoming = l["flow"] == "sink";
        let state = if incoming { "incoming" } else { "outgoing" };
        let ext = serde_json::json!({"name": format!("ext{index}"), "index": index, "state": state, "connection": index}).to_string();
        let ends = if incoming {
            format!("ext{index} -> v0")
        } else {
            format!("v0 -> ext{index}")
        };
        dot.push_str(&format!(
            "  {ends} [id={}, particle_id=1, pdg=1, particle=\"{p}\", directed=false, external=\"{}\", is_dummy=false, numerator=\"1\"];\n",
            l["edge"],
            ext.replace('"', "\\\"")
        ));
        legs.push(serde_json::json!({"edge": l["edge"], "flow": l["flow"], "hedge": l["hedge"], "momentum": l["momentum"], "particle": p}));
    }
    dot.push_str("  v0 -> v0 [id=99, particle=\"B\", external=\"null\"];\n}\n");
    let rec = serde_json::json!({
        "schema": "gammaloop.renormalize.record/1",
        "id": id,
        "status": r["status"],
        "gammaloop_id": "gl-test",
        "loops": r["loops"],
        "keys": keys,
        "legs": legs,
        "checks": {"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false},
        "key_form": "bmhv_canonical/1",
        "lorentz_scheme": "bmhv",
        "symbolic_couplings": true,
        "record_level": "elements",
        "depth_margin": 0,
    });
    (id, rec, dot)
}

/// The engine records of the sample.
fn engine_records(bundle: &Bundle) -> Vec<(String, serde_json::Value, String)> {
    let mut out = Vec::new();
    for (class, files) in bundle {
        for (f, t) in files {
            if f != "graphs.json" {
                out.push(engine_record(class, f, t));
            }
        }
    }
    out
}

/// Writes a work directory (two sets) under the target directory.
fn work_dir(name: &str, model_json: &str, recs: &[(String, serde_json::Value, String)]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("engine_sets_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("model_0000000000000000.json"), model_json).unwrap();
    for (n, chunk) in recs.chunks(recs.len().div_ceil(2).max(1)).enumerate() {
        let set = dir.join(format!("sets/s{n}"));
        std::fs::create_dir_all(set.join("dots")).unwrap();
        let mut lines = String::new();
        for (id, rec, dot) in chunk {
            lines.push_str(&rec.to_string());
            lines.push('\n');
            std::fs::write(set.join(format!("dots/{id}.dot")), dot).unwrap();
        }
        std::fs::write(set.join("records.jsonl"), lines).unwrap();
        // a tagged run's journal: its `begin` line
        std::fs::write(set.join("records.jsonl.journal"), "{\"event\":\"begin\"}\n").unwrap();
    }
    dir
}

fn read(
    name: &str,
    model_json: &str,
    recs: &[(String, serde_json::Value, String)],
    order: u32,
) -> Result<EngineSets, String> {
    read_engine_sets(&[work_dir(name, model_json, recs)], order).map_err(|e| e.to_string())
}

fn context(model: &Model) -> OrderContext<'_> {
    let q = oracle_basis(model, "bases/sm_one_family_counterterm_Q.json.gz");
    OrderContext::new(model, 1, q, None, None).unwrap()
}

/// The coefficients `(r, k) -> values` of a class's data at the parameter point.
fn values(
    src: &dyn LaurentSource,
    ctx: &OrderContext,
    class: &[String],
) -> Result<BTreeMap<(i32, i32), Vec<u64>>, String> {
    let field = PrimeField::standard();
    let fp = ctx.fingerprinter(&field, 6, ISign::Plus).unwrap();
    let names = ctx.space.names().to_vec();
    let smp = fp.samples(class, 2, 19).unwrap();
    let pl = src
        .laurent(class, &fp, &names, &smp)
        .map_err(|e| e.to_string())?;
    let point: Vec<u64> = names.iter().map(|n| fp.scalar_value(n).unwrap()).collect();
    let lau = pl.at(&point).unwrap();
    let channels = lau.admitted_channels().map_err(|e| e.to_string())?;
    Ok(channels[0]
        .1
        .iter()
        .map(|(k, v)| (*k, v.clone()))
        .filter(|(_, v)| v.iter().any(|x| *x != 0))
        .collect())
}

fn fields(c: &str) -> Vec<String> {
    match c {
        "B_B" => vec!["B".into(), "B".into()],
        _ => vec!["G".into(), "Q".into(), "Qbar".into()],
    }
}

/// The engine layout of the frozen records reads to the same class data as
/// the forest route (order 1), with the records' ids, key forms and loop
/// counts; at order 2 the same one-loop graphs, each key times an inserted
/// coupling `i (16 pi^2)^-1`, are the same data in the units of order 2
/// (`(16 pi^2) (-i)` times `i (16 pi^2)^-1` is one); without the `i` they
/// differ (by `-i`), without the loop factor they are refused (`pi` left).
#[test]
fn the_engine_layout_reads_to_the_forest_routes_class_data() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    let recs = engine_records(&bundle);
    let sets = read("same", &model_json, &recs, 1).unwrap();
    assert_eq!(sets.records(), recs.len());
    assert_eq!(
        sets.key_forms,
        BTreeMap::from([("bmhv_canonical/1".to_owned(), recs.len())])
    );
    let forest = RecordSource::from_bundle(&model, &model_json, bundle.clone()).unwrap();
    let engine = sets.source(&model, &sets.model_json).unwrap();
    assert!(engine.absent_c12().is_some());
    for c in CLASSES {
        let class = fields(c);
        assert_eq!(sets.classes[&class].ids.len(), bundle[c].len() - 1, "{c}");
        let want = values(&forest, &ctx, &class).unwrap();
        assert!(!want.is_empty(), "{c}: the forest route's data are zero");
        assert_eq!(values(&engine, &ctx, &class).unwrap(), want, "{c}");
    }
    // order 2: one-loop graphs with an inserted coupling `GC_INS = i (16 pi^2)^-1` (the writer's form: the
    // loop factor inside the coupling's expression) multiplying every key
    let with_coupling = |expr: &str| -> String {
        let mut doc: serde_json::Value = serde_json::from_str(&model_json).unwrap();
        doc["couplings"].as_array_mut().unwrap().push(
            serde_json::json!({"name": "GC_INS", "expression": expr, "orders": [], "value": null}),
        );
        doc.to_string()
    };
    let inserted: Vec<(String, serde_json::Value, String)> = recs
        .iter()
        .map(|(id, r, d)| {
            let mut r = r.clone();
            for k in r["keys"].as_array_mut().unwrap() {
                let v = k["value"].as_str().unwrap().to_owned();
                k["value"] = serde_json::json!(format!("({v})*UFO::{{}}::GC_INS"));
            }
            (id.clone(), r, d.clone())
        })
        .collect();
    let two = read(
        "order2",
        &with_coupling("(1/16)*1𝑖*(pi)^(-2)"),
        &inserted,
        2,
    )
    .unwrap();
    // the public constructor does not bypass the admission: a bundle of order-2 records handed to
    // RecordSource::from_bundle is refused when read, by name
    let mut unchecked = RecordSource::from_bundle(&model, &two.model_json, two.bundle().clone())
        .unwrap()
        .with_loop_ratio(feynkit_renorm::engine_sets::ENGINE_LOOP_RATIO)
        .unwrap();
    unchecked.accept_absent_c12(feynkit_renorm::engine_sets::ABSENT_C12);
    let err = values(&unchecked, &ctx, &fields(CLASSES[0])).unwrap_err();
    assert!(
        err.contains("order 2: a record of order >= 2 is read only from admitted engine sets"),
        "{err}"
    );
    // at order 2 the sets are never read without the completeness of their classes against their
    // enumeration (these synthetic graphs have none): refused by name; the translation itself is
    // checked through the source without that check
    let err = match two.source(&model, &two.model_json) {
        Ok(_) => panic!("order-2 sets read without their completeness"),
        Err(e) => e.to_string(),
    };
    assert!(
        err.contains("engine sets of order 2: the completeness of the class(es) B B")
            && err.contains("is not checked"),
        "{err}"
    );
    let src = two
        .source_without_completeness(&model, &two.model_json)
        .unwrap();
    for c in CLASSES {
        let class = fields(c);
        assert_eq!(
            values(&src, &ctx, &class).unwrap(),
            values(&forest, &ctx, &class).unwrap(),
            "{c} at order 2"
        );
    }
    // the same coupling written with a Laurent block of one eps^0 term: read as that term; with a
    // non-zero eps^-1 term: refused by name (not substitutable after the pole part); the expression
    // is written equal to the block (the model admission refuses a block that disagrees with it)
    let block = |terms: serde_json::Value| -> String {
        let mut doc: serde_json::Value = serde_json::from_str(&model_json).unwrap();
        let expression = terms
            .as_object()
            .unwrap()
            .iter()
            .map(|(k, t)| format!("({})*eps^({k})", t.as_str().unwrap()))
            .collect::<Vec<_>>()
            .join("+");
        doc["couplings"]
            .as_array_mut()
            .unwrap()
            .push(serde_json::json!({
            "name": "GC_INS", "expression": expression, "orders": [], "value": null,
            "laurent": {"variable": "eps", "terms": terms}}));
        doc.to_string()
    };
    let lau = read(
        "order2_laurent",
        &block(serde_json::json!({"0": "(1/16)*1𝑖*(pi)^(-2)", "-1": "0"})),
        &inserted,
        2,
    )
    .unwrap();
    assert_eq!(
        values(
            &lau.source_without_completeness(&model, &lau.model_json)
                .unwrap(),
            &ctx,
            &fields("B_B")
        )
        .unwrap(),
        values(&forest, &ctx, &fields("B_B")).unwrap()
    );
    let pole = read(
        "order2_pole",
        &block(serde_json::json!({"0": "(1/16)*1𝑖*(pi)^(-2)", "-1": "1𝑖*(pi)^(-2)"})),
        &inserted,
        2,
    )
    .unwrap();
    let err = values(
        &pole
            .source_without_completeness(&model, &pole.model_json)
            .unwrap(),
        &ctx,
        &fields("B_B"),
    )
    .unwrap_err();
    assert!(
        err.contains("GC_INS has Laurent terms eps^[\"-1\"]"),
        "{err}"
    );
    // controls: the coupling without its i (data times -i: different); without its loop factor (pi left:
    // refused with the record's id); the keys without the coupling at order 2 (pi left: refused)
    let class = fields("B_B");
    let no_i = read(
        "order2_no_i",
        &with_coupling("(1/16)*(pi)^(-2)"),
        &inserted,
        2,
    )
    .unwrap();
    assert_ne!(
        values(
            &no_i
                .source_without_completeness(&model, &no_i.model_json)
                .unwrap(),
            &ctx,
            &class
        )
        .unwrap(),
        values(&forest, &ctx, &class).unwrap()
    );
    for (name, model_text, rs) in [
        ("order2_no_factor", with_coupling("1𝑖"), &inserted),
        ("order2_no_coupling", model_json.clone(), &recs),
    ] {
        let sets = read(name, &model_text, rs, 2).unwrap();
        let err = values(
            &sets
                .source_without_completeness(&model, &sets.model_json)
                .unwrap(),
            &ctx,
            &class,
        )
        .unwrap_err();
        assert!(
            err.contains("pi left") && err.contains("(record B_B-"),
            "{name}: {err}"
        );
    }
}

fn refused(
    name: &str,
    model_json: &str,
    recs: &[(String, serde_json::Value, String)],
    order: u32,
    id: &str,
    why: &str,
) {
    let err = read(name, model_json, recs, order).unwrap_err();
    assert!(
        err.contains(&format!("{id}: ")) && err.contains(why),
        "{why}: {err}"
    );
}

/// Every record the reader cannot use is refused by its id and the reason,
/// never skipped: a status other than `ok`, a raised or missing engine check,
/// a key form it does not know, a key listed twice, a loop count above the
/// order, a leg whose particle disagrees with the graph's edge, a run field
/// of another run, another schema, a leg whose flow is not the graph's
/// direction, an external stub on the wrong side of its edge, an external
/// state other than incoming or outgoing, a graph without its record, a record
/// without its graph, two different records of one id; a key that does not
/// translate refuses the class with the record's id. Two work directories
/// with different model files are refused.
#[test]
fn the_engine_set_reader_refuses_by_record() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    let recs = engine_records(&bundle);
    let id = recs[0].0.clone();
    let edit = |f: &dyn Fn(&mut serde_json::Value)| {
        let mut out = recs.clone();
        f(&mut out[0].1);
        out
    };
    let r = edit(&|r| {
        r["status"] = serde_json::json!("refused");
        r["refusal"] = serde_json::json!("planted");
    });
    refused(
        "status",
        &model_json,
        &r,
        1,
        &id,
        "status \"refused\" (\"planted\")",
    );
    let r = edit(&|r| r["checks"]["logarithm"] = serde_json::json!(true));
    refused(
        "log",
        &model_json,
        &r,
        1,
        &id,
        "flags the pole keys with logarithm",
    );
    // C9: `auxiliary_mass` (alone or with `logarithm`) is read (its keys are split when the class is
    // read); beside any other flag it is refused at read
    let r = edit(&|r| {
        r["checks"]["auxiliary_mass"] = serde_json::json!(true);
        r["checks"]["master_constant"] = serde_json::json!(true);
    });
    refused(
        "aux_const",
        &model_json,
        &r,
        1,
        &id,
        "flags the pole keys with auxiliary_mass, master_constant",
    );
    let r = edit(&|r| {
        r["checks"]["auxiliary_mass"] = serde_json::json!(true);
        r["checks"]["logarithm"] = serde_json::json!(true);
    });
    let sets = read("aux_log", &model_json, &r, 1).unwrap();
    assert_eq!(sets.records(), recs.len());
    let r = edit(&|r| {
        r["checks"].as_object_mut().unwrap().remove("float");
    });
    refused(
        "float",
        &model_json,
        &r,
        1,
        &id,
        "engine check float missing",
    );
    let r = edit(&|r| r["key_form"] = serde_json::json!("other/9"));
    refused("form", &model_json, &r, 1, &id, "key form \"other/9\"");
    let r = edit(&|r| {
        let k = r["keys"][0].clone();
        r["keys"].as_array_mut().unwrap().push(k);
    });
    refused("twice", &model_json, &r, 1, &id, "twice");
    let r = edit(&|r| r["loops"] = serde_json::json!(2));
    refused("loops", &model_json, &r, 1, &id, "loop count 2 at order 1");
    let r = edit(&|r| r["legs"][0]["particle"] = serde_json::json!("W1"));
    refused(
        "leg",
        &model_json,
        &r,
        1,
        &id,
        "particle of the graph's edge",
    );
    let r = edit(&|r| r["lorentz_scheme"] = serde_json::json!("naive"));
    refused(
        "scheme",
        &model_json,
        &r,
        1,
        &id,
        "run field lorentz_scheme",
    );
    let r = edit(&|r| r["schema"] = serde_json::json!("other/1"));
    refused("schema", &model_json, &r, 1, &id, "schema");
    // the outgoing leg of `G Q Qbar` (the engine's layout: `v0 -> ext2`, state
    // `outgoing`, the edge's particle `Q1`, flow `source`): its flow must be
    // the graph's direction, its stub the edge's target, its state one of the two
    let k = recs
        .iter()
        .position(|(i, _, _)| i.starts_with("G_Q_Qbar"))
        .unwrap();
    let qid = recs[k].0.clone();
    let out_leg = recs[k].1["legs"]
        .as_array()
        .unwrap()
        .iter()
        .position(|l| l["flow"] == "source")
        .unwrap();
    assert!(recs[k].2.contains("v0 -> ext2"), "{}", recs[k].2);
    let mut r = recs.clone();
    r[k].1["legs"][out_leg]["flow"] = serde_json::json!("sink");
    refused("flow_out", &model_json, &r, 1, &qid, "is outgoing");
    let mut r = recs.clone();
    r[k].1["legs"][0]["flow"] = serde_json::json!("source");
    refused("flow_in", &model_json, &r, 1, &qid, "is incoming");
    let mut r = recs.clone();
    r[k].2 = r[k].2.replace("v0 -> ext2", "ext2 -> v0");
    refused(
        "stub",
        &model_json,
        &r,
        1,
        &qid,
        "(the stub ext2 must be its target)",
    );
    let mut r = recs.clone();
    r[k].2 = r[k].2.replace("outgoing", "sideways");
    refused(
        "state",
        &model_json,
        &r,
        1,
        &qid,
        "in state \"sideways\" (incoming or outgoing)",
    );
    let mut r = recs.clone();
    r[0].1["id"] = serde_json::json!("elsewhere");
    refused(
        "no_record",
        &model_json,
        &r,
        1,
        &id,
        "a graph without its record",
    );
    let err = read("no_record2", &model_json, &r, 1).unwrap_err();
    assert!(
        err.contains("elsewhere: a record without its graph"),
        "{err}"
    );
    // two different records of one id (the second set holds a changed copy)
    let mut r = recs.clone();
    let mut copy = r[0].clone();
    copy.1["loops"] = serde_json::json!(1);
    copy.1["keys"] = serde_json::json!([]);
    r.push(copy);
    refused("dup", &model_json, &r, 1, &id, "two different records");
    // a key that does not translate: the class is refused with the record's id
    let r = edit(&|r| r["keys"][0]["value"] = serde_json::json!("UFO::{}::not_a_coupling*𝜋^(-2)"));
    let sets = read("translate", &model_json, &r, 1).unwrap();
    let src = sets.source(&model, &sets.model_json).unwrap();
    let class = fields(id.split('-').next().unwrap());
    let err = values(&src, &ctx, &class).unwrap_err();
    assert!(err.contains(&format!("(record {id})")), "{err}");
    // two directories with different model files
    let a = work_dir("model_a", &model_json, &recs);
    let b = work_dir("model_b", &format!("{model_json} "), &recs);
    let err = read_engine_sets(&[a, b], 1).unwrap_err().to_string();
    assert!(err.contains("model files differ"), "{err}");
}

/// Records are read only with the loop's own insertion model of their order
/// or one equal to it by value: a set whose model file differs from the
/// loop's by one deleted vertex rule is refused by name, both sha256 named;
/// the same set with its own model, or with a byte-different file of the
/// same value, is read.
#[test]
fn records_of_another_model_than_the_loops_own_are_refused() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let recs = engine_records(&bundle);
    let sets = read("own_model", &model_json, &recs, 1).unwrap();
    assert!(sets.source(&model, &model_json).is_ok());
    let mut doc: serde_json::Value = serde_json::from_str(&model_json).unwrap();
    let rules = doc["vertex_rules"].as_array_mut().unwrap();
    assert!(!rules.is_empty());
    rules.remove(0);
    let own = doc.to_string();
    let err = sets
        .source(&model, &own)
        .err()
        .expect("refused")
        .to_string();
    assert!(
        err.contains("not the same model by value as the loop's own insertion model")
            && err.contains(&sets.model_sha256)
            && err.contains("only in the records' model"),
        "{err}"
    );
    // a copy of the records' model that differs by one byte (white space) is another file but
    // the same model by value: read, with the equivalence recorded
    let eq =
        feynkit_renorm::order_loop::records_of_own_model(&format!("{model_json} "), &model_json)
            .unwrap();
    assert!(!eq.identical && eq.groups > 0 && eq.rules_own == eq.rules_records);
    assert!(sets.source(&model, &format!("{model_json} ")).is_ok());
}

/// A class whose records are of two orders (one record of order 2 among records
/// of order 1) handed to the public constructor is refused by the record
/// source: a record of order 2 is read only from admitted engine sets (inside
/// admitted sets every record carries the sets' order, and records of different
/// orders stay refused); control: the unchanged class is read.
#[test]
fn a_class_with_records_of_two_orders_is_refused() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    let class = fields("B_B");
    let src = RecordSource::from_bundle(&model, &model_json, bundle.clone()).unwrap();
    assert!(values(&src, &ctx, &class).is_ok());
    let mut mixed = bundle;
    let files = mixed.get_mut("B_B").unwrap();
    let f = files
        .keys()
        .find(|f| f.as_str() != "graphs.json")
        .unwrap()
        .clone();
    let mut r: serde_json::Value = serde_json::from_str(&files[&f]).unwrap();
    // a graph of two loops at order 2: its keys carry one more loop factor i (16 pi^2)^-1
    r["loops"] = serde_json::json!(2);
    r["order"] = serde_json::json!(2);
    for (_, v) in r["keys"].as_object_mut().unwrap().iter_mut() {
        *v = serde_json::json!(format!("({})*(1/16)*1𝑖*𝜋^(-2)", v.as_str().unwrap()));
    }
    files.insert(f, r.to_string());
    let src = RecordSource::from_bundle(&model, &model_json, mixed).unwrap();
    let err = values(&src, &ctx, &class).unwrap_err();
    assert!(
        err.contains("order 2: a record of order >= 2 is read only from admitted engine sets"),
        "{err}"
    );
}

/// The sets of a work directory are read as ONE load whose scheme is read from EVERY set's journal (its `begin` line)
/// before any record. A set whose journal has no readable `begin` line is refused `SchemeUndeclared` (each form: no
/// journal, 0 bytes, a torn or unparseable first line, a first line that is not `begin`, a `begin` naming an unknown
/// scheme); a direct set beside a tagged one is `MixedSchemeLoad`; a set with neither a records file nor a journal
/// holds no run and is skipped, as before.
#[test]
fn the_sets_are_read_through_their_journals() {
    let (model_json, bundle) = sample();
    let recs = engine_records(&bundle);
    let journal = |dir: &PathBuf| dir.join("sets/s1/records.jsonl.journal");
    for (form, bytes) in [
        ("no journal", None),
        ("a 0-byte journal", Some("")),
        ("a torn first line", Some("{\"event\":\"beg")),
        ("an unparseable first line", Some("not json\n{\"event\":\"begin\"}\n")),
        ("a first line that is not begin", Some("{\"event\":\"started\",\"id\":\"g\",\"attempt\":1}\n")),
        ("a begin naming an unknown scheme", Some("{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv\"}\n")),
    ] {
        let dir = work_dir(&format!("journal_{}", form.replace(' ', "_")), &model_json, &recs);
        match bytes {
            None => std::fs::remove_file(journal(&dir)).unwrap(),
            Some(text) => std::fs::write(journal(&dir), text).unwrap(),
        }
        let err = read_engine_sets(&[dir], 1).unwrap_err().to_string();
        assert!(err.contains("REFUSED SchemeUndeclared"), "{form}: {err}");
    }
    let dir = work_dir("journal_mixed", &model_json, &recs);
    std::fs::write(journal(&dir), "{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv_direct\"}\n").unwrap();
    let err = read_engine_sets(&[dir], 1).unwrap_err().to_string();
    assert!(err.contains("REFUSED MixedSchemeLoad"), "{err}");
    let dir = work_dir("journal_empty_set", &model_json, &recs);
    std::fs::create_dir_all(dir.join("sets/s2/dots")).unwrap();
    read_engine_sets(&[dir], 1).expect("a set without a run is skipped");
}
