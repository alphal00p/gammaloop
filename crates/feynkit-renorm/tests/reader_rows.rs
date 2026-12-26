//! The reverse map's rows checked in the ONE model reader: `ForestCouplings::from_model_json` runs
//! `reverse_map::check_rows` with its port FIRST and refuses a file with any finding by the name `ReverseMapRow`
//! (`forest_keys::REVERSE_MAP_ROW`), the number of findings and the first one word for word.
//!
//! - The plant (a run model whose `parameter` row `m2` targets the other declared parameter `lambda`) is refused by
//!   that name on each of the three construction paths: `RecordSource` (`with_files`, through
//!   `RecordSource::from_bundle`), `ClassRecordSource::new`, and C10's admitted bundle (`EngineSets::source`, then
//!   `RecordSource::from_admitted_bundle`).
//! - A wrong-factor coupling (`g_s -> [coupling, W]`) passes the file alone and is refused by the reader: the reader
//!   always has a port, so the port check runs.
//! - One plant per check of the file alone on (the flavour-matrix entries and the renormalisation parameters of the
//!   internal-parameter form), each refused by the new name with its finding's text.
//! - Controls: the run model (the tracked fixture `multiplet/sm1f_multiplet_exact_rank.json.gz`, sha256 asserted) on
//!   the `RecordSource` and `ClassRecordSource::new` paths; the order-1 sample model of the engine sets
//!   (`forest_records/records_sample.json.gz`) on the `RecordSource` path; the written three-family model
//!   (`written/sm_bmhv.json.gz`, matrix entries) and the internal-parameter form (`orders/writer_parameters_one_family
//!   .json.gz`, coefficients) through the reader.
//!

mod matching_support;

use std::{collections::BTreeMap, path::PathBuf};

use feynkit_renorm::{
    engine_sets::{EngineSets, read_engine_sets},
    forest_keys::{ForestCouplings, KeyError, REVERSE_MAP_ROW, RecordSource, class_records::ClassRecordSource},
    group_graphs::sha256_hex,
    reverse_map::check_rows,
    spec::Model,
};
use matching_support::{fixtures, json};
use serde_json::{Value, json};

type Bundle = BTreeMap<String, BTreeMap<String, String>>;

const RUN_MODEL_829: &str = "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae";

/// A gzip fixture's text, its sha256 asserted when given.
fn fixture_text(rel: &str, sha: Option<&str>) -> String {
    use std::io::Read;
    let raw = std::fs::read(fixtures().join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_string(&mut text).expect("gzip");
    if let Some(sha) = sha {
        assert_eq!(sha256_hex(text.as_bytes()), sha, "{rel}");
    }
    text
}

/// The run model.
fn run_model_829() -> String {
    fixture_text("multiplet/sm1f_multiplet_exact_rank.json.gz", Some(RUN_MODEL_829))
}

/// The model file `text` with `edit` applied to its JSON.
fn edited(text: &str, edit: impl FnOnce(&mut Value)) -> String {
    let mut v: Value = serde_json::from_str(text).expect("JSON");
    edit(&mut v);
    serde_json::to_string(&v).expect("JSON")
}

/// The reverse map's table of parameters.
fn rows(v: &mut Value) -> &mut serde_json::Map<String, Value> {
    v.pointer_mut("/extensions/hepkit_renorm/reverse_map/parameters").and_then(Value::as_object_mut).expect("the table")
}

/// The declared parameter `name`.
fn declared<'v>(v: &'v mut Value, name: &str) -> &'v mut Value {
    v["parameters"].as_array_mut().expect("parameters").iter_mut().find(|p| p["name"] == name).unwrap_or_else(|| panic!("{name}"))
}

/// The plant: the `parameter` row `m2` targets the other declared parameter `lambda`.
fn r137(text: &str) -> String {
    edited(text, |v| {
        rows(v).insert("m2".into(), json!(["parameter", "lambda"]));
    })
}

/// Asserts the reader's refusal `e` is `ReverseMapRow`, its first finding containing `want`; returns its text.
fn refused_by_rows(what: &str, e: Option<KeyError>, want: &str) -> String {
    let e = e.unwrap_or_else(|| panic!("{what}: accepted"));
    let text = e.to_string();
    println!("READER ROWS {what}: {text}");
    match &e {
        KeyError::ReverseMapRow { count, first } => {
            assert!(*count >= 1, "{what}: {text}");
            assert!(first.contains(want), "{what}: the first finding {first:?} lacks {want:?}");
        }
        other => panic!("{what}: refused by another name: {other}"),
    }
    assert!(text.starts_with(&format!("{REVERSE_MAP_ROW}: ")), "{what}: {text}");
    text
}

/// The order-1 sample of the engine sets' tests: the records' model and the bundle of two classes.
fn sample() -> (String, Bundle) {
    let doc = json("forest_records/records_sample.json.gz");
    let model = doc["model_json"].as_str().expect("model_json").to_owned();
    let bundle = doc["classes"]
        .as_object()
        .expect("classes")
        .iter()
        .filter(|(c, _)| ["B_B", "G_Q_Qbar"].contains(&c.as_str()))
        .map(|(c, files)| {
            let files = files.as_object().expect("files").iter().map(|(f, t)| (f.clone(), t.as_str().expect("text").to_owned())).collect();
            (c.clone(), files)
        })
        .collect();
    (model, bundle)
}

/// The engine sets (order 1) of the sample's records, written in the engine's layout (as `tests/engine_sets.rs` writes
/// them) with the records' model `model_json`.
fn engine_sets(name: &str, model_json: &str, bundle: &Bundle) -> EngineSets {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("reader_rows_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("sets/s0/dots")).expect("dir");
    std::fs::write(dir.join("model_0000000000000000.json"), model_json).expect("model");
    let mut lines = String::new();
    for (class, files) in bundle {
        for (f, t) in files.iter().filter(|(f, _)| *f != "graphs.json") {
            let r: Value = serde_json::from_str(t).expect("record");
            let id = format!("{class}-{}", f.trim_end_matches(".json"));
            let keys: Vec<Value> = r["keys"]
                .as_object()
                .expect("keys")
                .iter()
                .map(|(k, v)| {
                    let (a, b) = k.split_once(',').expect("r,k");
                    json!({"r": a.parse::<i64>().expect("r"), "k": b.parse::<i64>().expect("k"), "value": v})
                })
                .collect();
            let mut legs = Vec::new();
            let mut dot = format!("digraph feynkit {{\n  graph [feynkit_name=\"{id}\"];\n");
            for l in r["legs"].as_array().expect("legs") {
                let p = l["particle"].as_str().expect("particle");
                let index = l["leg"].as_u64().expect("leg");
                let incoming = l["flow"] == "sink";
                let state = if incoming { "incoming" } else { "outgoing" };
                let ext = json!({"name": format!("ext{index}"), "index": index, "state": state, "connection": index}).to_string();
                let ends = if incoming { format!("ext{index} -> v0") } else { format!("v0 -> ext{index}") };
                dot.push_str(&format!(
                    "  {ends} [id={}, particle_id=1, pdg=1, particle=\"{p}\", directed=false, external=\"{}\", is_dummy=false, numerator=\"1\"];\n",
                    l["edge"],
                    ext.replace('"', "\\\"")
                ));
                legs.push(json!({"edge": l["edge"], "flow": l["flow"], "hedge": l["hedge"], "momentum": l["momentum"], "particle": p}));
            }
            dot.push_str("  v0 -> v0 [id=99, particle=\"B\", external=\"null\"];\n}\n");
            let rec = json!({
                "schema": "gammaloop.renormalize.record/1", "id": id, "status": r["status"], "gammaloop_id": "gl-test",
                "loops": r["loops"], "keys": keys, "legs": legs,
                "checks": {"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false},
                "key_form": "bmhv_canonical/1", "lorentz_scheme": "bmhv", "symbolic_couplings": true,
                "record_level": "elements", "depth_margin": 0,
            });
            lines.push_str(&rec.to_string());
            lines.push('\n');
            std::fs::write(dir.join(format!("sets/s0/dots/{id}.dot")), dot).expect("dot");
        }
    }
    std::fs::write(dir.join("sets/s0/records.jsonl"), lines).expect("records");
    // A tagged run's journal, as the sibling tests write it (engine_sets.rs:134, class_record_labels.rs:319,
    // order_step.rs:61)
    std::fs::write(dir.join("sets/s0/records.jsonl.journal"), "{\"event\":\"begin\"}\n").expect("journal");
    read_engine_sets(&[dir], 1).expect("the engine sets are read")
}

// ============================================================================================ the plant, three paths

/// The plant refused by `ReverseMapRow` on the `RecordSource` path (`with_files`) and on `ClassRecordSource::new`, on
/// the run model; the run model itself accepted on both (controls).
#[test]
fn plant_is_refused_on_the_record_source_and_the_class_record_source() {
    let port = Model::builtin("sm_one_family").expect("port");
    let good = run_model_829();
    let plant = r137(&good);
    let want = "row m2 -> [\"parameter\",\"lambda\"]: the target lambda is not the row's own name";
    refused_by_rows("the run model, RecordSource", RecordSource::from_bundle(&port, &plant, Bundle::new()).err(), want);
    refused_by_rows("the run model, ClassRecordSource::new", ClassRecordSource::new(&port, &plant).err(), want);
    assert!(RecordSource::from_bundle(&port, &good, Bundle::new()).is_ok(), "the run model accepted by RecordSource");
    assert!(ClassRecordSource::new(&port, &good).is_ok(), "the run model accepted by ClassRecordSource::new");
}

/// The plant refused by `ReverseMapRow` on C10's path: the engine sets admitted (the records' model the same model by
/// value as the loop's own), then `RecordSource::from_admitted_bundle` reads the records' model. The sample's own
/// model accepted on that path and on the `RecordSource` path (controls).
#[test]
fn plant_is_refused_on_c10s_admitted_bundle() {
    let port = Model::builtin("sm_one_family").expect("port");
    let (good, bundle) = sample();
    let plant = r137(&good);
    let want = "row m2 -> [\"parameter\",\"lambda\"]: the target lambda is not the row's own name";
    let sets = engine_sets("good", &good, &bundle);
    assert!(sets.source(&port, &good).is_ok(), "the sample's model accepted on the path of the admitted bundle");
    assert!(RecordSource::from_bundle(&port, &good, bundle.clone()).is_ok(), "the sample's model accepted by RecordSource");
    let planted = engine_sets("planted", &plant, &bundle);
    assert!(planted.admission(&plant).is_ok(), "the admission of the engine sets does not read the reverse map's rows");
    refused_by_rows("the sample, admitted bundle (EngineSets::source)", planted.source(&port, &plant).err(), want);
    refused_by_rows("the sample, RecordSource", RecordSource::from_bundle(&port, &plant, bundle).err(), want);
}

/// A wrong-factor coupling (`g_s -> [coupling, W]`): the file alone finds nothing; the reader, which always has a
/// port, refuses it by `ReverseMapRow` with the port's finding.
#[test]
fn the_wrong_factor_coupling_is_refused_by_the_reader() {
    let port = Model::builtin("sm_one_family").expect("port");
    let plant = edited(&run_model_829(), |v| {
        rows(v).insert("g_s".into(), json!(["coupling", "W"]));
    });
    let doc: Value = serde_json::from_str(&plant).expect("JSON");
    assert!(check_rows(&doc, None).findings.is_empty(), "the file alone finds nothing");
    let want = "row g_s -> [\"coupling\",\"W\"]: the coupling of the port's factor W is ";
    refused_by_rows("829a8ed5 wrong factor, RecordSource", RecordSource::from_bundle(&port, &plant, Bundle::new()).err(), want);
    refused_by_rows("829a8ed5 wrong factor, ClassRecordSource::new", ClassRecordSource::new(&port, &plant).err(), want);
}

// =================================================================================== the new checks of the file alone

/// The written three-family model with matrix entries (`written/sm_bmhv.json.gz`) and the port `sm`.
fn matrix_model() -> (String, Model) {
    (fixture_text("written/sm_bmhv.json.gz", None), Model::builtin("sm").expect("port"))
}

/// The internal-parameter form (`orders/writer_parameters_one_family.json.gz`) and the port `sm_one_family`.
fn coefficient_model() -> (String, Model) {
    (fixture_text("orders/writer_parameters_one_family.json.gz", None), Model::builtin("sm_one_family").expect("port"))
}

/// One plant of a new check: the file edited, refused through the reader by `ReverseMapRow`, the finding's text
/// `want` in its first finding; the same text found by the file alone (`check_rows` without a port).
fn plant(what: &str, base: &(String, Model), edit: impl FnOnce(&mut Value), want: &str) {
    let text = edited(&base.0, edit);
    let doc: Value = serde_json::from_str(&text).expect("JSON");
    let alone = check_rows(&doc, None);
    assert!(alone.findings.iter().any(|f| f.contains(want)), "{what}: the file alone: {:?}", alone.findings);
    refused_by_rows(what, ForestCouplings::from_model_json(&text, &base.1).err(), want);
}

/// Controls: the two written models with the new kinds pass THE check with their port and the reader.
#[test]
fn the_written_models_with_matrix_entries_and_coefficients_are_read() {
    for (what, (text, port)) in [("sm_bmhv", matrix_model()), ("writer_parameters_one_family", coefficient_model())] {
        let doc: Value = serde_json::from_str(&text).expect("JSON");
        let with = check_rows(&doc, Some(&port));
        assert!(with.findings.is_empty(), "{what}: {:?}", with.findings);
        ForestCouplings::from_model_json(&text, &port).unwrap_or_else(|e| panic!("{what}: {e}"));
    }
}

#[test]
fn a_matrix_entry_whose_target_is_not_an_entry_is_refused() {
    plant(
        "matrix target",
        &matrix_model(),
        |v| {
            rows(v).insert("Re_y_u_1_1".into(), json!(["matrix_entry_real", "y_u[1,1]"]));
        },
        "the target y_u[1,1] is not an entry B(i,j) of a matrix B with i, j >= 1",
    );
}

#[test]
fn a_matrix_entry_row_not_named_as_the_writer_names_it_is_refused() {
    plant(
        "matrix name",
        &matrix_model(),
        |v| {
            rows(v).insert("Re_y_u_1_2".into(), json!(["matrix_entry_real", "y_u(2,1)"]));
        },
        "the writer names the matrix_entry_real row of y_u(2,1) Re_y_u_2_1",
    );
}

#[test]
fn a_matrix_entry_declared_in_another_block_or_code_is_refused() {
    plant(
        "matrix block and code",
        &matrix_model(),
        |v| {
            declared(v, "Im_y_u_1_2")["lhacode"] = json!([2, 1]);
        },
        "the file declares Im_y_u_1_2 in the block \"IMY_U\" with the code [2,1], not in the block IMY_U with the code [1,2]",
    );
}

#[test]
fn an_internal_matrix_entry_without_its_parts_rows_is_refused() {
    plant(
        "matrix parts",
        &matrix_model(),
        |v| {
            rows(v).remove("Im_y_d_2_3");
        },
        "the entry y_d_2_3 is not external and the file has no row Im_y_d_2_3 -> [matrix_entry_imaginary, y_d(2,3)]",
    );
}

#[test]
fn a_matrix_entry_part_declared_other_than_external_is_refused() {
    plant(
        "matrix part internal",
        &matrix_model(),
        |v| {
            declared(v, "Re_y_e_3_3")["nature"] = json!("internal");
        },
        "the file declares Re_y_e_3_3 other than as an external parameter",
    );
}

#[test]
fn an_undeclared_matrix_entry_is_refused() {
    plant(
        "matrix undeclared",
        &matrix_model(),
        |v| {
            v["parameters"].as_array_mut().expect("parameters").retain(|p| p["name"] != "Re_y_u_3_1");
        },
        "row Re_y_u_3_1 -> [\"matrix_entry_real\",\"y_u(3,1)\"]: the file declares no parameter Re_y_u_3_1",
    );
}

/// A port that HAS the matrix, an entry above its generations: the file alone finds nothing (the entry is written
/// as the writer writes one, external in its block with its code), the port `sm` (3 generations) refuses it
/// through the reader by `ReverseMapRow` with the bound's finding.
#[test]
fn a_matrix_entry_above_the_ports_generations_is_refused_with_the_port() {
    let (text, sm) = matrix_model();
    let text = edited(&text, |v| {
        let mut entry = declared(v, "Re_y_u_3_1").clone();
        entry["name"] = json!("Re_y_u_4_1");
        entry["lhacode"] = json!([4, 1]);
        v["parameters"].as_array_mut().expect("parameters").push(entry);
        rows(v).insert("Re_y_u_4_1".into(), json!(["matrix_entry_real", "y_u(4,1)"]));
    });
    let doc: Value = serde_json::from_str(&text).expect("JSON");
    assert!(check_rows(&doc, None).findings.is_empty(), "the file alone: {:?}", check_rows(&doc, None).findings);
    let want = "the port model sm has 3 generations, not the entry (4,1)";
    let with = check_rows(&doc, Some(&sm));
    assert_eq!(with.findings.len(), 1, "{:?}", with.findings);
    assert!(with.findings[0].starts_with("row Re_y_u_4_1 -> "), "{:?}", with.findings);
    refused_by_rows("sm_bmhv, an entry above the port's generations", ForestCouplings::from_model_json(&text, &sm).err(), want);
}

#[test]
fn a_matrix_entry_outside_the_ports_matrices_or_generations_is_refused_with_the_port() {
    let (text, sm) = matrix_model();
    let doc: Value = serde_json::from_str(&text).expect("JSON");
    let one = Model::builtin("sm_one_family").expect("port");
    assert!(check_rows(&doc, None).findings.is_empty(), "the file alone finds nothing");
    assert!(check_rows(&doc, Some(&sm)).findings.is_empty(), "its own port finds nothing");
    let crossed = check_rows(&doc, Some(&one));
    assert!(
        crossed.findings.iter().any(|f| f.contains("the port model sm_one_family has no flavour matrix y_u")),
        "{:?}",
        crossed.findings
    );
    refused_by_rows("sm_bmhv with the port sm_one_family", ForestCouplings::from_model_json(&text, &one).err(), "the port model sm_one_family");
}

/// The first coefficient row of the internal-parameter form, and the first total row.
fn first_of(kind: &str) -> String {
    let (text, _) = coefficient_model();
    let v: Value = serde_json::from_str(&text).expect("JSON");
    v.pointer("/extensions/hepkit_renorm/reverse_map/parameters")
        .and_then(Value::as_object)
        .expect("the table")
        .iter()
        .find(|(_, r)| r[0] == kind)
        .map(|(n, _)| n.clone())
        .unwrap_or_else(|| panic!("no {kind} row"))
}

#[test]
fn an_undeclared_coefficient_is_refused() {
    let name = first_of("coefficient");
    plant(
        "coefficient undeclared",
        &coefficient_model(),
        |v| {
            v["parameters"].as_array_mut().expect("parameters").retain(|p| p["name"] != name.as_str());
        },
        &format!("the file declares no parameter {name}"),
    );
}

#[test]
fn a_coefficient_without_an_expression_is_refused() {
    let name = first_of("coefficient");
    plant(
        "coefficient expression",
        &coefficient_model(),
        |v| {
            declared(v, &name)["expression"] = Value::Null;
        },
        &format!("the file declares {name} other than as an internal parameter with an expression"),
    );
}

#[test]
fn a_coefficient_with_an_empty_target_is_refused() {
    let name = first_of("coefficient");
    plant(
        "coefficient empty target",
        &coefficient_model(),
        |v| {
            rows(v).insert(name.clone(), json!(["coefficient", ""]));
        },
        &format!("row {name} -> [\"coefficient\",\"\"]: the target is empty"),
    );
}

#[test]
fn a_total_whose_target_names_no_total_is_refused() {
    let name = first_of("coefficient_total");
    plant(
        "total target",
        &coefficient_model(),
        |v| {
            let r = rows(v);
            let t = r[&name][1].as_str().expect("target").replace(":total", ":sum");
            r.insert(name.clone(), json!(["coefficient_total", t]));
        },
        "does not name a total (:total)",
    );
}

#[test]
fn a_total_with_a_part_that_is_not_a_coefficient_row_is_refused() {
    let name = first_of("coefficient_total");
    plant(
        "total part",
        &coefficient_model(),
        |v| {
            let p = declared(v, &name);
            let e = p["expression"].as_str().expect("expression").to_owned();
            p["expression"] = json!(format!("{e}+g_s"));
        },
        &format!("the part g_s of the expression of {name} is not a row of kind coefficient"),
    );
}

// ====================================================================================== the N_g run model

