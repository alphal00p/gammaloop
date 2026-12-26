//! The COMPONENT route REFUSES direct records (direct records are read by the multiplet route only). Refused by name
//! (`DirectOnComponentRoute`) at every entry point: the engine sets' conversion and coupling field
//! (`engine_sets::{convert, coupling_field}`, through `read_engine_sets`) and every constructor of the record source
//! (`RecordSource::{new, from_bundle}`; the crate-private `from_admitted_bundle` shares their one constructor and is
//! reached only through engine sets, whose conversion refuses first). The inputs are the frozen forest records of two
//! classes (`forest_records/records_sample.json.gz`, the layout of `tests/engine_sets.rs`) rewritten as SYNTHETIC
//! records; the controls are the same records in the tagged blocks form. The tagged validators of converted records (an
//! unknown form, a direct field on a tagged form, window numbers, `raw` without its canonicalisation error) stay below.

mod matching_support;

use std::{collections::BTreeMap, path::PathBuf};

use feynkit_renorm::{
    direct::{DIRECT_KEY_FORM, DataForm},
    direct_completion::{
        BEGIN_EVENT, Binding, DIRECT_SCHEME, FINISHED_EVENT, LORENTZ_SCHEME, RECORDS_BYTES, RECORDS_SHA256, journal_path,
        write_derived_tagged_journal,
    },
    records_read::is_direct_record,
    engine_sets::{EngineSets, coupling_field, read_engine_sets},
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

/// An engine record (and its DOT) of a frozen forest record, in the DIRECT form (copy of `tests/engine_sets.rs`'
/// `engine_record` with the direct run fields): the refused input.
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
        "key_form": "bmhv_direct/1",
        "lorentz_scheme": "bmhv_direct",
        "couplings": "input_parameters",
        "record_level": "elements",
        "depth_margin": 0,
        "direct_option": "A",
        "constant": "not_requested",
    });
    (id, rec, dot)
}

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

fn work_dir(name: &str, model_json: &str, recs: &[(String, serde_json::Value, String)]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("direct_component_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("model_0000000000000000.json"), model_json).unwrap();
    let set = dir.join("sets/s0");
    std::fs::create_dir_all(set.join("dots")).unwrap();
    let mut lines = String::new();
    for (id, rec, dot) in recs {
        lines.push_str(&rec.to_string());
        lines.push('\n');
        std::fs::write(set.join(format!("dots/{id}.dot")), dot).unwrap();
    }
    std::fs::write(set.join("records.jsonl"), &lines).unwrap();
    // a SYNTHETIC records file gets the journal of its scheme, as the writers write it (the records' reader
    // refuses a file without one): direct when every record is direct (`begin` with the scheme, then `finished`
    // binding the bytes), else tagged (`begin` alone)
    let journal = journal_path(&set.join("records.jsonl"));
    if !recs.is_empty() && recs.iter().all(|(_, rec, _)| is_direct_record(rec)) {
        let mut binding = Binding::new();
        binding.update(lines.as_bytes());
        let begin = serde_json::json!({"event": BEGIN_EVENT, LORENTZ_SCHEME: DIRECT_SCHEME});
        let finished = serde_json::json!({"event": FINISHED_EVENT, RECORDS_SHA256: binding.sha256_hex(), RECORDS_BYTES: binding.bytes()});
        std::fs::write(journal, format!("{begin}\n{finished}\n")).unwrap();
    } else {
        write_derived_tagged_journal(&set.join("records.jsonl"), "direct_component synthetic fixture").unwrap();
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
    let lau = pl.at(&point).map_err(|e| e.to_string())?;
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

/// The key-text route refuses a converted record of an unknown form and a tagged one with a direct field, as the
/// preparation route does (one validator).
#[test]
fn converted_records_of_an_unknown_form_are_refused_on_every_route() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    let edit = |f: &dyn Fn(&mut serde_json::Value)| -> Bundle {
        let mut b = bundle.clone();
        let files = b.get_mut("B_B").unwrap();
        let name = files.keys().find(|n| n.as_str() != "graphs.json").unwrap().clone();
        let mut rec: serde_json::Value = serde_json::from_str(&files[&name]).unwrap();
        f(&mut rec);
        files.insert(name, rec.to_string());
        b
    };
    let class = fields("B_B");
    let legs = feynkit_renorm::functional::standard_legs(model.fields(), &class).unwrap();
    for (what, b) in [
        ("unknown form", edit(&|r| r["key_form"] = serde_json::json!("bmhv_direct/2"))),
        ("direct field on a tagged form", edit(&|r| r["direct_option"] = serde_json::json!("A"))),
    ] {
        let src = RecordSource::from_bundle(&model, &model_json, b).unwrap();
        let e = match src.package_atoms(&class, &legs) {
            Ok(_) => panic!("{what}: read by the key-text route"),
            Err(e) => e.to_string(),
        };
        assert!(
            e.contains("UnknownKeyForm") || e.contains("DirectFieldOnTaggedRecord"),
            "{what}: {e}"
        );
        let e = values(&src, &ctx, &class).unwrap_err();
        assert!(
            e.contains("UnknownKeyForm") || e.contains("DirectFieldOnTaggedRecord") || e.contains("key form"),
            "{what}: {e}"
        );
    }
}

/// A converted record's loop count (and order) outside `u32` is refused on both component routes by the range check,
/// never narrowed (it was refused only as "not admitted" at order >= 2, or narrowed).
#[test]
fn a_converted_records_window_numbers_are_range_checked_on_both_routes() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    let mut b = bundle.clone();
    let files = b.get_mut("B_B").unwrap();
    let name = files.keys().find(|n| n.as_str() != "graphs.json").unwrap().clone();
    let mut rec: serde_json::Value = serde_json::from_str(&files[&name]).unwrap();
    rec["loops"] = serde_json::json!(4_294_967_297u64);
    rec["order"] = serde_json::json!(4_294_967_297u64);
    files.insert(name, rec.to_string());
    let class = fields("B_B");
    let legs = feynkit_renorm::functional::standard_legs(model.fields(), &class).unwrap();
    let src = RecordSource::from_bundle(&model, &model_json, b).unwrap();
    let e = match src.package_atoms(&class, &legs) {
        Ok(_) => panic!("read by the key-text route"),
        Err(e) => e.to_string(),
    };
    assert!(e.contains("loop count 4294967297 is out of range"), "key text: {e}");
    let e = values(&src, &ctx, &class).unwrap_err();
    assert!(e.contains("loop count 4294967297 is out of range"), "preparation: {e}");
}

/// A converted record of key form `raw` without its recorded canonicalisation error is refused by the ONE
/// validator on both component routes (the preparation route alone required the error; the key-text route read
/// the record).
#[test]
fn a_raw_record_without_its_canonicalisation_error_is_refused_on_both_routes() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    let mut b = bundle.clone();
    let files = b.get_mut("B_B").unwrap();
    let name = files.keys().find(|n| n.as_str() != "graphs.json").unwrap().clone();
    let mut rec: serde_json::Value = serde_json::from_str(&files[&name]).unwrap();
    rec["key_form"] = serde_json::json!("raw");
    rec.as_object_mut().unwrap().remove("canonical_error");
    files.insert(name, rec.to_string());
    let class = fields("B_B");
    let legs = feynkit_renorm::functional::standard_legs(model.fields(), &class).unwrap();
    let src = RecordSource::from_bundle(&model, &model_json, b).unwrap();
    let e = match src.package_atoms(&class, &legs) {
        Ok(_) => panic!("read by the key-text route"),
        Err(e) => e.to_string(),
    };
    assert!(e.contains("RawWithoutCanonicalError"), "key text: {e}");
    let e = values(&src, &ctx, &class).unwrap_err();
    assert!(e.contains("RawWithoutCanonicalError"), "preparation: {e}");
}

/// The tagged control of [`engine_record`]: the same record in the new engine's blocks form (`bmhv_blocks/2`, scheme
/// `bmhv`, no direct field).
fn tagged(mut r: serde_json::Value) -> serde_json::Value {
    r["key_form"] = serde_json::json!("bmhv_blocks/2");
    r["lorentz_scheme"] = serde_json::json!("bmhv");
    let o = r.as_object_mut().unwrap();
    o.remove("direct_option");
    o.remove("constant");
    r
}

/// A direct record is refused by name at EVERY component entry point (the engine sets' conversion and coupling field;
/// `RecordSource::from_bundle` and `RecordSource::new`, before any class is read); the tagged controls are read, and
/// their source has the tagged form.
#[test]
fn direct_records_are_refused_at_every_component_entry_point() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (model_json, bundle) = sample();
    // the engine sets: the conversion refuses a direct engine record; the tagged control reads
    let recs = engine_records(&bundle);
    let e = read("component_direct", &model_json, &recs, 1).unwrap_err();
    assert!(e.contains("DirectOnComponentRoute"), "{e}");
    let mut one = engine_records(&bundle).into_iter().map(|(i, r, d)| (i, tagged(r), d)).collect::<Vec<_>>();
    one[0].1 = recs[0].1.clone();
    let e = read("component_one_direct", &model_json, &one, 1).unwrap_err();
    // the reader refuses the file first (one method per file: a direct record in a tagged run)
    assert!(e.contains("SchemeContradiction") && e.contains("line 1:"), "{e}");
    let control: Vec<_> = recs.iter().cloned().map(|(i, r, d)| (i, tagged(r), d)).collect();
    let sets = read("component_control", &model_json, &control, 1).unwrap();
    assert_eq!(sets.key_forms, BTreeMap::from([("bmhv_blocks/2".to_owned(), control.len())]));
    let src = sets.source(&model, &sets.model_json).unwrap();
    assert_eq!(src.form().unwrap(), DataForm::Tagged);
    let class = fields("B_B");
    assert!(!values(&src, &ctx, &class).unwrap().is_empty(), "the control reads");
    // the coupling field
    let e = coupling_field(DIRECT_KEY_FORM).unwrap_err();
    assert!(e.starts_with("DirectOnComponentRoute"), "{e}");
    assert_eq!(coupling_field("bmhv_blocks/2").unwrap(), ("couplings", "\"input_parameters\""));
    for old in ["bmhv_canonical/1", "raw_dummies_renamed/1", "raw"] {
        assert_eq!(coupling_field(old).unwrap(), ("symbolic_couplings", "true"));
    }
    let e = coupling_field("bmhv_direct/2").unwrap_err();
    assert!(e.contains("not one the reader knows"), "{e}");
    // the record source's constructors: one converted record of B_B stamped direct
    let mut b = bundle.clone();
    let files = b.get_mut("B_B").unwrap();
    let name = files.keys().find(|n| n.as_str() != "graphs.json").unwrap().clone();
    let mut rec: serde_json::Value = serde_json::from_str(&files[&name]).unwrap();
    rec["key_form"] = serde_json::json!(DIRECT_KEY_FORM);
    rec["direct_option"] = serde_json::json!("A");
    rec["constant"] = serde_json::json!("not_requested");
    files.insert(name, rec.to_string());
    match RecordSource::from_bundle(&model, &model_json, b.clone()) {
        Ok(_) => panic!("from_bundle constructed a source of a direct record"),
        Err(e) => assert!(e.to_string().contains("DirectOnComponentRoute: B_B/"), "{e}"),
    }
    let run_dir = |name: &str, b: &Bundle| -> PathBuf {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("direct_component_{name}"));
        let _ = std::fs::remove_dir_all(&dir);
        for (class, files) in b {
            std::fs::create_dir_all(dir.join(class)).unwrap();
            for (f, t) in files {
                std::fs::write(dir.join(class).join(f), t).unwrap();
            }
        }
        dir
    };
    match RecordSource::new(&model, &model_json, &run_dir("component_directory", &b)) {
        Ok(_) => panic!("new constructed a source of a direct record"),
        Err(e) => assert!(e.to_string().contains("DirectOnComponentRoute: B_B/"), "{e}"),
    }
    // the controls: the tagged bundle and its directory
    let forest = RecordSource::from_bundle(&model, &model_json, bundle.clone()).unwrap();
    assert_eq!(forest.form().unwrap(), DataForm::Tagged);
    RecordSource::new(&model, &model_json, &run_dir("component_directory_control", &bundle)).unwrap();
}
