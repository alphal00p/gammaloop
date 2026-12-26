//! Tests of the multiplet route on synthetic records carrying the stamp and on documents of `W W` at one loop, each
//! refusal with a planted input that fires.
//!
//! The documents are made up for these tests (`tests/fixtures/PROVENANCE.md`) by the direct method. Where a test needs one
//! of the tagged method, it is the tagged reading that the program itself makes of the direct document. Such a test shows
//! how a stamp is read; no calculation with the tagged method was run.

use super::*;

/// The contracted lines of two graphs, the record of the whole class, and the raw record of the first graph.
const LINES: &str = include_str!("../../tests/fixtures/contracted_direct_W_W.jsonl");
const CLASS_RECORD: &str = include_str!("../../tests/fixtures/class_record_direct_W_W.json");
const RAW: &str = include_str!("../../tests/fixtures/raw_direct_W_W.jsonl");
const INDEX: &str = "4492fdcec40a8009331b367d81325f9c8df7242a7d44c9a9a283e439f96c90f8";
/// The engine build that the documents of `W W` name.
const ENGINE: &str = "20b81be5e8d63b9e88f111cf0db509b6e3cdc13e";
/// Another engine build (a full commit id).
const OTHER_BUILD: &str = "0123456789abcdef0123456789abcdef01234567";

/// The two lines in their tagged reading.
fn lines() -> Vec<Value> {
    let tagged = |l: &str| contracted_line_v1(&serde_json::from_str(l).unwrap()).unwrap().0;
    LINES.lines().map(tagged).collect()
}

/// The class record without its direct stamp, as the tagged method writes one.
fn class_record() -> ClassRecord {
    let mut record = ClassRecord::read_any(&serde_json::from_str(CLASS_RECORD).unwrap(), ValueForm::Plain).unwrap();
    record.header.direct = None;
    ClassRecord::read(&record.to_json().unwrap(), ValueForm::Plain).unwrap()
}

/// The raw record with the two names by which a tagged record is told from a direct one.
fn raw_record() -> Value {
    let mut raw: Value = serde_json::from_str(RAW.trim()).unwrap();
    raw["lorentz_scheme"] = json!("bmhv");
    raw["key_form"] = json!("bmhv_blocks/2");
    raw
}

fn ids(v: &[Value]) -> Vec<String> {
    v.iter().map(|l| l["id"].as_str().unwrap().to_owned()).collect()
}

fn write_lines(p: &Path, v: &[Value]) {
    let text: String = v.iter().map(|l| serde_json::to_string(l).unwrap() + "\n").collect();
    std::fs::write(p, text).unwrap();
}

fn name_of(e: &eyre::Report) -> String {
    let s = format!("{e:#}");
    s.split_once("REFUSED [")
        .and_then(|(_, r)| r.split_once(']'))
        .map(|(n, _)| n.to_owned())
        .unwrap_or(s)
}

/// The contraction tool adds only graphs that are named to it: a chunk's sum and a class's name theirs, each id on a
/// line of its own, and every file of contracted lines.
#[test]
fn a_sum_names_its_graphs() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("class_record.json.tmp");
    let ids = ["W_W-1".to_owned(), "W_W-2".to_owned()];
    let files = [dir.path().join("a/contracted.jsonl"), dir.path().join("b/contracted.jsonl")];
    let frozen = json!({"engine_commit": "e", "contraction_tool_commit": "c", "row_form": "exact_rank"});
    let args = sum_args(Path::new("m"), "W_W", 3, &files, Path::new("n"), &frozen, &ids, &out).unwrap();
    let after = |name: &str| -> Vec<&str> { args.windows(2).filter(|w| w[0] == name).map(|w| w[1].as_str()).collect() };
    let [list] = after("--graphs")[..] else { panic!("{args:?}") };
    assert_eq!(std::fs::read_to_string(list).unwrap(), "W_W-1\nW_W-2\n");
    assert_eq!(after("--contracted"), files.each_ref().map(|f| f.to_str().unwrap()));
    let rest = ["--model", "--class", "--order", "--networks", "--engine-commit", "--tool-commit", "--row-form", "--out"];
    assert_eq!(rest.map(|name| after(name).join(" ")), ["m", "W_W", "3", "n", "e", "c", "exact_rank", out.to_str().unwrap()]);
}

#[test]
fn the_route_is_one_test_agreeing_with_plan_and_table() {
    assert_eq!(route_of(None, "gamma5-twoloop-plan/2", None).unwrap(), None);
    assert_eq!(
        route_of(Some("x".into()), PLAN3_FORMAT, Some("exact_rank")).unwrap(),
        Some("x".into())
    );
    // planted: each one of the three facts wrong
    for (i, p, f) in [
        (Some("x".to_owned()), "gamma5-twoloop-plan/2", Some("exact_rank")),
        (Some("x".to_owned()), PLAN3_FORMAT, None),
        (None, PLAN3_FORMAT, Some("exact_rank")),
        (None, "gamma5-twoloop-plan/2", Some("exact_rank")),
        (Some("x".to_owned()), "gamma5-twoloop-plan/2", None),
    ] {
        assert_eq!(name_of(&route_of(i, p, f).unwrap_err()), "FormulationMismatch");
    }
}

#[test]
fn a_model_file_name_with_a_dash_is_refused() {
    assert!(check_model_file_name(Path::new("/x/sm1f_multiplet_exact_rank.json")).is_ok());
    let e = check_model_file_name(Path::new("/x/sm1f-multiplet_exact_rank.json")).unwrap_err();
    assert_eq!(name_of(&e), "ModelFileNameDash");
    // the directory does not matter, the file name does
    assert!(check_model_file_name(Path::new("/a-b/model.json")).is_ok());
}

#[test]
fn the_row_form_is_checked_against_the_rank_table() {
    let model = json!({"extensions": {"hepkit_renorm": {"index_model": {"rules": {
        "S0_W_W_W_W": {"rank": 1, "rows": [{"label": null}]},
        "deltaS1_W_W_W_W": {"rank": 2, "rows": [{"label": 1}, {"label": 2}]},
    }}}}});
    let table = json!({"layouts": {"multiplet": {"rules": [
        {"rule": "S0_W_W_W_W", "rows": {"basis": 1, "default": 1, "exact_rank": 1}},
        {"rule": "deltaS1_W_W_W_W", "rows": {"basis": 6, "default": 3, "exact_rank": 2}},
    ]}}});
    assert!(check_row_form(&model, &table, "exact_rank").is_ok());
    assert_eq!(name_of(&check_row_form(&model, &table, "default").unwrap_err()), "RowFormMismatch");
    assert_eq!(name_of(&check_row_form(&model, &table, "basis").unwrap_err()), "RowFormMismatch");
    assert_eq!(name_of(&check_row_form(&model, &table, "rows").unwrap_err()), "RowFormUnknown");
    // a rule of the model the table does not list
    let mut extra = model.clone();
    extra["extensions"]["hepkit_renorm"]["index_model"]["rules"]["X"] = json!({"rows": [{}]});
    assert_eq!(name_of(&check_row_form(&extra, &table, "exact_rank").unwrap_err()), "RowFormMismatch");
}

#[test]
fn every_frozen_identifier_that_differs_is_named() {
    let was = json!({"engine_sha256": "a", "guard": {"engine_commit": "c", "admission_source_sha256": "s"},
        "contraction_tool_sha256": "t", "model_sha256": "m", "plan_sha256": "p", "dot_only_manifest_sha256": "d",
        "row_form": "exact_rank", "index_model_sha256": "i"});
    assert!(frozen_differences(&was, &was).is_empty());
    for key in ["engine_sha256", "guard", "contraction_tool_sha256", "model_sha256", "plan_sha256",
        "dot_only_manifest_sha256", "row_form", "index_model_sha256"]
    {
        let mut now = was.clone();
        now[key] = json!("planted");
        let d = frozen_differences(&was, &now);
        assert_eq!(d.len(), 1, "{key}");
        assert!(d[0].starts_with(&format!("{key}: frozen ")), "{d:?}");
    }
    // a key present on one side only is a difference too
    let mut now = was.clone();
    now.as_object_mut().unwrap().remove("row_form");
    assert!(frozen_differences(&was, &now)[0].starts_with("row_form: "));
}

/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn contracted_lines_of_the_chunk_pass_and_every_plant_is_refused_by_name() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("contracted.jsonl");
    let v = lines();
    let chunk = ids(&v);
    write_lines(&p, &v);
    assert_eq!(check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap().len(), 2);
    // a RAW record reaching the sum (the stamp's state raw: a synthetic record with the guard's stamp)
    let mut raw = v.clone();
    raw[1]["index_model"]["state"] = json!("raw");
    write_lines(&p, &raw);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "RawRecord");
    // no stamp
    let mut un = v.clone();
    un[0].as_object_mut().unwrap().remove("index_model");
    write_lines(&p, &un);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "UnstampedRecordOfIndexModel");
    // another block
    write_lines(&p, &v);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, &"1".repeat(64), ENGINE, &chunk).unwrap_err()), "ForeignIndexModel");
    // a label head in a field
    let mut lab = v.clone();
    lab[0]["key_meaning"] = json!("x*UFO::lab(101,2)");
    write_lines(&p, &lab);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "LabelHead");
    // a graph missing, a foreign graph, a graph twice
    write_lines(&p, &v[..1]);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "ContractedNotTheChunk");
    write_lines(&p, &v);
    assert_eq!(
        name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &[chunk[0].clone(), "W_W-0000000000000000".into()]).unwrap_err()),
        "ContractedNotTheChunk"
    );
    write_lines(&p, &[v[0].clone(), v[0].clone()]);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk[..1]).unwrap_err()), "ContractedNotTheChunk");
}

/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn the_rows_are_the_keys_of_a_class_record_of_contracted_records() {
    let rec = class_record();
    let rows = rows_of(&rec, 2);
    let n: usize = rec.keys.iter().map(|k| k.by_invariant.len()).sum();
    assert_eq!(rows.len(), n);
    assert!(n > 0);
    for (row, (k, x)) in rows
        .iter()
        .zip(rec.keys.iter().flat_map(|k| k.by_invariant.iter().map(move |x| (k, x))))
    {
        assert_eq!(row.key, (k.r as i32, k.k as i32));
        assert_eq!(row.invariant, x.j.to_string());
        assert_eq!(row.value, x.value);
        assert_eq!(row.loops, 2);
    }
    // a dimension factor is written after the invariant
    let mut rec2 = rec.clone();
    rec2.keys[0].by_invariant[0].dimension_factor.insert("N_g".into(), 1);
    rec2.keys[0].by_invariant[0].j = 3;
    assert_eq!(rows_of(&rec2, 2)[0].invariant, "3|{\"N_g\":1}");
}

/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn the_class_header_is_compared_with_the_frozen_identifiers() {
    let rec = class_record();
    let h = &rec.header;
    let frozen = json!({"index_model_sha256": h.index_model_sha256, "model_fingerprint": h.model_fingerprint,
        "model_sha256": h.model_file_sha256, "engine_commit": h.engine_commit,
        "contraction_tool_commit": h.contraction_tool_commit, "row_form": h.row_form});
    check_class_header(&rec, &frozen, &h.class, h.order).unwrap();
    for key in ["index_model_sha256", "model_fingerprint", "model_sha256", "engine_commit",
        "contraction_tool_commit", "row_form"]
    {
        let mut f = frozen.clone();
        f[key] = json!("planted");
        let e = check_class_header(&rec, &f, &h.class, h.order).unwrap_err();
        assert_eq!(name_of(&e), "ClassRecordHeader", "{key}");
    }
    assert_eq!(name_of(&check_class_header(&rec, &frozen, "B_B", h.order).unwrap_err()), "ClassRecordHeader");
    assert_eq!(name_of(&check_class_header(&rec, &frozen, &h.class, h.order + 1).unwrap_err()), "ClassRecordHeader");
}

/// Two chunks of one graph each in a run directory, with their units' records.
fn barrier_dir() -> (tempfile::TempDir, Vec<Value>, Vec<String>) {
    let dir = tempfile::tempdir().unwrap();
    let v = lines();
    let mut recs = Vec::new();
    for (k, l) in v.iter().enumerate() {
        let w = format!("work/W_W/c{k}-x");
        std::fs::create_dir_all(dir.path().join(&w)).unwrap();
        let p = dir.path().join(&w).join("contracted.jsonl");
        write_lines(&p, std::slice::from_ref(l));
        recs.push(json!({"work_dir": w, "contracted_sha256": file_sha256(&p).unwrap()}));
    }
    (dir, recs, ids(&v))
}

/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn the_barrier_sums_only_complete_unchanged_contracted_chunks() {
    let (dir, recs, all) = barrier_dir();
    let chunks: Vec<ChunkAtBarrier> = recs.iter().enumerate().map(|(k, r)| ChunkAtBarrier { chunk: k, record: r }).collect();
    assert_eq!(barrier_inputs(dir.path(), "W_W", &chunks, 2, &all, INDEX, ENGINE).unwrap().len(), 2);
    // a chunk without a result
    let e = barrier_inputs(dir.path(), "W_W", &chunks[..1], 2, &all, INDEX, ENGINE).unwrap_err();
    assert_eq!(name_of(&e), "MissingChunk");
    // a generated graph in no chunk
    let mut more = all.clone();
    more.push("W_W-ffffffffffffffff".into());
    assert_eq!(name_of(&barrier_inputs(dir.path(), "W_W", &chunks, 2, &more, INDEX, ENGINE).unwrap_err()), "MissingChunk");
    // a chunk's contracted file changed after its unit
    let p1 = dir.path().join("work/W_W/c1-x/contracted.jsonl");
    let mut v = lines();
    v[1]["loops"] = json!(2);
    write_lines(&p1, &v[1..]);
    assert_eq!(name_of(&barrier_inputs(dir.path(), "W_W", &chunks, 2, &all, INDEX, ENGINE).unwrap_err()), "ContractedChanged");
    // a RAW record among the chunk's lines (its sha256 recorded as the unit's): refused before any sum
    let mut raw = lines();
    raw[1]["index_model"]["state"] = json!("raw");
    write_lines(&p1, &raw[1..]);
    let recs2 = vec![recs[0].clone(), json!({"work_dir": "work/W_W/c1-x", "contracted_sha256": file_sha256(&p1).unwrap()})];
    let chunks2: Vec<ChunkAtBarrier> = recs2.iter().enumerate().map(|(k, r)| ChunkAtBarrier { chunk: k, record: r }).collect();
    assert_eq!(name_of(&barrier_inputs(dir.path(), "W_W", &chunks2, 2, &all, INDEX, ENGINE).unwrap_err()), "RawRecord");
    // a chunk's contracted file removed
    std::fs::remove_file(&p1).unwrap();
    assert_eq!(name_of(&barrier_inputs(dir.path(), "W_W", &chunks, 2, &all, INDEX, ENGINE).unwrap_err()), "MissingChunk");
}

#[test]
fn the_admission_source_is_the_pinned_file() {
    // THE admission's one file, pinned by feynkit-renorm's own test (`record_admission_pin.rs`)
    assert!(ADMISSION_SOURCE.contains("pub fn admit_record"));
    assert_eq!(sha256_hex(ADMISSION_SOURCE.as_bytes()).len(), 64);
}

#[test]
fn the_tool_refusal_lines_are_read_by_name() {
    let log = "x\nrefused [label_check] graph W_W-1: foreign label\nrefused [stale_networks] graph W_W-2: y\n";
    assert_eq!(tool_refusals(log).len(), 2);
    assert!(tool_refusals(log)[0].starts_with("refused [label_check]"));
}

/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_raw_record_reaching_a_sum_is_refused_raw_record() {
    // a raw record of W W (stamped raw by the engine)
    let raw = raw_record();
    assert_eq!(raw["index_model"]["state"], "raw");
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("contracted.jsonl");
    // among contracted lines of the unit
    let mut v = lines();
    v.push(raw.clone());
    let mut chunk = ids(&v);
    chunk.dedup();
    write_lines(&p, &v);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "RawRecord");
    // and at the barrier (its unit's sha256 recorded: only the admission can see it)
    let w = "work/W_W/c0-x";
    std::fs::create_dir_all(dir.path().join(w)).unwrap();
    let q = dir.path().join(w).join("contracted.jsonl");
    write_lines(&q, &v);
    let rec = json!({"work_dir": w, "contracted_sha256": file_sha256(&q).unwrap()});
    let chunks = [ChunkAtBarrier { chunk: 0, record: &rec }];
    assert_eq!(name_of(&barrier_inputs(dir.path(), "W_W", &chunks, 1, &chunk, INDEX, ENGINE).unwrap_err()), "RawRecord");
}

/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_record_of_another_engine_build_is_refused_by_name() {
    // mu_join 1 (e): the unit and the barrier read the ENGINE IDENTITY of every record (`gammaloop_id`) against the
    // run's frozen engine commit
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("contracted.jsonl");
    let v = lines();
    let chunk = ids(&v);
    // CONTROL: the records' own build passes
    write_lines(&p, &v);
    assert_eq!(check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap().len(), 2);
    // PLANT: one record of another build
    let mut other = v.clone();
    other[1]["gammaloop_id"] = json!(OTHER_BUILD);
    write_lines(&p, &other);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "ForeignEngineBuild");
    // REVERSE PLANT: "unidentified" records in a run frozen to an identified engine
    write_lines(&p, &v);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, OTHER_BUILD, &chunk).unwrap_err()), "ForeignEngineBuild");
    // a record without the field
    let mut none = v.clone();
    none[0].as_object_mut().unwrap().remove("gammaloop_id");
    write_lines(&p, &none);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "ForeignEngineBuild");
    // the same at the barrier
    let (bdir, recs, all) = barrier_dir();
    let chunks: Vec<ChunkAtBarrier> = recs.iter().enumerate().map(|(k, r)| ChunkAtBarrier { chunk: k, record: r }).collect();
    assert_eq!(barrier_inputs(bdir.path(), "W_W", &chunks, 2, &all, INDEX, ENGINE).unwrap().len(), 2);
    assert_eq!(
        name_of(&barrier_inputs(bdir.path(), "W_W", &chunks, 2, &all, INDEX, OTHER_BUILD).unwrap_err()),
        "ForeignEngineBuild"
    );
    let p1 = bdir.path().join("work/W_W/c1-x/contracted.jsonl");
    write_lines(&p1, &other[1..]);
    let recs2 = vec![recs[0].clone(), json!({"work_dir": "work/W_W/c1-x", "contracted_sha256": file_sha256(&p1).unwrap()})];
    let chunks2: Vec<ChunkAtBarrier> = recs2.iter().enumerate().map(|(k, r)| ChunkAtBarrier { chunk: k, record: r }).collect();
    assert_eq!(name_of(&barrier_inputs(bdir.path(), "W_W", &chunks2, 2, &all, INDEX, ENGINE).unwrap_err()), "ForeignEngineBuild");
    // a raw record of the unit (the chunk's records.jsonl), read directly
    let raw = raw_record();
    assert!(check_engine_build(&raw, ENGINE, "unit").is_ok());
    assert_eq!(name_of(&check_engine_build(&raw, OTHER_BUILD, "unit").unwrap_err()), "ForeignEngineBuild");
}

#[test]
fn a_multiplet_run_is_frozen_only_to_identified_binaries() {
    // mu_join 1 (c), (e): the engine's and the tool's `.commit` and the runner's build must be full commit ids
    let ok = json!({"engine_commit": OTHER_BUILD, "contraction_tool_commit": OTHER_BUILD, "runner_commit": OTHER_BUILD});
    assert!(check_identified(&ok).is_ok());
    for key in ["engine_commit", "contraction_tool_commit", "runner_commit"] {
        for bad in [json!(null), json!("unidentified"), json!("0123456789"), json!(OTHER_BUILD.to_uppercase())] {
            let mut planted = ok.clone();
            planted[key] = bad.clone();
            let e = check_identified(&planted).unwrap_err();
            assert_eq!(name_of(&e), "UnidentifiedBinary", "{key} = {bad}");
            assert!(format!("{e:#}").contains(key), "{key}");
        }
    }
    // the runner states its own build (not a file beside it)
    assert_eq!(feynkit_renorm::build_identity::build_commit(), option_env!("GAMMALOOP_ID").unwrap_or("unidentified"));
}

/// The format check of the records on the TAGGED path (permanent): in the runner, a record whose EXPLICIT format
/// value is not the base's tagged one is refused under ONE name, `UnknownRecordFormat`, AFTER the base's own checks
/// of that record: a contracted line of the chunk, a contracted line the barrier reads, a class record (or a chunk's
/// class sum); the unchanged documents pass, and an absent value keeps the base.
/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_record_of_another_format_is_refused_by_one_name_in_the_runner() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("contracted.jsonl");
    let v = lines();
    let chunk = ids(&v);
    write_lines(&p, &v);
    assert_eq!(check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap().len(), 2);
    let plants: [(&[&str], Value); 5] = [
        (&["value_form"], json!("bmhv_direct/1")),
        (&["contraction", "schema"], json!("gamma5.multiplet.contracted/2")),
        (&["key_form"], json!("planted/1")),
        (&["schema"], json!("planted.record/9")),
        (&["value_form"], json!(2)),
    ];
    for (field, value) in &plants {
        let mut w = v.clone();
        let (last, path) = field.split_last().unwrap();
        let mut at = &mut w[1];
        for k in path {
            at = &mut at[*k];
        }
        at[*last] = value.clone();
        write_lines(&p, &w);
        let e = check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err();
        assert_eq!(name_of(&e), "UnknownRecordFormat", "{field:?} = {value}: {e:#}");
    }
    // a base check of the same line still speaks first (here: another engine build)
    let mut w = v.clone();
    w[1]["value_form"] = json!("bmhv_direct/1");
    w[1]["gammaloop_id"] = json!(OTHER_BUILD);
    write_lines(&p, &w);
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err()), "ForeignEngineBuild");
    // the barrier's reading of the chunks' contracted lines
    let (bd, recs, all) = barrier_dir();
    let p1 = bd.path().join("work/W_W/c1-x/contracted.jsonl");
    let mut w = lines();
    w[1]["contraction"]["schema"] = json!("gamma5.multiplet.contracted/2");
    write_lines(&p1, &w[1..]);
    let recs2 = vec![recs[0].clone(), json!({"work_dir": "work/W_W/c1-x", "contracted_sha256": file_sha256(&p1).unwrap()})];
    let chunks2: Vec<ChunkAtBarrier> = recs2.iter().enumerate().map(|(k, r)| ChunkAtBarrier { chunk: k, record: r }).collect();
    assert_eq!(name_of(&barrier_inputs(bd.path(), "W_W", &chunks2, 2, &all, INDEX, ENGINE).unwrap_err()), "UnknownRecordFormat");
    // a class record (the same reader reads a chunk's class sum)
    let cp = dir.path().join("class_record.json");
    let whole = class_record().to_json().unwrap();
    std::fs::write(&cp, whole.to_string()).unwrap();
    assert!(read_class_record(&from_disk, &cp, ValueForm::Plain).is_ok());
    for (field, value) in [("schema", json!("gamma5.multiplet.class/2")), ("value_form", json!("bmhv_direct/1"))] {
        let mut cr = whole.clone();
        if field == "schema" {
            cr["schema"] = value.clone();
        } else {
            cr["header"]["value_form"] = value.clone();
        }
        std::fs::write(&cp, cr.to_string()).unwrap();
        let e = read_class_record(&from_disk, &cp, ValueForm::Plain).unwrap_err();
        assert_eq!(name_of(&e), "UnknownRecordFormat", "{field} = {value}: {e:#}");
    }
    // the classifier itself: an absent value keeps the base; a PRESENT null is refused (strict decoding)
    assert_eq!(foreign_format(RecordKind::Raw, &json!({"id": "a"})), None);
    assert!(foreign_format(RecordKind::Raw, &json!({"schema": null, "key_form": "bmhv_blocks/2"})).is_some_and(|d| d.starts_with("schema null")));
    assert!(foreign_format(RecordKind::Raw, &json!({"key_form": "bmhv_direct/1"})).is_some_and(|d| d.starts_with("key_form ")));
    // a DUPLICATED member is refused before any map is built (a map keeps the last one: here the tagged one)
    let mut w: Vec<String> = v.iter().map(|l| l.to_string()).collect();
    w[1] = w[1].replacen("\"value_form\":", "\"value_form\":\"bmhv_direct/1\",\"value_form\":", 1);
    std::fs::write(&p, w.iter().map(|l| format!("{l}\n")).collect::<String>()).unwrap();
    let e = check_contracted(ValueForm::Plain, &p, INDEX, ENGINE, &chunk).unwrap_err();
    assert_eq!(name_of(&e), "UnknownRecordFormat", "{e:#}");
    assert!(format!("{e:#}").contains("value_form: the member occurs more than once"), "{e:#}");
    let compact = whole.to_string();
    std::fs::write(&cp, format!("{{\"schema\":\"gamma5.multiplet.class/2\",{}", &compact[1..])).unwrap();
    let e = read_class_record(&from_disk, &cp, ValueForm::Plain).unwrap_err();
    assert_eq!(name_of(&e), "UnknownRecordFormat", "{e:#}");
    assert!(foreign_format_bytes(RecordKind::Class, b"{\"schema\":\"gamma5.multiplet.class/1\"}").is_none());
    assert!(foreign_format_bytes(RecordKind::Class, b"not json").is_none());
}

/// The format check in the runner's reading of a chunk's raw records: after the base's checks (every graph `ok`,
/// the engine build, one key form in the chunk), a raw record of another format is refused under
/// `UnknownRecordFormat`; the base's own failures keep their stage and name.
/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_raw_record_of_another_format_is_refused_by_one_name_after_the_base_checks() {
    let raw = raw_record();
    let build = raw["gammaloop_id"].as_str().unwrap().to_owned();
    let id = raw["id"].as_str().unwrap().to_owned();
    let p = crate::groups::Payload {
        group: "W_W".into(),
        class_fields: vec![],
        tuple: vec![],
        chunk: 0,
        chunks: 1,
        first: 0,
        end: 1,
        graphs_total: 1,
        order: 2,
        external_space: None,
    };
    // the records file's TEXT through the runner's own reader (the strict check reads the bytes of each kept line)
    let verdict_text = |text: &str| -> (std::result::Result<String, String>, &'static str) {
        let (records, foreign) = records_of(text.as_bytes(), Path::new("records.jsonl")).unwrap();
        let mut stage = "start";
        let out = records_verdict(&p, std::slice::from_ref(&id), &records, &foreign, EngineStep::Ran(Some(0), None), &build, &mut stage, false);
        (out.map_err(|e| format!("{e:#}")), stage)
    };
    let verdict = |r: &Value| verdict_text(&format!("{r}\n"));
    assert_eq!(verdict(&raw), (Ok("bmhv_blocks/2".to_owned()), "key_form"));
    // a duplicated key_form (the tagged one last): refused, the base checks passed first
    let dup = raw.to_string().replacen("\"key_form\":", "\"key_form\":\"bmhv_direct/1\",\"key_form\":", 1);
    let (out, stage) = verdict_text(&format!("{dup}\n"));
    assert!(out.as_ref().is_err_and(|e| e.contains("REFUSED [UnknownRecordFormat]") && e.contains("occurs more than once")), "{out:?}");
    assert_eq!(stage, "key_form");
    // the line KEPT for a graph is the one read: a foreign line followed by a tagged one of the same graph passes, as
    // the base reads the latest line (the tagged path's journal semantics are unchanged)
    let mut first = raw.clone();
    first["key_form"] = json!("bmhv_direct/1");
    assert_eq!(verdict_text(&format!("{first}\n{raw}\n")), (Ok("bmhv_blocks/2".to_owned()), "key_form"));
    for (field, value) in [("key_form", json!("bmhv_direct/1")), ("schema", json!("planted.record/9"))] {
        let mut r = raw.clone();
        r[field] = value.clone();
        let (out, stage) = verdict(&r);
        assert!(out.as_ref().is_err_and(|e| e.contains("REFUSED [UnknownRecordFormat]")), "{field}: {out:?}");
        assert_eq!(stage, "key_form");
    }
    // under a vertex cut: a record of the class's own external space, one of the other space, a value that is no
    // space; a record that states none is d_dimensional
    for (of_class, stated, passes) in [
        (ExternalSpace::DDimensional, Value::Null, true),
        (ExternalSpace::DDimensional, json!("d_dimensional"), true),
        (ExternalSpace::DDimensional, json!("four_dimensional"), false),
        (ExternalSpace::FourDimensional, json!("four_dimensional"), true),
        (ExternalSpace::FourDimensional, Value::Null, false),
        (ExternalSpace::FourDimensional, json!(4), false),
    ] {
        let mut r = raw.clone();
        r["external_space"] = stated.clone();
        let (records, foreign) = records_of(format!("{r}\n").as_bytes(), Path::new("records.jsonl")).unwrap();
        let p = crate::groups::Payload { external_space: Some(of_class), ..p.clone() };
        let mut stage = "start";
        let ran = EngineStep::Ran(Some(0), None);
        let out = records_verdict(&p, std::slice::from_ref(&id), &records, &foreign, ran, &build, &mut stage, false);
        assert_eq!(out.is_ok(), passes, "{of_class:?}, {stated}: {out:?}");
        if let Err(e) = out {
            assert_eq!((name_of(&e).as_str(), stage), (EXTERNAL_SPACE_NOT_THE_CLASS, "records"), "{e:#}");
        }
    }
    // a base failure first: a record that is not ok keeps its stage and its text
    let mut r = raw.clone();
    r["key_form"] = json!("bmhv_direct/1");
    r["status"] = json!("refused");
    let (out, stage) = verdict(&r);
    assert!(out.as_ref().is_err_and(|e| !e.contains("UnknownRecordFormat")), "{out:?}");
    assert_eq!(stage, "records");
}

/// A direct class record's rows are `rows_of`'s when every key coordinate fits the row's `i32`, and a key beyond it
/// is refused by name (`rows_of` itself narrows silently, kept for the tagged path).
/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_direct_class_records_rows_are_checked() {
    let rec = class_record();
    assert_eq!(rows_of_checked(&rec, 2).unwrap(), rows_of(&rec, 2));
    for (r, k) in [(i32::MAX as u32 + 1, 0), (0, u32::MAX)] {
        let mut wide = rec.clone();
        wide.keys[0].r = r;
        wide.keys[0].k = k;
        assert_eq!(name_of(&rows_of_checked(&wide, 2).unwrap_err()), "RowCoordinateOutOfRange");
        assert_eq!(rows_of(&wide, 2).len(), rows_of(&rec, 2).len());
    }
    let mut edge = rec.clone();
    edge.keys[0].r = i32::MAX as u32;
    assert!(rows_of_checked(&edge, 2).is_ok());
}

/// Fixtures: documents of one graph of a direct run: the engine's raw record and the `/2` contracted line
/// (`contract`), the class `gh_G_src_G` (ghost number 0, `not_requested`).
const K_RAW: &str = include_str!("../../tests/fixtures/raw_direct_gh_G_src_G.jsonl");
const K_LINE: &str = include_str!("../../tests/fixtures/contracted_direct_gh_G_src_G.jsonl");
/// The engine build of the fixtures.
const K_ENGINE: &str = "4b462edfd2b0eae43e3761f1eaa00f8cec26ff64";

/// A chunk's class sum of a direct run as `class-sum --chunk` writes it (`contract_networks.rs`: the schema `/2`, the
/// direct value form, the join's option, the constant `partial`, the join's three flagged-group fields) over a real
/// class document (that of `W W`), stating `join`: its header is the one the contraction's writer stamps.
fn direct_chunk_sum(join: &DirectStamp) -> Value {
    use feynkit_renorm::networks::formats::{CLASS_RECORD_SCHEMA_V2, DIRECT_VALUE_FORM, PARTIAL_CONSTANT};
    let mut v = class_record().to_json().unwrap();
    v["schema"] = json!(CLASS_RECORD_SCHEMA_V2);
    let h = v["header"].as_object_mut().unwrap();
    h.insert("value_form".into(), json!(DIRECT_VALUE_FORM));
    h.insert("direct_option".into(), json!(join.option));
    h.insert("constant".into(), json!(PARTIAL_CONSTANT));
    for (field, value) in join.d21_fields() {
        h.insert(field.into(), value);
    }
    // Beside them, the union of the members' erased groups (the join's), as `class-sum` writes it
    // (`contract_networks.rs`, `erased_field`); none for a join without erased groups
    if let Some((field, value)) = join.erased_field() {
        h.insert(field.into(), value);
    }
    v
}

/// Step 4d: a DIRECT run's worker reads the `/2` contracted line and its chunk sum. the raw record through the direct
/// member admission; the contracted line through THE line admission and the strict reader, its stamp kept; the
/// `partial` chunk sum through the core's chunk-sum reader with the join of the line's stamp (a sum that does not
/// state the join: `DirectClassNotAdmitted`); its rows range checked; the barrier's reading of the same line; the
/// barrier's class record through `read_any` (the `partial` sum refused by name).
/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_direct_run_reads_a_contracted_line_and_its_chunk_sum() {
    let dir = tempfile::tempdir().unwrap();
    let line: Value = serde_json::from_str(K_LINE.trim()).unwrap();
    let chunk = vec![line["id"].as_str().unwrap().to_owned()];
    // the raw record
    let raw: Value = serde_json::from_str(K_RAW.trim()).unwrap();
    let records: BTreeMap<String, Value> = [(chunk[0].clone(), raw)].into_iter().collect();
    admit_direct_raw("group gh_G_src_G chunk 0", &chunk, &records).unwrap();
    // the contracted line
    let p = dir.path().join("contracted.jsonl");
    std::fs::write(&p, K_LINE).unwrap();
    let (lines, stamps) = check_contracted_with(&from_disk, ValueForm::Plain, &p, INDEX, K_ENGINE, &chunk, true).unwrap();
    assert_eq!((lines.len(), stamps.len()), (1, 1));
    assert_eq!((stamps[0].option.as_str(), stamps[0].constant.as_str()), ("A", "not_requested"));
    // the partial chunk sum
    let join = join_direct_stamps(&stamps).unwrap();
    let sp = dir.path().join("chunk_sum.json");
    std::fs::write(&sp, direct_chunk_sum(&join).to_string()).unwrap();
    let sum = read_direct_chunk_sum(&from_disk, &sp, &stamps, ValueForm::Plain).unwrap();
    assert!(sum.header.direct.is_some(), "the join's class stamp");
    assert_eq!(rows_of_checked(&sum, 2).unwrap(), rows_of(&class_record(), 2));
    let mut other = direct_chunk_sum(&join);
    other["header"]["direct_option"] = json!("C");
    std::fs::write(&sp, other.to_string()).unwrap();
    let e = read_direct_chunk_sum(&from_disk, &sp, &stamps, ValueForm::Plain).unwrap_err();
    assert_eq!(name_of(&e), "DirectClassNotAdmitted", "{e:#}");
    assert!(format!("{e:#}").contains("ClassStampMismatch"), "{e:#}");
    // the class document
    let w = "work/gh_G_src_G/c0-x";
    std::fs::create_dir_all(dir.path().join(w)).unwrap();
    let cp = dir.path().join(w).join("contracted.jsonl");
    std::fs::write(&cp, K_LINE).unwrap();
    let rec = json!({"work_dir": w, "contracted_sha256": file_sha256(&cp).unwrap()});
    let at = [ChunkAtBarrier { chunk: 0, record: &rec }];
    let files = barrier_inputs_with(dir.path(), "gh_G_src_G", &at, 1, &chunk, INDEX, K_ENGINE, true).unwrap();
    assert_eq!(files, vec![cp]);
    // The class record (its constant the join's) is read; the `partial` sum is refused by name
    let rp = dir.path().join("class_record.json");
    let mut whole = direct_chunk_sum(&join);
    whole["header"]["constant"] = json!(join.constant);
    std::fs::write(&rp, whole.to_string()).unwrap();
    assert!(read_class_record_with(&from_disk, &rp, ValueForm::Plain, true).unwrap().header.direct.is_some());
    std::fs::write(&rp, direct_chunk_sum(&join).to_string()).unwrap();
    let e = read_class_record_with(&from_disk, &rp, ValueForm::Plain, true).unwrap_err();
    assert!(format!("{e:#}").contains("PartialClassRecord"), "{e:#}");
}

/// Step 4d: a TAGGED run is unchanged: the `/2` line, its raw record and the direct chunk sum are refused by the one
/// name `UnknownRecordFormat` by every tagged reader of the runner (the unit's, the barrier's); and a direct run
/// refuses a tagged document by the gate's names (`ContractedNotAdmitted`, `DirectRecordNotAdmitted`).
/// (A made-up document in its tagged reading: this shows how a stamp is read, no calculation with that method was run.)
#[test]
fn a_tagged_run_still_refuses_the_direct_documents_by_name() {
    let dir = tempfile::tempdir().unwrap();
    let line: Value = serde_json::from_str(K_LINE.trim()).unwrap();
    let chunk = vec![line["id"].as_str().unwrap().to_owned()];
    let p = dir.path().join("contracted.jsonl");
    std::fs::write(&p, K_LINE).unwrap();
    assert_eq!(name_of(&check_contracted(ValueForm::Plain, &p, INDEX, K_ENGINE, &chunk).unwrap_err()), "UnknownRecordFormat");
    let e = check_contracted_with(&from_disk, ValueForm::Plain, &p, INDEX, K_ENGINE, &chunk, false).unwrap_err();
    assert_eq!(name_of(&e), "UnknownRecordFormat");
    // the raw record: the format check's finding on its bytes (records_verdict refuses by it on a
    // tagged run)
    let (_, foreign) = records_of(K_RAW.as_bytes(), &dir.path().join("records.jsonl")).unwrap();
    assert!(foreign[&chunk[0]].is_some(), "{foreign:?}");
    // the barrier's reading of the same line
    let w = "work/gh_G_src_G/c0-x";
    std::fs::create_dir_all(dir.path().join(w)).unwrap();
    let cp = dir.path().join(w).join("contracted.jsonl");
    std::fs::write(&cp, K_LINE).unwrap();
    let rec = json!({"work_dir": w, "contracted_sha256": file_sha256(&cp).unwrap()});
    let at = [ChunkAtBarrier { chunk: 0, record: &rec }];
    let e = barrier_inputs(dir.path(), "gh_G_src_G", &at, 1, &chunk, INDEX, K_ENGINE).unwrap_err();
    assert_eq!(name_of(&e), "UnknownRecordFormat");
    // the direct chunk sum (and a direct class record) through the tagged class reader
    let (_, stamps) = check_contracted_with(&from_disk, ValueForm::Plain, &p, INDEX, K_ENGINE, &chunk, true).unwrap();
    let sp = dir.path().join("chunk_sum.json");
    std::fs::write(&sp, direct_chunk_sum(&join_direct_stamps(&stamps).unwrap()).to_string()).unwrap();
    assert_eq!(name_of(&read_class_record(&from_disk, &sp, ValueForm::Plain).unwrap_err()), "UnknownRecordFormat");
    assert_eq!(name_of(&read_class_record_with(&from_disk, &sp, ValueForm::Plain, false).unwrap_err()), "UnknownRecordFormat");
    // a direct run refuses the tagged documents by the gate's names
    let tp = dir.path().join("tagged.jsonl");
    let v = lines();
    write_lines(&tp, &v);
    let e = check_contracted_with(&from_disk, ValueForm::Plain, &tp, INDEX, ENGINE, &ids(&v), true).unwrap_err();
    assert_eq!(name_of(&e), "ContractedNotAdmitted", "{e:#}");
    let raw = raw_record();
    let id = raw["id"].as_str().unwrap().to_owned();
    let records: BTreeMap<String, Value> = [(id.clone(), raw)].into_iter().collect();
    let e = admit_direct_raw("group W_W chunk 0", &[id], &records).unwrap_err();
    assert_eq!(name_of(&e), "DirectRecordNotAdmitted", "{e:#}");
}

// ------------------------------------------------------------------------------------------------- flags and twins

/// The class of the pair in `tests/fixtures/erased_twin`: the engine's record of a graph with a planted numerator, whose
/// six retained groups are zero, and the line that the contraction wrote for it with the second decider's side file.
const TWIN_CLASS: &str = "B_gh_B_E_Ebar";
const TWIN_ID: &str = "B_gh_B_E_Ebar-916b30fbf2e31d6b";
const TWIN_RAW: &str = include_str!("../../../zside/tests/vectors/record_zero.json");
const TWIN_LINE: &str = include_str!("../../tests/fixtures/erased_twin/contracted.jsonl");
/// The sha256 of the side file: the frozen `second_verdicts_sha256`.
const TWIN_PIN: &str = "6839a08a3d930aa211b55a3e14aca83891c6439fd1b6298fe7e34dfd4df7e231";
/// The engine of the record (its `gammaloop_id`).
const TWIN_ENGINE: &str = "05d5ec66daeebc010b611cad722f52fb9494cd76";
/// The contraction tool's build that wrote the line.
const TWIN_TOOL: &str = "05d5ec66daeebc010b611cad722f52fb9494cd76";
/// The index model (the line's `index_model.sha256`).
const TWIN_INDEX: &str = "4492fdcec40a8009331b367d81325f9c8df7242a7d44c9a9a283e439f96c90f8";
/// The sha256 of the model file.
const TWIN_MODEL: &str = "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae";
/// The chunk sum of the twin's line, `class-sum --chunk`.
const TWIN_SUM: &str = include_str!("../../tests/fixtures/erased_twin/chunk_sum.json");

/// A one-chunk DIRECT unit of [`TWIN_CLASS`] in a fresh run directory, as compute leaves it for its checks: the
/// records, their journal and the contracted lines given; the chunk's step (1) and the run's frozen DOT-only outputs
/// both the files of `dot_only`; the chunk sum `chunk_sum` (`class-sum --chunk` of the tool over the pair's
/// line); the usage of an engine that ran (rc 0); the frozen key form the records'. The frozen identity: the run's
/// engine, tool, index model and model file (constants), the model fingerprint and row form of the sum's header, and
/// the side file's pin.
struct TwinUnit {
    dir: tempfile::TempDir,
    work: String,
    files: Vec<NamedFile>,
    spec: UnitSpec,
    frozen: Value,
    ids: Vec<String>,
}

fn twin_unit(records: &[u8], journal: &[u8], contracted: &[u8], chunk_sum: &[u8], dot_only: &Path) -> TwinUnit {
    let class = TWIN_CLASS;
    let dir = tempfile::tempdir().unwrap();
    let run = dir.path().to_path_buf();
    let mut ids: Vec<String> = records
        .split(|b| *b == b'\n')
        .filter(|l| !l.is_empty())
        .map(|l| serde_json::from_slice::<Value>(l).unwrap()["id"].as_str().unwrap().to_owned())
        .collect();
    ids.sort();
    ids.dedup();
    let copy_dot = |to: &Path| {
        std::fs::create_dir_all(to.join(class)).unwrap();
        for f in ["class_bases.jsonl".to_owned(), format!("{class}/networks.jsonl"), format!("{class}/coordinates.jsonl")] {
            std::fs::copy(dot_only.join(&f), to.join(&f)).unwrap();
        }
    };
    copy_dot(&run.join("dot_only"));
    let work = format!("work/{class}/c0-twin");
    let w = run.join(&work);
    copy_dot(&w.join("dot_only"));
    std::fs::write(w.join("records.jsonl"), records).unwrap();
    std::fs::write(w.join(RECORDS_JOURNAL), journal).unwrap();
    std::fs::write(w.join("contracted.jsonl"), contracted).unwrap();
    // the chunk sum as the tool wrote it (the negatives keep the pair's sum)
    std::fs::write(w.join("chunk_sum.json"), chunk_sum).unwrap();
    let h = serde_json::from_slice::<Value>(chunk_sum).unwrap()["header"].clone();
    let frozen = json!({
        "index_model_sha256": TWIN_INDEX, "model_fingerprint": h["model_fingerprint"], "model_sha256": TWIN_MODEL,
        "engine_commit": TWIN_ENGINE, "contraction_tool_commit": TWIN_TOOL, "row_form": h["row_form"],
        "second_verdicts_sha256": TWIN_PIN,
    });
    let order = h["order"].as_u64().unwrap() as u32;
    let mut used = json!({"graph_ids": ids});
    for k in USAGE_FIELDS {
        used[k] = json!(1);
    }
    used["engine_rc"] = json!(0);
    used["engine_signal"] = Value::Null;
    std::fs::write(w.join(USAGE), serde_json::to_string(&used).unwrap() + "\n").unwrap();
    let first: Value = serde_json::from_slice(records.split(|b| *b == b'\n').next().unwrap()).unwrap();
    std::fs::write(crate::groups::frozen_key_form_path(&run), first["key_form"].as_str().unwrap()).unwrap();
    let spec: UnitSpec = serde_json::from_value(json!({"id": unit_id(class, 0), "class": class, "stratum": "s",
        "loops": 1, "sort_key": unit_id(class, 0), "predicted_s": 1.0, "predicted_rss_mb": 1.0,
        "payload": {"group": class, "class_fields": [], "tuple": [], "chunk": 0, "chunks": 1, "first": 0,
                    "end": ids.len(), "graphs_total": ids.len(), "order": order}}))
    .unwrap();
    let files = unit_file_names(class, &work)
        .into_iter()
        .map(|n| {
            let b = std::fs::read(run.join(&n)).unwrap();
            NamedFile { path: n, sha256: sha256_hex(&b), len: b.len() as u64 }
        })
        .collect();
    TwinUnit { dir, work, files, spec, frozen, ids }
}

/// The checks of a [`TwinUnit`] as the worker of a direct run (option A) runs them, the frozen identity `frozen`.
fn twin_checks(u: &TwinUnit, frozen: &Value) -> std::result::Result<UnitOutcome, UnitFailure> {
    let direct = DirectDeclared { option: feynkit_renorm::direct_admission::DirectOptionLabel::A };
    unit_checks_with(u.dir.path(), &u.dir.path().join("dot_only"), frozen, None, &u.spec, &u.work, &u.files, Some(direct))
        .unwrap()
}

/// `(unclean_records, no_unclean_record)` of a unit's values; a failure: its stage and detail.
fn unclean_count(o: &std::result::Result<UnitOutcome, UnitFailure>) -> std::result::Result<(u64, bool), String> {
    match o {
        Ok(UnitOutcome::Values { checks, record, .. }) => {
            Ok((record["unclean_records"].as_u64().unwrap(), checks["no_unclean_record"]))
        }
        Err(f) => Err(format!("{f:?}")),
    }
}

/// The WORKER's checks of a direct unit of the pair of `tests/fixtures/erased_twin`: the raw record raises two engine flags, its admitted twin resolves them under the frozen side pin, so the unit
/// has no unclean record and the barrier takes its chunk; the raw record is unchanged. Each negative of the order (a
/// missing before-identification entry, a dirty contracted flag, an absent raw flag, a wrong side pin) and an
/// unpinned run leave the record unclean (or fail the unit), never clean.
#[test]
fn the_worker_counts_the_erased_twin_clean_and_each_negative_not() {
    let dot = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/erased_twin/dot_only");
    let check = |raw: &[u8], line: &[u8], pin: Option<&str>| {
        let u = twin_unit(raw, b"", line, TWIN_SUM.as_bytes(), &dot);
        let mut frozen = u.frozen.clone();
        match pin {
            Some(p) => frozen["second_verdicts_sha256"] = json!(p),
            None => {
                frozen.as_object_mut().unwrap().remove("second_verdicts_sha256");
            }
        }
        let o = twin_checks(&u, &frozen);
        (u, o)
    };
    let (u, o) = check(TWIN_RAW.as_bytes(), TWIN_LINE.as_bytes(), Some(TWIN_PIN));
    assert_eq!(unclean_count(&o), Ok((0, true)));
    let Ok(UnitOutcome::Values { checks, record, .. }) = &o else { unreachable!() };
    assert!(checks.values().all(|v| *v), "{checks:?}");
    assert_eq!(u.ids, vec![TWIN_ID.to_owned()]);
    // the raw record is the fixture's, byte for byte (the resolution writes nothing)
    assert_eq!(std::fs::read(u.dir.path().join(&u.work).join("records.jsonl")).unwrap(), TWIN_RAW.as_bytes());
    // the barrier: no unclean record, and the chunk's contracted file admitted
    let at = [ChunkAtBarrier { chunk: 0, record }];
    let inputs = barrier_inputs_with(u.dir.path(), TWIN_CLASS, &at, 1, &u.ids, TWIN_INDEX, TWIN_ENGINE, true).unwrap();
    assert_eq!(inputs, vec![u.dir.path().join(&u.work).join("contracted.jsonl")]);
    let (raw, line): (Value, Value) = (serde_json::from_str(TWIN_RAW.trim()).unwrap(), serde_json::from_str(TWIN_LINE.trim()).unwrap());
    let bytes = |v: &Value| serde_json::to_string(v).unwrap() + "\n";
    let not_clean = |o: &std::result::Result<UnitOutcome, UnitFailure>, why: &str| match unclean_count(o) {
        Ok(got) => assert_eq!(got, (1, false), "{why}"),
        Err(failed) => eprintln!("{why}: the unit fails ({failed})"),
    };
    // no pin, a wrong pin
    not_clean(&check(TWIN_RAW.as_bytes(), TWIN_LINE.as_bytes(), None).1, "no pin");
    not_clean(&check(TWIN_RAW.as_bytes(), TWIN_LINE.as_bytes(), Some(&"0".repeat(64))).1, "a wrong pin");
    // a missing before-identification entry
    let mut l = line.clone();
    let list = l["erased_groups"].as_array_mut().unwrap();
    let at = list.iter().position(|e| e["group"].as_str().is_some_and(|g| g.contains("/before_mass_identification/")));
    list.remove(at.unwrap());
    not_clean(&check(TWIN_RAW.as_bytes(), bytes(&l).as_bytes(), Some(TWIN_PIN)).1, "a missing before-identification entry");
    // a dirty contracted flag
    let mut l = line.clone();
    l["checks"]["logarithm"] = json!(true);
    not_clean(&check(TWIN_RAW.as_bytes(), bytes(&l).as_bytes(), Some(TWIN_PIN)).1, "a dirty contracted flag");
    // an absent raw flag (the others raised: still unclean)
    let mut r = raw.clone();
    r["checks"].as_object_mut().unwrap().remove("float");
    not_clean(&check(bytes(&r).as_bytes(), TWIN_LINE.as_bytes(), Some(TWIN_PIN)).1, "an absent raw flag");
}

/// The pair with a row label in the text of its first retained group, in the raw record, in its line and in the
/// header of their chunk sum alike; the group is named by the sha256 of the new text wherever a side names it.
fn twin_with_a_row_label() -> [Value; 3] {
    let raw: Value = serde_json::from_str(TWIN_RAW.trim()).unwrap();
    let terms = raw["retained_constant_groups"][0]["terms"].as_str().unwrap().to_owned();
    let labelled = format!("UFO::{{}}::lab(18,3)*{terms}");
    let (was, now) = (sha256_hex(terms.as_bytes()), sha256_hex(labelled.as_bytes()));
    let plant = |text: &str| -> Value {
        let text = serde_json::from_str::<Value>(text.trim()).unwrap().to_string();
        let text = text.replace(&json!(terms).to_string(), &json!(labelled).to_string());
        serde_json::from_str(&text.replace(&was, &now).replace(&was[..16], &now[..16])).unwrap()
    };
    [TWIN_RAW, TWIN_LINE, TWIN_SUM].map(plant)
}

/// The line with the one key `value`.
fn twin_line_with_key(line: &Value, value: &str) -> Value {
    let mut line = line.clone();
    line["keys"] = json!([{"r": 0, "k": 1, "by_invariant": [{"dimension_factor": {}, "j": 0, "value": value}]}]);
    line
}

/// On a direct run: a row label in a retained group that both deciders erased passes the worker and the barrier; in a
/// key beside it, or when the entry is for another text, both refuse `LabelHead`.
#[test]
fn a_row_label_passes_the_worker_and_the_barrier_only_in_an_erased_group() {
    let dot = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/erased_twin/dot_only");
    let [raw, line, sum] = twin_with_a_row_label();
    let unit = |line: &Value| {
        let (raw, line) = (raw.to_string() + "\n", line.to_string() + "\n");
        twin_unit(raw.as_bytes(), b"", line.as_bytes(), sum.to_string().as_bytes(), &dot)
    };
    let barrier = |u: &TwinUnit| {
        let p = u.dir.path().join(&u.work).join("contracted.jsonl");
        let record = json!({"work_dir": u.work, "contracted_sha256": file_sha256(&p).unwrap()});
        let at = [ChunkAtBarrier { chunk: 0, record: &record }];
        barrier_inputs_with(u.dir.path(), TWIN_CLASS, &at, 1, &u.ids, TWIN_INDEX, TWIN_ENGINE, true)
    };
    for groups in [&line["retained_constant_groups"], &sum["header"]["retained_constant_groups"]] {
        assert!(groups[0]["terms"].as_str().unwrap().contains("lab(18,3)"));
    }
    let u = unit(&line);
    let o = twin_checks(&u, &u.frozen);
    assert_eq!(unclean_count(&o), Ok((0, true)));
    let Ok(UnitOutcome::Values { checks, .. }) = &o else { unreachable!() };
    assert!(checks.values().all(|v| *v), "{checks:?}");
    assert_eq!(barrier(&u).unwrap(), vec![u.dir.path().join(&u.work).join("contracted.jsonl")]);
    let mut other = line.clone();
    let terms = &mut other["retained_constant_groups"][0]["terms"];
    *terms = json!(terms.as_str().unwrap().replacen("lab(18,3)", "lab(18,4)", 1));
    for (what, line) in [("a label in a key", twin_line_with_key(&line, "UFO::{}::lab(18,3)")), ("another text than the entry's", other)] {
        let u = unit(&line);
        let failed = unclean_count(&twin_checks(&u, &u.frozen)).expect_err(what);
        assert!(failed.contains("REFUSED [LabelHead]"), "{what}: {failed}");
        assert_eq!(name_of(&barrier(&u).expect_err(what)), "LabelHead", "{what}");
    }
}

/// The `/3` gate asks THE admission for every contracted line. On the pair, by the gate's own chunk reader and
/// class check: a line without a label gives the facts that it gave before; a label in an erased group changes no
/// refusal of the chunk; in a key, in a group without its entry, or under another index model the line is refused
/// `ContractedNotAdmitted`, with the admission's own name.
#[test]
fn the_gate_asks_the_admission_for_every_contracted_line_of_a_direct_run() {
    use crate::groups_gate::{ChunkFound, ClassFacts, ContractedFacts, Counts, DirectClassFacts, Sealed};
    let dot = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/erased_twin/dot_only");
    // the facts of the line, and what the class check refuses: (name, detail), each run in a folder of its own, whose
    // name is taken out of the details
    let gate = |[raw, line, sum]: [&Value; 3], index: &str| -> (ContractedFacts, Vec<(String, String)>) {
        let (raw, line) = (raw.to_string() + "\n", line.to_string() + "\n");
        let u = twin_unit(raw.as_bytes(), b"", line.as_bytes(), sum.to_string().as_bytes(), &dot);
        let sha = |f: &str| file_sha256(&u.dir.path().join(&u.work).join(f)).unwrap();
        let record = json!({"formulation": FORMULATION, "group": TWIN_CLASS, "work_dir": u.work,
            "graph_ids_sha256": sha256_hex(TWIN_ID.as_bytes()), "records_sha256": sha("records.jsonl"),
            "contracted_sha256": sha("contracted.jsonl"), "chunk_sum_sha256": sha("chunk_sum.json"),
            "chunk": 0, "chunks": 1, "first": 0, "end": 1, "graphs": 1});
        let unit = unit_id(TWIN_CLASS, 0);
        let direct = Some((1, unit.as_str(), Some(TWIN_PIN)));
        let (found, facts) = crate::groups_gate::read_chunk_with(
            u.dir.path(), TWIN_CLASS, 0, 1, (0, 1), Some(&u.ids), &record, &BTreeMap::new(), index, ValueForm::Plain, direct,
        );
        let ChunkFound::Values { contracted, .. } = &found else { panic!("{found:?}") };
        let line = contracted[0].clone();
        let c = ClassFacts {
            id: TWIN_CLASS.into(), status: "generated".into(), total: Some(1), ghost_number: 1, chunks_planned: 1,
            chunks: vec![found], generated: Some(u.ids.clone()), listing_invalid: vec![], networks: None,
            class_record: None, summary: None, status_entry: None,
        };
        let d = DirectClassFacts { chunks: vec![facts], class_record: None };
        let sealed = Sealed { engine_commit: TWIN_ENGINE.into(), tool_commit: TWIN_TOOL.into() };
        let out = crate::groups_gate::check_class_with(&c, &sealed, &mut Counts::default(), Some(&d));
        let folder = u.dir.path().display().to_string();
        (line, out.iter().map(|r| (r.name.to_owned(), r.detail.replace(&folder, "RUN"))).collect())
    };
    let refused = |out: &[(String, String)]| -> Vec<String> {
        out.iter().filter(|(name, _)| name == "ContractedNotAdmitted").map(|(_, detail)| detail.clone()).collect()
    };
    let read = |text: &str| -> Value { serde_json::from_str(text.trim()).unwrap() };
    let line = read(TWIN_LINE);
    let (facts, before) = gate([&read(TWIN_RAW), &line, &read(TWIN_SUM)], TWIN_INDEX);
    assert_eq!(facts, ContractedFacts::of(&line), "the facts of a line without a label");
    assert!(refused(&before).is_empty(), "{before:?}");
    // a label in an erased group: refused is what was refused without it (the facts that this test does not build)
    let [raw, line, sum] = twin_with_a_row_label();
    let (facts, out) = gate([&raw, &line, &sum], TWIN_INDEX);
    assert_eq!((facts, out), (ContractedFacts::of(&line), before.clone()));
    // the refusals of the admission, each alone beside those
    let mut unnamed = line.clone();
    unnamed["erased_groups"].as_array_mut().unwrap().remove(0);
    let in_key = twin_line_with_key(&line, "UFO::{}::lab(18,3)");
    let without = gate([&raw, &twin_line_with_key(&line, "UFO::{}::g_s^6"), &sum], TWIN_INDEX).1;
    let other_model = "0".repeat(64);
    let cases = [
        ("a label in a key", "[LabelHead]", in_key.clone(), TWIN_INDEX),
        ("a group without its entry", "[LabelHead]", unnamed, TWIN_INDEX),
        ("another index model", "[ForeignIndexModel]", line, other_model.as_str()),
    ];
    for (what, name, line, index) in cases {
        let (facts, out) = gate([&raw, &line, &sum], index);
        assert!(facts.refused.as_ref().is_some_and(|why| why.starts_with(name)), "{what}: {facts:?}");
        assert!(refused(&out).iter().any(|detail| detail.contains(TWIN_ID) && detail.contains(name)), "{what}: {out:?}");
    }
    // nothing else in the gate sees the label in a key: the other refusals are those of the same key without it
    let mut out = gate([&raw, &in_key, &sum], TWIN_INDEX).1;
    out.retain(|(name, detail)| name != "ContractedNotAdmitted" || !detail.contains("[LabelHead]"));
    assert_eq!(out, without);
}

/// A resume with ONE changed effective value is refused by name before any work (the comparison of
/// `check_frozen_sealed`) on a control run; a production run resumed with a value off its default is refused before
/// any comparison; the same effective value spelled otherwise is no mismatch.
#[test]
fn j1_a_resume_with_one_changed_switch_is_refused() {
    use gammalooprs::engine_switches::FAST_RESTORE;
    let base = json!({"engine_sha256": "e", "plan_sha256": "p"});
    let control = RunPins { control_switches: true, ..RunPins::default() };
    let shadow = engine_switches_of(|n| (n == FAST_RESTORE).then(|| "shadow".into())).expect("SETUP: shadow resolves");
    let was = identity_with_switches(None, base.clone(), &shadow, &control).unwrap();
    assert_eq!(was[ENGINE_SWITCHES][FAST_RESTORE], json!("shadow"));
    assert_eq!(was[ENGINE_SWITCHES_CONTROL], json!(true));
    // the same effective value, spelled otherwise: admitted
    let respelled = engine_switches_of(|n| (n == FAST_RESTORE).then(|| " SHADOW ".into())).unwrap();
    let now = identity_with_switches(Some(&was), base.clone(), &respelled, &control).unwrap();
    refuse_changed_identity(&was, &now).unwrap();
    // ONE effective value changed at resume (unset: the default `on`): refused by name
    let changed = engine_switches_of(|_| None).unwrap();
    let now = identity_with_switches(Some(&was), base.clone(), &changed, &control).unwrap();
    let e = refuse_changed_identity(&was, &now).unwrap_err();
    assert_eq!(name_of(&e), "FrozenIdentifier");
    let text = format!("{e:#}");
    assert!(text.contains(ENGINE_SWITCHES) && text.contains(FAST_RESTORE), "{text}");
    // a production run frozen on the defaults and resumed with the shadow mode: refused before any comparison
    let production = RunPins::default();
    let was_p = identity_with_switches(None, base.clone(), &changed, &production).unwrap();
    let e = identity_with_switches(Some(&was_p), base, &shadow, &production).unwrap_err();
    assert_eq!(name_of(&e), "EngineSwitchNotProduction");
    assert!(format!("{e:#}").contains(FAST_RESTORE));
}

/// The production identity records exactly the five switches at the engine's production defaults and nothing else
/// of an environment (no control key); an invalid value is refused by the switch's name, never quoted.
#[test]
fn j1_the_production_identity_holds_exactly_the_five_switches() {
    use gammalooprs::engine_switches::{BMHV_MEMO_CAP_BYTES, NAMES, production_defaults};
    let base = json!({"engine_sha256": "e", "plan_sha256": "p"});
    let defaults = engine_switches_of(|_| None).expect("SETUP: the defaults resolve");
    let id = identity_with_switches(None, base, &defaults, &RunPins::default()).unwrap();
    let keys: BTreeSet<&str> = id.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(keys, BTreeSet::from(["engine_sha256", "plan_sha256", ENGINE_SWITCHES]));
    let names: BTreeSet<&str> = id[ENGINE_SWITCHES].as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(names, NAMES.into_iter().collect::<BTreeSet<_>>());
    assert_eq!(id[ENGINE_SWITCHES], json!(production_defaults()));
    // an invalid value: refused by the switch's name, never quoted
    let e = engine_switches_of(|n| (n == BMHV_MEMO_CAP_BYTES).then(|| "j1-planted-cap".into())).unwrap_err();
    assert_eq!(name_of(&e), "EngineSwitchInvalid");
    let text = format!("{e:#}");
    assert!(text.contains(BMHV_MEMO_CAP_BYTES) && !text.contains("j1-planted-cap"), "{text}");
}

/// An EARLIER identity, frozen without the switch record, is compared as before, byte for byte, whatever the switches
/// (the record applies to new identities only); the gate's recomputation (`with_recorded_switches`) lets a sealed
/// record stand as sealed, leaves an earlier identity as it is, and refuses a record the engine's resolvers do not
/// admit or a control record under a production run.
#[test]
fn j1_earlier_identities_are_kept_and_the_gate_admits_a_sealed_record_again() {
    use gammalooprs::engine_switches::FAST_RESTORE;
    let base = json!({"engine_sha256": "e", "plan_sha256": "p"});
    let production = RunPins::default();
    let control = RunPins { control_switches: true, ..RunPins::default() };
    let shadow = engine_switches_of(|n| (n == FAST_RESTORE).then(|| "shadow".into())).expect("SETUP: shadow resolves");
    let defaults = engine_switches_of(|_| None).expect("SETUP: the defaults resolve");
    // an earlier identity: unchanged and admitted, even under the shadow mode
    let now = identity_with_switches(Some(&base), base.clone(), &shadow, &production).unwrap();
    assert_eq!(serde_json::to_vec(&now).unwrap(), serde_json::to_vec(&base).unwrap());
    refuse_changed_identity(&base, &now).unwrap();
    assert_eq!(with_recorded_switches(base.clone(), &base, &production).unwrap(), base);
    // a new production identity's sealed record stands as sealed
    let sealed = identity_with_switches(None, base.clone(), &defaults, &production).unwrap();
    assert_eq!(with_recorded_switches(base.clone(), &sealed, &production).unwrap(), sealed);
    // a value that is not the engine's canonical spelling: refused
    let mut spelled = sealed.clone();
    spelled[ENGINE_SWITCHES][FAST_RESTORE] = json!("ON");
    let e = with_recorded_switches(base.clone(), &spelled, &production).unwrap_err();
    assert_eq!(name_of(&e), "EngineSwitchRecord");
    // a control record: admitted under the control role only
    let sealed_c = identity_with_switches(None, base.clone(), &shadow, &control).unwrap();
    assert_eq!(with_recorded_switches(base.clone(), &sealed_c, &control).unwrap(), sealed_c);
    let e = with_recorded_switches(base, &sealed_c, &production).unwrap_err();
    assert_eq!(name_of(&e), "EngineSwitchNotProduction");
}

// ---------------------------------------------------------------------- the flags of the raw records

/// A raw record with the four flags `false`, the clean shape the engine writes (`checks_json`).
fn clean_record(id: &str) -> Value {
    json!({"id": id, "status": "ok",
           "checks": {"auxiliary_mass": false, "float": false, "logarithm": false, "master_constant": false}})
}

/// The clean record of the graph `g` with one edit.
fn edited_record(edit: impl FnOnce(&mut Value)) -> Value {
    let mut r = clean_record("g");
    edit(&mut r);
    r
}

/// The order's planted records, each the clean record with one edit.
fn planted_records() -> Vec<(&'static str, Value)> {
    vec![
        (
            "no checks",
            edited_record(|r| {
                r.as_object_mut().unwrap().remove("checks");
            }),
        ),
        ("checks not an object", edited_record(|r| r["checks"] = json!([false, false, false, false]))),
        (
            "one flag missing",
            edited_record(|r| {
                r["checks"].as_object_mut().unwrap().remove("float");
            }),
        ),
        ("a flag \"yes\"", edited_record(|r| r["checks"]["logarithm"] = json!("yes"))),
        ("an extra key true", edited_record(|r| r["checks"]["another"] = json!(true))),
    ]
}

/// The clean controls, the four flags `false`, and the four `false` with an extra key `false`.
fn clean_records() -> Vec<(&'static str, Value)> {
    vec![
        ("the four flags false", clean_record("g")),
        ("the four false and an extra key false", edited_record(|r| r["checks"]["another"] = json!(false))),
    ]
}

/// The worker's count on the one-graph unit `g` holding `record` (twin resolutions `resolved`), and the barrier's
/// reading of the sealed record the worker writes from it (`unclean_records`, its count).
fn worker_and_barrier(record: &Value, resolved: &BTreeSet<String>) -> (usize, Option<String>) {
    let ids = vec!["g".to_owned()];
    let records = BTreeMap::from([("g".to_owned(), record.clone())]);
    let unclean = unclean_graphs(&ids, &records, resolved);
    let sealed = json!({"unclean_records": unclean.len()});
    (unclean.len(), barrier_unclean_failure(&sealed, 0))
}

/// Every planted record (no `checks`, `checks` not an object, one flag missing, a flag `"yes"`, an extra key
/// `true`) is UNCLEAN in the worker's count ([`unclean_graphs`]) and its class FAILS at the barrier
/// ([`barrier_unclean_failure`] on the sealed record the worker writes). The paired positive controls (the four
/// flags `false`; the four `false` with an extra key `false`) are clean and their class passes.
#[test]
fn every_planted_record_is_unclean_in_the_worker_and_fails_its_class_at_the_barrier() {
    let none = BTreeSet::new();
    for (what, r) in planted_records() {
        assert!(record_unclean(&r) && !crate::groups::record_flags_clear(&r), "{what}");
        let (count, failure) = worker_and_barrier(&r, &none);
        assert_eq!(count, 1, "{what}: unclean in the worker's count");
        assert_eq!(failure.as_deref(), Some("unclean records: 1 (chunk 0)"), "{what}: its class fails at the barrier");
    }
    for (what, r) in clean_records() {
        assert!(!record_unclean(&r) && crate::groups::record_flags_clear(&r), "{what}");
        assert_eq!(worker_and_barrier(&r, &none), (0, None), "{what}: clean, its class passes");
    }
}

/// Twin resolutions stay as they are. The pair of `tests/fixtures/erased_twin`: its raw record raises two flags, so
/// it is unclean by the rule, and its admitted twin resolves them under the side pin (`resolved_raw_flags`,
/// unchanged), so it is not unclean in the worker's count. The paired control: without the pin nothing is resolved
/// and it is unclean. The same on a synthetic raised record: named resolved, not unclean and its class passes; not
/// resolved, unclean and its class fails.
#[test]
fn a_twin_resolved_record_is_still_not_unclean() {
    use crate::direct_readers::resolved_raw_flags;
    let raw: Value = serde_json::from_str(TWIN_RAW.trim()).unwrap();
    assert!(record_unclean(&raw), "the raw record raises its flags");
    let ids = vec![TWIN_ID.to_owned()];
    let records = BTreeMap::from([(TWIN_ID.to_owned(), raw)]);
    let count = |resolved: &BTreeSet<String>| unclean_graphs(&ids, &records, resolved).len();
    let resolved = resolved_raw_flags(TWIN_RAW.as_bytes(), Some(TWIN_LINE.as_bytes()), Some(TWIN_PIN));
    assert!(resolved.contains(TWIN_ID), "{resolved:?}");
    assert_eq!(count(&resolved), 0, "twin-resolved: not unclean");
    let unpinned = resolved_raw_flags(TWIN_RAW.as_bytes(), Some(TWIN_LINE.as_bytes()), None);
    assert!(!unpinned.contains(TWIN_ID), "{unpinned:?}");
    assert_eq!(count(&unpinned), 1, "without the pin: unclean");
    let raised = edited_record(|r| r["checks"]["logarithm"] = json!(true));
    assert_eq!(worker_and_barrier(&raised, &BTreeSet::from(["g".to_owned()])), (0, None));
    let failed = Some("unclean records: 1 (chunk 0)".to_owned());
    assert_eq!(worker_and_barrier(&raised, &BTreeSet::new()), (1, failed));
}

/// ONE rule. On every planted record, every control and the pair's raised raw record, `!record_unclean(r)` is
/// `RawFacts::of(r).flags_clear == Some(true)` (the end gate's reading), and the gate's `None` stays exactly the
/// record without a `checks` object.
#[test]
fn the_worker_and_the_end_gate_read_the_flags_by_one_rule() {
    use crate::groups_gate::RawFacts;
    let raw: Value = serde_json::from_str(TWIN_RAW.trim()).unwrap();
    let all = planted_records().into_iter().chain(clean_records()).chain([("the raised raw record", raw)]);
    for (what, r) in all {
        let gate = RawFacts::of(&r).flags_clear;
        assert_eq!(!record_unclean(&r), gate == Some(true), "{what}");
        assert_eq!(gate.is_none(), !r["checks"].is_object(), "{what}: None exactly without a checks object");
    }
}

/// THE BARRIER never reads a missing `unclean_records` as 0. A sealed unit record without it, or with one that is
/// not a non-negative integer (null, -1, 1.5, the text "0", a list), FAILS its class with the reason. The paired
/// controls: 0 passes; 2 fails as before.
#[test]
fn the_barrier_fails_a_class_whose_sealed_record_lacks_unclean_records() {
    let invalid = "unclean records: unclean_records missing or not a non-negative integer (chunk 3)";
    let missing = json!({"graphs": 3, "cleaned_records": 0});
    assert_eq!(barrier_unclean_failure(&missing, 3).as_deref(), Some(invalid));
    for v in [Value::Null, json!(-1), json!(1.5), json!("0"), json!([0])] {
        let sealed = json!({"graphs": 3, "unclean_records": v.clone(), "cleaned_records": 0});
        assert_eq!(barrier_unclean_failure(&sealed, 3).as_deref(), Some(invalid), "{v}");
    }
    assert_eq!(barrier_unclean_failure(&json!({"unclean_records": 0}), 3), None);
    let two = barrier_unclean_failure(&json!({"unclean_records": 2}), 3);
    assert_eq!(two.as_deref(), Some("unclean records: 2 (chunk 3)"));
}
