//! The order step as one library call ([`feynkit_renorm::order_loop::order_step`]),
//! end to end at order 1 on a small committed fixture: the engine's one-loop
//! records of the class `E Ebar` (the three graphs that the native generator
//! makes from the records' model, the minimal model of order 2), the loop's own
//! insertion model, a plan header of the run (its generator: the selection, the
//! model, the tool commit), an empty store of the orders below and the bases of
//! the context; and planted refusals through the same public entry: a missing
//! plan, a class list that is not a named subset of the enumeration nor the
//! enumeration, a record set of another model than the loop's own, a record
//! dropped (completeness against the native generator, by name), another
//! selection in the run's plan (one refusal of the generator identity), another
//! generator commit with the same ids (admitted, the identical ids recorded).
//!
//! The step reads records of the tagged method. The fixture's are made up for
//! these tests with the direct method, and [`tagged`] gives them the other stamp.
//! So the tests show how the step reads its input; no calculation with the
//! tagged method was run, and the values here are not its values.

use std::path::{Path, PathBuf};

use feynkit_renorm::{
    native_enumeration::SELECTION,
    order_loop::{BasesPaths, OrderStepInputs, RefusalStage, load_order_step, order_step},
    orders::ClassSelection,
    spec::Model,
};

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(rel)
}

fn gunzip(p: &Path) -> String {
    let raw = std::fs::read(p).unwrap();
    let mut t = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut t).unwrap();
    t
}

/// The class `E Ebar`, whose ids are those of its complete enumeration.
const E_EBAR: &str = "e_ebar_one_loop";
/// The component tuple `L1 L1~`, five graphs: for the tests of a group record that change several members.
const L1: &str = "l1_l1_one_loop";

/// A document of the direct method with the stamp of the tagged one.
fn tagged(direct: &str) -> serde_json::Value {
    let mut doc: serde_json::Value = serde_json::from_str(direct).unwrap();
    let fields = doc.as_object_mut().unwrap();
    for field in feynkit_renorm::direct_admission::DIRECT_FIELDS {
        fields.remove(field);
    }
    fields.insert("key_form".into(), "bmhv_blocks/2".into());
    if fields.contains_key("lorentz_scheme") {
        fields.insert("lorentz_scheme".into(), "bmhv".into());
    }
    doc
}

/// The model of the fixtures' records.
fn records_model() -> String {
    gunzip(&fixture("rigid_su2/model_order2_minimal.json.gz"))
}

/// One fixture written in the engine's layout below the test's temporary
/// directory.
struct Unpacked {
    /// The model file and `sets/<set>/{records.jsonl, dots/}`.
    work: PathBuf,
    /// The run's plan header.
    plan: PathBuf,
    /// The set of the records.
    set: PathBuf,
    /// The file of the records' model.
    model_file: PathBuf,
    /// The group record of the set.
    group: serde_json::Value,
}

/// The fixture `file` below the temporary directory `name`.
fn unpack(name: &str, file: &str) -> Unpacked {
    let root = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("order_step_{name}"));
    let _ = std::fs::remove_dir_all(&root);
    let doc: serde_json::Value =
        serde_json::from_str(&gunzip(&fixture(&format!("order_step/{file}.json.gz")))).unwrap();
    let work = root.join("work");
    let set = work.join("sets/x");
    std::fs::create_dir_all(set.join("dots")).unwrap();
    let model_json = records_model();
    let model_file = work.join("model_records.json");
    std::fs::write(&model_file, &model_json).unwrap();
    let text = |v: &serde_json::Value| v.as_str().unwrap().to_owned();
    let records: String =
        text(&doc["records.jsonl"]).lines().map(|line| format!("{}\n", tagged(line))).collect();
    std::fs::write(set.join("records.jsonl"), records).unwrap();
    std::fs::write(set.join("records.jsonl.journal"), "{\"event\":\"begin\"}\n").unwrap();
    for (d, t) in doc["dots"].as_object().unwrap() {
        std::fs::write(set.join("dots").join(d), text(t)).unwrap();
    }
    let plan = root.join("plan.json");
    std::fs::write(&plan, plan_header(&model_json, FIXTURE_COMMIT, SELECTION)).unwrap();
    // no order lies below the first
    let store = feynkit_renorm::store::OrderStore::new("sm_one_family", 1).unwrap();
    std::fs::write(root.join("lower_store.json"), store.to_json().unwrap()).unwrap();
    Unpacked { work, plan, set, model_file, group: tagged(&text(&doc["group"])) }
}

/// The generator commit the fixture's run states (and this test's build states as its own).
const FIXTURE_COMMIT: &str = "the generator of the fixture";

/// A plan header of a run: its generator (tool commit, selection) and model.
fn plan_header(model_json: &str, commit: &str, selection: &str) -> String {
    use sha2::Digest;
    let sha: String = sha2::Sha256::digest(model_json.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    serde_json::json!({"format": "gamma5-twoloop-plan/2", "tool_commit": commit,
        "tool_binary_sha256": "fixture", "selection": selection,
        "model": {"name": "model_order2_minimal", "sha256": sha}, "order": 1, "groups": []})
    .to_string()
}

const REASON: &str = "the default test of the order step on the fixture E Ebar";

fn inputs<'m>(model: &'m Model, on: &Unpacked) -> OrderStepInputs<'m> {
    let ee = vec!["E".to_owned(), "Ebar".to_owned()];
    OrderStepInputs {
        model,
        order: 1,
        target: 1,
        lower_store: on.work.with_file_name("lower_store.json"),
        sets_dirs: vec![on.work.clone()],
        own_model: fixture("order_step/own_model_order2.json.gz"),
        plan: on.plan.clone(),
        generator_commit: FIXTURE_COMMIT.to_owned(),
        bases: BasesPaths {
            counterterm: fixture("bases/sm_one_family_counterterm_Q.json.gz"),
            breaking: fixture("bases/sm_one_family_breaking_N.json.gz"),
            singular: fixture("bases_rows/singular1.json.gz"),
        },
        selection: [
            ClassSelection::subset(&[ee], REASON),
            ClassSelection::subset(&[], REASON),
        ],
    }
}

/// End to end: the partial step on `E Ebar` (ghost number 0) with no
/// ghost-number-1 class: the hand-over admitted, the class complete against
/// its enumeration, `deltaS^(1)` read off at `eps^-1`, the
/// subset's mark on the fits, and every check named with the inputs it misses (the pole identities need the
/// ghost-1 classes); the report's comparable part is JSON that reads back
/// equal.
/// (Made-up records with the stamp of the tagged method: no calculation with that method was run.)
#[test]
fn the_order_step_runs_end_to_end_on_e_ebar() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let model = Model::builtin("sm_one_family").unwrap();
    let r = order_step(&inputs(&model, &unpack("e2e", E_EBAR))).unwrap_or_else(|e| panic!("{e}"));
    let v = r.comparable(&model);
    eprintln!(
        "classes {:?}; subsets {:?}; closed {:?}; checks {}; missing {}; keys by bound {:?}; seconds {:?}",
        r.classes,
        r.subsets,
        r.closed,
        r.checks.len(),
        r.missing.len(),
        v["keys by bound"],
        r.seconds
    );
    assert_eq!((r.order, r.target), (1, 1));
    assert_eq!(r.classes[0].len(), 1);
    assert!(r.classes[1].is_empty());
    assert_eq!(r.completeness.len(), 1, "{:?}", r.completeness);
    assert_eq!(r.hand_over.records, 3);
    // a partial step says on which subset it ran
    assert!(
        r.selection
            .iter()
            .all(|s| s.as_deref().is_some_and(|s| s.contains(REASON))),
        "{:?}",
        r.selection
    );
    assert!(
        !r.subsets.is_empty() && r.subsets.iter().all(|m| m.contains(REASON)),
        "{:?}",
        r.subsets
    );
    // deltaS^(1) at its pole, non-zero on E Ebar
    assert_eq!(r.singular.keys().copied().collect::<Vec<_>>(), vec![1]);
    assert!(r.singular.values().all(|f| !f.is_zero()));
    assert!(!r.keys_by_bound.is_empty());
    // the normalisation of DeltaS^(L) is a default from order 2 on; every check with an outcome, the
    // identities named with their inputs
    assert!(r.defaults.is_empty(), "{:?}", r.defaults);
    assert_eq!(v["defaults applied"].as_array().map(Vec::len), Some(0));
    assert!(
        r.checks
            .iter()
            .any(|c| c.outcome.starts_with("not run") && !c.missing.is_empty())
    );
    assert!(!r.missing.is_empty());
    assert_eq!(
        r.closed.len(),
        r.checks.iter().filter(|c| c.outcome == "closed").count()
    );
    // the report as the driver stores it reads back equal
    let text = serde_json::to_string(&v).unwrap();
    let back: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(back, v);
    assert!(v.get("seconds").is_none());
}

/// Planted refusals through the public entry, each by stage and input:
/// a missing plan; a class list that is not a named subset of the
/// enumeration (a class outside it; a subset without its reason); records
/// made with another model than the loop's own.
/// (Made-up records with the stamp of the tagged method: no calculation with that method was run.)
#[test]
fn the_order_step_refuses_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let on = unpack("refusals", E_EBAR);
    // (1) the run's plan is missing
    let mut a = inputs(&model, &on);
    a.plan = on.work.join("no_such_plan.json");
    let e = order_step(&a).unwrap_err();
    eprintln!("(1) {e}");
    assert_eq!((e.stage, e.input.as_str()), (RefusalStage::Inputs, "plan"));
    assert!(e.reason.contains("no_such_plan.json"), "{e}");
    // (2a) a class outside the model's enumeration of ghost number 0
    let mut b = inputs(&model, &on);
    b.selection[0] = ClassSelection::subset(&[vec!["E".to_owned(), "E".to_owned()]], REASON);
    let e = order_step(&b).unwrap_err();
    eprintln!("(2a) {e}");
    assert_eq!(
        (e.stage, e.input.as_str()),
        (RefusalStage::Selection, "selection[0]")
    );
    assert!(
        e.reason.contains("not a named subset") && e.reason.contains("E E"),
        "{e}"
    );
    // (2b) a list without its reason is not a named subset
    let mut b = inputs(&model, &on);
    b.selection[0] = ClassSelection::subset(&[vec!["E".to_owned(), "Ebar".to_owned()]], " ");
    let e = order_step(&b).unwrap_err();
    eprintln!("(2b) {e}");
    assert_eq!(
        (e.stage, e.input.as_str()),
        (RefusalStage::Selection, "selection[0]")
    );
    // (3) records of another model: the loop's own model without its vertex rules
    let mut own: serde_json::Value =
        serde_json::from_str(&gunzip(&fixture("order_step/own_model_order2.json.gz"))).unwrap();
    own["vertex_rules"] = serde_json::json!([]);
    let other = on.work.with_file_name("other_model.json");
    std::fs::write(&other, own.to_string()).unwrap();
    let mut c = inputs(&model, &on);
    c.own_model = other;
    let e = order_step(&c).unwrap_err();
    eprintln!("(3) {e}");
    assert_eq!(
        (e.stage, e.input.as_str()),
        (RefusalStage::HandOver, "own_model")
    );
    // an order below the target is not provided as one call
    let mut d = inputs(&model, &on);
    d.target = 2;
    let e = order_step(&d).unwrap_err();
    assert_eq!(e.stage, RefusalStage::NotProvided);
}

/// The completeness against the native generator through the public entry:
/// a record dropped (with its graph) is refused by name; another selection in
/// the run's plan is ONE refusal of the generator identity, before any set is
/// compared; another tool commit with the same ids is admitted with the
/// identical ids recorded, and a dropped record under another commit is ONE
/// refusal of the generator identity (never a list of missing graphs). The
/// records' class order is the model's: the source's leg-order sign is +1.
/// (Made-up records with the stamp of the tagged method: no calculation with that method was run.)
#[test]
fn the_completeness_against_the_native_generator_through_the_entry() {
    let model = Model::builtin("sm_one_family").unwrap();
    // complete, in the model's order
    let on = unpack("native_ok", E_EBAR);
    let lo = load_order_step(&inputs(&model, &on)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(lo.completeness.len(), 1);
    assert_eq!(lo.completeness[0].records, 3);
    assert_eq!(lo.completeness[0].graphs, 3);
    let src = lo.sets.source(&model, &lo.own_model_json).unwrap();
    let ee = vec!["E".to_owned(), "Ebar".to_owned()];
    assert_eq!(src.leg_order_signs().get(&ee), Some(&1));
    // another commit, the same ids: admitted, recorded
    let mut b = inputs(&model, &on);
    b.generator_commit = "another build".into();
    let lo = load_order_step(&b).unwrap_or_else(|e| panic!("{e}"));
    assert!(
        lo.completeness[0]
            .generator_note
            .contains("the id sets of this class are equal"),
        "{}",
        lo.completeness[0].generator_note
    );
    // a dropped record
    let on = unpack("native_dropped", E_EBAR);
    let set = &on.set;
    let text = std::fs::read_to_string(set.join("records.jsonl")).unwrap();
    let mut lines: Vec<&str> = text.lines().collect();
    let gone: serde_json::Value = serde_json::from_str(lines.remove(0)).unwrap();
    let gid = gone["id"].as_str().unwrap();
    std::fs::write(set.join("records.jsonl"), lines.join("\n") + "\n").unwrap();
    std::fs::remove_file(set.join("dots").join(format!("{gid}.dot"))).unwrap();
    let e = match load_order_step(&inputs(&model, &on)) {
        Err(e) => e,
        Ok(_) => panic!("a dropped record was admitted"),
    };
    eprintln!("dropped: {e}");
    assert_eq!(e.stage, RefusalStage::Completeness);
    assert!(
        e.reason.contains(&format!("graph {gid}")) && e.reason.contains("has no record"),
        "{e}"
    );
    let mut c = inputs(&model, &on);
    c.generator_commit = "another build".into();
    let e = match load_order_step(&c) {
        Err(e) => e,
        Ok(_) => panic!("a dropped record was admitted"),
    };
    assert!(
        e.reason
            .contains("the generator of this build (commit another build) is not the run's")
            && !e.reason.contains("has no record"),
        "{e}"
    );
    // another selection in the run's plan
    let mut other = inputs(&model, &on);
    other.plan = on.work.with_file_name("plan_other_selection.json");
    std::fs::write(&other.plan, plan_header(&records_model(), FIXTURE_COMMIT, "another selection")).unwrap();
    let e = match load_order_step(&other) {
        Err(e) => e,
        Ok(_) => panic!("another selection was admitted"),
    };
    assert!(
        e.reason
            .contains("the generator of this build is not the run's: selection"),
        "{e}"
    );
}

/// A class ALL of whose records, and whose group record, have NO key (every coefficient zero; the
/// a run has classes like that, with a group record `keys: []`): the fixture's records of `E Ebar`
/// with every key removed. The reader, the completeness (the
/// records are the native graphs), the fit and the order step admit it as a class WITH records
/// whose data are zero: `deltaS^(1)` zero, the class taken, not a class without
/// records and not a "computed zero" without records; its group record with `keys: []` is read and
/// admitted with its members.
/// (Made-up records with the stamp of the tagged method: no calculation with that method was run.)
#[test]
fn a_class_whose_records_have_no_key_is_read_as_zero_with_its_records() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let model = Model::builtin("sm_one_family").unwrap();
    let mut on = unpack("all_zero", E_EBAR);
    let set = on.set.clone();
    let text = std::fs::read_to_string(set.join("records.jsonl")).unwrap();
    let mut out = String::new();
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let mut r: serde_json::Value = serde_json::from_str(line).unwrap();
        r["keys"] = serde_json::json!([]);
        r["keys_before_mass_identification"] = serde_json::json!([]);
        r["key_terms"] = serde_json::json!([]);
        out.push_str(&r.to_string());
        out.push('\n');
    }
    std::fs::write(set.join("records.jsonl"), out).unwrap();
    let r = order_step(&inputs(&model, &on)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(r.hand_over.records, 3);
    assert_eq!(r.completeness.len(), 1);
    assert_eq!(r.completeness[0]["records"], 3);
    assert!(
        r.classes[0].iter().any(|c| c == "E Ebar"),
        "{:?}",
        r.classes
    );
    assert!(r.computed_zero.is_empty(), "{:?}", r.computed_zero);
    assert_eq!(r.singular.keys().copied().collect::<Vec<_>>(), vec![1]);
    assert!(
        r.singular.values().all(|f| f.is_zero()),
        "deltaS^(1) is not zero"
    );
    // the group record with keys [] over the same members
    on.group["keys"] = serde_json::json!([]);
    let gp = on.work.with_file_name("group.json");
    std::fs::write(&gp, on.group.to_string()).unwrap();
    let mut gs = feynkit_renorm::engine_sets::read_group_record(
        &gp,
        &set.join("records.jsonl"),
        &set.join("dots"),
        &on.model_file,
    )
    .unwrap_or_else(|e| panic!("{e}"));
    let lo = load_order_step(&inputs(&model, &on)).unwrap();
    let ctx = feynkit_renorm::order_loop::native_context(&gs, &on.plan, FIXTURE_COMMIT, model.name())
        .unwrap();
    let c = gs
        .check_completeness(&ctx)
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!((c[0].records, c[0].graphs), (3, 3));
    gs.source(&model, &lo.own_model_json)
        .unwrap_or_else(|e| panic!("{e}"));
}

/// A group record's members are read from their records file through its journal's `begin` line (`read_group_record`):
/// read with the run's tagged `begin`; refused `SchemeUndeclared` by name for each form of "no readable `begin`" (no
/// journal, 0 bytes, a torn or unparseable first line, a first line that is not `begin`), and `DirectRunNotFinished`
/// under a direct `begin` without a `finished` line (a direct file is checked complete before any line is parsed).
/// (Made-up records with the stamp of the tagged method: no calculation with that method was run.)
#[test]
fn a_group_record_is_read_through_its_records_journal() {
    let Unpacked { work, set, model_file, group, .. } = unpack("group_journal", L1);
    let gp = work.with_file_name("group.json");
    std::fs::write(&gp, group.to_string()).unwrap();
    let records = set.join("records.jsonl");
    let journal = set.join("records.jsonl.journal");
    let read = || {
        feynkit_renorm::engine_sets::read_group_record(&gp, &records, &set.join("dots"), &model_file)
            .map(|_| ())
            .map_err(|e| e.to_string())
    };
    read().unwrap_or_else(|e| panic!("with its journal: {e}"));
    for (form, bytes, name) in [
        ("no journal", None, "SchemeUndeclared"),
        ("a 0-byte journal", Some(""), "SchemeUndeclared"),
        ("a torn first line", Some("{\"event\":\"beg"), "SchemeUndeclared"),
        ("an unparseable first line", Some("not json\n{\"event\":\"begin\"}\n"), "SchemeUndeclared"),
        ("a first line that is not begin", Some("{\"event\":\"started\",\"id\":\"g\",\"attempt\":1}\n"), "SchemeUndeclared"),
        ("a direct begin", Some("{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv_direct\"}\n"), "DirectRunNotFinished"),
    ] {
        match bytes {
            None => std::fs::remove_file(&journal).unwrap(),
            Some(text) => std::fs::write(&journal, text).unwrap(),
        }
        let e = read().expect_err(form);
        assert!(e.contains(&format!("group: REFUSED {name}")), "{form}: {e}");
    }
}

/// `records` with `term` added to the key `(r, k)` of the LAST record of `id` (the one the reader keeps): `(value)+(term)`,
/// or the key `term` when the record lacks it.
fn add_to_key(records: &mut [serde_json::Value], id: &str, (r, k): (u64, u64), term: &str) {
    let rec = records.iter_mut().rev().find(|x| x["id"] == id).unwrap();
    let keys = rec["keys"].as_array_mut().unwrap();
    match keys.iter_mut().find(|x| x["r"] == r && x["k"] == k) {
        Some(key) => {
            let v = key["value"].as_str().unwrap().to_owned();
            key["value"] = serde_json::json!(format!("({v})+({term})"));
        }
        None => keys.push(serde_json::json!({"r": r, "k": k, "value": term})),
    }
}

/// `records` with the key `(r, k)` of the last record of `id` multiplied by `factor` (`(value)*(factor)`; a key the
/// record lacks is added as `UFO::ee^2*(factor)`).
fn multiply_key(records: &mut [serde_json::Value], id: &str, (r, k): (u64, u64), factor: &str) {
    let rec = records.iter_mut().rev().find(|x| x["id"] == id).unwrap();
    let keys = rec["keys"].as_array_mut().unwrap();
    match keys.iter_mut().find(|x| x["r"] == r && x["k"] == k) {
        Some(key) => {
            let v = key["value"].as_str().unwrap().to_owned();
            key["value"] = serde_json::json!(format!("({v})*({factor})"));
        }
        None => keys.push(serde_json::json!({"r": r, "k": k, "value": format!("UFO::ee^2*({factor})")})),
    }
}

/// The member `id` restated with `loops` loops in the group (its weight at order 3) and in its last record.
fn restate_loops(group: &mut serde_json::Value, records: &mut [serde_json::Value], id: &str, loops: u32) {
    let m = group["graphs"].as_array_mut().unwrap().iter_mut().find(|m| m["id"] == id).unwrap();
    m["loops"] = serde_json::json!(loops);
    m["weight"] = serde_json::json!(if loops % 2 == 1 { 1 } else { -1 });
    records.iter_mut().rev().find(|x| x["id"] == id).unwrap()["loops"] = serde_json::json!(loops);
}

/// The tagged group import (`read_group_record`) rechecks EVERY member's own keys under the member's own loop count
/// before the group's sum is read, whatever its flags say, and narrows the group's order exactly. The fixture's group
/// (the tuple `L1 L1~`, ghost number 0, five members of one loop, two of them restated with 2) is read at order 3 (the weights `(-1)^(3 - L)`); each
/// case is planted in the members' records, the group's keys untouched (the sum the reader in an earlier version admits
/// with its synthetic `loops = order`). The cases: positive L=3 (a member restated with 3 loops, its `(0, 1)` times `1
/// + zeta(3)`: read); the witness, an L=1 member's `(0, 1)` times `1 + zeta(3)` (refused at L = 1, which the order-3
/// aggregate admits at `(0, 1)`); the same at L=2; the witness with every engine flag written cleared; two opposite
/// illegal parts that cancel in the sum, at `(0, 1)` of two L=1 members and at `(0, 2)`, disallowed even at L=3, of two
/// members restated with 3 loops; a non-linear constant (`(0, 1)` times `zeta(3)^2` on an L=3 member); the order
/// 4294967299. In an earlier version every refusal below is an `Ok` (no member key is read, the order is cast `as
///   u32`).
/// (Made-up records with the stamp of the tagged method: no calculation with that method was run.)
#[test]
fn the_group_import_rechecks_every_member_under_its_own_loops() {
    use serde_json::{Value, json};
    let Unpacked { work, set, model_file, mut group, .. } = unpack("members", L1);
    let records_path = set.join("records.jsonl");
    let mut original: Vec<Value> = std::fs::read_to_string(&records_path)
        .unwrap()
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    group["order"] = json!(3);
    let members: Vec<String> = original.iter().map(|r| r["id"].as_str().unwrap().to_owned()).collect();
    assert!(members.len() == 5 && original.iter().all(|r| r["loops"] == 1), "{members:?}");
    for id in &members[3..] {
        restate_loops(&mut group, &mut original, id, 2);
    }
    let ids = |loops: i64| -> Vec<String> {
        group["graphs"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|m| m["loops"] == loops)
            .map(|m| m["id"].as_str().unwrap().to_owned())
            .collect()
    };
    let (one, two) = (ids(1), ids(2));
    assert!(one.len() >= 2 && two.len() >= 2, "members of 1 and 2 loops: {} and {}", one.len(), two.len());
    let gp = work.with_file_name("group.json");
    let read = |g: &Value, records: &[Value]| -> Result<(), String> {
        std::fs::write(&gp, g.to_string()).unwrap();
        let lines: Vec<String> = records.iter().map(Value::to_string).collect();
        std::fs::write(&records_path, lines.join("\n")).unwrap();
        feynkit_renorm::engine_sets::read_group_record(&gp, &records_path, &set.join("dots"), &model_file)
            .map(|_| ())
            .map_err(|e| e.to_string())
    };
    let witness = "1+symbolica::zeta(3)";
    let at = |id: &str, loops: u32, (r, k): (u32, u32)| {
        format!(
            "{id} ({loops} loops): the graph's own key ({r}, {k}) before any sum: the constant zeta3 at the engine key (r, k) = ({r}, {k}) of a tagged record, ghost number 0, L = {loops}"
        )
    };
    let mut cases: Vec<(&str, Value, Vec<Value>, Option<String>)> = Vec::new();
    cases.push(("control: the group at order 3", group.clone(), original.clone(), None));
    {
        let (mut g, mut r) = (group.clone(), original.clone());
        restate_loops(&mut g, &mut r, &two[0], 3);
        multiply_key(&mut r, &two[0], (0, 1), witness);
        cases.push(("positive L=3: (0, 1) times 1 + zeta(3)", g, r, None));
    }
    {
        let mut r = original.clone();
        multiply_key(&mut r, &one[0], (0, 1), witness);
        cases.push(("the witness: L=1 at order 3", group.clone(), r, Some(at(&one[0], 1, (0, 1)))));
    }
    {
        let mut r = original.clone();
        multiply_key(&mut r, &two[0], (0, 1), witness);
        cases.push(("L=2 at order 3", group.clone(), r, Some(at(&two[0], 2, (0, 1)))));
    }
    {
        let mut r = original.clone();
        multiply_key(&mut r, &one[0], (0, 1), witness);
        let rec = r.iter_mut().rev().find(|x| x["id"] == one[0].as_str()).unwrap();
        rec["checks"] = json!({"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false, "clean": true});
        cases.push(("cleared flags: the witness, every engine flag written false", group.clone(), r, Some(at(&one[0], 1, (0, 1)))));
    }
    {
        let mut r = original.clone();
        add_to_key(&mut r, &one[0], (0, 1), "UFO::ee^2*symbolica::zeta(3)");
        add_to_key(&mut r, &one[1], (0, 1), "-UFO::ee^2*symbolica::zeta(3)");
        cases.push(("opposite-sign cancellation at (0, 1), two L=1 members", group.clone(), r, Some(at(&one[0], 1, (0, 1)))));
    }
    {
        let (mut g, mut r) = (group.clone(), original.clone());
        restate_loops(&mut g, &mut r, &two[0], 3);
        restate_loops(&mut g, &mut r, &two[1], 3);
        add_to_key(&mut r, &two[0], (0, 2), "UFO::ee^2*symbolica::zeta(3)");
        add_to_key(&mut r, &two[1], (0, 2), "-UFO::ee^2*symbolica::zeta(3)");
        cases.push(("opposite-sign cancellation at (0, 2), disallowed even at L=3", g, r, Some(at(&two[0], 3, (0, 2)))));
    }
    {
        let (mut g, mut r) = (group.clone(), original.clone());
        restate_loops(&mut g, &mut r, &two[0], 3);
        multiply_key(&mut r, &two[0], (0, 1), "symbolica::zeta(3)^2");
        cases.push((
            "non-linear: (0, 1) times zeta(3)^2 at L=3",
            g,
            r,
            Some(format!("{} (3 loops): the graph's own key (0, 1) before any sum: not linear in the declared constants", two[0])),
        ));
    }
    {
        let mut g = group.clone();
        g["order"] = json!(4294967299_u64);
        cases.push((
            "the order 4294967299 (the weights of its parity, that of 3)",
            g,
            original.clone(),
            Some("REFUSED [NotExactInteger] at engine_sets::read_group_record: the group's order does not fit u32: 4294967299".to_owned()),
        ));
    }
    for (name, g, r, want) in &cases {
        match (read(g, r), want) {
            (Ok(()), None) => {}
            (Err(e), Some(w)) => assert!(e.contains(w.as_str()), "{name}: {e}\n  wanted: {w}"),
            (got, want) => panic!("{name}: {got:?}, wanted {want:?}"),
        }
    }
}
