//! Focused tests of the runner's pre-use binding (`crate::multiplet::with_model_admission`, the seeded refusal before
//! the seal, and the config's pins). Each test builds the three run inputs the binding reads (the run model, the
//! plan, the rank table) and the identity's digests of them, as `multiplet_identity` states them; the identity is
//! otherwise opaque here. The genuine record of [`genuine`] is assembled here, its pre-launch evidence a stand-in.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::group_plan::plan3::MODEL_ADMISSION_FIELD;
use feynkit_renorm::pre_use_route as route;
use serde_json::{Value, json};

use super::GroupsConfig;
use crate::multiplet::{ModelAdmissionPin, RunPins, SeedPin, refuse_seed_on_pre_use_route, with_model_admission};

const PIN: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
const OTHER: &str = "fedcba9876543210fedcba9876543210fedcba9876543210fedcba9876543210";

/// A run model holding an index-model block whose flavour group's two spaces have the dimension `dim`.
fn model_text(dim: Value) -> String {
    let block = json!({
        "format": feynkit_renorm::index_model::FORMAT,
        "conventions": {},
        "index_spaces": [
            {"name": "gen", "dim": dim, "dual": "genbar"},
            {"name": "genbar", "dim": dim, "dual": "gen"},
        ],
        "groups": [{"name": "flavour", "kind": "flavour", "spaces": {"Q": "gen", "Qbar": "genbar"}}],
        "gradings": [],
        "tensors": [],
        "particles": {},
        "rules": {},
    });
    json!({"extensions": {"hepkit_renorm": {"index_model": block}}}).to_string()
}

/// The three inputs and the identity's digests of them: a symbolic or numeric run model, a plan with `port` (none
/// when `None`) and `pin` (no key when `None`).
struct Run {
    _dir: tempfile::TempDir,
    root: PathBuf,
    inputs: BTreeMap<String, PathBuf>,
    identity: Value,
}

fn write(path: &Path, bytes: &[u8]) -> PathBuf {
    std::fs::write(path, bytes).unwrap();
    path.to_path_buf()
}

fn run(symbolic: bool, port: Option<&str>, pin: Option<&str>) -> Run {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().to_path_buf();
    let model = model_text(if symbolic { json!("N_g") } else { json!(3) });
    let mut plan = json!({"format": feynkit_renorm::group_plan::plan3::PLAN3_FORMAT, "order": 3});
    if let Some(p) = port {
        plan["port_model"] = json!(p);
    }
    if let Some(p) = pin {
        plan[MODEL_ADMISSION_FIELD] = json!(p);
    }
    let plan = plan.to_string();
    let table = json!({"layouts": {"multiplet": {"rules": []}}}).to_string();
    let inputs = BTreeMap::from([
        ("rules".to_owned(), write(&root.join("rules.json"), model.as_bytes())),
        ("plan".to_owned(), write(&root.join("plan.json"), plan.as_bytes())),
        ("rank_table".to_owned(), write(&root.join("rank_table.json"), table.as_bytes())),
    ]);
    let identity = json!({
        "model_sha256": sha256_hex(model.as_bytes()),
        "plan_sha256": sha256_hex(plan.as_bytes()),
        "rank_table_sha256": sha256_hex(table.as_bytes()),
        "other": "kept",
    });
    Run { _dir: dir, root, inputs, identity }
}

fn pins(order: Option<u32>, record: Option<(&Path, &str)>) -> RunPins {
    RunPins {
        run_order: order,
        model_admission: record.map(|(path, sha256)| ModelAdmissionPin {
            path: path.to_path_buf(),
            sha256: sha256.to_owned(),
            composition_producer_sha256: None,
        }),
        ..Default::default()
    }
}

/// The refusal name of a binding (`REFUSED [<name>] ..`).
fn refused(r: eyre::Result<Value>) -> String {
    let e = format!("{:#}", r.expect_err("a refusal"));
    let name = e.split_once("REFUSED [").and_then(|(_, rest)| rest.split_once(']')).map(|(n, _)| n.to_owned());
    name.unwrap_or_else(|| panic!("no refusal name in {e}"))
}

#[test]
fn a_sealed_order_reads_nothing_and_keeps_the_identity() {
    let identity = json!({"model_sha256": "x", "kept": true});
    let none = BTreeMap::from([("rules".to_owned(), PathBuf::from("/nonexistent/rules.json"))]);
    for order in [1, 2] {
        let out = with_model_admission(identity.clone(), &none, &pins(Some(order), None)).expect("nothing read");
        assert_eq!(out, identity, "order {order}: the identity as before");
        let r = with_model_admission(identity.clone(), &none, &pins(Some(order), Some((Path::new("/r"), PIN))));
        assert_eq!(refused(r), route::STATED_NOT_REQUIRED);
    }
}

#[test]
fn a_numeric_run_on_the_route_keeps_the_identity_and_refuses_a_record() {
    let r = run(false, Some("sm_one_family"), None);
    let out = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None)).expect("a numeric run");
    assert_eq!(out, r.identity, "no model_admission_sha256 on the numeric route");
    let record = write(&r.root.join("record.json"), b"{}\n");
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), Some((&record, PIN))));
    assert_eq!(refused(x), route::STATED_NOT_REQUIRED);
    let r = run(false, Some("sm_one_family"), Some(PIN));
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(4), None));
    assert_eq!(refused(x), route::STATED_NOT_REQUIRED, "a pinned plan on the numeric route");
}

#[test]
fn a_symbolic_run_needs_the_plans_pin_and_the_configured_record() {
    // an older /3 plan (no key): cannot launch
    let r = run(true, Some("sm_ng"), None);
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None))), route::PIN_NOT_STATED);
    let record = write(&r.root.join("record.json"), b"{}\n");
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), Some((&record, PIN))));
    assert_eq!(refused(x), route::PIN_NOT_STATED, "a configured record does not replace the plan's pin");
    // a pinned plan without the configured record
    let r = run(true, Some("sm_ng"), Some(PIN));
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None))), route::RECORD_NOT_GIVEN);
    // the config's pin is not the plan's
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), Some((Path::new("/r"), OTHER))));
    assert_eq!(refused(x), route::PIN_NOT_THE_PLAN);
}

#[test]
fn the_record_is_checked_by_the_consumers_check_on_the_runs_bytes() {
    use feynkit_renorm::model_admission::{RECORD_MALFORMED, RECORD_NOT_THE_PIN, RECORD_UNREADABLE};
    // the configured record missing
    let r = run(true, Some("sm_ng"), Some(PIN));
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), Some((&r.root.join("none.json"), PIN))));
    assert_eq!(refused(x), RECORD_UNREADABLE);
    // a substituted record: its bytes are not the pin
    let record = write(&r.root.join("record.json"), b"{}\n");
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), Some((&record, PIN))));
    assert_eq!(refused(x), RECORD_NOT_THE_PIN);
    // a file that IS the pin but no record
    let bytes = b"not a record\n";
    let pin = sha256_hex(bytes);
    let r = run(true, Some("sm_ng"), Some(&pin));
    let record = write(&r.root.join("record.json"), bytes);
    let x = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), Some((&record, &pin))));
    assert_eq!(refused(x), RECORD_MALFORMED);
}

#[test]
fn a_relabelled_or_missing_port_cannot_downgrade_a_symbolic_run() {
    let r = run(true, Some("sm_one_family"), None);
    assert_eq!(
        refused(with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None))),
        route::PORT_NOT_THE_RUN_MODEL
    );
    let r = run(true, None, None);
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None))), route::PORT_NOT_STATED);
    // a symbolic port over a numeric run model is refused too (here for its missing pin; with a record, the model's
    // agreement is read after the record's check: `feynkit_renorm::pre_use_route`'s tests)
    let r = run(false, Some("sm_ng"), None);
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None))), route::PIN_NOT_STATED);
}

/// The plans of the sealed orders 1 and 2 keep their planning port (`sm_one_family`) over symbolic bytes: nothing
/// is read there and the identity is as before. At order 3 or above the plan's port is the writer's `--port-model`
/// resolved by the step's resolver (`pre_use_route::plan_port`): a plan of `sm_ng` passes the port's agreement and
/// reaches the check (here refused by it: no genuine record), at the first freeze, the worker's open, a restart and
/// the gate alike (they all bind through `with_model_admission`); the one-family port is refused there, never a
/// fallback.
#[test]
fn the_sealed_plans_keep_their_planning_port_and_a_new_plan_states_the_steps_port() {
    use feynkit_renorm::model_admission::RECORD_UNREADABLE;
    let sealed = run(true, Some("sm_one_family"), None);
    for order in [1, 2] {
        let out =
            with_model_admission(sealed.identity.clone(), &sealed.inputs, &pins(Some(order), None)).expect("sealed");
        assert_eq!(out, sealed.identity, "order {order}: a sealed plan as before");
    }
    let new = run(true, Some("sm_ng"), Some(PIN));
    let missing = new.root.join("none.json");
    let x = with_model_admission(new.identity.clone(), &new.inputs, &pins(Some(3), Some((&missing, PIN))));
    assert_eq!(refused(x), RECORD_UNREADABLE, "the step's port passes the agreement; the check before the first use decides");
    let x = with_model_admission(sealed.identity.clone(), &sealed.inputs, &pins(Some(3), None));
    assert_eq!(refused(x), route::PORT_NOT_THE_RUN_MODEL, "the one-family port at order 3: refused");
}

#[test]
fn an_unstated_order_refuses_a_symbolic_run_model_only() {
    let r = run(true, Some("sm_ng"), None);
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &pins(None, None))), route::ORDER_NOT_STATED);
    let r = run(false, Some("sm_one_family"), None);
    assert_eq!(with_model_admission(r.identity.clone(), &r.inputs, &pins(None, None)).unwrap(), r.identity);
}

#[test]
fn the_bytes_read_are_the_bytes_the_identity_hashed() {
    let r = run(true, Some("sm_ng"), Some(PIN));
    for key in ["model_sha256", "plan_sha256", "rank_table_sha256"] {
        let mut identity = r.identity.clone();
        identity[key] = json!(OTHER);
        let record = write(&r.root.join("record.json"), b"{}\n");
        let x = with_model_admission(identity, &r.inputs, &pins(Some(3), Some((&record, PIN))));
        assert_eq!(refused(x), route::INPUT_CHANGED, "{key}");
    }
}

#[test]
fn a_seeded_symbolic_run_on_the_route_is_refused_before_its_seal() {
    let seed = SeedPin { source_run: PathBuf::from("/nonexistent/source"), unseeded_units: vec![] };
    let seeded = |order: Option<u32>| RunPins { seed: Some(seed.clone()), ..pins(order, None) };
    let r = run(true, Some("sm_ng"), None);
    let e = format!("{:#}", refuse_seed_on_pre_use_route(&r.inputs, &seeded(Some(3))).unwrap_err());
    assert!(e.contains(route::SEEDED), "{e}");
    let e = format!("{:#}", refuse_seed_on_pre_use_route(&r.inputs, &seeded(None)).unwrap_err());
    assert!(e.contains(route::SEEDED), "{e}");
    refuse_seed_on_pre_use_route(&r.inputs, &seeded(Some(2))).expect("a sealed order: nothing read");
    refuse_seed_on_pre_use_route(&r.inputs, &pins(Some(3), None)).expect("an unseeded run");
    let r = run(false, Some("sm_one_family"), None);
    refuse_seed_on_pre_use_route(&r.inputs, &seeded(Some(3))).expect("a numeric run");
}

#[test]
fn the_configs_pins_carry_its_order_and_record_and_project_as_before_without_one() {
    let base = "name = \"g\"\norder = 3\nmax_graphs_per_chunk = 10\nrow_form = \"default\"\n";
    let read = |text: &str| -> GroupsConfig { toml::Value::Table(toml::from_str(text).unwrap()).try_into().unwrap() };
    let plain = read(base);
    let p = plain.pins().unwrap();
    assert_eq!((p.run_order, p.model_admission.clone()), (Some(3), None));
    let science = toml::Value::try_from(&plain).unwrap();
    assert!(science.get("model_admission").is_none(), "a run without the record projects as before");
    let with = format!("{base}model_admission = {{ path = \"/r/record.json\", sha256 = \"{PIN}\" }}\n");
    let pinned = read(&with);
    let pin =
        ModelAdmissionPin { path: PathBuf::from("/r/record.json"), sha256: PIN.to_owned(), composition_producer_sha256: None };
    assert_eq!(pinned.pins().unwrap().model_admission, Some(pin.clone()));
    assert_eq!(toml::Value::try_from(&pinned).unwrap().get("model_admission").cloned(), Some(toml::Value::try_from(&pin).unwrap()));
    // the gate's reading of the same table
    let table: toml::Table = toml::from_str(&with).unwrap();
    assert_eq!(RunPins::of_backend(&table).unwrap(), pinned.pins().unwrap());
    // an unknown key of the pin is refused
    let bad = format!("{base}model_admission = {{ path = \"/r\", sha256 = \"{PIN}\", kind = \"x\" }}\n");
    let table: toml::Table = toml::from_str(&bad).unwrap();
    assert!(toml::Value::Table(table.clone()).try_into::<GroupsConfig>().is_err());
    assert!(RunPins::of_backend(&table).is_err());
}

/// `groups-dots` runs THE shared admission (`crate::multiplet::admit_before_dots`) before any generation, reuse or
/// write of the DOT cache. Each refusal leaves the run directory exactly as it was (no `dots/`, no freeze; a frozen
/// file unchanged): a plan without the pin, a pinned plan without the configured record, a missing record, a record
/// that is not its pin (replaced, also after the run was frozen), a configured pin that is not the plan's, and an
/// order-three plan under a copied order-two config (refused, not passed by the sealed-order exemption). A numeric run
/// passes and writes nothing.
#[test]
fn groups_dots_admits_the_record_before_any_dot_write() {
    use crate::multiplet::admit_before_dots;
    use feynkit_renorm::model_admission::{RECORD_NOT_THE_PIN, RECORD_UNREADABLE};
    fn at(r: &Run) -> PathBuf {
        let d = r.root.join("run");
        std::fs::create_dir_all(&d).unwrap();
        d
    }
    fn names(d: &Path) -> Vec<String> {
        let mut v: Vec<String> =
            std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
        v.sort();
        v
    }
    let dots = |r: &Run, p: &RunPins| -> String {
        let d = at(r);
        let before = names(&d);
        let name = refused(admit_before_dots(&d, &r.inputs, "default", p).map(|()| Value::Null));
        assert_eq!(names(&d), before, "{name}: nothing written");
        name
    };
    let r = run(true, Some("sm_ng"), None);
    assert_eq!(dots(&r, &pins(Some(3), None)), route::PIN_NOT_STATED);
    let r = run(true, Some("sm_ng"), Some(PIN));
    assert_eq!(dots(&r, &pins(Some(3), None)), route::RECORD_NOT_GIVEN);
    assert_eq!(dots(&r, &pins(Some(3), Some((&r.root.join("none.json"), PIN)))), RECORD_UNREADABLE);
    let record = write(&r.root.join("record.json"), b"{}\n");
    assert_eq!(dots(&r, &pins(Some(3), Some((&record, PIN)))), RECORD_NOT_THE_PIN);
    assert_eq!(dots(&r, &pins(Some(3), Some((&record, OTHER)))), route::PIN_NOT_THE_PLAN);
    // replaced after the run was frozen: refused before the frozen identifiers are recomputed, the freeze kept
    let frozen = crate::groups::frozen_path(&at(&r));
    let mut was = json!({});
    was[MODEL_ADMISSION_FIELD] = json!(PIN);
    let text = was.to_string();
    write(&frozen, text.as_bytes());
    assert_eq!(dots(&r, &pins(Some(3), Some((&record, PIN)))), RECORD_NOT_THE_PIN);
    assert_eq!(std::fs::read_to_string(&frozen).unwrap(), text, "the freeze unchanged");
    // an order-three plan under a copied order-two config
    let r = run(true, Some("sm_ng"), Some(PIN));
    assert_eq!(dots(&r, &pins(Some(2), None)), "PlanMismatch");
    // a numeric run on the route: admitted, nothing written (not frozen: no identifiers recomputed)
    let r = run(false, Some("sm_one_family"), None);
    let d = at(&r);
    admit_before_dots(&d, &r.inputs, "default", &pins(Some(3), None)).expect("a numeric run");
    assert!(names(&d).is_empty());
}

// ------------------------------------------ the trusted composition and the seal

/// The lower store's pin a composition states (a stand-in).
const LOWER_STORE: &str = "c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3";
/// The lower store's producer report pin (a stand-in).
const LOWER_REPORT: &str = "d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4";

fn canonical(v: &Value) -> Vec<u8> {
    let mut b = feynkit_renorm::index_model::canonical_json_bytes(v);
    b.push(b'\n');
    b
}

/// A genuine record of a run ([`genuine`]) and its maker's composition files.
struct Genuine {
    record: PathBuf,
    pin: String,
    producer: PathBuf,
    producer_sha: String,
    store: PathBuf,
}

/// A GENUINE pre-use record of the run `r`'s model and rank table in the form (`model_admission::check_pre_use`),
/// assembled here: the direct symbolic write of order 3 with every input file pinned, the regeneration byte-equal, the
/// pre-launch evidence a STAND-IN of the stages (unbound, of this model and composition), and the composition a
/// realistic direct composition of order 3 at target 3, option A (its producer report and its store, the files the
/// anchored check reads before the seal). `change` may change the provenance the record states before it is written. The
/// plan is re-written with the record's pin and the identity's digest of it updated.
fn genuine(r: &mut Run, change: impl FnOnce(&mut Value)) -> Genuine {
    use feynkit_renorm::direct::OPTION_FIELD;
    use feynkit_renorm::direct_closing::PRODUCER;
    use feynkit_renorm::m13_ng::{PRE_LAUNCH_CHECK, direct_composition_producer};
    use feynkit_renorm::model_admission::{KIND_PRE_USE, SCHEMA};
    let d = r.root.join("maker");
    std::fs::create_dir_all(d.join("second")).unwrap();
    let store_prov = json!({
        "producer": direct_composition_producer(), "order": 3, "target": 3, "value_form": "symbolic",
        OPTION_FIELD: "A", "lower_store_sha256": LOWER_STORE, "producer_report_sha256": LOWER_REPORT,
    });
    let prov = json!({
        "producer": PRODUCER, "kind": "composition", "order": 3, "target": 3, "value_form": "symbolic",
        OPTION_FIELD: "A", "inputs_allow_final": false, "lower_store_sha256": LOWER_STORE,
        "producer_report_sha256": LOWER_REPORT,
    });
    let store_bytes = canonical(&json!({"header": {"provenance": store_prov}, "groups": []}));
    let store = write(&d.join("composition_store_o3.json"), &store_bytes);
    let store_sha = sha256_hex(&store_bytes);
    let report = json!({"order": 3, "target": 3, "pass": true, "store": {"sha256": store_sha}, "provenance": prov});
    let report_bytes = canonical(&report);
    let producer = write(&d.join("producer_report.json"), &report_bytes);
    let producer_sha = sha256_hex(&report_bytes);
    let (base_bytes, base_table_bytes) = (b"{\"base\":1}\n".as_slice(), b"{\"rows\":[]}\n".as_slice());
    let base = write(&d.join("base_model.json"), base_bytes);
    let base_table = write(&d.join("base_rank_table.json"), base_table_bytes);
    let (base_sha, base_table_sha) = (sha256_hex(base_bytes), sha256_hex(base_table_bytes));
    let model = std::fs::read(&r.inputs["rules"]).unwrap();
    let table = std::fs::read(&r.inputs["rank_table"]).unwrap();
    let (model_sha, table_sha) = (sha256_hex(&model), sha256_hex(&table));
    let s = |p: &Path| p.display().to_string();
    let argv: Vec<String> = [
        s(&d.join("writer")).as_str(), "write",
        "--store", s(&store).as_str(), "--store-sha256", store_sha.as_str(),
        "--producer", s(&producer).as_str(), "--producer-sha256", producer_sha.as_str(),
        "--base", s(&base).as_str(), "--base-sha256", base_sha.as_str(),
        "--layout", "multiplet", "--loops", "direct",
        "--out", s(&d.join("second/model.json")).as_str(),
        "--generations", "symbolic", "--max-loop-order", "2",
        "--base-rank-table", s(&base_table).as_str(), "--base-rank-table-sha256", base_table_sha.as_str(),
        "--rank-table", s(&d.join("second/rank_table.json")).as_str(),
    ]
    .iter()
    .map(|x| (*x).to_owned())
    .collect();
    let args_sha = sha256_hex(format!("{}\n", argv.join("\n")).as_bytes());
    let pinned = |p: &Path, h: &str, n: usize| json!({"path": s(p), "sha256": h, "bytes": n});
    let h = |c: char| c.to_string().repeat(64);
    let mut launch_prov = json!({"producer": direct_composition_producer(), "order": 3, "writer_max_loop_order": 2});
    change(&mut launch_prov);
    let record = json!({
        "schema": SCHEMA,
        "kind": KIND_PRE_USE,
        "model": {"sha256": model_sha, "bytes": model.len()},
        "port_model": "sm_ng",
        "order": 3,
        "sealed_run": {"plan_sha256": null},
        "regeneration": {
            "writer": {"binary_sha256": h('1'), "binary_bytes": 1, "commit": "0".repeat(40)},
            "arguments": {"sha256": args_sha, "argv": argv},
            "exit": 0,
            "receipt_sha256": h('2'),
            "write_log_sha256": h('3'),
            "script_sha256": h('4'),
            "inputs": [
                pinned(&store, &store_sha, store_bytes.len()),
                pinned(&producer, &producer_sha, report_bytes.len()),
                pinned(&base, &base_sha, base_bytes.len()),
                pinned(&base_table, &base_table_sha, base_table_bytes.len()),
            ],
            "outputs": [
                {"role": "document", "regenerated_sha256": model_sha, "original_sha256": model_sha, "bytes": model.len(), "byte_equal": true},
                {"role": "rank_table", "regenerated_sha256": table_sha, "original_sha256": table_sha, "bytes": table.len(), "byte_equal": true},
            ],
        },
        "composition": {"store": {"path": s(&store), "sha256": store_sha}, "producer": {"path": s(&producer), "sha256": producer_sha}},
        "pre_launch_m13_ng": {
            "check": PRE_LAUNCH_CHECK,
            "bound": false,
            "model_sha256": model_sha,
            "composition_sha256": store_sha,
            "composition_provenance": launch_prov,
            "port_model": "sm_ng",
            "consuming_order": 3,
            "operators": ["O"],
            "expected_groups": 1,
            "written_groups": 1,
            "values": {"groups": 1, "digest": h('5')},
            "propagator_gate_run": true,
            "statement": ["a stand-in of the pre-launch stages (groups/preuse_tests.rs)"],
            "states": "stand-in",
        },
        "limits": [],
        "made_by": {"tool": "groups/preuse_tests.rs", "build_commit": "0".repeat(40)},
    });
    let bytes = canonical(&record);
    let pin = sha256_hex(&bytes);
    let record = write(&d.join("record.json"), &bytes);
    let mut plan: Value = serde_json::from_slice(&std::fs::read(&r.inputs["plan"]).unwrap()).unwrap();
    plan[MODEL_ADMISSION_FIELD] = json!(pin);
    let plan = plan.to_string();
    write(&r.inputs["plan"], plan.as_bytes());
    r.identity["plan_sha256"] = json!(sha256_hex(plan.as_bytes()));
    Genuine { record, pin, producer, producer_sha, store }
}

/// The pins of a run of order 3 configured with the genuine record `g` and the trusted composition `anchor`.
fn anchored(g: &Genuine, anchor: Option<&str>) -> RunPins {
    RunPins {
        run_order: Some(3),
        model_admission: Some(ModelAdmissionPin {
            path: g.record.clone(),
            sha256: g.pin.clone(),
            composition_producer_sha256: anchor.map(str::to_owned),
        }),
        ..Default::default()
    }
}

/// The runner's binding: a genuine record is admitted before the run's seal with its composition's files read, its
/// anchor frozen; the sealed reader (worker open, resume, barrier, the gate's recomputation, a frozen run's
/// `groups-dots`) states the same identity and reads no file of the maker, so it admits the run after those files moved,
/// while the run's first freeze and an unfrozen run's `groups-dots` refuse it. The trusted composition stays required
/// after the seal.
#[test]
fn a_genuine_record_is_admitted_before_the_seal_and_needs_no_maker_file_after_it() {
    use crate::multiplet::{MODEL_ADMISSION_COMPOSITION, admit_before_dots, with_model_admission_before_seal};
    use feynkit_renorm::model_admission::{COMPOSITION_ANCHOR_OWED, COMPOSITION_NOT_ANCHORED};
    let mut r = run(true, Some("sm_ng"), None);
    let g = genuine(&mut r, |_| {});
    let p = anchored(&g, Some(g.producer_sha.as_str()));
    let before = with_model_admission_before_seal(r.identity.clone(), &r.inputs, &p)
        .unwrap_or_else(|e| panic!("admitted before the seal: {e:#}"));
    assert_eq!(before[MODEL_ADMISSION_FIELD], json!(g.pin));
    assert_eq!(before[MODEL_ADMISSION_COMPOSITION], json!(g.producer_sha));
    assert_eq!(with_model_admission(r.identity.clone(), &r.inputs, &p).expect("the sealed reader"), before);
    let d = r.root.join("run");
    std::fs::create_dir_all(&d).unwrap();
    admit_before_dots(&d, &r.inputs, "default", &p).expect("groups-dots before the seal");
    // no trusted composition, a malformed one, another one: refused before and after the seal
    for (anchor, want) in [(None, COMPOSITION_ANCHOR_OWED), (Some("abc"), COMPOSITION_ANCHOR_OWED), (Some(OTHER), COMPOSITION_NOT_ANCHORED)] {
        let q = anchored(&g, anchor);
        assert_eq!(refused(with_model_admission_before_seal(r.identity.clone(), &r.inputs, &q)), want, "{anchor:?}");
        assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &q)), want, "{anchor:?} after the seal");
    }
    // the maker's files moved away after the seal
    let gone = r.root.join("gone");
    std::fs::create_dir_all(&gone).unwrap();
    std::fs::rename(&g.producer, gone.join("producer_report.json")).unwrap();
    std::fs::rename(&g.store, gone.join("store.json")).unwrap();
    assert_eq!(refused(with_model_admission_before_seal(r.identity.clone(), &r.inputs, &p)), COMPOSITION_NOT_ANCHORED);
    assert_eq!(refused(admit_before_dots(&d, &r.inputs, "default", &p).map(|()| Value::Null)), COMPOSITION_NOT_ANCHORED);
    assert_eq!(with_model_admission(r.identity.clone(), &r.inputs, &p).expect("no file of the maker after the seal"), before);
    // a FROZEN run's groups-dots: the record admitted by the sealed reader (no refusal by the route), then the frozen
    // identifiers recomputed (this fixture holds no engine: refused there, after the admission)
    write(&crate::groups::frozen_path(&d), before.to_string().as_bytes());
    let e = format!("{:#}", admit_before_dots(&d, &r.inputs, "default", &p).unwrap_err());
    assert!(e.contains("the multiplet route needs the run input \"engine\""), "{e}");
}

/// A run whose record names a lower-order solution that this program did not compute: refused before the seal and after
/// it, with the sentence that says what is missing. A run's configuration has no option for one: an option of that kind
/// is refused as an unknown field, like every other.
#[test]
fn a_run_of_a_lower_order_solution_that_this_build_cannot_read_is_refused() {
    use crate::multiplet::with_model_admission_before_seal;
    use feynkit_renorm::m13_ng::{LOWER_SOLUTION_KEYS, LOWER_SOLUTION_UNREADABLE};
    use feynkit_renorm::model_admission::LOWER_SOLUTION_NOT_READABLE;
    let mut r = run(true, Some("sm_ng"), None);
    let g = genuine(&mut r, |provenance| provenance[LOWER_SOLUTION_KEYS[0]] = json!("elsewhere"));
    let p = anchored(&g, Some(g.producer_sha.as_str()));
    for x in [
        with_model_admission_before_seal(r.identity.clone(), &r.inputs, &p),
        with_model_admission(r.identity.clone(), &r.inputs, &p),
    ] {
        let e = format!("{:#}", x.as_ref().expect_err("a refusal"));
        assert!(e.contains(LOWER_SOLUTION_UNREADABLE), "{e}");
        assert_eq!(refused(x), LOWER_SOLUTION_NOT_READABLE);
    }
    let with = format!(
        "name = \"g\"\norder = 3\nmax_graphs_per_chunk = 10\nrow_form = \"default\"\n\
         model_admission = {{ path = \"/r/record.json\", sha256 = \"{PIN}\", lower_solution = \"{OTHER}\" }}\n"
    );
    let config: Result<GroupsConfig, _> = toml::Value::Table(toml::from_str(&with).unwrap()).try_into();
    let e = format!("{:#}", config.expect_err("an unknown field"));
    assert!(e.contains("unknown field"), "{e}");
}

#[test]
fn the_trusted_composition_is_a_config_pin_read_by_the_back_end_and_the_gate() {
    let base = "name = \"g\"\norder = 3\nmax_graphs_per_chunk = 10\nrow_form = \"default\"\n";
    let with = format!(
        "{base}model_admission = {{ path = \"/r/record.json\", sha256 = \"{PIN}\", composition_producer_sha256 = \"{OTHER}\" }}\n"
    );
    let config: GroupsConfig = toml::Value::Table(toml::from_str(&with).unwrap()).try_into().unwrap();
    let pin = config.pins().unwrap().model_admission.expect("the pin");
    assert_eq!(pin.composition_producer_sha256.as_deref(), Some(OTHER));
    let science = toml::Value::try_from(&config).unwrap();
    let projected = science.get("model_admission").and_then(|m| m.get("composition_producer_sha256")).and_then(toml::Value::as_str);
    assert_eq!(projected, Some(OTHER), "the trusted composition enters the science text");
    let table: toml::Table = toml::from_str(&with).unwrap();
    assert_eq!(RunPins::of_backend(&table).unwrap(), config.pins().unwrap(), "the gate reads the same pin");
    // stated where the route reads nothing: refused with the record's pin
    let none = BTreeMap::from([("rules".to_owned(), PathBuf::from("/nonexistent/rules.json"))]);
    for order in [1, 2] {
        let p = RunPins { run_order: Some(order), model_admission: Some(pin.clone()), ..Default::default() };
        assert_eq!(refused(with_model_admission(json!({"model_sha256": "x"}), &none, &p)), route::STATED_NOT_REQUIRED, "{order}");
    }
}

// ------------------------------------------------------------------------------------------ the vertex cut

/// [`run`] with the plan's `max_vertex_loop_order` set to `cut` (no key when `None`).
fn run_cut(cut: Option<Value>, pin: Option<&str>) -> Run {
    let mut r = run(true, Some("sm_ng"), pin);
    let path = r.inputs["plan"].clone();
    let mut plan: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    if let Some(c) = cut {
        plan["max_vertex_loop_order"] = c;
    }
    let text = plan.to_string();
    write(&path, text.as_bytes());
    r.identity["plan_sha256"] = json!(sha256_hex(text.as_bytes()));
    r
}

#[test]
fn a_cut_run_states_its_cut_twice_and_needs_no_record() {
    use feynkit_renorm::group_plan::vertex_cut::VertexCut;
    let cut_pins = || RunPins { vertex_cut: VertexCut::LoopOrderZero, ..pins(Some(3), None) };
    let r = run_cut(Some(json!(0)), None);
    let out = with_model_admission(r.identity.clone(), &r.inputs, &cut_pins()).expect("no record is needed");
    assert_eq!(out, r.identity, "nothing is added to the identity: its plan_sha256 binds the header");
    // the plan alone, the config alone, or a value that is no cut: refused
    let alone = with_model_admission(r.identity.clone(), &r.inputs, &pins(Some(3), None));
    assert_eq!(refused(alone), "PlanMismatch");
    let r = run_cut(None, None);
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &cut_pins())), "PlanMismatch");
    for bad in [json!(null), json!(1), json!("0")] {
        let r = run_cut(Some(bad), None);
        assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &cut_pins())), "PlanMismatch");
    }
    // a record stated for a run that uses no counterterm: refused, by the plan's pin and by the config's
    let r = run_cut(Some(json!(0)), Some(PIN));
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &cut_pins())), route::STATED_NOT_REQUIRED);
    let r = run_cut(Some(json!(0)), None);
    let record = write(&r.root.join("record.json"), b"{}\n");
    let p = RunPins { vertex_cut: VertexCut::LoopOrderZero, ..pins(Some(3), Some((&record, PIN))) };
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &p)), route::STATED_NOT_REQUIRED);
    // the complementary run uses counterterms: its record is asked for as in every run of its order
    let path = r.inputs["plan"].clone();
    let mut plan: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    plan.as_object_mut().unwrap().remove("max_vertex_loop_order").unwrap();
    plan["min_vertex_loop_order"] = json!(1);
    let mut rest = run_cut(None, None);
    let text = plan.to_string();
    write(&rest.inputs["plan"], text.as_bytes());
    rest.identity["plan_sha256"] = json!(sha256_hex(text.as_bytes()));
    let p = RunPins { vertex_cut: VertexCut::Counterterms, ..pins(Some(3), None) };
    assert_eq!(refused(with_model_admission(rest.identity.clone(), &rest.inputs, &p)), route::PIN_NOT_STATED);
    // no seed under a cut
    let seed = SeedPin { source_run: PathBuf::from("/nonexistent/source"), unseeded_units: vec![] };
    let p = RunPins { seed: Some(seed), ..cut_pins() };
    assert_eq!(refused(with_model_admission(r.identity.clone(), &r.inputs, &p)), route::SEEDED);
}

#[test]
fn the_config_states_the_cut_as_zero_on_the_multiplet_route_only() {
    use feynkit_renorm::group_plan::vertex_cut::VertexCut;
    use gammaloop_renorm::backend::BackendFactory;
    let base = "name = \"groups\"\norder = 3\nmax_graphs_per_chunk = 10\n";
    let table = |text: &str| -> toml::Table { toml::from_str(text).unwrap() };
    let read = |text: &str| toml::Value::Table(table(text)).try_into::<GroupsConfig>();
    let plain = read(&format!("{base}row_form = \"default\"\n")).unwrap();
    assert_eq!(plain.pins().unwrap().vertex_cut, VertexCut::Uncut);
    let science = toml::Value::try_from(&plain).unwrap();
    for key in ["max_vertex_loop_order", "min_vertex_loop_order"] {
        assert!(science.get(key).is_none(), "a run without a cut projects as before");
    }
    let text = format!("{base}row_form = \"default\"\nmax_vertex_loop_order = 0\n");
    let cut = read(&text).unwrap();
    assert_eq!(cut.pins().unwrap().vertex_cut, VertexCut::LoopOrderZero);
    assert_eq!(toml::Value::try_from(&cut).unwrap()["max_vertex_loop_order"], toml::Value::Integer(0));
    assert_eq!(RunPins::of_backend(&table(&text)).unwrap(), cut.pins().unwrap(), "the gate reads the same cut");
    let rest = format!("{base}row_form = \"default\"\nmin_vertex_loop_order = 1\n");
    assert_eq!(read(&rest).unwrap().pins().unwrap().vertex_cut, VertexCut::Counterterms);
    assert_eq!(RunPins::of_backend(&table(&rest)).unwrap(), read(&rest).unwrap().pins().unwrap());
    // a run of these keys (under a cut the factory reads the environment of the workers in the run's configuration)
    let run = tempfile::tempdir().unwrap();
    let factory = |text: &str| {
        std::fs::write(run.path().join("config.toml"), format!("[backend]\n{text}")).unwrap();
        super::GroupsFactory.create(&table(text), run.path()).map(|_| ())
    };
    factory(&text).expect("the multiplet route takes the cut");
    factory(&rest).expect("and its complement");
    let both = format!("{text}min_vertex_loop_order = 1\n");
    assert!(factory(&both).is_err() && RunPins::of_backend(&table(&both)).is_err());
    let e = format!("{:#}", factory(&format!("{base}max_vertex_loop_order = 0\n")).unwrap_err());
    assert!(e.contains("max_vertex_loop_order"), "the component route refuses it: {e}");
    for bad in ["1", "-1", "\"0\"", "0.0", "false"] {
        let text = format!("{base}row_form = \"default\"\nmax_vertex_loop_order = {bad}\n");
        assert!(read(&text).is_err() || read(&text).unwrap().pins().is_err(), "{bad}");
        assert!(factory(&text).is_err() && RunPins::of_backend(&table(&text)).is_err(), "{bad}");
    }
}
