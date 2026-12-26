//! The retrospective record: the maker on stand-in evidence in a private temporary directory, the check and the step's
//! target rule. The cross-target positive case: a record made from the regeneration evidence of a sealed run is
//! admitted at every target >= 3 that re-closes its order (no composition is bound); the focused refusals each change
//! ONE thing. Then the pre-use record: its maker on the stand-in evidence of a realistic direct symbolic write (every
//! option of the writer's `write_loops`, each input file with its digest argument, a fresh second directory and the
//! launcher's receipt) and a stand-in pre-launch result, its check by any reader, the concrete refusals, the kinds kept
//! apart. Then the step's pre-use arm: a pre-use record admitted on one symbolic port (the step's, the verified plan's
//! and the record's) whose pin the plan names, each broken link refused with one change, and the sealed lower plans'
//! numeric planning port kept on the retrospective route. Then the trusted composition: its digest owed, compared and its
//! files read before the seal only, a record re-pointed to other files refused (with the record-only check as the
//! control), and a composition or record that names a lower-order solution this program did not compute refused.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};

use serde_json::Value;

use super::*;

static NEXT: AtomicU32 = AtomicU32::new(0);

const PORT: &str = "toy_port";
const ORDER: u32 = 2;
const COMMIT: &str = "0123456789abcdef0123456789abcdef01234567";
const MODEL: &[u8] = b"{\"name\":\"toy_port\",\"rules\":[1,2,3]}\n";
const TABLE: &[u8] = b"{\"rows\":[[0,1],[1,0]]}\n";

fn put(p: &Path, b: &[u8]) -> String {
    std::fs::write(p, b).expect("write a fixture file");
    crate::certificate::sha256_hex(b)
}

/// What a SEALED lower plan states as the step reads its verified plan ([`StepPlan`]): its sha256, the numeric
/// planning port `sm_one_family` it was built with (the retrospective route never compares it) and no pre-use pin.
fn sealed(sha256: &str) -> StepPlan<'_> {
    StepPlan { sha256, port_model: "sm_one_family", model_admission_sha256: None }
}

/// Stand-in regeneration evidence of one sealed model, every file in a private directory (removed on drop).
struct Fx {
    dir: PathBuf,
    plan: String,
    writer: PathBuf,
    writer_sha: String,
    commit: PathBuf,
    store: PathBuf,
    store_sha: String,
    model: PathBuf,
    model_sha: String,
    table: PathBuf,
    table_sha: String,
    doc: PathBuf,
    regen_table: PathBuf,
    args: PathBuf,
    args_sha: String,
    receipt: PathBuf,
    receipt_sha: String,
    log: PathBuf,
    log_sha: String,
    script: PathBuf,
    script_sha: String,
}

impl Fx {
    fn new(tag: &str, model: &[u8]) -> Fx {
        let dir = std::env::temp_dir().join(format!(
            "feynkit-model-admission-{}-{}-{tag}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("out")).expect("fixture directory");
        let j = |n: &str| dir.join(n);
        let (writer, commit, store, model_p, table, doc, regen_table, args, receipt, log, script) = (
            j("writer"),
            j("writer.commit"),
            j("store.json"),
            j("model.json"),
            j("rank_table.json"),
            j("out/model.json"),
            j("out/rank_table.json"),
            j("argv.txt"),
            j("rc.txt"),
            j("write.log"),
            j("launch.sh"),
        );
        let writer_sha = put(&writer, b"a stand-in writer binary");
        put(&commit, format!("{COMMIT}\n").as_bytes());
        let store_sha = put(&store, b"{\"store\":1}\n");
        let model_sha = put(&model_p, model);
        let table_sha = put(&table, TABLE);
        put(&doc, model);
        put(&regen_table, TABLE);
        let receipt_sha = put(&receipt, b"UNIT_START_RC=0 t0\nWRITE_RC=0 t1\nCMP_DOC_RC=0 t1\nUNIT_RC=0 t1\n");
        let log_sha = put(&log, b"written\n");
        let script_sha = put(&script, b"#!/bin/bash\n");
        let mut fx = Fx {
            plan: "ab".repeat(32),
            writer,
            writer_sha,
            commit,
            store,
            store_sha,
            model: model_p,
            model_sha,
            table,
            table_sha,
            doc,
            regen_table,
            args,
            args_sha: String::new(),
            receipt,
            receipt_sha,
            log,
            log_sha,
            script,
            script_sha,
            dir,
        };
        let argv = fx.argv(&[]);
        fx.set_args(&argv);
        fx
    }

    /// The writer's arguments as run: the writer, the store, the rank table, the document, then `extra`.
    fn argv(&self, extra: &[&str]) -> Vec<String> {
        let s = |p: &Path| p.display().to_string();
        let mut a = vec![
            s(&self.writer),
            "write".to_owned(),
            "--store".to_owned(),
            s(&self.store),
            "--generations".to_owned(),
            "symbolic".to_owned(),
            "--max-loop-order".to_owned(),
            "1".to_owned(),
            "--rank-table".to_owned(),
            s(&self.regen_table),
            "--out".to_owned(),
            s(&self.doc),
        ];
        a.extend(extra.iter().map(|x| (*x).to_owned()));
        a
    }

    fn set_args(&mut self, argv: &[String]) {
        self.args_sha = put(&self.args, format!("{}\n", argv.join("\n")).as_bytes());
    }

    fn set_receipt(&mut self, text: &str) {
        self.receipt_sha = put(&self.receipt, text.as_bytes());
    }

    fn inputs(&self) -> MakeInputs<'_> {
        MakeInputs {
            model: Pinned { path: &self.model, sha256: &self.model_sha },
            port_model: PORT,
            order: ORDER,
            sealed_plan_sha256: Some(&self.plan),
            writer: Pinned { path: &self.writer, sha256: &self.writer_sha },
            writer_commit: COMMIT,
            writer_commit_file: &self.commit,
            arguments: Pinned { path: &self.args, sha256: &self.args_sha },
            receipt: Pinned { path: &self.receipt, sha256: &self.receipt_sha },
            write_log: Pinned { path: &self.log, sha256: &self.log_sha },
            script: Pinned { path: &self.script, sha256: &self.script_sha },
            inputs: vec![Pinned { path: &self.store, sha256: &self.store_sha }],
            document: &self.doc,
            rank_table: Some(Output {
                regenerated: &self.regen_table,
                original: Pinned { path: &self.table, sha256: &self.table_sha },
            }),
            limits: vec!["G1: a stated gap of the historical attribution".to_owned()],
        }
    }

    fn make(&self) -> (Vec<u8>, String) {
        let r = make_retrospective(&self.inputs()).expect("the record is made");
        let pin = crate::certificate::sha256_hex(&r);
        (r, pin)
    }
}

impl Drop for Fx {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn maker_refusal(inp: &MakeInputs<'_>) -> &'static str {
    make_retrospective(inp).expect_err("refused").name
}

fn check(record: &[u8], pin: &str, model: &[u8], port: &str, order: u32, plan: &str) -> Result<Admitted, &'static str> {
    check_retrospective(record, pin, model, port, order, plan).map_err(|r| r.name)
}

/// The record changed by `f`, re-written canonically, and its new pin.
fn tampered(record: &[u8], f: impl FnOnce(&mut Value)) -> (Vec<u8>, String) {
    let mut v: Value = serde_json::from_slice(record).expect("JSON");
    f(&mut v);
    let mut b = crate::index_model::canonical_json_bytes(&v);
    b.push(b'\n');
    let pin = crate::certificate::sha256_hex(&b);
    (b, pin)
}

#[test]
fn the_record_round_trips_and_is_admitted_across_targets() {
    let fx = Fx::new("round_trip", MODEL);
    let (record, pin) = fx.make();
    assert!(record.ends_with(b"\n"));
    let v: Value = serde_json::from_slice(&record).expect("JSON");
    assert_eq!(v["kind"], KIND_RETROSPECTIVE);
    assert_eq!(v["model"]["sha256"], fx.model_sha.as_str());
    assert_eq!(v["regeneration"]["arguments"]["argv"][0], fx.writer.display().to_string());
    assert_eq!(v["regeneration"]["outputs"].as_array().map(Vec::len), Some(2));
    // the cross-target positive case: the record of the sealed run (made once, from the evidence of its own target)
    // is admitted by the re-closure of its order at target 3 AND at target 4; nothing of a composition is compared
    for target in [3, 4] {
        let a = admit_at(rule_at(true, ORDER, target), Some((record.as_slice(), pin.as_str())), MODEL, PORT, ORDER, &sealed(&fx.plan))
            .expect("admitted")
            .expect("read");
        assert_eq!(a.pin, pin);
        assert_eq!(a.report["statement"], STATEMENT);
        assert_eq!(a.report["sealed_plan_sha256"], fx.plan.as_str());
        assert!(a.report.get("composition_sha256").is_none() && a.report.get("m13_ng").is_none());
    }
    // the other sealed lower order (1): its own record, admitted at target 3 AND at target 4 as well
    let mut inp = fx.inputs();
    inp.order = 1;
    let one = make_retrospective(&inp).expect("the order-1 record is made");
    let one_pin = crate::certificate::sha256_hex(&one);
    for target in [3, 4] {
        let a = admit_at(rule_at(true, 1, target), Some((one.as_slice(), one_pin.as_str())), MODEL, PORT, 1, &sealed(&fx.plan))
            .expect("admitted")
            .expect("read");
        assert_eq!(a.pin, one_pin);
    }
    // a record that states no sealed plan is admitted with any plan (the run pin is checked only when present)
    let (open, open_pin) = tampered(&record, |v| v["sealed_run"]["plan_sha256"] = Value::Null);
    assert!(check(&open, &open_pin, MODEL, PORT, ORDER, &"cd".repeat(32)).is_ok());
}

#[test]
fn a_changed_model_byte_or_another_models_record_is_foreign() {
    let fx = Fx::new("foreign", MODEL);
    let (record, pin) = fx.make();
    let mut changed = MODEL.to_vec();
    changed[10] ^= 1;
    assert_eq!(check(&record, &pin, &changed, PORT, ORDER, &fx.plan).unwrap_err(), FOREIGN_MODEL);
    let other = Fx::new("other_model", b"{\"name\":\"toy_port\",\"rules\":[4]}\n");
    let (theirs, their_pin) = other.make();
    assert_eq!(check(&theirs, &their_pin, MODEL, PORT, ORDER, &other.plan).unwrap_err(), FOREIGN_MODEL);
}

#[test]
fn the_port_model_and_the_order_are_the_steps() {
    let fx = Fx::new("port_order", MODEL);
    let (record, pin) = fx.make();
    assert_eq!(check(&record, &pin, MODEL, "another_port", ORDER, &fx.plan).unwrap_err(), FOREIGN_PORT_OR_ORDER);
    assert_eq!(check(&record, &pin, MODEL, PORT, ORDER - 1, &fx.plan).unwrap_err(), FOREIGN_PORT_OR_ORDER);
}

#[test]
fn the_pin_the_bytes_and_the_keys_are_exact() {
    let fx = Fx::new("pin_keys", MODEL);
    let (record, _) = fx.make();
    assert_eq!(check(&record, &"00".repeat(32), MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_NOT_THE_PIN);
    assert_eq!(check(&record, "not a pin", MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_NOT_THE_PIN);
    // not canonical (pretty-printed), though the pin is its own
    let v: Value = serde_json::from_slice(&record).expect("JSON");
    let pretty = serde_json::to_vec_pretty(&v).expect("JSON");
    let pretty_pin = crate::certificate::sha256_hex(&pretty);
    assert_eq!(check(&pretty, &pretty_pin, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_MALFORMED);
    // one key more, at the top and inside the regeneration (a composition digest is no key of the record)
    let (extra, extra_pin) = tampered(&record, |v| v["composition_sha256"] = Value::String("ab".repeat(32)));
    assert_eq!(check(&extra, &extra_pin, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_MALFORMED);
    let (inner, inner_pin) = tampered(&record, |v| v["regeneration"]["cmp"] = Value::from(0));
    assert_eq!(check(&inner, &inner_pin, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_MALFORMED);
    // one key less
    let (less, less_pin) = tampered(&record, |v| {
        v["regeneration"].as_object_mut().expect("object").remove("receipt_sha256");
    });
    assert_eq!(check(&less, &less_pin, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_MALFORMED);
}

#[test]
fn only_a_retrospective_record_of_this_schema_is_admitted() {
    let fx = Fx::new("kind", MODEL);
    let (record, _) = fx.make();
    for (key, value) in [("kind", "pre_use"), ("schema", "model-admission/0")] {
        let (r, p) = tampered(&record, |v| v[key] = Value::String(value.to_owned()));
        assert_eq!(check(&r, &p, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), RECORD_KIND, "{key}");
    }
}

#[test]
fn a_stated_sealed_plan_must_be_the_steps() {
    let fx = Fx::new("sealed_plan", MODEL);
    let (record, pin) = fx.make();
    assert_eq!(check(&record, &pin, MODEL, PORT, ORDER, &"cd".repeat(32)).unwrap_err(), SEALED_RUN_MISMATCH);
}

#[test]
fn a_record_without_a_successful_byte_equal_regeneration_is_refused() {
    let fx = Fx::new("not_regenerated", MODEL);
    let (record, _) = fx.make();
    let (r, p) = tampered(&record, |v| v["regeneration"]["exit"] = Value::from(1));
    assert_eq!(check(&r, &p, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), NOT_REGENERATED);
    let (r, p) = tampered(&record, |v| v["regeneration"]["outputs"][1]["byte_equal"] = Value::Bool(false));
    assert_eq!(check(&r, &p, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), NOT_REGENERATED);
    let (r, p) = tampered(&record, |v| v["regeneration"]["outputs"][1]["regenerated_sha256"] = Value::String("ef".repeat(32)));
    assert_eq!(check(&r, &p, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), NOT_REGENERATED);
    let (r, p) = tampered(&record, |v| {
        v["regeneration"]["outputs"].as_array_mut().expect("list").remove(0);
    });
    assert_eq!(check(&r, &p, MODEL, PORT, ORDER, &fx.plan).unwrap_err(), NOT_REGENERATED);
}

#[test]
fn the_maker_refuses_an_unpinned_file_argument_and_a_relative_path() {
    let mut fx = Fx::new("unpinned", MODEL);
    let stray = fx.dir.join("stray.json");
    let stray_sha = put(&stray, b"{}\n");
    let stray_s = stray.display().to_string();
    let argv = fx.argv(&["--base", stray_s.as_str()]);
    fx.set_args(&argv);
    assert_eq!(maker_refusal(&fx.inputs()), UNPINNED_FILE_ARGUMENT);
    let argv = fx.argv(&["--base", "out/elsewhere.json"]);
    fx.set_args(&argv);
    assert_eq!(maker_refusal(&fx.inputs()), MAKER_INPUT);
    // a pinned input the arguments do not name; an input whose bytes are not its pin
    let argv = fx.argv(&[]);
    fx.set_args(&argv);
    {
        let mut inp = fx.inputs();
        inp.inputs.push(Pinned { path: &stray, sha256: &stray_sha });
        assert_eq!(maker_refusal(&inp), MAKER_INPUT);
    }
    let mut inp = fx.inputs();
    inp.inputs[0].sha256 = &stray_sha;
    assert_eq!(maker_refusal(&inp), PIN_MISMATCH);
}

#[test]
fn the_maker_requires_the_writers_exit_zero_exactly_once() {
    let mut fx = Fx::new("exit", MODEL);
    for receipt in ["WRITE_RC=1 t1\n", "UNIT_RC=0 t1\n", "WRITE_RC=0 t1\nWRITE_RC=0 t2\n", "WRITE_RC=00 t1\n"] {
        fx.set_receipt(receipt);
        assert_eq!(maker_refusal(&fx.inputs()), WRITER_EXIT, "{receipt:?}");
    }
}

#[test]
fn the_maker_refuses_regenerated_bytes_that_differ() {
    let fx = Fx::new("bytes_differ", MODEL);
    let mut doc = MODEL.to_vec();
    doc[3] ^= 1;
    put(&fx.doc, &doc);
    assert_eq!(maker_refusal(&fx.inputs()), BYTES_DIFFER);
    put(&fx.doc, MODEL);
    put(&fx.regen_table, b"{\"rows\":[[0,1],[1,1]]}\n");
    assert_eq!(maker_refusal(&fx.inputs()), BYTES_DIFFER);
}

#[test]
fn the_maker_binds_the_writer_and_its_outputs_to_the_arguments() {
    let mut fx = Fx::new("writer_outputs", MODEL);
    let other = "00".repeat(32);
    // the writer's bytes are not its pin; its commit file states another commit; the first argument is another binary
    {
        let mut inp = fx.inputs();
        inp.writer.sha256 = &other;
        assert_eq!(maker_refusal(&inp), WRITER_NOT_PINNED);
    }
    put(&fx.commit, b"fedcba9876543210fedcba9876543210fedcba98\n");
    assert_eq!(maker_refusal(&fx.inputs()), WRITER_NOT_PINNED);
    put(&fx.commit, format!("{COMMIT}\n").as_bytes());
    let mut argv = fx.argv(&[]);
    argv[0] = fx.dir.join("another_writer").display().to_string();
    fx.set_args(&argv);
    assert_eq!(maker_refusal(&fx.inputs()), WRITER_NOT_PINNED);
    // the document is not the value of --out; the arguments write a rank table the maker is not given
    let argv = fx.argv(&[]);
    fx.set_args(&argv);
    let mut inp = fx.inputs();
    inp.document = &fx.table;
    assert_eq!(maker_refusal(&inp), OUTPUT_NOT_IN_ARGUMENTS);
    let mut inp = fx.inputs();
    inp.rank_table = None;
    assert_eq!(maker_refusal(&inp), OUTPUT_NOT_IN_ARGUMENTS);
    // a pin that is not a sha256; the arguments' bytes not their pin
    let mut inp = fx.inputs();
    inp.model.sha256 = "zz";
    assert_eq!(maker_refusal(&inp), MAKER_INPUT);
    let mut inp = fx.inputs();
    inp.arguments.sha256 = &other;
    assert_eq!(maker_refusal(&inp), PIN_MISMATCH);
}

#[test]
fn the_target_rule_reads_requires_or_refuses() {
    let fx = Fx::new("rule", MODEL);
    let (record, pin) = fx.make();
    let given = Some((record.as_slice(), pin.as_str()));
    let name = |r: Result<Option<Admitted>, Refusal>| r.map(|a| a.map(|a| a.pin)).map_err(|r| r.name);
    // a numeric model, or a target below 3: nothing read, the output unchanged; a record given is refused
    assert_eq!(rule_at(false, 2, 3), Rule::NotRead);
    assert_eq!(rule_at(true, 1, 2), Rule::NotRead);
    assert_eq!(rule_at(true, 2, 2), Rule::NotRead);
    assert_eq!(name(admit_at(Rule::NotRead, None, MODEL, PORT, ORDER, &sealed(&fx.plan))), Ok(None));
    assert_eq!(name(admit_at(rule_at(true, 2, 2), given, MODEL, PORT, ORDER, &sealed(&fx.plan))), Err(NOT_ADMITTED_HERE));
    assert_eq!(name(admit_at(rule_at(false, 2, 3), given, MODEL, PORT, ORDER, &sealed(&fx.plan))), Err(NOT_ADMITTED_HERE));
    // the re-closure of an order below the target: required, and admitted when it checks
    assert_eq!(rule_at(true, 2, 3), Rule::Retrospective);
    assert_eq!(name(admit_at(Rule::Retrospective, None, MODEL, PORT, ORDER, &sealed(&fx.plan))), Err(RECORD_OWED));
    assert_eq!(name(admit_at(Rule::Retrospective, given, MODEL, PORT, ORDER, &sealed(&fx.plan))), Ok(Some(pin.clone())));
    // a new run (the order of the target): a retrospective record is no launch evidence; the pre-use record is owed
    assert_eq!(rule_at(true, 3, 3), Rule::PreUseOwed);
    assert_eq!(name(admit_at(Rule::PreUseOwed, given, MODEL, PORT, 3, &sealed(&fx.plan))), Err(RETROSPECTIVE_NOT_LAUNCH));
    assert_eq!(name(admit_at(Rule::PreUseOwed, None, MODEL, PORT, 3, &sealed(&fx.plan))), Err(RECORD_OWED));
}

#[test]
fn order_three_stays_on_the_pre_use_route_at_a_higher_target() {
    // a larger target alone never turns a new order-3 run into a sealed lower order
    let fx = Fx::new("order_three", MODEL);
    let mut inp = fx.inputs();
    inp.order = 3;
    let record = make_retrospective(&inp).expect("an order-3 record is made");
    let pin = crate::certificate::sha256_hex(&record);
    // the record itself checks at order 3: the refusals below are the rule's, not the record's
    assert!(check(&record, &pin, MODEL, PORT, 3, &fx.plan).is_ok());
    for target in [3, 4, 5] {
        assert_eq!(rule_at(true, 3, target), Rule::PreUseOwed, "target {target}");
    }
    assert_eq!(rule_at(true, 4, 5), Rule::PreUseOwed);
    let name = |r: Result<Option<Admitted>, Refusal>| r.map(|a| a.map(|a| a.pin)).map_err(|r| r.name);
    // order 3 at target 4: with the record, not launch evidence; without one, the pre-use record is owed
    let with = admit_at(rule_at(true, 3, 4), Some((record.as_slice(), pin.as_str())), MODEL, PORT, 3, &sealed(&fx.plan));
    assert_eq!(name(with), Err(RETROSPECTIVE_NOT_LAUNCH));
    let without = admit_at(rule_at(true, 3, 4), None, MODEL, PORT, 3, &sealed(&fx.plan));
    assert_eq!(name(without), Err(RECORD_OWED));
    // the numeric and target-2 routes are unchanged at order 3
    assert_eq!(rule_at(false, 3, 4), Rule::NotRead);
    assert_eq!(rule_at(true, 3, 2), Rule::NotRead);
}

// ------------------------------------------------------------------------------------- the pre-use record

/// The order of the pre-use fixtures (a new run: an order outside the sealed lower orders).
const NEW_ORDER: u32 = 3;

/// The pre-use evidence of a REALISTIC direct symbolic write of order 3 (every option of `write_loops`, `--loops
/// direct`, `--max-loop-order 2`, every input file with its digest option), on stand-in bytes in [`Fx`]'s private
/// directory: the first write in `first/`, the second write in the fresh `second/`, the inputs in `inputs/` (the
/// composition store, its producer report stating the store's sha256, the base model and its rank table). The
/// launcher's receipt states the fresh directory and both writes. No sealed plan. `Fx` gives the writer, its commit
/// file, the arguments file, the receipt, the log and the script. The M13-ng pre-launch result is a STAND-IN
/// (`PreLaunch::stand_in`, tests only): the real stages are in `tests/ng_preuse_prelaunch.rs`.
struct Pre {
    fx: Fx,
    first: PathBuf,
    model: PathBuf,
    model_sha: String,
    table: PathBuf,
    table_sha: String,
    second: PathBuf,
    doc: PathBuf,
    regen_table: PathBuf,
    store: PathBuf,
    store_sha: String,
    producer: PathBuf,
    producer_sha: String,
    base: PathBuf,
    base_sha: String,
    base_table: PathBuf,
    base_table_sha: String,
}

impl Pre {
    fn new(tag: &str) -> Pre {
        let fx = Fx::new(tag, MODEL);
        let d = fx.dir.clone();
        for s in ["first", "second", "inputs"] {
            std::fs::create_dir_all(d.join(s)).expect("a fixture directory");
        }
        let (first, second) = (d.join("first"), d.join("second"));
        let model = first.join("sm_ng_o3_direct.json");
        let model_sha = put(&model, MODEL);
        let table = first.join("rank_table.json");
        let table_sha = put(&table, TABLE);
        let doc = second.join("sm_ng_o3_direct.json");
        put(&doc, MODEL);
        let regen_table = second.join("rank_table.json");
        put(&regen_table, TABLE);
        let store = d.join("inputs/composition_store_o3.json");
        let store_sha = put(&store, b"{\"store\":3}\n");
        let producer = d.join("inputs/producer_report.json");
        let producer_sha = put(&producer, format!("{{\"store\":{{\"sha256\":\"{store_sha}\"}}}}\n").as_bytes());
        let base = d.join("inputs/base_model.json");
        let base_sha = put(&base, b"{\"base\":1}\n");
        let base_table = d.join("inputs/base_rank_table.json");
        let base_table_sha = put(&base_table, b"{\"rows\":[]}\n");
        let mut pre = Pre {
            fx,
            first,
            model,
            model_sha,
            table,
            table_sha,
            second,
            doc,
            regen_table,
            store,
            store_sha,
            producer,
            producer_sha,
            base,
            base_sha,
            base_table,
            base_table_sha,
        };
        let argv = pre.argv_with(&[]);
        pre.fx.set_args(&argv);
        let receipt = pre.receipt();
        pre.fx.set_receipt(&receipt);
        pre
    }

    /// The direct write's arguments as a launcher runs it: the writer, `write`, then every option with its value,
    /// each value replaced by `change`'s when named there.
    fn argv_with(&self, change: &[(&str, &str)]) -> Vec<String> {
        let s = |p: &Path| p.display().to_string();
        let options = [
            ("--store", s(&self.store)),
            ("--store-sha256", self.store_sha.clone()),
            ("--producer", s(&self.producer)),
            ("--producer-sha256", self.producer_sha.clone()),
            ("--base", s(&self.base)),
            ("--base-sha256", self.base_sha.clone()),
            ("--layout", "multiplet".to_owned()),
            ("--loops", "direct".to_owned()),
            ("--out", s(&self.doc)),
            ("--generations", "symbolic".to_owned()),
            ("--max-loop-order", (NEW_ORDER - 1).to_string()),
            ("--base-rank-table", s(&self.base_table)),
            ("--base-rank-table-sha256", self.base_table_sha.clone()),
            ("--rank-table", s(&self.regen_table)),
        ];
        let mut a = vec![s(&self.fx.writer), "write".to_owned()];
        for (o, v) in options {
            a.push(o.to_owned());
            a.push(change.iter().find(|(c, _)| *c == o).map_or(v, |(_, x)| (*x).to_owned()));
        }
        a
    }

    /// The launcher's receipt: the fresh second directory, the writer's exit, both writes with their digests.
    fn receipt(&self) -> String {
        format!(
            "UNIT_START_RC=0 t0\nFRESH_DIR={} entries=0\nWRITE_RC=0 t1\nWROTE={} sha256={}\nWROTE={} sha256={}\nUNIT_RC=0 t1\n",
            self.second.display(),
            self.doc.display(),
            self.model_sha,
            self.regen_table.display(),
            self.table_sha
        )
    }

    fn inputs(&self) -> MakeInputs<'_> {
        let mut inp = self.fx.inputs();
        inp.model = Pinned { path: &self.model, sha256: &self.model_sha };
        inp.order = NEW_ORDER;
        inp.sealed_plan_sha256 = None;
        inp.inputs = vec![
            Pinned { path: &self.store, sha256: &self.store_sha },
            Pinned { path: &self.producer, sha256: &self.producer_sha },
            Pinned { path: &self.base, sha256: &self.base_sha },
            Pinned { path: &self.base_table, sha256: &self.base_table_sha },
        ];
        inp.document = &self.doc;
        inp.rank_table = Some(Output {
            regenerated: &self.regen_table,
            original: Pinned { path: &self.table, sha256: &self.table_sha },
        });
        inp
    }

    fn composition(&self) -> Composition<'_> {
        Composition {
            store: Pinned { path: &self.store, sha256: &self.store_sha },
            producer: Pinned { path: &self.producer, sha256: &self.producer_sha },
        }
    }

    fn launch(&self) -> crate::m13_ng::PreLaunch {
        crate::m13_ng::PreLaunch::stand_in(&self.model_sha, &self.store_sha, PORT, NEW_ORDER)
    }

    fn make(&self) -> (Vec<u8>, String) {
        let r = make_pre_use(&self.inputs(), &self.composition(), &self.launch()).expect("the pre-use record is made");
        let pin = crate::certificate::sha256_hex(&r);
        (r, pin)
    }

    fn refusal(&self, inp: &MakeInputs<'_>, c: &Composition<'_>) -> &'static str {
        make_pre_use(inp, c, &self.launch()).expect_err("refused").name
    }

    /// The maker's refusal of this evidence with the second write's outputs at `doc` and `table` (arguments unchanged).
    fn refusal_with_outputs(&self, doc: &Path, table: &Path) -> &'static str {
        let mut inp = self.inputs();
        inp.document = doc;
        inp.rank_table = Some(Output { regenerated: table, original: Pinned { path: &self.table, sha256: &self.table_sha } });
        self.refusal(&inp, &self.composition())
    }

    /// The maker's refusal of this evidence with the input `path` left out of the pinned inputs.
    fn refusal_without_input(&self, path: &Path) -> &'static str {
        let mut inp = self.inputs();
        inp.inputs.retain(|p| p.path != path);
        self.refusal(&inp, &self.composition())
    }
}

/// The reader of the run: the model's bytes, the port model, the new order, the rank table's bytes when held.
fn reader(table: Option<&'static [u8]>) -> PreUseSubject<'static> {
    PreUseSubject { model_bytes: MODEL, port_model: PORT, order: NEW_ORDER, rank_table_bytes: table }
}

fn check_pre(record: &[u8], pin: &str, subject: &PreUseSubject<'_>) -> Result<Admitted, &'static str> {
    check_pre_use(record, pin, subject).map_err(|r| r.name)
}

#[test]
fn the_pre_use_record_round_trips_and_is_checked_by_any_reader() {
    let pre = Pre::new("pre_round_trip");
    let (record, pin) = pre.make();
    assert!(record.ends_with(b"\n"));
    let v: Value = serde_json::from_slice(&record).expect("JSON");
    let keys: Vec<&str> = v.as_object().expect("object").keys().map(String::as_str).collect();
    let mut want = PRE_USE_KEYS.to_vec();
    want.sort_unstable();
    assert_eq!(keys, want);
    assert_eq!(v["kind"], KIND_PRE_USE);
    assert_eq!(v["sealed_run"]["plan_sha256"], Value::Null, "no sealed plan: made before the plan");
    assert_eq!(v["composition"]["store"]["sha256"], pre.store_sha.as_str());
    assert_eq!(v["composition"]["producer"]["sha256"], pre.producer_sha.as_str());
    // the recorded arguments are the realistic direct write, as run
    let argv: Vec<String> = pre.argv_with(&[]);
    assert_eq!(v["regeneration"]["arguments"]["argv"], serde_json::json!(argv));
    assert_eq!(v["regeneration"]["inputs"].as_array().map(Vec::len), Some(4));
    let launch: Vec<&str> = v["pre_launch_m13_ng"].as_object().expect("object").keys().map(String::as_str).collect();
    let mut want = crate::m13_ng::PRE_LAUNCH_KEYS.to_vec();
    want.sort_unstable();
    assert_eq!(launch, want);
    assert_eq!(v["pre_launch_m13_ng"]["bound"], Value::Bool(false));
    assert_eq!(
        v["pre_launch_m13_ng"]["composition_provenance"],
        serde_json::json!({"producer": crate::m13_ng::direct_composition_producer(), "order": NEW_ORDER, "writer_max_loop_order": NEW_ORDER - 1})
    );
    // a reader holding the rank table, and one that does not (stated in its report)
    for table in [Some(TABLE), None] {
        let a = check_pre(&record, &pin, &reader(table)).expect("admitted");
        assert_eq!(a.pin, pin);
        assert_eq!(a.report["kind"], KIND_PRE_USE);
        assert_eq!(a.report["statement"], STATEMENT_PRE_USE);
        assert_eq!(a.report["rank_table"]["compared_by_reader"], Value::Bool(table.is_some()));
        assert_eq!(a.report["pre_launch_m13_ng"]["check"], crate::m13_ng::PRE_LAUNCH_CHECK);
    }
    // the record FILE, read once; its reader states the trusted composition (here after a seal, so the stand-in
    // composition files are not read; the files themselves are read in the anchored tests below)
    let path = pre.fx.dir.join("record.json");
    put(&path, &record);
    let sealed = Some(CompositionAnchor::Sealed(&pre.producer_sha));
    assert_eq!(read_and_check_pre_use(&path, &pin, &reader(Some(TABLE)), sealed).map(|a| a.pin), Ok(pin.clone()));
    assert_eq!(read_and_check_pre_use(&path, &pin, &reader(Some(TABLE)), None).map_err(|r| r.name), Err(COMPOSITION_ANCHOR_OWED));
    assert_eq!(
        read_and_check_pre_use(&pre.fx.dir.join("no_record.json"), &pin, &reader(None), sealed).map_err(|r| r.name),
        Err(RECORD_UNREADABLE)
    );
    // the retrospective record keeps its keys: no composition, no pre-launch evidence (its own stand-in evidence)
    let (retro, _) = Fx::new("pre_round_trip_retro", MODEL).make();
    let r: Value = serde_json::from_slice(&retro).expect("JSON");
    assert!(r.get("composition").is_none() && r.get("pre_launch_m13_ng").is_none());
}

#[test]
fn a_digest_argument_in_upper_case_is_read_as_the_writer_reads_it() {
    let mut pre = Pre::new("pre_upper");
    let upper = pre.store_sha.to_ascii_uppercase();
    let argv = pre.argv_with(&[("--store-sha256", upper.as_str())]);
    pre.fx.set_args(&argv);
    let (record, pin) = pre.make();
    assert!(check_pre(&record, &pin, &reader(Some(TABLE))).is_ok());
}

#[test]
fn the_pre_use_check_is_the_readers_bytes_port_order_and_rank_table() {
    let pre = Pre::new("pre_reader");
    let (record, pin) = pre.make();
    let mut changed = MODEL.to_vec();
    changed[10] ^= 1;
    let s = PreUseSubject { model_bytes: &changed, ..reader(None) };
    assert_eq!(check_pre(&record, &pin, &s).unwrap_err(), FOREIGN_MODEL);
    let s = PreUseSubject { port_model: "another_port", ..reader(None) };
    assert_eq!(check_pre(&record, &pin, &s).unwrap_err(), FOREIGN_PORT_OR_ORDER);
    let s = PreUseSubject { order: NEW_ORDER + 1, ..reader(None) };
    assert_eq!(check_pre(&record, &pin, &s).unwrap_err(), FOREIGN_PORT_OR_ORDER);
    let other_table: &'static [u8] = b"{\"rows\":[[1,1],[1,0]]}\n";
    assert_eq!(check_pre(&record, &pin, &reader(Some(other_table))).unwrap_err(), FOREIGN_RANK_TABLE);
    assert_eq!(check_pre(&record, &"00".repeat(32), &reader(None)).unwrap_err(), RECORD_NOT_THE_PIN);
    assert_eq!(check_pre(&record, "not a pin", &reader(None)).unwrap_err(), RECORD_NOT_THE_PIN);
}

#[test]
fn the_kinds_do_not_cross_and_the_steps_rule_is_unchanged() {
    let pre = Pre::new("pre_kinds");
    let (record, pin) = pre.make();
    // a retrospective record offered to the pre-use check: refused by its kind
    let (retro, retro_pin) = Fx::new("pre_kinds_retro", MODEL).make();
    assert_eq!(check_pre(&retro, &retro_pin, &reader(None)).unwrap_err(), RECORD_KIND);
    // a pre-use record offered to the retrospective check (unchanged): refused by its keys
    assert_eq!(check(&record, &pin, MODEL, PORT, NEW_ORDER, &pre.fx.plan).unwrap_err(), RECORD_MALFORMED);
    // the step's rule (`rule_at`) is unchanged; its admission (`admit_at`)has the pre-use arm: the
    // re-closure route refuses this record by its keys; the numeric and target-two route reads none
    let given = Some((record.as_slice(), pin.as_str()));
    let name = |r: Result<Option<Admitted>, Refusal>| r.map(|a| a.map(|a| a.pin)).map_err(|r| r.name);
    assert_eq!(name(admit_at(Rule::Retrospective, given, MODEL, PORT, 2, &sealed(&pre.fx.plan))), Err(RECORD_MALFORMED));
    // the pre-use route: this record (of the stand-in port `toy_port`, not symbolic) under a sealed plan's numeric
    // planning port is refused by the one-symbolic-port check. History (before P3): the pre-use route refused any
    // record by the retrospective name, `Err(RETROSPECTIVE_NOT_LAUNCH)`.
    assert_eq!(name(admit_at(rule_at(true, 3, 3), given, MODEL, PORT, 3, &sealed(&pre.fx.plan))), Err(PRE_USE_PORT_MISMATCH));
    assert_eq!(name(admit_at(rule_at(true, 3, 2), given, MODEL, PORT, 3, &sealed(&pre.fx.plan))), Err(NOT_ADMITTED_HERE));
    assert_eq!(name(admit_at(rule_at(false, 3, 3), given, MODEL, PORT, 3, &sealed(&pre.fx.plan))), Err(NOT_ADMITTED_HERE));
}

#[test]
fn the_pre_use_maker_refuses_a_stated_plan_no_table_and_a_foreign_pre_launch() {
    let pre = Pre::new("pre_maker");
    let c = pre.composition();
    // a sealed plan stated (no circular pin); no rank table
    let mut inp = pre.inputs();
    inp.sealed_plan_sha256 = Some(&pre.fx.plan);
    assert_eq!(pre.refusal(&inp, &c), PRE_USE_PLAN_STATED);
    let mut inp = pre.inputs();
    inp.rank_table = None;
    assert_eq!(pre.refusal(&inp, &c), MAKER_INPUT);
    // the pre-launch result of other model bytes, another composition, port or order
    let other = "cd".repeat(32);
    for stand_in in [
        crate::m13_ng::PreLaunch::stand_in(&other, &pre.store_sha, PORT, NEW_ORDER),
        crate::m13_ng::PreLaunch::stand_in(&pre.model_sha, &other, PORT, NEW_ORDER),
        crate::m13_ng::PreLaunch::stand_in(&pre.model_sha, &pre.store_sha, "another_port", NEW_ORDER),
        crate::m13_ng::PreLaunch::stand_in(&pre.model_sha, &pre.store_sha, PORT, NEW_ORDER + 1),
    ] {
        assert_eq!(make_pre_use(&pre.inputs(), &c, &stand_in).expect_err("refused").name, PRE_LAUNCH_NOT_BOUND);
    }
}

/// The writer reads every file by its digest argument.
#[test]
fn a_changed_report_at_the_same_path_or_a_missing_input_is_refused() {
    let pre = Pre::new("pre_pins");
    // The authentic arguments name --producer P --producer-sha256 A; a later report B for the same store replaces A
    // at P; the maker is given B for the producer input and the composition
    let b_sha = put(&pre.producer, format!("{{\"store\":{{\"sha256\":\"{}\"}},\"later\":true}}\n", pre.store_sha).as_bytes());
    assert_ne!(b_sha, pre.producer_sha);
    {
        let mut inp = pre.inputs();
        inp.inputs[1] = Pinned { path: &pre.producer, sha256: &b_sha };
        let c = Composition { producer: Pinned { path: &pre.producer, sha256: &b_sha }, ..pre.composition() };
        assert_eq!(pre.refusal(&inp, &c), ARGUMENT_PIN_MISMATCH);
    }
    // given A (the arguments' pin) while the file at P is B: the input's own pin refuses it
    assert_eq!(pre.refusal(&pre.inputs(), &pre.composition()), PIN_MISMATCH);
    put(&pre.producer, format!("{{\"store\":{{\"sha256\":\"{}\"}}}}\n", pre.store_sha).as_bytes());
    // the composition given as another pinned file than the write's --producer
    let stray = pre.fx.dir.join("inputs/stray_producer.json");
    let stray_sha = put(&stray, format!("{{\"store\":{{\"sha256\":\"{}\"}},\"stray\":1}}\n", pre.store_sha).as_bytes());
    let c = Composition { producer: Pinned { path: &stray, sha256: &stray_sha }, ..pre.composition() };
    assert_eq!(pre.refusal(&pre.inputs(), &c), COMPOSITION_NOT_BOUND);
    // the base model (a real input of the direct write): left out of the inputs while it exists (an unpinned file
    // argument), and while it is missing (not silently ignored: the write's --base has no pinned input)
    assert_eq!(pre.refusal_without_input(&pre.base), UNPINNED_FILE_ARGUMENT);
    let saved = std::fs::read(&pre.base).expect("the base");
    std::fs::remove_file(&pre.base).expect("remove the base");
    assert_eq!(pre.refusal_without_input(&pre.base), ARGUMENT_PIN_MISMATCH, "a missing file is not ignored");
    // pinned but missing: read by its pin, refused
    assert_eq!(pre.refusal(&pre.inputs(), &pre.composition()), MAKER_INPUT);
    std::fs::write(&pre.base, saved).expect("restore the base");
    // the same for the base rank table
    assert_eq!(pre.refusal_without_input(&pre.base_table), UNPINNED_FILE_ARGUMENT);
    // the authentic evidence is made again once restored
    assert!(make_pre_use(&pre.inputs(), &pre.composition(), &pre.launch()).is_ok());
    // the producer report must state the store's sha256 (as the writer requires): a report of another store, its
    // digest argued and pinned consistently
    let mut other = Pre::new("pre_pins_other_store");
    other.producer_sha = put(&other.producer, b"{\"store\":{\"sha256\":\"0000\"}}\n");
    let argv = other.argv_with(&[]);
    other.fx.set_args(&argv);
    assert_eq!(other.refusal(&other.inputs(), &other.composition()), COMPOSITION_NOT_BOUND);
}

/// The write is the direct symbolic write of the record's order.
#[test]
fn the_write_must_be_the_direct_symbolic_write_of_the_order() {
    let mut pre = Pre::new("pre_direct");
    let bare = "base_model.json";
    for change in [
        [("--max-loop-order", "1")],
        [("--max-loop-order", "02")],
        [("--loops", "tagged")],
        [("--generations", "numeric")],
        [("--layout", "component")],
        [("--base-sha256", "not a digest")],
        [("--base", bare)],
    ] {
        let argv = pre.argv_with(&change);
        pre.fx.set_args(&argv);
        let refused = if change[0].1 == bare {
            // a bare relative file name: no input names it, so the regeneration's path scan passes it
            pre.refusal_without_input(&pre.base)
        } else {
            pre.refusal(&pre.inputs(), &pre.composition())
        };
        assert_eq!(refused, NOT_DIRECT_WRITE, "{change:?}");
    }
    // a relative --base with a directory: the regeneration's own refusal
    let argv = pre.argv_with(&[("--base", "inputs/base_model.json")]);
    pre.fx.set_args(&argv);
    assert_eq!(pre.refusal_without_input(&pre.base), MAKER_INPUT);
    // an option given twice, an option left out, and the subcommand
    let mut argv = pre.argv_with(&[]);
    argv.extend(["--max-loop-order".to_owned(), "2".to_owned()]);
    pre.fx.set_args(&argv);
    assert_eq!(pre.refusal(&pre.inputs(), &pre.composition()), NOT_DIRECT_WRITE);
    let mut argv = pre.argv_with(&[]);
    let at = argv.iter().position(|a| a == "--base-rank-table-sha256").expect("the option");
    argv.drain(at..at + 2);
    pre.fx.set_args(&argv);
    assert_eq!(pre.refusal(&pre.inputs(), &pre.composition()), NOT_DIRECT_WRITE);
    let mut argv = pre.argv_with(&[]);
    argv[1] = "ng-check".to_owned();
    pre.fx.set_args(&argv);
    assert_eq!(pre.refusal(&pre.inputs(), &pre.composition()), NOT_DIRECT_WRITE);
    // the arguments of order 3 for a record of order 4
    let argv = pre.argv_with(&[]);
    pre.fx.set_args(&argv);
    {
        let mut inp = pre.inputs();
        inp.order = NEW_ORDER + 1;
        assert_eq!(pre.refusal(&inp, &pre.composition()), NOT_DIRECT_WRITE);
    }
    // the realistic arguments again: made
    assert!(make_pre_use(&pre.inputs(), &pre.composition(), &pre.launch()).is_ok());
}

/// The second write is separate on the file system, and the launcher records it.
#[cfg(unix)]
#[test]
fn the_second_write_must_be_separate_and_recorded() {
    let mut pre = Pre::new("pre_separate");
    let d = pre.fx.dir.clone();
    let (doc, table) = ("sm_ng_o3_direct.json", "rank_table.json");
    // a symlinked directory that resolves to the first write's (one copy of each file only)
    let alias = d.join("alias");
    std::os::unix::fs::symlink(&pre.first, &alias).expect("a symlink");
    assert_eq!(pre.refusal_with_outputs(&alias.join(doc), &alias.join(table)), REGENERATION_NOT_SEPARATE);
    // hard links of the originals in another directory: the same files (device, inode)
    let linked = d.join("linked");
    std::fs::create_dir_all(&linked).expect("a directory");
    std::fs::hard_link(&pre.model, linked.join(doc)).expect("a hard link");
    std::fs::hard_link(&pre.table, linked.join(table)).expect("a hard link");
    assert_eq!(pre.refusal_with_outputs(&linked.join(doc), &linked.join(table)), REGENERATION_NOT_SEPARATE);
    // the two outputs in two directories; the second directory inside the first
    let third = d.join("third");
    std::fs::create_dir_all(&third).expect("a directory");
    put(&third.join(table), TABLE);
    assert_eq!(pre.refusal_with_outputs(&pre.doc, &third.join(table)), REGENERATION_NOT_SEPARATE);
    let nested = pre.first.join("again");
    std::fs::create_dir_all(&nested).expect("a directory");
    put(&nested.join(doc), MODEL);
    put(&nested.join(table), TABLE);
    assert_eq!(pre.refusal_with_outputs(&nested.join(doc), &nested.join(table)), REGENERATION_NOT_SEPARATE);
    // the launcher's receipt: no fresh directory, another directory, a non-empty directory, a write's digest wrong,
    // a write missing, a write more
    let good = pre.receipt();
    for bad in [
        good.lines().filter(|l| !l.starts_with(RECEIPT_FRESH_DIR)).map(|l| format!("{l}\n")).collect::<String>(),
        good.replace(&format!("FRESH_DIR={}", pre.second.display()), &format!("FRESH_DIR={}", pre.first.display())),
        good.replace(&format!("FRESH_DIR={} entries=0", pre.second.display()), &format!("FRESH_DIR={} entries=2", pre.second.display())),
        good.replace(&format!("sha256={}", pre.table_sha), &format!("sha256={}", "ab".repeat(32))),
        good.lines().filter(|l| !l.contains(table)).map(|l| format!("{l}\n")).collect::<String>(),
        format!("{good}{RECEIPT_WROTE}{} sha256={}\n", pre.first.join(doc).display(), pre.model_sha),
    ] {
        pre.fx.set_receipt(&bad);
        assert_eq!(pre.refusal(&pre.inputs(), &pre.composition()), SECOND_WRITE_NOT_RECORDED, "{bad}");
    }
    pre.fx.set_receipt(&good);
    assert!(make_pre_use(&pre.inputs(), &pre.composition(), &pre.launch()).is_ok());
}

#[test]
fn a_tampered_pre_use_record_is_refused() {
    let pre = Pre::new("pre_tampered");
    let (record, _) = pre.make();
    let refused = |f: &dyn Fn(&mut Value)| {
        let (r, p) = tampered(&record, |v| f(v));
        check_pre(&r, &p, &reader(Some(TABLE))).unwrap_err()
    };
    let b = "ef".repeat(32);
    assert_eq!(refused(&|v| v["sealed_run"]["plan_sha256"] = Value::String("ab".repeat(32))), PRE_USE_PLAN_STATED);
    assert_eq!(
        refused(&|v| {
            v["regeneration"]["outputs"].as_array_mut().expect("list").retain(|o| o["role"] != "rank_table");
        }),
        NOT_REGENERATED
    );
    // the arguments: another maximum, the tagged mode
    for (option, value) in [("--max-loop-order", "1"), ("--loops", "tagged")] {
        let changed = refused(&|v| {
            let a = v["regeneration"]["arguments"]["argv"].as_array_mut().expect("argv");
            let i = a.iter().position(|x| x == option).expect("the option");
            a[i + 1] = Value::from(value);
        });
        assert_eq!(changed, NOT_DIRECT_WRITE, "{option}");
    }
    // The producer input and the composition both pinned by B, the arguments still by A
    assert_eq!(
        refused(&|v| {
            v["regeneration"]["inputs"][1]["sha256"] = Value::from(b.clone());
            v["composition"]["producer"]["sha256"] = Value::from(b.clone());
        }),
        ARGUMENT_PIN_MISMATCH
    );
    assert_eq!(refused(&|v| v["composition"]["store"]["sha256"] = Value::String(b.clone())), COMPOSITION_NOT_BOUND);
    assert_eq!(refused(&|v| v["composition"]["producer"]["path"] = Value::String("/elsewhere.json".to_owned())), COMPOSITION_NOT_BOUND);
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["bound"] = Value::Bool(true)), PRE_LAUNCH_NOT_BOUND);
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["model_sha256"] = Value::String(b.clone())), PRE_LAUNCH_NOT_BOUND);
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["composition_sha256"] = Value::String(b.clone())), PRE_LAUNCH_NOT_BOUND);
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["consuming_order"] = Value::from(2)), PRE_LAUNCH_NOT_BOUND);
    // The composition's provenance order, its producer
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["composition_provenance"]["order"] = Value::from(2)), PRE_LAUNCH_NOT_BOUND);
    assert_eq!(
        refused(&|v| v["pre_launch_m13_ng"]["composition_provenance"]["producer"] = Value::from("tagged")),
        PRE_LAUNCH_NOT_BOUND
    );
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["extra"] = Value::from(0)), RECORD_MALFORMED);
    assert_eq!(refused(&|v| v["pre_launch_m13_ng"]["operators"] = Value::Array(Vec::new())), RECORD_MALFORMED);
    assert_eq!(
        refused(&|v| {
            v.as_object_mut().expect("object").remove("pre_launch_m13_ng");
        }),
        RECORD_MALFORMED
    );
    assert_eq!(refused(&|v| v["kind"] = Value::String(KIND_RETROSPECTIVE.to_owned())), RECORD_KIND);
}

#[test]
fn a_new_symbolic_run_from_order_three_needs_a_pre_use_record() {
    assert!(pre_use_required(true, 3) && pre_use_required(true, 4));
    assert!(!pre_use_required(true, 1) && !pre_use_required(true, 2));
    assert!(!pre_use_required(false, 3) && !pre_use_required(false, 4));
    assert_eq!(port_is_symbolic("sm_ng"), Ok(true));
    assert_eq!(port_is_symbolic("sm_one_family"), Ok(false));
    assert_eq!(port_is_symbolic("no_such_port").map_err(|r| r.name), Err(MAKER_INPUT));
}

#[test]
fn the_checked_maker_refuses_an_unsupported_combination_and_writes_nothing_on_a_refused_stage() {
    let pre = Pre::new("pre_checked");
    let c = pre.composition();
    let checked = |port: &'static str, order: u32| {
        let mut inp = pre.inputs();
        inp.port_model = port;
        inp.order = order;
        make_pre_use_checked(&inp, &c).expect_err("refused")
    };
    // unsupported: a numeric port; a sealed lower order; an unknown port
    assert_eq!(checked("sm_one_family", NEW_ORDER).name, PRE_USE_UNSUPPORTED);
    assert_eq!(checked("sm_ng", 2).name, PRE_USE_UNSUPPORTED);
    assert_eq!(checked("sm_ng", 1).name, PRE_USE_UNSUPPORTED);
    assert_eq!(checked(PORT, NEW_ORDER).name, MAKER_INPUT);
    // supported, the cheap checks pass on the realistic stand-in evidence, and the stages refuse the stand-in
    // composition store (not a store): the refusal names the stage, and no record is returned
    let r = checked("sm_ng", NEW_ORDER);
    assert_eq!(r.name, PRE_LAUNCH_REFUSED, "{}", r.detail);
    assert!(r.detail.starts_with(&format!("[{}]", crate::m13_ng::INPUT)), "{}", r.detail);
}

// ------------------------------------------------------------------------------------------ the step's pre-use arm

/// The symbolic port of the new direct route (one symbolic port at planning, admission and closing;
/// [`port_is_symbolic`] reads it from the built-in specification, not a file name).
const NG: &str = "sm_ng";

impl Pre {
    /// The pre-use record of this evidence made for the port model `port` (with the stand-in pre-launch result of the
    /// same port), and its pin.
    fn make_for(&self, port: &'static str) -> (Vec<u8>, String) {
        let mut inp = self.inputs();
        inp.port_model = port;
        let launch = crate::m13_ng::PreLaunch::stand_in(&self.model_sha, &self.store_sha, port, NEW_ORDER);
        let r = make_pre_use(&inp, &self.composition(), &launch).expect("the pre-use record is made");
        let pin = crate::certificate::sha256_hex(&r);
        (r, pin)
    }
}

/// The step's admission on the pre-use route: the given record, the plan-verified model bytes, the step's port model
/// and order, and what the verified plan states; the admitted pin or the refusal's name.
fn pre_use_arm(
    given: Option<(&[u8], &str)>,
    model_bytes: &[u8],
    port_model: &str,
    order: u32,
    plan: &StepPlan<'_>,
) -> Result<Option<String>, &'static str> {
    admit_at(Rule::PreUseOwed, given, model_bytes, port_model, order, plan).map(|a| a.map(|a| a.pin)).map_err(|r| r.name)
}

#[test]
fn the_step_admits_a_pre_use_record_on_one_symbolic_port_whose_pin_the_verified_plan_names() {
    let pre = Pre::new("p3_admitted");
    let (record, pin) = pre.make_for(NG);
    let v: Value = serde_json::from_slice(&record).expect("JSON");
    assert_eq!(v["port_model"], NG);
    assert_eq!(v["order"], NEW_ORDER);
    assert_eq!(v["pre_launch_m13_ng"]["bound"], Value::Bool(false));
    // the verified plan of the new run: its sha256, the step's symbolic port, the record's pin
    let plan = StepPlan { sha256: &pre.fx.plan, port_model: NG, model_admission_sha256: Some(pin.as_str()) };
    // the route of a new run of order 3 on the symbolic port: at its own target and at a higher one
    assert_eq!(port_is_symbolic(NG), Ok(true));
    for target in [NEW_ORDER, NEW_ORDER + 1] {
        let rule = rule_at(true, NEW_ORDER, target);
        assert_eq!(rule, Rule::PreUseOwed, "target {target}");
        let a = admit_at(rule, Some((record.as_slice(), pin.as_str())), MODEL, NG, NEW_ORDER, &plan)
            .expect("admitted")
            .expect("read");
        assert_eq!(a.pin, pin);
        assert_eq!(a.report["kind"], KIND_PRE_USE);
        assert_eq!(a.report["statement"], STATEMENT_PRE_USE);
        assert_eq!(a.report["port_model"], NG);
        assert_eq!(a.report["order"], NEW_ORDER);
        assert_eq!(
            a.report["plan"],
            serde_json::json!({"sha256": pre.fx.plan, "port_model": NG, "model_admission_sha256": pin})
        );
        // the step reads no rank table: stated as not compared (the run's worker compares it)
        assert_eq!(a.report["rank_table"]["compared_by_reader"], Value::Bool(false));
        // the record's pre-launch M13-ng evidence stays unbound: it never stands for the step's own bound M13-ng
        // (check 10, which reads no record and runs unchanged)
        assert_eq!(a.report["pre_launch_m13_ng"]["bound"], Value::Bool(false));
        assert_eq!(a.report["pre_launch_m13_ng"]["check"], crate::m13_ng::PRE_LAUNCH_CHECK);
    }
}

#[test]
fn the_steps_pre_use_arm_refuses_each_broken_link() {
    let pre = Pre::new("p3_refused");
    let (record, pin) = pre.make_for(NG);
    let given = Some((record.as_slice(), pin.as_str()));
    let plan = StepPlan { sha256: &pre.fx.plan, port_model: NG, model_admission_sha256: Some(pin.as_str()) };
    // the positive case each refusal below changes ONE thing of
    assert_eq!(pre_use_arm(given, MODEL, NG, NEW_ORDER, &plan), Ok(Some(pin.clone())));
    // no record: owed
    assert_eq!(pre_use_arm(None, MODEL, NG, NEW_ORDER, &plan), Err(RECORD_OWED));
    // a retrospective record, even one the plan names: no launch evidence
    let (retro, retro_pin) = Fx::new("p3_refused_retro", MODEL).make();
    let names_retro = StepPlan { model_admission_sha256: Some(retro_pin.as_str()), ..plan };
    assert_eq!(
        pre_use_arm(Some((retro.as_slice(), retro_pin.as_str())), MODEL, NG, NEW_ORDER, &names_retro),
        Err(RETROSPECTIVE_NOT_LAUNCH)
    );
    // ONE symbolic port: the plan states the numeric planning port (as the sealed lower plans do): no fallback to it
    let numeric_plan = StepPlan { port_model: "sm_one_family", ..plan };
    assert_eq!(pre_use_arm(given, MODEL, NG, NEW_ORDER, &numeric_plan), Err(PRE_USE_PORT_MISMATCH));
    // the step's port is numeric: under the symbolic plan, and under a plan of the same numeric port
    assert_eq!(pre_use_arm(given, MODEL, "sm_one_family", NEW_ORDER, &plan), Err(PRE_USE_PORT_MISMATCH));
    assert_eq!(pre_use_arm(given, MODEL, "sm_one_family", NEW_ORDER, &numeric_plan), Err(PRE_USE_PORT_MISMATCH));
    // an unknown port, even one the plan states as well: not symbolic
    let unknown_plan = StepPlan { port_model: PORT, ..plan };
    assert_eq!(pre_use_arm(given, MODEL, PORT, NEW_ORDER, &unknown_plan), Err(PRE_USE_PORT_MISMATCH));
    // the plan names no pin, or another pin
    let other = "cd".repeat(32);
    let names_none = StepPlan { model_admission_sha256: None, ..plan };
    assert_eq!(pre_use_arm(given, MODEL, NG, NEW_ORDER, &names_none), Err(PRE_USE_NOT_IN_PLAN));
    let names_other = StepPlan { model_admission_sha256: Some(other.as_str()), ..plan };
    assert_eq!(pre_use_arm(given, MODEL, NG, NEW_ORDER, &names_other), Err(PRE_USE_NOT_IN_PLAN));
    // the supplied pin in upper case: not the pin the plan names (lower case, C1)
    let upper = pin.to_ascii_uppercase();
    assert_eq!(pre_use_arm(Some((record.as_slice(), upper.as_str())), MODEL, NG, NEW_ORDER, &plan), Err(PRE_USE_NOT_IN_PLAN));
    // the plan's pin and the supplied pin one, but not the record's sha256
    assert_eq!(
        pre_use_arm(Some((record.as_slice(), other.as_str())), MODEL, NG, NEW_ORDER, &names_other),
        Err(RECORD_NOT_THE_PIN)
    );
    // the record's port is not the step's and the plan's: a record of another port, named by the plan
    let (foreign, foreign_pin) = pre.make();
    let names_foreign = StepPlan { model_admission_sha256: Some(foreign_pin.as_str()), ..plan };
    assert_eq!(
        pre_use_arm(Some((foreign.as_slice(), foreign_pin.as_str())), MODEL, NG, NEW_ORDER, &names_foreign),
        Err(FOREIGN_PORT_OR_ORDER)
    );
    // another order: a new run of order 4 (on the pre-use route as well) offered the order-3 record
    assert_eq!(rule_at(true, NEW_ORDER + 1, NEW_ORDER + 1), Rule::PreUseOwed);
    assert_eq!(pre_use_arm(given, MODEL, NG, NEW_ORDER + 1, &plan), Err(FOREIGN_PORT_OR_ORDER));
    // other model bytes than the record's (the step's are the bytes its plan's digest verified)
    let mut changed = MODEL.to_vec();
    changed[10] ^= 1;
    assert_eq!(pre_use_arm(given, &changed, NG, NEW_ORDER, &plan), Err(FOREIGN_MODEL));
    // the record's own checks run on this route unchanged (two of them, each record named by the plan): the
    // composition no longer bound; a pre-launch result claimed as bound
    let (bad, bad_pin) = tampered(&record, |v| v["composition"]["store"]["sha256"] = Value::String("ef".repeat(32)));
    let names_bad = StepPlan { model_admission_sha256: Some(bad_pin.as_str()), ..plan };
    assert_eq!(
        pre_use_arm(Some((bad.as_slice(), bad_pin.as_str())), MODEL, NG, NEW_ORDER, &names_bad),
        Err(COMPOSITION_NOT_BOUND)
    );
    let (bound, bound_pin) = tampered(&record, |v| v["pre_launch_m13_ng"]["bound"] = Value::Bool(true));
    let names_bound = StepPlan { model_admission_sha256: Some(bound_pin.as_str()), ..plan };
    assert_eq!(
        pre_use_arm(Some((bound.as_slice(), bound_pin.as_str())), MODEL, NG, NEW_ORDER, &names_bound),
        Err(PRE_LAUNCH_NOT_BOUND)
    );
    // where the rule reads no record (a numeric model, a target below 3), a given record is refused by the rule
    let name = |r: Result<Option<Admitted>, Refusal>| r.map(|a| a.map(|a| a.pin)).map_err(|r| r.name);
    assert_eq!(name(admit_at(rule_at(false, NEW_ORDER, NEW_ORDER), given, MODEL, NG, NEW_ORDER, &plan)), Err(NOT_ADMITTED_HERE));
    assert_eq!(name(admit_at(rule_at(true, NEW_ORDER, 2), given, MODEL, NG, NEW_ORDER, &plan)), Err(NOT_ADMITTED_HERE));
}

#[test]
fn the_sealed_lower_plans_keep_their_numeric_planning_port_on_the_retrospective_route() {
    let fx = Fx::new("p3_sealed", MODEL);
    let (record, pin) = fx.make();
    let given = Some((record.as_slice(), pin.as_str()));
    // the sealed plan's port is not compared on this route (it states `sm_one_family`; the step's is its own), and a
    // pre-use pin, were a plan to state one, is not read here
    let other = "cd".repeat(32);
    for plan in [
        sealed(&fx.plan),
        StepPlan { port_model: NG, ..sealed(&fx.plan) },
        StepPlan { model_admission_sha256: Some(other.as_str()), ..sealed(&fx.plan) },
    ] {
        for target in [3, 4] {
            let a = admit_at(rule_at(true, ORDER, target), given, MODEL, PORT, ORDER, &plan)
                .expect("admitted")
                .expect("read");
            assert_eq!(a.pin, pin);
            assert_eq!(a.report["sealed_plan_sha256"], fx.plan.as_str());
            assert!(a.report.get("plan").is_none());
        }
    }
    // the sealed plan's sha256 is still the run pin: another plan is refused
    let another = StepPlan { sha256: &other, ..sealed(&fx.plan) };
    assert_eq!(
        admit_at(Rule::Retrospective, given, MODEL, PORT, ORDER, &another).map(|_| ()).map_err(|r| r.name),
        Err(SEALED_RUN_MISMATCH)
    );
}

// ------------------------------------- the trusted composition and the seal

/// A sha256 of nothing here (a wrong pin or a wrong trusted composition).
const FOREIGN: &str = "b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2b2";
/// The lower store's pin a realistic composition states (a stand-in).
const LOWER_STORE: &str = "c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3";
/// The lower store's producer report pin (a stand-in).
const LOWER_REPORT: &str = "d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4";

/// A change of a composition's producer report and store (the report, the store), before they are written.
type Change = fn(&mut Value, &mut Value);

impl Pre {
    /// This evidence with a REALISTIC direct composition of order 3 at target 3, option A: the store with its header's
    /// provenance (`direct_closing::compose`) and its producer report (`direct_closing::composing`: order, target, pass,
    /// the store's sha256, the provenance), both changed by `change` (the report, the store) before they are written; the
    /// pins and the write's digest arguments re-stated.
    fn with_composition_by(mut self, change: impl FnOnce(&mut Value, &mut Value)) -> Pre {
        let (prov, store_prov) = composition_provenances();
        let mut store = serde_json::json!({"header": {"provenance": store_prov}, "groups": []});
        let mut report = serde_json::json!({"order": NEW_ORDER, "target": NEW_ORDER, "pass": true, "provenance": prov});
        change(&mut report, &mut store);
        self.store_sha = put(&self.store, &canonical(&store));
        if report.get("store").is_none() {
            report["store"] = serde_json::json!({"sha256": self.store_sha});
        }
        self.producer_sha = put(&self.producer, &canonical(&report));
        let argv = self.argv_with(&[]);
        self.fx.set_args(&argv);
        self
    }

    /// [`Pre::with_composition_by`] unchanged.
    fn with_composition(self) -> Pre {
        self.with_composition_by(|_, _| {})
    }

    /// The trusted composition before the seal: the digest of this evidence's producer report.
    fn before_seal(&self) -> Option<CompositionAnchor<'_>> {
        Some(CompositionAnchor::BeforeSeal(&self.producer_sha))
    }

    /// The record `record` as a file of this evidence, read by `subject` under `anchor`.
    fn read_as(&self, name: &str, record: &[u8], pin: &str, subject: &PreUseSubject<'_>, anchor: Option<CompositionAnchor<'_>>) -> Result<Admitted, &'static str> {
        let path = self.fx.dir.join(name);
        put(&path, record);
        read_and_check_pre_use(&path, pin, subject, anchor).map_err(|r| r.name)
    }
}

/// The provenance of a DIRECT composition of order 3 at target 3, option A, in its producer report and in its store's
/// header.
fn composition_provenances() -> (Value, Value) {
    use crate::direct::OPTION_FIELD;
    let report = serde_json::json!({
        "producer": crate::direct_closing::PRODUCER,
        "kind": "composition",
        "order": NEW_ORDER,
        "target": NEW_ORDER,
        "value_form": "symbolic",
        OPTION_FIELD: "A",
        "inputs_allow_final": false,
        "lower_store_sha256": LOWER_STORE,
        "producer_report_sha256": LOWER_REPORT,
    });
    let store = serde_json::json!({
        "producer": crate::m13_ng::direct_composition_producer(),
        "order": NEW_ORDER,
        "target": NEW_ORDER,
        "value_form": "symbolic",
        OPTION_FIELD: "A",
        "lower_store_sha256": LOWER_STORE,
        "producer_report_sha256": LOWER_REPORT,
    });
    (report, store)
}

/// The record `v` with its composition's `key` (`store` or `producer`) moved to `path` holding `bytes`: the
/// composition block, the write's option and digest argument, the regeneration's pinned input, the pre-launch
/// composition digest (the store) and the arguments' digest, ALL re-stated (the record's internal digests consistent;
/// re-pinned by [`tampered`]).
fn relocated(v: &mut Value, key: &str, old: &Path, path: &Path, bytes: &[u8]) {
    let sha = put(path, bytes);
    let (old_s, new_s) = (old.display().to_string(), path.display().to_string());
    v["composition"][key] = serde_json::json!({"path": new_s, "sha256": sha});
    let (option, digest) = (format!("--{key}"), format!("--{key}-sha256"));
    let argv = v["regeneration"]["arguments"]["argv"].as_array_mut().expect("argv");
    let i = argv.iter().position(|a| *a == option.as_str()).expect("the option");
    argv[i + 1] = Value::from(new_s.clone());
    let j = argv.iter().position(|a| *a == digest.as_str()).expect("the digest option");
    argv[j + 1] = Value::from(sha.clone());
    for input in v["regeneration"]["inputs"].as_array_mut().expect("inputs") {
        if input["path"] == old_s.as_str() {
            *input = serde_json::json!({"path": new_s, "sha256": sha, "bytes": bytes.len()});
        }
    }
    if key == "store" {
        v["pre_launch_m13_ng"]["composition_sha256"] = Value::from(sha);
    }
    restate_arguments(v);
}

/// The record's arguments digest re-stated from its argv (the arguments file: the argv joined by newlines, one final
/// newline).
fn restate_arguments(v: &mut Value) {
    let argv = v["regeneration"]["arguments"]["argv"].as_array().expect("argv");
    let text: Vec<&str> = argv.iter().map(|a| a.as_str().expect("text")).collect();
    v["regeneration"]["arguments"]["sha256"] = Value::from(crate::certificate::sha256_hex(format!("{}\n", text.join("\n")).as_bytes()));
}

/// The bytes a composition file is written with: its canonical JSON and one newline.
fn canonical(v: &Value) -> Vec<u8> {
    let mut b = crate::index_model::canonical_json_bytes(v);
    b.push(b'\n');
    b
}

/// A composition whose producer report or store, or a record whose provenance, names a lower-order solution that this
/// program did not compute: refused by the maker, by every reader of the record (the step's arm too) and by the readers
/// of the composition's files, each time with the same sentence.
#[test]
fn a_file_that_names_another_lower_order_solution_is_refused_with_a_plain_sentence() {
    use crate::m13_ng::{LOWER_SOLUTION_KEYS, LOWER_SOLUTION_UNREADABLE};
    let plain = |what: &str, r: Refusal| {
        assert_eq!(r.name, LOWER_SOLUTION_NOT_READABLE, "{what}: {}", r.detail);
        assert!(r.detail.contains(LOWER_SOLUTION_UNREADABLE), "{what}: {}", r.detail);
    };
    for (k, key) in LOWER_SOLUTION_KEYS.into_iter().enumerate() {
        for value in [Value::from("elsewhere"), Value::from(false), Value::Null] {
            // the maker, from the composition's producer report
            let pre = Pre::new(&format!("lower_maker_{k}")).with_composition_by(|r, _| r["provenance"][key] = value.clone());
            plain(key, make_pre_use(&pre.inputs(), &pre.composition(), &pre.launch()).expect_err("no record"));
            // a reader, from the record alone
            let pre = Pre::new(&format!("lower_record_{k}")).with_composition();
            let (record, _) = pre.make();
            let (named, pin) = tampered(&record, |v| v["pre_launch_m13_ng"]["composition_provenance"][key] = value.clone());
            plain(key, check_pre_use(&named, &pin, &reader(Some(TABLE))).expect_err("not admitted"));
            // a reader before the seal, from the store the record's composition names (the record alone is admitted)
            let pre = Pre::new(&format!("lower_store_{k}")).with_composition_by(|_, s| s["header"]["provenance"][key] = value.clone());
            let (record, pin) = pre.make();
            assert!(check_pre_use(&record, &pin, &reader(Some(TABLE))).is_ok(), "the control");
            plain(key, check_pre_use_anchored(&record, &pin, &reader(Some(TABLE)), pre.before_seal()).expect_err("not admitted"));
        }
    }
    // the step's arm
    let pre = Pre::new("lower_step").with_composition();
    let (record, _) = pre.make_for(NG);
    let (named, pin) = tampered(&record, |v| v["pre_launch_m13_ng"]["composition_provenance"][LOWER_SOLUTION_KEYS[0]] = Value::from("elsewhere"));
    let plan = StepPlan { sha256: &pre.fx.plan, port_model: NG, model_admission_sha256: Some(pin.as_str()) };
    assert_eq!(pre_use_arm(Some((named.as_slice(), pin.as_str())), MODEL, NG, NEW_ORDER, &plan), Err(LOWER_SOLUTION_NOT_READABLE));
}

/// A genuine record with its composition re-pointed to (a) `{}`, (b) a forged report of the genuine store, (c) an
/// unrelated composition pair; every internal digest of the record re-stated (composition, arguments and their digest,
/// pinned inputs, pre-launch composition) and the record re-pinned. The trusted composition (the genuine report's
/// digest, stated OUTSIDE the record) is unchanged: refused before the seal and after it, the record's own check
/// admitting it alone (the control).
#[test]
fn a_record_re_pointed_to_a_replacement_producer_or_pair_is_refused_against_the_trusted_composition() {
    let pre = Pre::new("t1").with_composition();
    let (record, genuine_pin) = pre.make();
    let trusted = pre.producer_sha.clone();
    let s = reader(Some(TABLE));
    let d = pre.fx.dir.join("forged");
    std::fs::create_dir_all(&d).expect("a fixture directory");
    let other = Pre::new("t1_other").with_composition_by(|r, _| r["note"] = Value::from("another composition"));
    let other_store = std::fs::read(&other.store).expect("the other store");
    let other_report = std::fs::read(&other.producer).expect("the other report");
    let forged_report =
        format!("{{\"provenance\":{{\"producer\":\"direct_closing\"}},\"store\":{{\"sha256\":\"{}\"}}}}\n", pre.store_sha);
    // (what, the composition files moved: the key, the new path, its bytes)
    type Moves<'a> = Vec<(&'a str, PathBuf, Vec<u8>)>;
    let cases: [(&str, Moves<'_>); 3] = [
        ("an empty JSON object", vec![("producer", d.join("empty.json"), b"{}\n".to_vec())]),
        ("a forged report", vec![("producer", d.join("forged_report.json"), forged_report.into_bytes())]),
        (
            "an unrelated pair",
            vec![("store", d.join("pair_store.json"), other_store), ("producer", d.join("pair_report.json"), other_report)],
        ),
    ];
    for (what, moves) in cases {
        let (forged, pin) = tampered(&record, |v| {
            for (key, path, bytes) in &moves {
                let old = if *key == "store" { &pre.store } else { &pre.producer };
                relocated(v, key, old, path, bytes);
            }
        });
        // the control: the record alone is self-consistent
        assert!(check_pre(&forged, &pin, &s).is_ok(), "{what}: the control");
        for anchor in [CompositionAnchor::BeforeSeal(&trusted), CompositionAnchor::Sealed(&trusted)] {
            assert_eq!(
                pre.read_as("forged.json", &forged, &pin, &s, Some(anchor)).map(|a| a.pin),
                Err(COMPOSITION_NOT_ANCHORED),
                "{what}, {anchor:?}"
            );
        }
        // the record never selects its own anchor: none stated is owed
        assert_eq!(pre.read_as("forged.json", &forged, &pin, &s, None).map(|a| a.pin), Err(COMPOSITION_ANCHOR_OWED), "{what}");
    }
    // a trusted digest of the forged files themselves: the files are read before the seal and are no direct
    // composition of the order ({} and the forged report)
    for (name, bytes) in [("empty.json", b"{}\n".to_vec()), ("forged_report.json", std::fs::read(d.join("forged_report.json")).expect("forged"))] {
        let (forged, pin) = tampered(&record, |v| relocated(v, "producer", &pre.producer, &d.join(name), &bytes));
        let h = crate::certificate::sha256_hex(&bytes);
        assert_eq!(
            pre.read_as("forged.json", &forged, &pin, &s, Some(CompositionAnchor::BeforeSeal(&h))).map(|a| a.pin),
            Err(COMPOSITION_NOT_ANCHORED),
            "{name}"
        );
    }
    // the genuine record of the untouched composition is admitted
    assert!(pre.read_as("genuine.json", &record, &genuine_pin, &s, pre.before_seal()).is_ok());
}

#[test]
fn the_trusted_composition_is_owed_well_formed_and_decided_after_the_records_own_refusals() {
    let pre = Pre::new("anchor_owed").with_composition();
    let (record, pin) = pre.make();
    let s = reader(Some(TABLE));
    let read = |pin: &str, anchor| pre.read_as("record.json", &record, pin, &s, anchor).map(|a| a.pin);
    assert_eq!(read(&pin, None), Err(COMPOSITION_ANCHOR_OWED));
    let upper = pre.producer_sha.to_ascii_uppercase();
    for bad in ["", "abc", upper.as_str()] {
        assert_eq!(read(&pin, Some(CompositionAnchor::BeforeSeal(bad))), Err(COMPOSITION_ANCHOR_OWED), "{bad:?}");
        assert_eq!(read(&pin, Some(CompositionAnchor::Sealed(bad))), Err(COMPOSITION_ANCHOR_OWED), "{bad:?}");
    }
    // the record's own refusals first
    assert_eq!(read(FOREIGN, None), Err(RECORD_NOT_THE_PIN));
    // a trusted composition the record does not name
    assert_eq!(read(&pin, Some(CompositionAnchor::BeforeSeal(FOREIGN))), Err(COMPOSITION_NOT_ANCHORED));
    assert_eq!(read(&pin, Some(CompositionAnchor::Sealed(FOREIGN))), Err(COMPOSITION_NOT_ANCHORED));
    // the genuine record: before the seal its files are read and stated; after it none
    let a = pre.read_as("record.json", &record, &pin, &s, pre.before_seal()).expect("admitted before the seal");
    let b = &a.report["composition_anchor"];
    assert_eq!(b["phase"], "before_seal");
    assert_eq!(b["files_read"], Value::Bool(true));
    assert_eq!(b["producer_sha256"], pre.producer_sha.as_str());
    assert_eq!((b["order"].as_u64(), b["target"].as_u64(), b[crate::direct::OPTION_FIELD].as_str()), (Some(3), Some(3), Some("A")));
    assert_eq!(b["lower"], serde_json::json!({"store_sha256": LOWER_STORE, "producer_report_sha256": LOWER_REPORT}));
    let a = pre.read_as("record.json", &record, &pin, &s, Some(CompositionAnchor::Sealed(&pre.producer_sha))).expect("sealed");
    assert_eq!(
        a.report["composition_anchor"],
        serde_json::json!({"phase": "sealed", "producer_sha256": pre.producer_sha, "files_read": false})
    );
}

/// After the seal no file of the maker is read (the composition's report and store moved, changed or removed:
/// admitted); before it the same is refused.
#[test]
fn after_the_seal_no_file_of_the_maker_is_read_and_before_it_a_moved_or_changed_file_is_refused() {
    let pre = Pre::new("m2").with_composition();
    let (record, pin) = pre.make();
    let s = reader(Some(TABLE));
    let sealed = Some(CompositionAnchor::Sealed(&pre.producer_sha));
    let read = |anchor| pre.read_as("record.json", &record, &pin, &s, anchor).map(|a| a.pin);
    assert_eq!(read(pre.before_seal()), Ok(pin.clone()));
    let (report, store) = (std::fs::read(&pre.producer).expect("report"), std::fs::read(&pre.store).expect("store"));
    // the report changed at its path
    put(&pre.producer, format!("{{\"later\":true,\"store\":{{\"sha256\":\"{}\"}}}}\n", pre.store_sha).as_bytes());
    assert_eq!(read(pre.before_seal()), Err(COMPOSITION_NOT_ANCHORED), "a changed report");
    assert_eq!(read(sealed), Ok(pin.clone()), "a changed report after the seal");
    // the report restored, the store changed at its path
    put(&pre.producer, &report);
    put(&pre.store, b"{\"later\":true}\n");
    assert_eq!(read(pre.before_seal()), Err(COMPOSITION_NOT_ANCHORED), "a changed store");
    assert_eq!(read(sealed), Ok(pin.clone()), "a changed store after the seal");
    // both moved away
    std::fs::remove_file(&pre.producer).expect("remove the report");
    std::fs::remove_file(&pre.store).expect("remove the store");
    assert_eq!(read(pre.before_seal()), Err(COMPOSITION_NOT_ANCHORED), "moved");
    let a = pre.read_as("record.json", &record, &pin, &s, sealed).expect("admitted after the seal with the files moved");
    assert_eq!(a.report["composition_anchor"]["files_read"], Value::Bool(false));
    // restored
    put(&pre.producer, &report);
    put(&pre.store, &store);
    assert_eq!(read(pre.before_seal()), Ok(pin.clone()), "restored");
}

#[test]
fn before_the_seal_the_recorded_arguments_are_the_ones_their_digest_pins() {
    let pre = Pre::new("args_digest").with_composition();
    let (record, _) = pre.make();
    let s = reader(Some(TABLE));
    let (r, pin) = tampered(&record, |v| v["regeneration"]["arguments"]["sha256"] = Value::from(FOREIGN));
    assert!(check_pre(&r, &pin, &s).is_ok(), "the record's own check does not compare it");
    assert_eq!(pre.read_as("args.json", &r, &pin, &s, pre.before_seal()).map(|a| a.pin), Err(NOT_REGENERATED));
    // the digest re-stated from the argv is the maker's
    let (same, _) = tampered(&record, restate_arguments);
    assert_eq!(same, record);
}

#[test]
fn the_trusted_composition_must_be_the_direct_composition_of_the_records_order() {
    use crate::direct::OPTION_FIELD;
    let cases: [(&str, Change); 11] = [
        ("not passed", |r: &mut Value, _: &mut Value| r["pass"] = Value::Bool(false)),
        ("another report producer", |r: &mut Value, _: &mut Value| r["provenance"]["producer"] = Value::from("direct_closing_x")),
        ("another store producer", |_: &mut Value, s: &mut Value| s["header"]["provenance"]["producer"] = Value::from("elsewhere::composition")),
        ("a report of order 4", |r: &mut Value, _: &mut Value| {
            r["order"] = Value::from(4);
            r["provenance"]["order"] = Value::from(4);
        }),
        ("a store of order 2", |_: &mut Value, s: &mut Value| s["header"]["provenance"]["order"] = Value::from(2)),
        ("a target below the order", |r: &mut Value, s: &mut Value| {
            r["target"] = Value::from(2);
            r["provenance"]["target"] = Value::from(2);
            s["header"]["provenance"]["target"] = Value::from(2);
        }),
        ("two targets", |_: &mut Value, s: &mut Value| s["header"]["provenance"]["target"] = Value::from(4)),
        ("two options", |_: &mut Value, s: &mut Value| s["header"]["provenance"][OPTION_FIELD] = Value::from("C")),
        ("no option", |r: &mut Value, s: &mut Value| {
            r["provenance"].as_object_mut().expect("object").remove(OPTION_FIELD);
            s["header"]["provenance"].as_object_mut().expect("object").remove(OPTION_FIELD);
        }),
        ("two lower stores", |_: &mut Value, s: &mut Value| s["header"]["provenance"]["lower_store_sha256"] = Value::from(LOWER_REPORT)),
        ("two lower reports", |_: &mut Value, s: &mut Value| s["header"]["provenance"]["producer_report_sha256"] = Value::from(LOWER_STORE)),
    ];
    for (k, (what, f)) in cases.into_iter().enumerate() {
        let pre = Pre::new(&format!("shape_{k}")).with_composition_by(f);
        let (record, pin) = pre.make();
        assert_eq!(
            pre.read_as("record.json", &record, &pin, &reader(Some(TABLE)), pre.before_seal()).map(|a| a.pin),
            Err(COMPOSITION_NOT_ANCHORED),
            "{what}"
        );
    }
}

/// The step's arm states no trusted composition (a documented limit): it relies on its verified plan's pin, which the
/// anchored plan writer and the run's anchored first freeze admitted. A record re-pointed to other files is not that
/// pin; the plan's own record is admitted without a trusted composition.
#[test]
fn the_steps_arm_relies_on_its_verified_plans_pin() {
    let pre = Pre::new("arm_limit").with_composition();
    let (record, pin) = pre.make_for(NG);
    let (forged, forged_pin) =
        tampered(&record, |v| relocated(v, "producer", &pre.producer, &pre.fx.dir.join("empty.json"), b"{}\n"));
    let plan = StepPlan { sha256: &pre.fx.plan, port_model: NG, model_admission_sha256: Some(pin.as_str()) };
    assert_eq!(pre_use_arm(Some((forged.as_slice(), forged_pin.as_str())), MODEL, NG, NEW_ORDER, &plan), Err(PRE_USE_NOT_IN_PLAN));
    assert_eq!(pre_use_arm(Some((record.as_slice(), pin.as_str())), MODEL, NG, NEW_ORDER, &plan), Ok(Some(pin.clone())));
}
