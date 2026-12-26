//! The pre-use route on the COMPILED binaries (no `#[cfg(test)]` stand-in): the plan writer's trusted composition
//! (`--composition-producer-sha256`, held outside the record) owed, compared and its files read before any plan
//! exists; a genuine record (assembled here) admitted only with it and refused once the maker's files moved (a planning
//! reader runs before any seal); a record, or the composition it names, of a lower-order solution that this program did
//! not compute refused with a plain sentence.

use std::path::{Path, PathBuf};
use std::process::Command;

use feynkit_renorm::certificate::sha256_hex;
use feynkit_renorm::m13_ng::{LOWER_SOLUTION_KEYS, LOWER_SOLUTION_UNREADABLE};
use feynkit_renorm::model_admission::{
    COMPOSITION_ANCHOR_OWED, COMPOSITION_NOT_ANCHORED, LOWER_SOLUTION_NOT_READABLE,
};
use feynkit_renorm::pre_use_route::STATED_NOT_REQUIRED;
use serde_json::{Value, json};

const OTHER: &str = "fedcba9876543210fedcba9876543210fedcba9876543210fedcba9876543210";
const LOWER_STORE: &str = "c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3c3";
const LOWER_REPORT: &str = "d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4d4";

fn scratch(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("preuse_revision_cli").join(format!("{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn put(p: &Path, bytes: &[u8]) -> String {
    std::fs::write(p, bytes).unwrap();
    sha256_hex(bytes)
}

fn canonical(v: &Value) -> Vec<u8> {
    let mut b = feynkit_renorm::index_model::canonical_json_bytes(v);
    b.push(b'\n');
    b
}

/// A run model holding only an index-model block with a flavour group of symbolic dimension (`N_g`).
fn symbolic_model(dir: &Path) -> PathBuf {
    let block = json!({
        "format": feynkit_renorm::index_model::FORMAT,
        "conventions": {},
        "index_spaces": [
            {"name": "gen", "dim": "N_g", "dual": "genbar"},
            {"name": "genbar", "dim": "N_g", "dual": "gen"},
        ],
        "groups": [{"name": "flavour", "kind": "flavour", "spaces": {"Q": "gen", "Qbar": "genbar"}}],
        "gradings": [],
        "tensors": [],
        "particles": {},
        "rules": {},
    });
    let p = dir.join("run_model.json");
    std::fs::write(&p, json!({"extensions": {"hepkit_renorm": {"index_model": block}}}).to_string()).unwrap();
    p
}

/// A genuine pre-use record of `model` for the port `sm_ng` at order 3 and its maker's composition files.
struct Genuine {
    record: PathBuf,
    pin: String,
    producer: PathBuf,
    producer_sha: String,
    store: PathBuf,
}

/// The record in the form over `model`'s bytes (`model_admission::check_pre_use`): the direct symbolic write of
/// order 3, every input pinned, the regeneration byte-equal, a STAND-IN of the pre-launch stages (unbound), and a
/// realistic direct composition of order 3 at target 3, option A, whose producer report and store are the files a
/// planning reader reads. `change` may change the provenance of the store and of the record before they are written.
fn genuine(dir: &Path, model: &Path, change: impl FnOnce(&mut Value, &mut Value)) -> Genuine {
    use feynkit_renorm::direct::OPTION_FIELD;
    use feynkit_renorm::direct_closing::PRODUCER;
    use feynkit_renorm::m13_ng::{PRE_LAUNCH_CHECK, direct_composition_producer};
    use feynkit_renorm::model_admission::{KIND_PRE_USE, SCHEMA};
    let d = dir.join("maker");
    std::fs::create_dir_all(d.join("second")).unwrap();
    let mut store_prov = json!({
        "producer": direct_composition_producer(), "order": 3, "target": 3, "value_form": "symbolic",
        OPTION_FIELD: "A", "lower_store_sha256": LOWER_STORE, "producer_report_sha256": LOWER_REPORT,
    });
    let prov = json!({
        "producer": PRODUCER, "kind": "composition", "order": 3, "target": 3, "value_form": "symbolic",
        OPTION_FIELD: "A", "inputs_allow_final": false, "lower_store_sha256": LOWER_STORE,
        "producer_report_sha256": LOWER_REPORT,
    });
    let mut launch_prov = json!({"producer": direct_composition_producer(), "order": 3, "writer_max_loop_order": 2});
    change(&mut store_prov, &mut launch_prov);
    let store_bytes = canonical(&json!({"header": {"provenance": store_prov}, "groups": []}));
    let store = d.join("composition_store_o3.json");
    let store_sha = put(&store, &store_bytes);
    let report = json!({"order": 3, "target": 3, "pass": true, "store": {"sha256": store_sha}, "provenance": prov});
    let report_bytes = canonical(&report);
    let producer = d.join("producer_report.json");
    let producer_sha = put(&producer, &report_bytes);
    let (base_bytes, base_table_bytes) = (b"{\"base\":1}\n".as_slice(), b"{\"rows\":[]}\n".as_slice());
    let (base, base_table) = (d.join("base_model.json"), d.join("base_rank_table.json"));
    let (base_sha, base_table_sha) = (put(&base, base_bytes), put(&base_table, base_table_bytes));
    let model_bytes = std::fs::read(model).unwrap();
    let model_sha = sha256_hex(&model_bytes);
    let table_bytes = b"{\"rank_table\":\"a stand-in\"}\n".as_slice();
    let table_sha = sha256_hex(table_bytes);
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
    let record = json!({
        "schema": SCHEMA,
        "kind": KIND_PRE_USE,
        "model": {"sha256": model_sha, "bytes": model_bytes.len()},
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
                {"role": "document", "regenerated_sha256": model_sha, "original_sha256": model_sha, "bytes": model_bytes.len(), "byte_equal": true},
                {"role": "rank_table", "regenerated_sha256": table_sha, "original_sha256": table_sha, "bytes": table_bytes.len(), "byte_equal": true},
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
            "statement": ["a stand-in of the pre-launch stages (tests/preuse_revision_cli.rs)"],
            "states": "stand-in",
        },
        "limits": [],
        "made_by": {"tool": "tests/preuse_revision_cli.rs", "build_commit": "0".repeat(40)},
    });
    let bytes = canonical(&record);
    let record = d.join("record.json");
    let pin = put(&record, &bytes);
    Genuine { record, pin, producer, producer_sha, store }
}

/// Runs a binary: (exit code, stderr).
fn run(exe: &str, args: &[&str]) -> (Option<i32>, String) {
    let o = Command::new(exe).args(args).output().expect("the binary runs");
    (o.status.code(), String::from_utf8_lossy(&o.stderr).into_owned())
}

const GROUP_GRAPHS: &str = env!("CARGO_BIN_EXE_feynkit-group-graphs");

/// `feynkit-group-graphs plan` of `model` at `order` with the record `g` and the trusted composition
/// `anchor`; (exit code, stderr). A refusal by a pre-use name writes no plan (asserted); an admitted toy
/// run model is refused by the loader after the admission (any plan of an earlier call removed first).
fn plan(dir: &Path, model: &Path, order: &str, g: &Genuine, anchor: Option<&str>) -> (Option<i32>, String) {
    let (m, r, out) = (model.display().to_string(), g.record.display().to_string(), dir.join("plan.json"));
    let _ = std::fs::remove_file(&out);
    let o = out.display().to_string();
    let mut args: Vec<&str> = vec!["plan", "--model", &m, "--port-model", "sm_ng", "--order", order, "--out", &o];
    args.extend(["--model-admission", r.as_str(), "--model-admission-sha256", g.pin.as_str()]);
    if let Some(a) = anchor {
        args.extend(["--composition-producer-sha256", a]);
    }
    let x = run(GROUP_GRAPHS, &args);
    if x.1.contains("ModelAdmission") || x.1.contains("PreUse") {
        assert!(!out.exists(), "no plan written on a refusal: {}", x.1);
    }
    x
}

/// No pre-use refusal of the record's check or of the route in `err`: the admission passed (the toy run model is then
/// refused by the loader, after it).
fn admitted(err: &str) {
    assert!(!err.contains("ModelAdmission") && !err.contains("PreUse"), "the admission refused: {err}");
}

#[test]
fn the_plan_writer_reads_the_trusted_composition_before_any_plan() {
    let dir = scratch("plan");
    let model = symbolic_model(&dir);
    let g = genuine(&dir, &model, |_, _| {});
    // the trusted composition owed, another one, a malformed one
    let (_, err) = plan(&dir, &model, "3", &g, None);
    assert!(err.contains(COMPOSITION_ANCHOR_OWED), "{err}");
    let (_, err) = plan(&dir, &model, "3", &g, Some(OTHER));
    assert!(err.contains(COMPOSITION_NOT_ANCHORED), "{err}");
    let (_, err) = plan(&dir, &model, "3", &g, Some("abc"));
    assert!(err.contains(COMPOSITION_ANCHOR_OWED), "{err}");
    // the genuine record with its trusted composition: admitted
    let (_, err) = plan(&dir, &model, "3", &g, Some(g.producer_sha.as_str()));
    admitted(&err);
    // a sealed order: the trusted composition is a statement refused there
    let (_, err) = plan(&dir, &model, "2", &g, Some(g.producer_sha.as_str()));
    assert!(err.contains(STATED_NOT_REQUIRED), "{err}");
    // A planning reader runs before any seal: the maker's files moved away are refused
    let gone = dir.join("gone");
    std::fs::create_dir_all(&gone).unwrap();
    std::fs::rename(&g.producer, gone.join("producer_report.json")).unwrap();
    std::fs::rename(&g.store, gone.join("store.json")).unwrap();
    let (_, err) = plan(&dir, &model, "3", &g, Some(g.producer_sha.as_str()));
    assert!(err.contains(COMPOSITION_NOT_ANCHORED), "{err}");
}

/// The record names a lower-order solution that this program did not compute, or only the composition behind the record
/// names one (the record itself is silent): no plan, and the sentence that says what is missing.
#[test]
fn no_plan_is_written_for_a_lower_order_solution_that_this_build_cannot_read() {
    for in_the_record in [true, false] {
        let dir = scratch(if in_the_record { "lower_in_the_record" } else { "lower_in_the_store" });
        let model = symbolic_model(&dir);
        let g = genuine(&dir, &model, |store, record| {
            let p = if in_the_record { record } else { store };
            p[LOWER_SOLUTION_KEYS[0]] = json!("elsewhere");
        });
        let (code, err) = plan(&dir, &model, "3", &g, Some(g.producer_sha.as_str()));
        assert_ne!(code, Some(0), "{err}");
        assert!(err.contains(LOWER_SOLUTION_NOT_READABLE) && err.contains(LOWER_SOLUTION_UNREADABLE), "{err}");
    }
}
