//! The plan writer `feynkit-group-graphs plan` and `dropped-classes` with a model on the pre-use route, refused by name
//! BEFORE any work (no plan, count or summary written). The positive path (a genuine record admitted, the pin stamped
//! into the plan `/3`) needs the record fixture at order three, which is owed; the stamp itself is tested in
//! (`tests/preuse_plan_key.rs`).

use std::path::{Path, PathBuf};
use std::process::Command;

use feynkit_renorm::model_admission::RECORD_UNREADABLE;
use feynkit_renorm::pre_use_route::{PIN_NOT_STATED, PORT_NOT_THE_RUN_MODEL, RECORD_NOT_GIVEN, STATED_NOT_REQUIRED};
use serde_json::json;

const PIN: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("preuse_plan_writer_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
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

/// Runs the binary: (exit code, stderr).
fn run(args: &[&str]) -> (Option<i32>, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs")).args(args).output().expect("the binary runs");
    (o.status.code(), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn refused_by(args: &[&str], name: &str) {
    let (code, err) = run(args);
    assert_eq!(code, Some(2), "{args:?}: {err}");
    assert!(err.contains(name), "{args:?}: {name} not in {err}");
}

#[test]
fn a_symbolic_plan_on_the_route_is_refused_before_any_work() {
    let dir = scratch("symbolic");
    let model = symbolic_model(&dir);
    let out = dir.join("plan.json");
    let base = |order: &'static str| {
        vec![
            "plan".to_owned(),
            "--model".to_owned(),
            model.display().to_string(),
            "--port-model".to_owned(),
            "sm_ng".to_owned(),
            "--order".to_owned(),
            order.to_owned(),
            "--out".to_owned(),
            out.display().to_string(),
        ]
    };
    let with = |order: &'static str, extra: &[&str]| {
        let mut v = base(order);
        v.extend(extra.iter().map(|s| (*s).to_owned()));
        v
    };
    // The borrowed strings' lifetime tied to the argument (a closure cannot)
    fn refs(v: &[String]) -> Vec<&str> {
        v.iter().map(String::as_str).collect()
    }
    // an older invocation (no record): refused
    refused_by(&refs(&base("3")), PIN_NOT_STATED);
    refused_by(&refs(&with("4", &["--model-admission-sha256", PIN])), RECORD_NOT_GIVEN);
    let record = dir.join("none.json").display().to_string();
    refused_by(&refs(&with("3", &["--model-admission-sha256", PIN, "--model-admission", &record])), RECORD_UNREADABLE);
    // a sealed order: a statement refused, nothing read
    refused_by(&refs(&with("2", &["--model-admission-sha256", PIN])), STATED_NOT_REQUIRED);
    assert!(!out.exists(), "no plan written");
}

#[test]
fn a_relabelled_port_cannot_plan_a_symbolic_run_model_as_numeric() {
    let dir = scratch("relabel");
    let model = symbolic_model(&dir);
    let out = dir.join("plan.json");
    let args = [
        "plan",
        "--model",
        model.to_str().unwrap(),
        "--port-model",
        "sm_one_family",
        "--order",
        "3",
        "--out",
        out.to_str().unwrap(),
    ];
    refused_by(&args, PORT_NOT_THE_RUN_MODEL);
    assert!(!out.exists(), "no plan written");
}

#[test]
fn dropped_classes_with_a_model_is_on_the_route() {
    let dir = scratch("dropped");
    let model = symbolic_model(&dir);
    let out = dir.join("out");
    let m = model.to_str().unwrap();
    let o = out.to_str().unwrap();
    refused_by(&["dropped-classes", "--port-model", "sm_ng", "--out", o, "--model", m, "--order", "3"], PIN_NOT_STATED);
    // the route's options without a model: refused, no model is opened
    refused_by(&["dropped-classes", "--port-model", "sm_ng", "--out", o, "--model-admission-sha256", PIN], STATED_NOT_REQUIRED);
    assert!(!out.join("dropped_classes_summary.json").exists(), "no summary written");
}

/// A wrong NUMERIC port on symbolic bytes is refused by both subcommands on the route, with or without a
/// record: the one-family port is never a fallback for a symbolic run model. The successful symbolic resolver is
/// exercised in `pre_use_route::tests` (the check doubled); through this binary it needs the genuine order-three
/// record (the receipt).
#[test]
fn a_wrong_numeric_port_on_symbolic_bytes_is_refused_with_or_without_a_record() {
    let dir = scratch("wrong_port");
    let model = symbolic_model(&dir);
    let m = model.to_str().unwrap();
    let plan = dir.join("plan.json");
    let p = plan.to_str().unwrap();
    let out = dir.join("out");
    let o = out.to_str().unwrap();
    let record = dir.join("none.json");
    let r = record.to_str().unwrap();
    let stated = ["--model-admission-sha256", PIN, "--model-admission", r];
    for order in ["3", "4"] {
        let plan_args = ["plan", "--model", m, "--port-model", "sm_one_family", "--order", order, "--out", p];
        refused_by(&plan_args, PORT_NOT_THE_RUN_MODEL);
        refused_by(&[&plan_args[..], &stated[..]].concat(), PORT_NOT_THE_RUN_MODEL);
        let dropped_args =
            ["dropped-classes", "--port-model", "sm_one_family", "--out", o, "--model", m, "--order", order];
        refused_by(&dropped_args, PORT_NOT_THE_RUN_MODEL);
        refused_by(&[&dropped_args[..], &stated[..]].concat(), PORT_NOT_THE_RUN_MODEL);
    }
    assert!(!plan.exists(), "no plan written");
    assert!(!out.join("dropped_classes_summary.json").exists(), "no summary written");
}

/// The older path without a model keeps `Model::builtin` (a symbolic port refused by its multiplicity, as before).
#[test]
fn dropped_classes_without_a_model_loads_its_port_as_before() {
    let dir = scratch("dropped_builtin");
    let out = dir.join("out");
    refused_by(&["dropped-classes", "--port-model", "sm_ng", "--out", out.to_str().unwrap()], "NoSamplingSize");
    assert!(!out.join("dropped_classes_summary.json").exists(), "no summary written");
}

/// `plan3-check` of an order-three plan on symbolic run-model bytes runs the plan writer's admission
/// (`pre_use_route::admit`) with the plan's own pin, refused by name before any proof is re-run and before any report
/// is written: a plan without the pin, a pinned plan without the record, a missing record, a symbolic `--port-model`
/// that is not the plan's (`PreUseStepPortNotThePlans`), a numeric port on the symbolic bytes. The positive path needs
/// the genuine order-three record (the receipt).
#[test]
fn plan3_check_on_the_route_admits_before_any_proof() {
    use feynkit_renorm::group_plan::plan3::{Plan3, Plan3Header};
    use feynkit_renorm::model_admission::PRE_USE_PORT_MISMATCH;
    let dir = scratch("plan3_check");
    let model = symbolic_model(&dir);
    let m = model.to_str().unwrap();
    let out = dir.join("report.json");
    let o = out.to_str().unwrap();
    let write_plan = |name: &str, port: &str, pin: Option<&str>| -> String {
        let plan = Plan3 {
            header: Plan3Header {
                generated_utc: "2026-12-16T00:00:00Z".into(),
                order: 3,
                model_name: "m".into(),
                model_sha256: "m".into(),
                model_fingerprint: "fp".into(),
                index_model_sha256: "im".into(),
                port_model: port.into(),
                tool_commit: "c".into(),
                tool_binary_sha256: "b".into(),
                max_graphs_per_chunk: 5000,
                stages: json!(null),
                class_bases_sha256: Some("cb".into()),
                stage_scope: Default::default(),
                model_admission_sha256: pin.map(str::to_owned),
                vertex_cut: Default::default(),
            },
            classes: Vec::new(),
        };
        let p = dir.join(name);
        std::fs::write(&p, serde_json::to_string(&plan.to_json()).unwrap()).unwrap();
        p.display().to_string()
    };
    let unpinned = write_plan("unpinned.json", "sm_ng", None);
    let pinned = write_plan("pinned.json", "sm_ng", Some(PIN));
    let numeric = write_plan("numeric.json", "sm_one_family", None);
    let record = dir.join("none.json").display().to_string();
    let check = |plan: &str, port: &str, name: &str, extra: &[&str]| {
        let args = ["plan3-check", "--plan", plan, "--model", m, "--port-model", port, "--out", o];
        refused_by(&[&args[..], extra].concat(), name);
    };
    check(unpinned.as_str(), "sm_ng", PIN_NOT_STATED, &[]);
    check(pinned.as_str(), "sm_ng", RECORD_NOT_GIVEN, &[]);
    check(pinned.as_str(), "sm_ng", RECORD_UNREADABLE, &["--model-admission", record.as_str()]);
    check(numeric.as_str(), "sm_ng", PRE_USE_PORT_MISMATCH, &[]);
    check(numeric.as_str(), "sm_one_family", PORT_NOT_THE_RUN_MODEL, &[]);
    assert!(!out.exists(), "no report written");
}
