//! The CLI: `direct-step` refuses the lower chain's options at order 1 `LowerAtOrderOne` and a binding file it cannot
//! read `BindingUnreadable`, each WITH its report; its basis files are declared inputs, with no
//! file name of a model in its code; `direct-admission` on direct data is retired (`DirectAdmissionRetired`,
//! no report), also with `--tagged` on a store of the direct form. A usage error is no refusal: exit 2, one stderr line
//! naming the option, nothing written.
//!
//! Every input is a nonexistent path, so that a file opened before the refusal would show as that file's error.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

const BIN_SOURCE: &str = include_str!("../src/bin/feynkit-mu-ladder.rs");
const NONE: &str = "/nonexistent/direct_closing_cli";

fn out_dir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("direct_closing_cli")
        .join(format!("{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn mu_ladder(args: &[String]) -> (i32, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_feynkit-mu-ladder")).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn direct_step(order: &str, out: &Path, extra: &[&str]) -> Vec<String> {
    let pin = "a".repeat(64);
    let out = out.display().to_string();
    let mut v: Vec<String> = [
        "direct-step", "--port-model", "sm_one_family", "--model", NONE, "--classes", NONE, "--plan", NONE,
        "--counterterm-basis", NONE, "--breaking-basis", NONE, "--singular-basis", NONE, "--class-bases", NONE,
        "--order", order, "--target", "2", "--option", "A", "--verdict", NONE, "--verdict-sha256", &pin, "--out", &out,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    v.extend(extra.iter().map(|s| (*s).to_owned()));
    v
}

fn report(path: &Path) -> Value {
    serde_json::from_slice(&std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))).unwrap()
}

#[test]
fn the_lower_chains_options_at_order_one_refuse_lower_at_order_one_with_a_report() {
    for given in [
        &["--lower", NONE][..],
        &["--lower-producer", NONE, "--lower-producer-sha256", &"b".repeat(64)][..],
    ] {
        let out = out_dir(&format!("lower1_{}", given.len()));
        let (code, err) = mu_ladder(&direct_step("1", &out, given));
        assert_ne!(code, 0, "{err}");
        assert!(err.contains("LowerAtOrderOne"), "{err}");
        let r = report(&out.join("direct_order1_T2_step.json"));
        assert_eq!(r["refusal"]["name"], "LowerAtOrderOne", "{r}");
        assert_eq!(r["pass"], false);
        assert_eq!(r["provenance"]["final"], false, "a refusal is never final: {r}");
    }
}

#[test]
fn a_binding_file_that_cannot_be_read_refuses_binding_unreadable_with_a_report() {
    let out = out_dir("no_verdict");
    let (code, err) = mu_ladder(&direct_step("1", &out, &[]));
    assert_ne!(code, 0, "{err}");
    assert!(err.contains("BindingUnreadable"), "{err}");
    let r = report(&out.join("direct_order1_T2_step.json"));
    assert_eq!(r["refusal"]["name"], "BindingUnreadable", "{r}");
    assert_eq!(r["evidence"]["binding"]["path"], NONE, "{r}");
    // The Binding carrier prints its name ONCE (stderr), and the report's detail holds no name prefix, as every other
    // refusal's
    assert_eq!(err.matches("BindingUnreadable").count(), 1, "{err}");
    let detail = r["refusal"]["detail"].as_str().expect("the detail");
    assert!(!detail.is_empty() && !detail.starts_with("BindingUnreadable"), "{detail}");
    assert!(detail.contains(NONE), "{detail}");
}

/// `args` without the option `key` and its value.
fn without(args: &[String], key: &str) -> Vec<String> {
    let k = args.iter().position(|a| a == key).unwrap_or_else(|| panic!("{key} given"));
    args.iter().enumerate().filter(|(i, _)| *i != k && *i != k + 1).map(|(_, a)| a.clone()).collect()
}

#[test]
fn usage_errors_are_no_refusals_exit_two_one_line_naming_the_option_nothing_written() {
    // A missing required option (`--lower` at l >= 2, a basis option) or an unknown option is a USAGE error: exit
    // 2, ONE stderr line naming the option, no refusal name, no report, nothing written. NoLowerStore is reachable
    // through the library entry only (step 5).
    let pin = "b".repeat(64);
    let order2 = |out: &Path| {
        direct_step("2", out, &["--lower", NONE, "--lower-producer", NONE, "--lower-producer-sha256", &pin,
            "--component-model", NONE, "--publication", NONE])
    };
    for (what, names) in [
        ("lower_l2", "required option(s) --lower missing"),
        ("singular", "required option(s) --singular-basis missing"),
        ("class_bases", "required option(s) --class-bases missing"),
        ("unknown", "--bases"),
    ] {
        let out = out_dir(&format!("usage_{what}"));
        let args = match what {
            "lower_l2" => without(&order2(&out), "--lower"),
            "singular" => without(&direct_step("1", &out, &[]), "--singular-basis"),
            "class_bases" => without(&direct_step("1", &out, &[]), "--class-bases"),
            _ => direct_step("1", &out, &["--bases", NONE]),
        };
        let (code, err) = mu_ladder(&args);
        assert_eq!(code, 2, "{what}: {err}");
        assert_eq!(err.trim_end().lines().count(), 1, "{what}: one line: {err}");
        assert!(err.starts_with("feynkit-mu-ladder: ") && err.contains(names), "{what}: {err}");
        assert!(!out.exists(), "{what}: nothing written");
    }
}

#[test]
fn the_direct_step_takes_its_basis_files_as_declared_inputs() {
    // the old directory option is no option of direct-step, and its code names no file of a model (the three
    // bases and the class bases are given by path)
    let out = out_dir("bases_dir");
    let (code, err) = mu_ladder(&direct_step("1", &out, &["--bases", NONE]));
    assert_ne!(code, 0, "{err}");
    assert!(err.contains("--bases"), "{err}");
    assert!(!out.exists(), "nothing written for an unknown option");
    // direct_step_cmd is one call of direct_cmd (shared with direct-stage4-check and
    // direct-f1-compare), whose body this reads
    let body = BIN_SOURCE
        .split("\nfn direct_cmd(")
        .nth(1)
        .unwrap()
        .split("\n}\n")
        .next()
        .unwrap();
    for name in ["bases_under", "sm_one_family", ".json.gz", "bases_rows", "\"bases\""] {
        assert!(!body.contains(name), "direct_cmd names {name}");
    }
    for key in ["\"counterterm-basis\"", "\"breaking-basis\"", "\"singular-basis\"", "\"class-bases\""] {
        assert!(body.contains(key), "direct_cmd does not declare {key}");
    }
}

#[test]
fn direct_admission_on_direct_data_is_retired_and_writes_no_report() {
    // Refused by name before any file is read, no `pass: true` anywhere
    let out = out_dir("admission").join("report.json");
    let args: Vec<String> = [
        "direct-admission", "--port-model", "sm_one_family", "--lower", NONE, "--model", NONE, "--component-model",
        NONE, "--out",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .chain([out.display().to_string()])
    .collect();
    let (code, err) = mu_ladder(&args);
    assert_ne!(code, 0, "{err}");
    assert!(err.contains("DirectAdmissionRetired"), "{err}");
    assert!(!out.exists(), "no report");
    // the tagged control stays (it reads its files: the nonexistent store is its first error)
    let mut tagged = args.clone();
    tagged.push("--tagged".into());
    let (code, err) = mu_ladder(&tagged);
    assert_ne!(code, 0);
    assert!(err.contains(NONE) && !err.contains("DirectAdmissionRetired"), "{err}");
    let body = BIN_SOURCE
        .split("\nfn direct_admission_cmd(")
        .nth(1)
        .unwrap()
        .split("\n}\n")
        .next()
        .unwrap();
    assert!(!body.contains("admit_run_model_direct"), "the R direct M13 is no longer called");
}

#[test]
fn direct_admission_with_tagged_on_a_direct_store_is_retired_by_the_data_form() {
    // `--tagged --lower <direct store>` refuses DirectAdmissionRetired, decided by the store's direct stamp (this
    // module's form and the runner's), before any admission, no report
    let dir = out_dir("admission_direct_store");
    std::fs::create_dir_all(&dir).unwrap();
    let vf = feynkit_renorm::direct_closing::VALUE_FORM;
    for (what, provenance) in [
        ("direct_closing", serde_json::json!({"producer": "direct_closing", "value_form": vf, "order": 1, "target": 2})),
        ("the runner", serde_json::json!({"direct": {"value_form": vf}})),
    ] {
        let store = dir.join(format!("{}.json", what.replace(' ', "_")));
        std::fs::write(&store, serde_json::to_vec(&serde_json::json!({"header": {"provenance": provenance}})).unwrap())
            .unwrap();
        let out = dir.join(format!("{}_report.json", what.replace(' ', "_")));
        let args: Vec<String> = [
            "direct-admission", "--tagged", "--port-model", "sm_one_family", "--lower", &store.display().to_string(),
            "--model", NONE, "--component-model", NONE, "--out", &out.display().to_string(),
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
        let (code, err) = mu_ladder(&args);
        assert_eq!(code, 2, "{what}: {err}");
        assert!(err.contains("DirectAdmissionRetired"), "{what}: {err}");
        assert!(!err.contains(NONE), "{what}: decided before the model files are read: {err}");
        assert!(!out.exists(), "{what}: no report");
    }
}

/// `direct-admission --tagged` calls `order_l::admit_run_model` with NO publication receipt and
/// `engine_and_fit_window(0)`; a component model that is not one of the two pinned model files is
/// refused `ReceiptMissing`, by the name (fail closed), in the report (`pass` false).
#[test]
fn direct_admission_tagged_on_a_non_pinned_component_model_refuses_receipt_missing() {
    let dir = out_dir("admission_receipt");
    std::fs::create_dir_all(&dir).unwrap();
    let m = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let lower = dir.join("lower.json");
    let tagged = feynkit_renorm::store::OrderStore::new(m.name(), 2).unwrap().to_native_json().unwrap();
    std::fs::write(&lower, tagged).unwrap();
    let model = dir.join("model.json");
    std::fs::write(&model, "{\"name\": \"not one of the pinned files\"}").unwrap();
    let out = dir.join("report.json");
    let args: Vec<String> = [
        "direct-admission", "--tagged", "--port-model", "sm_one_family", "--lower", &lower.display().to_string(),
        "--model", &model.display().to_string(), "--component-model", &model.display().to_string(),
        "--out", &out.display().to_string(),
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let (code, err) = mu_ladder(&args);
    assert_ne!(code, 0, "{err}");
    let r = report(&out);
    assert_eq!(r["pass"], false, "{r}");
    let refusal = r["admission"]["refusal"].as_str().unwrap_or_default();
    assert!(refusal.starts_with("ReceiptMissing:"), "{r}");
}
