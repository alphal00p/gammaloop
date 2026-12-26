//! The boundary of the entry in one table (`COMMANDS`), the development tools' reports marked; a missing required
//! option refused before anything is opened, the root's pin first; a step's output directory new or empty; the
//! reading rule in the report's header. The reports' provenance is in `mu_ladder_order_of_checks.rs` (the inventory).
//!
//! The CLI tests give nonexistent paths for every input, so that any file opened before the refusal would show as
//! that file's error; each writes into a new directory under cargo's directory for the files of integration tests;
//! nothing is deleted.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::Command;

const BIN_SOURCE: &str = include_str!("../src/bin/feynkit-mu-ladder.rs");
/// The binary's output helpers (`feynkit_renorm::cli_io`).
const CLI_IO_SOURCE: &str = include_str!("../src/cli_io.rs");
const TOOL: &str = "a development tool outside the entry's contract: not reviewed; never evidence for an acceptance by itself";

fn base(name: &str) -> PathBuf {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join("mu_ladder_command_table")
        .join(format!("{name}-{}-{stamp}", std::process::id()));
    assert!(!d.exists());
    d
}

fn mu_ladder(args: &[String]) -> (i32, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_feynkit-mu-ladder"))
        .args(args)
        .output()
        .unwrap();
    (
        o.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

fn strings(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| (*s).to_owned()).collect()
}

/// THE BOUNDARY in one table: `COMMANDS` holds every command of the binary with its scope; the entry is exactly
/// `order-step`, `order1-step`, `compare-stores` and the direct closing's `direct-step`, `direct-composition`; the other
/// seventeen are development tools; `main` dispatches through
/// the table only; the one writer marks a development tool's report.
#[test]
fn the_boundary_is_one_table() {
    let rows: Vec<(String, String)> = BIN_SOURCE
        .lines()
        .filter_map(|l| {
            let l = l.trim();
            let cmd = l.strip_prefix("(\"")?.split('"').next()?.to_owned();
            let scope = l.split("Scope::").nth(1)?.split(',').next()?.to_owned();
            Some((cmd, scope))
        })
        .collect();
    assert_eq!(rows.len(), 24, "{rows:?}");
    let entry: Vec<&str> = rows
        .iter()
        .filter(|r| r.1 == "Entry")
        .map(|r| r.0.as_str())
        .collect();
    // the direct closing's entries: direct-step, direct-composition, direct-stage4-check (the check of
    // stage 4 after the solve), direct-f1-compare (the comparison)
    assert_eq!(
        entry,
        ["order-step", "order1-step", "compare-stores", "direct-step", "direct-composition", "direct-stage4-check",
            "direct-f1-compare"]
    );
    // development tools of the direct method: direct-sources, direct-admission
    assert_eq!(rows.iter().filter(|r| r.1 == "DevelopmentTool").count(), 17);
    assert!(
        !BIN_SOURCE.contains("Some(\"order-step\")"),
        "main dispatches through COMMANDS only"
    );
    // sealed_report_text moved to feynkit_renorm::cli_io, the command's scope its parameter; the binary passes its
    // command's scope, a scope not set read as a development tool (as before the move)
    let sealed = CLI_IO_SOURCE
        .split("\npub fn sealed_report_text(")
        .nth(1)
        .unwrap()
        .split("\n}\n")
        .next()
        .unwrap();
    assert!(sealed.contains("if scope != Scope::Entry {") && sealed.contains("\"development_tool\""));
    let scope = BIN_SOURCE.split("\nfn scope() -> Scope {").nth(1).unwrap().split("\n}\n").next().unwrap();
    assert!(scope.contains("Some(s) => *s") && scope.contains("None => Scope::DevelopmentTool"), "{scope}");
    assert_eq!(BIN_SOURCE.matches("cli_io::sealed_report_text(").count(), 2);
    assert_eq!(BIN_SOURCE.matches(", outcome, scope())").count(), 2);
}

/// A development tool's report says so (`development_tool: true` and the fixed sentence); an entry command's report
/// does not.
#[test]
fn a_development_tool_report_says_so_and_an_entry_report_does_not() {
    let d = base("marks");
    std::fs::create_dir_all(&d).unwrap();
    let f = d.join("records.jsonl");
    std::fs::write(&f, "{\"id\": \"g1\", \"keys\": []}\n").unwrap();
    // a tagged run's journal: its `begin` line
    std::fs::write(d.join("records.jsonl.journal"), "{\"event\":\"begin\"}\n").unwrap();
    let tool = d.join("same.json");
    let (rc, err) = mu_ladder(&strings(&[
        "same-records",
        "--first",
        f.to_str().unwrap(),
        "--second",
        f.to_str().unwrap(),
        "--out",
        tool.to_str().unwrap(),
    ]));
    assert_eq!(rc, 0, "{err}");
    let r: Value = serde_json::from_slice(&std::fs::read(&tool).unwrap()).unwrap();
    assert_eq!(r["development_tool"], true);
    assert_eq!(r["development_tool_scope"], TOOL);
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let s = d.join("store.json");
    std::fs::write(
        &s,
        feynkit_renorm::store::OrderStore::new(model.name(), 2)
            .unwrap()
            .to_native_json()
            .unwrap(),
    )
    .unwrap();
    let entry = d.join("compare.json");
    let (rc, err) = mu_ladder(&strings(&[
        "compare-stores",
        "--port-model",
        "sm_one_family",
        "--a",
        s.to_str().unwrap(),
        "--b",
        s.to_str().unwrap(),
        "--out",
        entry.to_str().unwrap(),
    ]));
    assert_eq!(rc, 0, "{err}");
    let r: Value = serde_json::from_slice(&std::fs::read(&entry).unwrap()).unwrap();
    assert!(
        r.get("development_tool").is_none() && r.get("development_tool_scope").is_none(),
        "{r}"
    );
}

/// The arguments of an entry command with every input a NONEXISTENT path under `d` (so that a file opened before a
/// refusal would show as that file's error), as (option, value) pairs; `out` a new path.
fn entry_args(cmd: &str, order: u32, d: &Path) -> Vec<(&'static str, String)> {
    let x = |n: &str| d.join(format!("absent_{n}")).to_str().unwrap().to_owned();
    let mut a: Vec<(&'static str, String)> = match cmd {
        "order-step" => vec![
            ("verdict-sha256", "0".repeat(64)),
            ("verdict", x("verdict")),
            ("plan", x("plan")),
            ("model", x("model")),
            ("classes", x("classes")),
            ("bases", x("bases")),
            ("port-model", "sm_one_family".into()),
            ("order", order.to_string()),
            ("target", "2".into()),
            ("out", x("out")),
        ],
        "order1-step" => vec![
            ("verdict-sha256", "0".repeat(64)),
            ("verdict", x("verdict")),
            ("plan", x("plan")),
            ("model", x("model")),
            ("classes", x("classes")),
            ("bases", x("bases")),
            ("store", x("store")),
            ("port-model", "sm_one_family".into()),
            ("out", x("out")),
        ],
        "compare-stores" => vec![
            ("port-model", "sm_one_family".into()),
            ("a", x("a")),
            ("b", x("b")),
            ("out", x("out")),
        ],
        _ => unreachable!(),
    };
    if cmd == "order-step" && order >= 2 {
        a.extend([
            ("lower-producer-sha256", "0".repeat(64)),
            ("lower-producer", x("producer")),
            ("lower", x("lower")),
            ("component-model", x("component")),
        ]);
    }
    a
}

fn argv(cmd: &str, pairs: &[(&'static str, String)]) -> Vec<String> {
    let mut v = vec![cmd.to_owned()];
    for (k, val) in pairs {
        v.push(format!("--{k}"));
        v.push(val.clone());
    }
    v
}

/// For each entry command (and each order of `order-step`), EVERY required option, missing alone, is refused by
/// name with the command's options, before anything is opened (every input is a nonexistent path: no file error
/// appears) and nothing is written. The required options: `order-step` order 1: verdict-sha256, verdict, plan,
/// model, classes, bases, port-model, order, target, out; order >= 2: also lower-producer-sha256, lower-producer,
/// lower, component-model; `order1-step`: verdict-sha256, verdict, plan, model, classes, bases, store, port-model,
/// out; `compare-stores`: port-model, a, b, out.
#[test]
fn om4_every_required_option_missing_is_refused_before_anything_is_opened() {
    let mut cases = 0;
    for (cmd, order) in [
        ("order-step", 1),
        ("order-step", 2),
        ("order1-step", 1),
        ("compare-stores", 0),
    ] {
        let d = base("om4");
        let all = entry_args(cmd, order, &d);
        for (k, _) in &all {
            let without: Vec<(&'static str, String)> =
                all.iter().filter(|(n, _)| n != k).cloned().collect();
            let (rc, err) = mu_ladder(&argv(cmd, &without));
            assert_eq!(rc, 2, "{cmd} {order} without --{k}: {err}");
            assert!(
                err.contains("missing: REFUSED before any file is opened"),
                "{cmd} {order} without --{k}: {err}"
            );
            assert!(
                err.contains(&format!("--{k}")) && !err.contains("No such file"),
                "{cmd} {order} without --{k}: {err}"
            );
            assert!(err.contains("the options of this command"), "{err}");
            assert!(
                !d.exists(),
                "{cmd} {order} without --{k}: something was written"
            );
            cases += 1;
        }
    }
    assert_eq!(cases, 10 + 14 + 9 + 4);
}

/// A step's output directory that is a file, or a directory with anything in it, is refused before any input is
/// opened (every input a nonexistent path: no file error), its contents untouched; an empty directory passes the
/// rule (the step then stops at the first input, the root, as the nonexistent path it is).
#[test]
fn om5_the_output_directory_must_be_new_or_empty() {
    for cmd in ["order-step", "order1-step"] {
        let d = base("om5");
        std::fs::create_dir_all(&d).unwrap();
        let mut a = entry_args(cmd, 1, &d);
        let out = d.join("out");
        for (k, v) in &mut a {
            if *k == "out" {
                *v = out.to_str().unwrap().to_owned();
            }
        }
        // a directory holding an earlier invocation's file
        std::fs::create_dir_all(&out).unwrap();
        std::fs::write(out.join("order1_T2_step.json"), "{\"earlier\": true}").unwrap();
        let (rc, err) = mu_ladder(&argv(cmd, &a));
        assert_eq!(rc, 2, "{err}");
        assert!(
            err.contains("OutputNotFresh")
                && err.contains("not empty")
                && !err.contains("No such file"),
            "{err}"
        );
        assert_eq!(
            std::fs::read_to_string(out.join("order1_T2_step.json")).unwrap(),
            "{\"earlier\": true}"
        );
        assert_eq!(std::fs::read_dir(&out).unwrap().count(), 1);
        // a file
        let file = d.join("a_file");
        std::fs::write(&file, "x").unwrap();
        let mut b = a.clone();
        for (k, v) in &mut b {
            if *k == "out" {
                *v = file.to_str().unwrap().to_owned();
            }
        }
        let (rc, err) = mu_ladder(&argv(cmd, &b));
        assert_eq!(rc, 2, "{err}");
        assert!(
            err.contains("OutputNotFresh") && err.contains("not a readable directory"),
            "{err}"
        );
        // an empty directory passes the rule: the step goes on to its root (absent here)
        let empty = d.join("empty");
        std::fs::create_dir_all(&empty).unwrap();
        for (k, v) in &mut b {
            if *k == "out" {
                *v = empty.to_str().unwrap().to_owned();
            }
        }
        let (rc, err) = mu_ladder(&argv(cmd, &b));
        assert_eq!(rc, 2, "{err}");
        assert!(
            !err.contains("OutputNotFresh") && err.contains("absent_verdict"),
            "{err}"
        );
        assert_eq!(std::fs::read_dir(&empty).unwrap().count(), 0);
    }
}

