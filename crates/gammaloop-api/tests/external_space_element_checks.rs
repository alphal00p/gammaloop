//! Under the four-dimensional external space the direct method's element checks (C1 and the exact-zero step, in both
//! mass states) read the element keys AFTER `P_ext`, as the graph keys are read. One test on a graph with the legs
//! `B gh_B` (about ten seconds a run): the flags of the four-dimensional record's element `[2,3,4,5,6]` must be read on
//! its projected keys. The test asks: on both sides the element clean in both mass states, `coloured_elements_clean` true,
//! `no_flagged_group`, and THE contraction gate admits the record (`admit_direct_member`, then
//! `direct_flagged_constant`: not refused); the comparison tool's two verdicts (`compare_spaces`): the graph keys pass
//! while the raw keys differ, and the element decisions are equal; the full record's `key_meaning` is
//! `BMHV_DIRECT_MEANING` then `MULTIPLET_MEANING` (this model has an index-model block), the four-dimensional one's has
//! `FOUR_DIMENSIONAL_EXTERNAL_MEANING` between the two (`record_ok`'s order).

use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

use gammaloop_api::commands::compare_records::external_space;
use gammaloop_api::commands::contract_networks::direct_flagged_constant;
use gammaloop_api::commands::renormalize::{
    admit_direct_member, BMHV_DIRECT_MEANING, FOUR_DIMENSIONAL_EXTERNAL_MEANING, MULTIPLET_MEANING,
};
use serde_json::{json, Value};

/// The settings file of the controls, byte for byte.
const SETTINGS: &str = r#"[global.generation.uv]
generate_integrated = true
[global.generation.uv.lorentz_scheme]
scheme = "bmhv_direct"
direct_option = "A"
[global.generation.uv.lorentz_scheme.bmhv]
max_split_gammas = 1000
[global.generation.uv.vakint]
evaluation_methods = ["rustred"]
n_cores = 1
[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
[global.log_style]
include_fields = true
"#;
const SETTINGS_SHA256: &str = "b2f417fda8b27ca60b73149f2145dec9aacb9d268c7160f9e97414f0d3e1cc79";
/// The model (`sm_one_loop_direct.json.gz`, unpacked).
const MODEL_SHA256: &str = "53ab0a08c84a2e0cc1f9fcc6414e8d6a9e342cb1ca0078f8962e3687d605f4ee";

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/external_space")
}

fn sha256(bytes: &[u8]) -> String {
    feynkit_renorm::group_graphs::sha256_hex(bytes)
}

/// The settings file, written into `dir`, its bytes checked.
fn settings_file(dir: &Path) -> PathBuf {
    assert_eq!(sha256(SETTINGS.as_bytes()), SETTINGS_SHA256, "the controls' settings");
    let path = dir.join("settings.toml");
    fs::write(&path, SETTINGS).unwrap();
    path
}

/// The model `gz`, written plain into `dir/name`, its bytes checked.
fn model_file(gz: &Path, dir: &Path, name: &str, want: &str) -> PathBuf {
    let text = feynkit_renorm::order_loop::read_input_text(gz, "model").unwrap();
    assert_eq!(sha256(text.as_bytes()), want, "{}", gz.display());
    let path = dir.join(name);
    fs::write(&path, text).unwrap();
    path
}

/// One process: the graph of `class` (one DOT file) renormalised into `root/<name>.jsonl`, in the four-dimensional
/// external space when `four`; the records file and its one record.
fn run(root: &Path, settings: &Path, model: &Path, class: &str, name: &str, four: bool) -> (PathBuf, Value) {
    let records = root.join(format!("{name}.jsonl"));
    let space = if four {
        " --external-space four-dimensional"
    } else {
        ""
    };
    let commands = format!(
        "set global file {}; import model {}; import graphs {} -p grp -i grp; renormalize -p grp -i grp --records {} \
         --loop-momentum-rule on --alias-loop-coefficients on --wall-limit 7200{space}; quit",
        settings.display(),
        model.display(),
        fixture().join("dots").join(class).display(),
        records.display()
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join(format!("state_{name}")))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop failed: {}", e.kind()));
    let text = fs::read_to_string(&records).unwrap_or_else(|error| {
        panic!(
            "no records of {name} ({error}):\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    let lines: Vec<Value> = text.lines().map(|line| serde_json::from_str(line).unwrap()).collect();
    assert_eq!(lines.len(), 1, "{name}: one record");
    (records, lines.into_iter().next().unwrap())
}

/// The element of `record` with the support `support`.
fn element<'a>(record: &'a Value, support: &[u64]) -> &'a Value {
    record["elements"]
        .as_array()
        .unwrap_or_else(|| panic!("{}: no elements", record["id"]))
        .iter()
        .find(|element| element["support"] == json!(support))
        .unwrap_or_else(|| panic!("{}: no element {support:?}", record["id"]))
}

/// The C1 flags `checks` raises, sorted.
fn raised(checks: &Value) -> Vec<String> {
    let mut flags: Vec<String> = checks
        .as_object()
        .unwrap_or_else(|| panic!("not the checks of a coloured element: {checks}"))
        .iter()
        .filter(|(_, raised)| **raised == Value::Bool(true))
        .map(|(flag, _)| flag.clone())
        .collect();
    flags.sort();
    flags
}

#[test]
fn b2a_element_checks_read_the_projected_keys_and_the_element_stays_clean() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let settings = settings_file(root);
    let model = model_file(&fixture().join("sm_one_loop_direct.json.gz"), root, "sm_one_loop_direct.json", MODEL_SHA256);
    let (full_path, full) = run(root, &settings, &model, "B_gh_B", "full", false);
    let (four_path, four) = run(root, &settings, &model, "B_gh_B", "four", true);
    for (side, record) in [("full", &full), ("four", &four)] {
        assert_eq!(record["status"], "ok", "{side}");
        assert_eq!(record["id"], "B_gh_B-05e03a19e5c07c7a", "{side}");
        let e = element(record, &[2, 3, 4, 5, 6]);
        assert_eq!(e["prescription"], "ColouredPolePart", "{side}");
        assert_eq!(raised(&e["checks"]), Vec::<String>::new(), "{side}: after the mass identification");
        assert_eq!(
            raised(&e["checks_before_mass_identification"]),
            Vec::<String>::new(),
            "{side}: before the mass identification"
        );
        assert_eq!(e["retained_constant_groups"], json!([]), "{side}");
        assert_eq!(record["coloured_elements_clean"], true, "{side}");
        assert_eq!(record["constant_flagged_groups"], "no_flagged_group", "{side}");
        // THE contraction gate: the admission of the record, then the refusal of an unresolved stamp (none)
        let stamp = admit_direct_member(record, "key_form")
            .unwrap_or_else(|e| panic!("{side}: {e}"))
            .unwrap_or_else(|| panic!("{side}: not a direct record"));
        assert!(stamp.elements_clean && !stamp.unresolved(), "{side}");
        assert_eq!(direct_flagged_constant(record, &stamp, None, "test"), Ok(None), "{side}");
    }
    assert!(full.get("external_space").is_none());
    assert_eq!(four["external_space"], "four_dimensional");
    // the multiplet model (index-model block) appends MULTIPLET_MEANING last, after the four-dimensional text
    assert_eq!(full["key_meaning"], format!("{BMHV_DIRECT_MEANING} {MULTIPLET_MEANING}"));
    assert_eq!(
        four["key_meaning"],
        format!("{BMHV_DIRECT_MEANING} {FOUR_DIMENSIONAL_EXTERNAL_MEANING} {MULTIPLET_MEANING}")
    );
    // the comparison tool: the graph keys and the element decisions, two verdicts
    let outcome = external_space::compare_spaces(&external_space::Inputs {
        full: full_path,
        four: four_path,
        model,
        tool_commit: feynkit_renorm::build_identity::build_commit().into(),
    })
    .unwrap();
    let d = &outcome.document;
    let graph = &d["graphs"][0];
    assert_eq!(d["graph_keys"]["status"], "pass", "{}", d["graph_keys"]);
    assert_eq!(graph["status"], "pass");
    assert!(
        !graph["keys_differing_raw"].as_array().unwrap().is_empty(),
        "the raw keys differ (the hatted parts the four-dimensional run does not carry)"
    );
    assert_eq!(d["element_checks"]["status"], "equal", "{}", graph["element_checks"]["differences"]);
    assert_eq!(graph["element_checks"]["differences"], json!([]));
    assert!(outcome.pass);
}

