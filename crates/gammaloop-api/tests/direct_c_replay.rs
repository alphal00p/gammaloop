//! Option C of the direct method in the BMHV scheme against option A on graphs with one ghost leg, generated from the
//! Standard Model: the seven graphs of `tests/fixtures/direct_replay` (`direct_replay.rs`: one loop, `B_gh_B` and
//! `B_B_gh_B`, without children; two loops, `B_gh_B` x3, `W_gh_W`, `B_B_gh_B`, with coloured children; open external
//! vector indices), with one model and one set of options, through `gammaloop ... renormalize`.
//!
//! Asked per graph and per prefactor route (`--open-slot-threshold` 0: every prefactor through the fallback route; 5:
//! the open-slot route): both records `ok`, key form `bmhv_direct/1`, certificate `complete`; every key of C EQUAL BY
//! VALUE to A's (`compare_records::compare_keys`: expanded difference, summed labels, the scheme's canonical form of
//! the difference, the exact reduction); C's fields `fallbacks`, `root_channels`, the requested scalar and master
//! orders written; the constant's flagged groups (`retained_constant_groups`) the same in both. With `C_REPLAY_OUT`
//! set, every records file is copied there (the evidence).

use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

use gammaloop_api::commands::compare_records::{
    compare_keys, load_model, parse_value, record_keys, values_equal,
};
use gammalooprs::uv::{
    ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
    UVgenerationSettings, UvLorentzScheme,
    lorentz::{BmhvDirectSettings, DirectOption},
    settings::VakintSettings,
};
use serde_json::Value;

mod sample_class;

const GRAPHS: [&str; 7] = [
    "B_B_gh_B-304a3daffa91afdd",
    "B_B_gh_B-c956089d10618e56",
    "B_gh_B-5a97e146b774ea03",
    "B_gh_B-6ad18f3de38922d3",
    "B_gh_B-7cdc1538f490f5dd",
    "B_gh_B-be9bdf798ffc6085",
    "W_gh_W-33f5f01a6a376641",
];

/// The settings of the tagged records switched to the direct method, option `option` (as `direct_replay.rs`).
fn settings_text(option: &str) -> String {
    format!(
        r#"[global.generation.uv]
generate_integrated = true
[global.generation.uv.lorentz_scheme]
scheme = "bmhv_direct"
direct_option = "{option}"
[global.generation.uv.lorentz_scheme.bmhv]
max_split_gammas = 1000
[global.generation.uv.vakint]
evaluation_methods = ["rustred"]
n_cores = 1
[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
"#
    )
}

/// The same settings as a value (the comparison's canonical form).
fn settings(option: DirectOption) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: option,
            bmhv: BmhvSchemeSettings {
                max_split_gammas: 1000,
                ..Default::default()
            },
            publication_manifest_sha256: None,
        }),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        },
        ..Default::default()
    }
}

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/direct_replay")
}

/// The fermionic graphs (`gh_B_E_Ebar`: an open Dirac chain at the root; `tests/fixtures/direct_c_fermion`).
fn fermion_fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/direct_c_fermion")
}

const FERMION_GRAPHS: [&str; 4] = [
    "gh_B_E_Ebar-02f4ea6062eb86f9",
    "gh_B_E_Ebar-03bdc08b11723cb3",
    "gh_B_E_Ebar-2cf3c753632555bf",
    "gh_B_E_Ebar-c4d7cae4b1acb83a",
];

/// The model file, written plain into `dir`.
fn model_file(dir: &Path) -> PathBuf {
    let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let text = feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap();
    let path = dir.join("model.json");
    fs::write(&path, text).unwrap();
    path
}

/// The records of the seven graphs under option `option` and `--open-slot-threshold threshold` (one process for the
/// three classes, one records file per class), by graph id; copied to `C_REPLAY_OUT/<tag>/` when it is set.
fn records(root: &Path, option: &str, threshold: usize) -> BTreeMap<String, Value> {
    let lines = records_of(
        root,
        option,
        threshold,
        &fixture(),
        &["B_gh_B", "B_B_gh_B", "W_gh_W"],
        "",
    );
    assert_eq!(
        lines.keys().map(String::as_str).collect::<Vec<_>>(),
        GRAPHS,
        "one record per graph"
    );
    lines
}

/// The records of the graphs of `classes` (one directory each under `fixture/dots`) under option `option` and
/// `--open-slot-threshold threshold`, by graph id; copied to `C_REPLAY_OUT/<tag>/` when it is set.
fn records_of(
    root: &Path,
    option: &str,
    threshold: usize,
    fixture: &Path,
    classes: &[&str],
    label: &str,
) -> BTreeMap<String, Value> {
    records_of_with(root, option, threshold, fixture, classes, label, "")
}

/// [`records_of`] with `extra` options appended to each `renormalize` command.
fn records_of_with(
    root: &Path,
    option: &str,
    threshold: usize,
    fixture: &Path,
    classes: &[&str],
    label: &str,
    extra: &str,
) -> BTreeMap<String, Value> {
    let tag = format!("{label}{option}_slots{threshold}");
    let dir = root.join(&tag);
    fs::create_dir_all(&dir).unwrap();
    let settings = dir.join("settings.toml");
    fs::write(&settings, settings_text(option)).unwrap();
    let model = model_file(&dir);
    let mut commands = format!(
        "set global file {}; import model {};",
        settings.display(),
        model.display()
    );
    for class in classes {
        commands.push_str(&format!(
            " import graphs {} -p {class} -i g; renormalize -p {class} -i g --records {} \
             --loop-momentum-rule on --alias-loop-coefficients on --open-slot-threshold {threshold} \
             --wall-limit 1800 {extra};",
            fixture.join("dots").join(class).display(),
            dir.join(format!("records_{class}.jsonl")).display()
        ));
    }
    commands.push_str(" quit");
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(&dir)
        .arg("--clean-state")
        .arg("-s")
        .arg(dir.join("state"))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        // the spawn error by its message only, never by Debug
        .unwrap_or_else(|error| panic!("could not run gammaloop: {error}"));
    let out = std::env::var_os("C_REPLAY_OUT").map(|out| PathBuf::from(out).join(&tag));
    if let Some(out) = &out {
        fs::create_dir_all(out).unwrap();
    }
    let mut lines = BTreeMap::new();
    for class in classes.iter().copied() {
        let path = dir.join(format!("records_{class}.jsonl"));
        let text = fs::read_to_string(&path).unwrap_or_else(|error| {
            panic!(
                "no records of {class} under {tag} ({error}):\n{}\n{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr)
            )
        });
        if let Some(out) = &out {
            fs::write(out.join(format!("records_{class}.jsonl")), &text).unwrap();
        }
        for line in text.lines() {
            let record: Value = serde_json::from_str(line).unwrap();
            lines.insert(record["id"].as_str().unwrap().to_owned(), record);
        }
    }
    lines
}

#[test]
fn c_against_a_on_the_real_replay_graphs() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    for threshold in [0, 5] {
        let a = records(root, "A", threshold);
        let c = records(root, "C", threshold);
        compare_c_with_a(root, &a, &c, &GRAPHS, threshold);
    }
}

/// C against A on graphs with a ghost leg and an open Dirac chain E Ebar at the root (`gh_B_E_Ebar`, with one and with
/// two loops), both prefactor routes, as on the bosonic graphs.
#[test]
fn c_against_a_on_real_fermion_chain_graphs() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    for threshold in [0, 5] {
        let a = records_of(
            root,
            "A",
            threshold,
            &fermion_fixture(),
            &["gh_B_E_Ebar"],
            "fermion_",
        );
        let c = records_of(
            root,
            "C",
            threshold,
            &fermion_fixture(),
            &["gh_B_E_Ebar"],
            "fermion_",
        );
        assert_eq!(
            a.keys().map(String::as_str).collect::<Vec<_>>(),
            FERMION_GRAPHS
        );
        assert_eq!(
            c.keys().map(String::as_str).collect::<Vec<_>>(),
            FERMION_GRAPHS
        );
        compare_c_with_a(root, &a, &c, &FERMION_GRAPHS, threshold);
    }
}

/// Every graph of `ids`: both records `ok`, `complete`, every key of C equal to A's by value, C's fields written,
/// the constant's flagged groups equal.
fn compare_c_with_a(
    root: &Path,
    a: &BTreeMap<String, Value>,
    c: &BTreeMap<String, Value>,
    ids: &[&str],
    threshold: usize,
) {
    let model = load_model(&model_file(root)).unwrap();
    let compare = settings(DirectOption::A);
    {
        for id in ids.iter().copied() {
            let (ra, rc) = (&a[id], &c[id]);
            let what = format!("{id} (open-slot threshold {threshold})");
            for (option, record) in [("A", ra), ("C", rc)] {
                assert_eq!(
                    record["status"], "ok",
                    "{what}, {option}: {} ({})",
                    record["status"], record["error"]
                );
                assert_eq!(record["key_form"], "bmhv_direct/1", "{what}, {option}");
                assert_eq!(record["direct_option"], option, "{what}");
                assert_eq!(record["constant"], "complete", "{what}, {option}");
            }
            // the open poles and the projected constant: every key by value
            let verdicts = compare_keys(
                &compare,
                &model,
                &record_keys(rc).unwrap(),
                &record_keys(ra).unwrap(),
            )
            .unwrap();
            let different: Vec<&Value> = verdicts
                .iter()
                .filter(|verdict| verdict["status"] != "equal")
                .collect();
            let rules: Vec<String> = verdicts
                .iter()
                .map(|verdict| format!("({},{}) {}", verdict["r"], verdict["k"], verdict["rule"]))
                .collect();
            assert!(
                different.is_empty(),
                "{what}: C differs from A on {different:?}"
            );
            assert!(
                verdicts.iter().any(|verdict| verdict["k"] == 0),
                "{what}: a projected constant key (0,0)"
            );
            // the constant's flagged groups: the same in both options
            assert_eq!(
                rc["retained_constant_groups"], ra["retained_constant_groups"],
                "{what}: the retained constant groups"
            );
            assert_eq!(
                rc["constant_flagged_groups"], ra["constant_flagged_groups"],
                "{what}: the constant's flag status"
            );
            // C's instrumentation
            for field in [
                "fallbacks",
                "root_channels",
                "scalar_order_max",
                "root_scalar_order_max",
                "master_order_max",
                "master_depth_max",
            ] {
                assert!(rc.get(field).is_some(), "{what}: C's field {field}");
                assert!(ra.get(field).is_none(), "{what}: A writes no {field}");
            }
            eprintln!(
                "EVIDENCE {what}: keys equal by value [{}]; C fallbacks {} root_channels {} scalar_order_max {} \
                 root_scalar_order_max {} master (order {}, depth {}); constant flags {} retained {}",
                rules.join(", "),
                rc["fallbacks"],
                rc["root_channels"],
                rc["scalar_order_max"],
                rc["root_scalar_order_max"],
                rc["master_order_max"],
                rc["master_depth_max"],
                rc["constant_flagged_groups"],
                rc["retained_constant_groups"]
            );
        }
    }
}

/// Option C's records through the multiplet contraction and the class sum (the contraction refused every option C
/// record by its fields `fallbacks`, ...): the graph of `W_W_gh_B` in `fixtures/eps_anchor_w_w_gh_b` (as
/// `direct_replay.rs` does in direct A), renormalized under option C, contracted (nothing refused; a `/2` line
/// with option C's fields) and summed (a class record of option C, its keys equal to those of option A's class
/// record by value).
#[test]
fn option_c_records_are_contracted_and_summed() {
    use gammaloop_api::commands::contract_networks::{
        ClassSumInputs, ContractInputs, OPTION_C_LINE_FIELDS, class_sum, contract,
    };
    let eps_fixture =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/eps_anchor_w_w_gh_b");
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let model = model_file(root);
    let networks = sample_class::networks_of_dots(&model, "W_W_gh_B", &eps_fixture.join("dots"), root.join("networks"));
    let engine_model = load_model(&model).unwrap();
    let mut class_keys = BTreeMap::new();
    for option in ["A", "C"] {
        let dir = root.join(option);
        fs::create_dir_all(&dir).unwrap();
        let settings_path = dir.join("settings.toml");
        fs::write(&settings_path, settings_text(option)).unwrap();
        let records = dir.join("records.jsonl");
        let commands = format!(
            "set global file {}; import model {}; import graphs {} -p W_W_gh_B -i g; renormalize -p W_W_gh_B -i g \
             --records {} --loop-momentum-rule on --alias-loop-coefficients on --wall-limit 1800; quit",
            settings_path.display(),
            model.display(),
            eps_fixture.join("dots").display(),
            records.display()
        );
        let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
            .current_dir(&dir)
            .arg("--clean-state")
            .arg("-s")
            .arg(dir.join("state"))
            .arg("-n")
            .arg("run")
            .arg("-c")
            .arg(&commands)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .output()
            // the spawn error by its message only, never by Debug
            .unwrap_or_else(|error| panic!("could not run gammaloop: {error}"));
        let text = fs::read_to_string(&records).unwrap_or_else(|error| {
            panic!(
                "no records ({error}):\n{}\n{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr)
            )
        });
        let record: Value = serde_json::from_str(text.trim()).unwrap();
        assert_eq!(record["status"], "ok", "{option}: {}", record["error"]);
        assert_eq!(record["direct_option"], option);
        let commit = feynkit_renorm::build_identity::build_commit().to_owned();
        let contracted = dir.join("contracted.jsonl");
        let outcome = contract(&ContractInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            dots: eps_fixture.join("dots"),
            records: records.clone(),
            networks: networks.clone(),
            out: contracted.clone(),
            tool_commit: commit.clone(),
        })
        .unwrap();
        assert!(
            outcome.contracted == 1 && outcome.refused.is_empty() && outcome.not_ok.is_empty(),
            "{option}: the contraction: {outcome:?}"
        );
        let line: Value =
            serde_json::from_str(fs::read_to_string(&contracted).unwrap().trim()).unwrap();
        assert_eq!(
            line["contraction"]["schema"],
            "gamma5.multiplet.contracted/2"
        );
        assert_eq!(line["direct_option"], option);
        for field in OPTION_C_LINE_FIELDS {
            assert_eq!(
                line.get(field).is_some(),
                option == "C",
                "{option}: the contracted line's field {field}"
            );
        }
        let out = dir.join("class_record.json");
        class_sum(&ClassSumInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            order: 2,
            contracted: vec![contracted],
            networks: sample_class::class_of(
                &networks,
                "W_W_gh_B",
                dir.join("networks_of_one"),
                &["W_W_gh_B-03dade8e29528c97"],
            ),
            engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
            tool_commit: commit,
            row_form: Some("exact_rank".into()),
            out: out.clone(),
            // a whole-class sum (not one chunk's): its header constant is `complete`, which the test asserts
            chunk: false,
            expected: sample_class::named(dir.join("graphs"), &["W_W_gh_B-03dade8e29528c97"]),
        })
        .unwrap();
        let class: Value = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
        assert_eq!(class["schema"], "gamma5.multiplet.class/2");
        assert_eq!(class["header"]["direct_option"], option);
        assert_eq!(class["header"]["constant"], "complete");
        // the class keys by (r, k, invariant j)
        let mut keys = BTreeMap::new();
        for key in class["keys"].as_array().unwrap() {
            for entry in key["by_invariant"].as_array().unwrap() {
                keys.insert(
                    (
                        key["r"].as_u64().unwrap(),
                        key["k"].as_u64().unwrap(),
                        entry["j"].as_u64().unwrap(),
                    ),
                    entry["value"].as_str().unwrap().to_owned(),
                );
            }
        }
        class_keys.insert(option, keys);
    }
    let (a, c) = (&class_keys["A"], &class_keys["C"]);
    assert!(!a.is_empty(), "the class keys");
    assert_eq!(
        a.keys().collect::<Vec<_>>(),
        c.keys().collect::<Vec<_>>(),
        "the same class keys"
    );
    let compare = settings(DirectOption::A);
    for (key, value_a) in a {
        let verdict = values_equal(
            &compare,
            &engine_model,
            &parse_value(&c[key]).unwrap(),
            &parse_value(value_a).unwrap(),
        )
        .unwrap();
        assert!(
            verdict.is_equal(),
            "the class key {key:?} of C against A's: {verdict:?}"
        );
    }
    eprintln!(
        "EVIDENCE class record W_W_gh_B: C against A equal on {} class keys",
        a.len()
    );
}

/// Option C's record fields are refused on a tagged document and on a document of option A: before, the admission
/// let them through and the `/1` reading stripped them from an option-A line silently.
#[test]
fn option_c_fields_are_refused_on_tagged_and_option_a_documents() {
    use gammaloop_api::commands::{contract_networks::DIRECT_VALUE_FORM, renormalize::admit_direct_member};
    let tagged = serde_json::json!({"id": "t", "key_form": "bmhv_blocks/2", "fallbacks": 5});
    let refused = admit_direct_member(&tagged, "key_form").err().expect("a tagged record with fallbacks is refused");
    assert!(refused.starts_with("DirectFieldOnTaggedRecord"), "{refused}");
    let option_a = serde_json::json!({"id": "a", "key_form": DIRECT_VALUE_FORM, "direct_option": "A",
        "root_channels": {"certified": 0}});
    let refused = admit_direct_member(&option_a, "key_form").err().expect("an option-A record with root_channels is refused");
    assert!(refused.starts_with("OptionCFieldOnOptionA"), "{refused}");
}

/// Option C's six fields are REQUIRED with their types on an option-C document, at the raw (`key_form`) and the
/// contracted (`value_form`) graph boundaries: a missing field, a `root_channels` without one of its eight counts,
/// `fallbacks` against `root_channels.fallbacks`, a master order without its depth, a string for an order; before,
/// the admission checked them on tagged and option-A documents only and a contraction copied whichever were present.
#[test]
fn option_c_fields_are_required_with_their_types() {
    use gammaloop_api::commands::{contract_networks::DIRECT_VALUE_FORM, renormalize::admit_direct_member};
    let valid = |form_field: &str| {
        let mut document = serde_json::json!({"id": "c", "direct_option": "C", "fallbacks": 2,
            "root_channels": {"certified": 1, "pole": 1, "constant": 1, "zero_constant": 0, "fallbacks": 2,
                "margin": 0, "empty": 0, "mixed": 0},
            "scalar_order_max": 0, "root_scalar_order_max": null, "master_order_max": 0, "master_depth_max": 1});
        document[form_field] = DIRECT_VALUE_FORM.into();
        document
    };
    for form_field in ["key_form", "value_form"] {
        // the six fields admitted: the admission goes on to the next field of the direct form
        let next = admit_direct_member(&valid(form_field), form_field).err().expect("no constant");
        assert!(next.starts_with("MissingDirectField"), "{form_field}: {next}");
        let cases: [(&str, &str, Value); 6] = [
            ("fallbacks", "MissingOptionCField", Value::Null),
            ("root_channels", "InvalidOptionCField", serde_json::json!({"certified": 1, "fallbacks": 2})),
            ("fallbacks", "OptionCFallbacksDisagree", serde_json::json!(0)),
            ("master_depth_max", "InvalidOptionCField", Value::Null),
            ("scalar_order_max", "InvalidOptionCField", serde_json::json!("0")),
            ("fallbacks", "InvalidOptionCField", serde_json::json!(-1)),
        ];
        for (field, name, value) in cases {
            let mut document = valid(form_field);
            if name == "MissingOptionCField" {
                document.as_object_mut().unwrap().remove(field);
            } else {
                document[field] = value.clone();
            }
            let refused = admit_direct_member(&document, form_field)
                .err()
                .unwrap_or_else(|| panic!("{form_field}: {field} = {value} admitted"));
            assert!(refused.starts_with(name), "{form_field}: {field} = {value}: {refused}");
        }
    }
}

/// `renormalize` has no census option (the same path given to `--records` and the deleted `--census-file` put a
/// census line into the records file): the record writer writes records and their journal only, and the option is
/// refused by the parser.
#[test]
fn renormalize_has_no_census_option() {
    use gammaloop_api::state::CommandHistory;
    let with = CommandHistory::from_raw_string(
        "renormalize -p B_gh_B -i g --records out.jsonl --census-file out.jsonl",
    );
    assert!(with.is_err(), "--census-file is not an option of renormalize");
    let without = CommandHistory::from_raw_string("renormalize -p B_gh_B -i g --records out.jsonl");
    assert!(without.is_ok(), "the same command without it parses");
}

/// The settings of a census run: B\* (`bmhv`), the direct options `A` and `C` (as [`settings_text`]) or the
/// conventional scheme.
fn census_settings_text(scheme: &str) -> String {
    let head = "[global.generation.uv]\ngenerate_integrated = true\n[global.generation.uv.lorentz_scheme]\n";
    let tail = "[global.generation.uv.vakint]\nevaluation_methods = [\"rustred\"]\nn_cores = 1\n\
                [global.generation.uv.renormalization_prescription]\nlog_divergent = \"PolePart\"\n\
                massive_power_divergent = \"PolePart\"\nmassless_power_divergent = \"PolePart\"\n";
    match scheme {
        "bmhv" => format!("{head}scheme = \"bmhv\"\nmax_split_gammas = 1000\n{tail}"),
        "conventional" => format!("{head}scheme = \"conventional\"\n{tail}"),
        option => settings_text(option),
    }
}

/// `gammaloop-request-census` on the class `B_gh_B` of the replay fixture under `scheme`, open-slot threshold 5 (the
/// options of the deleted option's test), into `dir/census.jsonl` unless `out` is given: (exit code, stderr).
fn request_census(dir: &Path, scheme: &str, out: Option<&Path>) -> (Option<i32>, String) {
    fs::create_dir_all(dir).unwrap();
    let settings = dir.join("settings.toml");
    fs::write(&settings, census_settings_text(scheme)).unwrap();
    let model = model_file(dir);
    let setup = format!(
        "set global file {}; import model {}; import graphs {} -p B_gh_B -i g",
        settings.display(),
        model.display(),
        fixture().join("dots").join("B_gh_B").display()
    );
    let out = out.map(Path::to_path_buf).unwrap_or_else(|| dir.join("census.jsonl"));
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop-request-census"))
        .current_dir(dir)
        .arg("--state")
        .arg(dir.join("state"))
        .arg("--setup")
        .arg(&setup)
        .args(["-p", "B_gh_B", "-i", "g", "--loop-momentum-rule", "on", "--alias-loop-coefficients", "on"])
        .args(["--open-slot-threshold", "5", "--out"])
        .arg(&out)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        // the spawn error by its message only, never by Debug
        .unwrap_or_else(|error| panic!("could not run gammaloop-request-census: {error}"));
    (output.status.code(), String::from_utf8_lossy(&output.stderr).into_owned())
}

/// The rows of `gammaloop-request-census` EQUAL the rows the deleted `renormalize --census-file` wrote on the same
/// graphs (the class `B_gh_B` of the replay fixture, threshold 5), for B\*, A and C: the rows of the deleted option
/// are the fixture `tests/fixtures/request_census/old_<scheme>.jsonl` (written by the deleted option), compared by
/// value per graph id, for the two graphs with one loop. For the two graphs with two loops only the fields of the row
/// and a greater depth than that of a one-loop graph are asked for. The census writes no records file.
#[test]
fn request_census_rows_equal_the_rows_of_the_deleted_option() {
    let directory = tempfile::tempdir().unwrap();
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/request_census");
    for scheme in ["bmhv", "A", "C"] {
        let dir = directory.path().join(scheme);
        let (code, stderr) = request_census(&dir, scheme, None);
        assert_eq!(code, Some(0), "{scheme}: {stderr}");
        let rows = |path: &Path| -> BTreeMap<String, Value> {
            fs::read_to_string(path)
                .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
                .lines()
                .map(|line| {
                    let row: Value = serde_json::from_str(line).unwrap();
                    (row["id"].as_str().unwrap().to_owned(), row)
                })
                .collect()
        };
        let new = rows(&dir.join("census.jsonl"));
        let old = rows(&fixtures.join(format!("old_{scheme}.jsonl")));
        assert_eq!(new.len(), 4, "{scheme}: one row per graph");
        assert_eq!(old.len(), 2, "{scheme}: the rows of the one-loop graphs");
        for (id, row) in &old {
            assert_eq!(new.get(id), Some(row), "{scheme} {id}: the row of the deleted option");
        }
        let (fields, least) = old
            .values()
            .map(|row| (row.as_object().unwrap().keys().collect::<Vec<_>>(), row["master_depth_max"].as_i64().unwrap()))
            .next()
            .unwrap();
        for (id, row) in new.iter().filter(|(id, _)| !old.contains_key(*id)) {
            assert_eq!(row.as_object().unwrap().keys().collect::<Vec<_>>(), fields, "{scheme} {id}: the fields");
            assert!(row["master_depth_max"].as_i64().unwrap() > least, "{scheme} {id}: deeper than one loop");
        }
        let records: Vec<_> = fs::read_dir(&dir)
            .unwrap()
            .filter_map(|entry| entry.ok())
            .filter(|entry| entry.file_name().to_string_lossy().starts_with("records"))
            .collect();
        assert!(records.is_empty(), "{scheme}: the census writes no records file");
        eprintln!("EVIDENCE request census {scheme}: {} rows equal to the deleted option's", old.len());
    }
}

/// `gammaloop-request-census` refuses an existing output path in any form, a records file included, before anything
/// is evaluated (the file is unchanged), and the conventional scheme (no output written).
#[test]
fn request_census_refuses_an_existing_output_and_the_conventional_scheme() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let records = root.join("records_B_gh_B.jsonl");
    let text = "{\"id\":\"B_gh_B-5a97e146b774ea03\",\"status\":\"ok\"}\n";
    fs::write(&records, text).unwrap();
    let hard = root.join("hard_link.jsonl");
    fs::hard_link(&records, &hard).unwrap();
    let soft = root.join("soft_link.jsonl");
    std::os::unix::fs::symlink(&records, &soft).unwrap();
    for (what, out) in [("a records file", &records), ("a hard link to it", &hard), ("a link to it", &soft)] {
        let (code, stderr) = request_census(&root.join("refused"), "C", Some(out.as_path()));
        assert_eq!(code, Some(2), "{what}: refused: {stderr}");
        assert!(stderr.contains("OutputExists"), "{what}: {stderr}");
        assert_eq!(fs::read_to_string(&records).unwrap(), text, "{what}: the records file unchanged");
    }
    let dir = root.join("conventional");
    let (code, stderr) = request_census(&dir, "conventional", None);
    assert_eq!(code, Some(2), "the conventional scheme refused: {stderr}");
    assert!(stderr.contains("ConventionalRefused"), "{stderr}");
    assert!(!dir.join("census.jsonl").exists(), "no output for a refused scheme");
}
