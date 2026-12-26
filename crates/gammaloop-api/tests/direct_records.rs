//! The records of the direct (coloured-vertex) method in the BMHV scheme through `gammaloop ... renormalize`: the record's fields
//! (every field of the tagged writer kept), a direct run that never reuses a path and a stopped one void, its files
//! left in place, the symbols the model's only, and the group sum of direct records through the completion check. On
//! the toy child (`tests/resources/renormalize_records/toy_one_loop`, a ghost-one one-loop root whose projected
//! constant is non-zero) with the toy model.

use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output, Stdio},
};

use feynkit_renorm::direct_completion::{journal_path, verify_direct_completion};
use gammaloop_api::commands::renormalize::{self, group_sum};
use gammaloop_api::commands::compare_records::bmhv_settings;
use gammalooprs::{
    initialisation::test_initialise,
    model::Model,
    uv::{
        lorentz::{BmhvDirectSettings, DirectOption},
        ApproximationType, BmhvSchemeSettings, BmhvSymbols, RenormalizationPrescriptionSettings, UVgenerationSettings,
        UvLorentzScheme,
    },
};
use serde_json::{json, Value};

const TOY_MODEL: &str = "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json";
const TOY_CHILD: &str = "tests/resources/renormalize_records/toy_one_loop/toy_child_1l_o1_0.dot";

fn settings_text(scheme: &str, roles: Option<&str>) -> String {
    let mut text = String::from("[global.generation.uv]\ngenerate_integrated = true\n\n[global.generation.uv.lorentz_scheme]\n");
    if scheme == "bmhv" {
        text.push_str("scheme = \"bmhv\"\n");
    } else {
        text.push_str("scheme = \"bmhv_direct\"\ndirect_option = \"A\"\n");
        if let Some(roles) = roles {
            text.push_str(&format!("\n[global.generation.uv.lorentz_scheme.bmhv]\ninsertion_roles = {roles}\n"));
        }
    }
    text.push_str(
        "\n[global.generation.uv.vakint]\nevaluation_methods = [\"rustred\"]\n\n\
         [global.generation.uv.renormalization_prescription]\nlog_divergent = \"PolePart\"\n\
         massive_power_divergent = \"PolePart\"\nmassless_power_divergent = \"PolePart\"\n",
    );
    text
}

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// `renormalize` over the toy child into `records` with the settings `settings` (a file in `root`).
fn run(root: &Path, settings: &str, records: &Path, options: &str) -> Output {
    let settings_path = root.join(format!(
        "settings_{}.toml",
        records.file_stem().unwrap().to_string_lossy()
    ));
    fs::write(&settings_path, settings).unwrap();
    let dots = root.join("dots");
    fs::create_dir_all(&dots).unwrap();
    fs::copy(repository().join(TOY_CHILD), dots.join("toy_child.dot")).unwrap();
    let commands = format!(
        "set global file {}; import model {}; import graphs {} -p toy -i g; renormalize -p toy -i g --records {} \
         {options}; quit",
        settings_path.display(),
        repository().join(TOY_MODEL).display(),
        dots.display(),
        records.display()
    );
    Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join(format!("state_{}", records.file_stem().unwrap().to_string_lossy())))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop: {e}"))
}

fn record(records: &Path, output: &Output) -> Value {
    let text = fs::read_to_string(records).unwrap_or_else(|error| {
        panic!(
            "no records ({error}):\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    let lines: Vec<Value> = text.lines().map(|line| serde_json::from_str(line).unwrap()).collect();
    assert_eq!(lines.len(), 1, "one record");
    lines.into_iter().next().unwrap()
}

fn fields(value: &Value) -> BTreeSet<String> {
    value.as_object().unwrap().keys().cloned().collect()
}

/// The direct record of the toy child: its form, option, certificate, meaning; every field of the tagged record of
/// the same graph present (no B* field removed; also in every key and element entry); `value_symbolic_colour`
/// beside the keys; `c12` written as not computed; `--capabilities` lists the form and the scheme.
#[test]
fn the_direct_record_keeps_every_tagged_field() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let tagged_records = root.join("tagged.jsonl");
    let output = run(root, &settings_text("bmhv", None), &tagged_records, "--record-level elements");
    let tagged = record(&tagged_records, &output);
    let direct_records = root.join("direct.jsonl");
    let output = run(root, &settings_text("bmhv_direct", None), &direct_records, "--record-level elements");
    let direct = record(&direct_records, &output);
    assert_eq!(direct["status"], "ok", "{}", direct["error"]);
    assert_eq!(direct["key_form"], "bmhv_direct/1");
    assert_eq!(direct["lorentz_scheme"], "bmhv_direct");
    assert_eq!(direct["direct_option"], "A");
    assert_eq!(direct["constant"], "complete");
    assert_eq!(direct["key_meaning"], renormalize::BMHV_DIRECT_MEANING);
    assert_eq!(direct["c12"]["computed"], false, "C12 is not run on a direct graph");
    // The typed reason, from the closed enum of feynkit-renorm's direct admission
    assert_eq!(direct["c12"]["not_computed"], "direct_scheme");
    assert_eq!(tagged["c12"].get("not_computed"), None, "the tagged record is unchanged");
    let missing: Vec<_> = fields(&tagged).difference(&fields(&direct)).cloned().collect();
    assert!(missing.is_empty(), "tagged fields missing in the direct record: {missing:?}");
    assert!(direct["keys"].as_array().unwrap().iter().any(|key| key["k"] == 0), "the constant (0, 0)");
    for key in direct["keys"].as_array().unwrap() {
        assert!(key.get("value_symbolic_colour").is_some(), "value_symbolic_colour beside {key}");
    }
    let tagged_element = &tagged["elements"][0];
    let direct_element = &direct["elements"][0];
    let missing: Vec<_> = fields(tagged_element).difference(&fields(direct_element)).cloned().collect();
    assert!(missing.is_empty(), "tagged element fields missing: {missing:?}");
    // The constant's flagged groups (none here) and the run's three counts of its constants
    assert_eq!(direct["retained_constant_groups"], serde_json::json!([]));
    assert_eq!(direct["constant_flagged_groups"], "no_flagged_group");
    let journal = fs::read_to_string(root.join("direct.jsonl.journal")).unwrap();
    // The direct begin line names the method; the tagged begin line names none
    let begin = |text: &str| -> Value { serde_json::from_str(text.lines().next().expect("a begin line")).unwrap() };
    assert_eq!(begin(&journal)["event"], "begin");
    assert_eq!(begin(&journal)["lorentz_scheme"], "bmhv_direct");
    let tagged_begin = begin(&fs::read_to_string(root.join("tagged.jsonl.journal")).unwrap());
    assert_eq!((tagged_begin["event"].as_str(), tagged_begin.get("lorentz_scheme")), (Some("begin"), None));
    let finished: Value = journal
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).unwrap())
        .filter(|line| line["event"] == "finished")
        .last()
        .expect("the run's finished line");
    assert_eq!(
        finished["direct_constants"],
        serde_json::json!({"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 0})
    );
    // The finished line is the journal's last and binds exactly the bytes of the records file
    let completion = verify_direct_completion(&direct_records).expect("a finished direct run");
    assert_eq!(completion.finished, finished, "the finished line is the journal's last");
    let bytes = fs::read(&direct_records).unwrap();
    assert_eq!(completion.records_bytes, bytes.len() as u64);
    assert_eq!(completion.records_sha256, feynkit_renorm::group_graphs::sha256_hex(&bytes));
    assert_eq!(completion.group, None);
    // The counts are O(1) counters of the run; each `done` line carries the record's certificate and flagged
    // status
    let done: Value = journal
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).unwrap())
        .find(|line| line["event"] == "done")
        .expect("the graph's done line");
    assert_eq!(done["constant"], "complete");
    assert_eq!(done["constant_flagged_groups"], "no_flagged_group");
    // No symbols override, the digest of the model's four regularization symbols, the run's loop
    // normalisation
    assert_eq!(direct["symbols"], Value::Null);
    assert_eq!(direct["regularization_sha256"], renormalize::regularization_sha256(&toy_model()).unwrap());
    assert_eq!(direct["loop_normalisation"], renormalize::loop_normalisation(&direct_settings()));
    assert_eq!(direct["loop_normalisation"]["additional_normalization"], "-1");
    // The run's actual normalization in the stamp
    assert_eq!(
        direct["loop_normalisation"],
        json!({"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"})
    );
    let capabilities = renormalize::capabilities();
    assert_eq!(capabilities["key_form"]["bmhv_direct"], "bmhv_direct/1");
    assert!(capabilities["lorentz_schemes"].as_array().unwrap().iter().any(|scheme| scheme == "bmhv_direct"));
}

fn output_text(output: &Output) -> String {
    format!("{}{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr))
}

fn journal_lines(journal: &Path) -> Vec<Value> {
    fs::read_to_string(journal)
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).unwrap())
        .collect()
}

/// A direct run never reuses a path: an existing records file is refused by name (`DirectRecordsExist`), with or
/// without `--resume`, and left as it was, its journal too; an EMPTY records file is refused the same way and no
/// journal is created beside it. The first run is a finished run that passes the completion check.
#[test]
fn a_direct_run_never_reuses_a_path() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let records = root.join("direct.jsonl");
    let journal = root.join("direct.jsonl.journal");
    let settings = settings_text("bmhv_direct", None);
    let output = run(root, &settings, &records, "");
    assert_eq!(record(&records, &output)["status"], "ok");
    verify_direct_completion(&records).expect("a finished direct run");
    let (bytes, journal_bytes) = (fs::read(&records).unwrap(), fs::read(&journal).unwrap());
    for options in ["--resume", ""] {
        let output = run(root, &settings, &records, options);
        let text = output_text(&output);
        assert!(text.contains("DirectRecordsExist"), "{options:?}: an existing records file is not refused:\n{text}");
        assert_eq!(fs::read(&records).unwrap(), bytes, "{options:?}: the records file is left as it was");
        assert_eq!(fs::read(&journal).unwrap(), journal_bytes, "{options:?}: the journal is left as it was");
    }
    let empty = root.join("empty.jsonl");
    fs::write(&empty, "").unwrap();
    for options in ["--resume", ""] {
        let output = run(root, &settings, &empty, options);
        let text = output_text(&output);
        assert!(text.contains("DirectRecordsExist"), "{options:?}: an empty records file is not refused:\n{text}");
        assert_eq!(fs::read(&empty).unwrap(), b"", "{options:?}: nothing appended");
        assert!(!root.join("empty.jsonl.journal").exists(), "{options:?}: no journal created");
    }
}

/// A stopped direct run is void and leaves its files: under a wall limit the toy child outlives, the process ends with
/// status 124; the records file stays in place with the timed-out record; the journal's LAST line is `stopped` with
/// `void: true` and the three flagged-group counts of the records written before the graph in flight (none here;
/// nonzero counts: the lib test `a_direct_stop_writes_each_line_whatever_failed_before`), after the graph's `done`
/// diagnostic; there is no `finished` line, so the completion check refuses the run by name (`DirectRunNotFinished`),
/// and the verified reading of the group sum with it. Nothing is renamed, moved or removed. A new run goes to fresh
/// paths.
#[test]
fn a_stopped_direct_run_is_void_and_leaves_its_files() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let records = root.join("direct.jsonl");
    let settings = settings_text("bmhv_direct", None);
    let output = run(root, &settings, &records, "--wall-limit 0.001");
    assert_eq!(output.status.code(), Some(124), "the stop's exit status:\n{}", output_text(&output));
    let lines = journal_lines(&records);
    assert_eq!(lines.len(), 1, "the timed-out record, in place");
    assert_eq!(lines[0]["status"], "timed_out");
    let journal = journal_lines(&root.join("direct.jsonl.journal"));
    let stopped = journal.last().expect("the journal's last line");
    assert_eq!(stopped["event"], "stopped", "{stopped}");
    assert_eq!(stopped["void"], true, "{stopped}");
    assert_eq!(
        stopped["direct_constants"],
        json!({"no_flagged_group": 0, "flagged_all_resolved": 0, "unresolved": 0}),
        "{stopped}"
    );
    let done = &journal[journal.len() - 2];
    assert_eq!((&done["event"], &done["status"]), (&json!("done"), &json!("timed_out")), "{done}");
    assert!(journal.iter().all(|line| line["event"] != "finished"), "no finished line");
    assert!(!root.join("direct.stopped.jsonl").exists(), "nothing is moved");
    let refusal = verify_direct_completion(&records).expect_err("a void run").to_string();
    assert!(refusal.starts_with("DirectRunNotFinished") && refusal.contains("a void run"), "{refusal}");
    let refused = renormalize::group_sum_of_records(&records, Some(1), &direct_settings(), &toy_model());
    let text = format!("{:?}", refused.as_ref().err());
    assert!(text.contains("DirectRunNotFinished"), "the group sum of a void run: {text}");
    let fresh = root.join("fresh.jsonl");
    let output = run(root, &settings, &fresh, "");
    assert_eq!(record(&fresh, &output)["status"], "ok", "a new run on fresh paths");
    verify_direct_completion(&fresh).expect("the new run is finished");
}

/// The direct method runs with Vakint's MSbar and the additional normalisation -1 only, exact strings; another
/// normalisation (`FMFTandMATAD`, whose records of an older build carried the same two texts) or another additional
/// normalisation is refused by name (`DirectNormalisationRefused`) BEFORE the workflow trace and the workflow dump
/// are created, and no records file, journal, trace or dump directory exists after it.
#[test]
fn another_direct_normalisation_is_refused_before_the_trace() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    for (index, (key, value)) in
        [("normalization", "FMFTandMATAD"), ("additional_normalization", "1"), ("additional_normalization", "-1.0")]
            .into_iter()
            .enumerate()
    {
        let settings = settings_text("bmhv_direct", None).replace(
            "evaluation_methods = [\"rustred\"]\n",
            &format!("evaluation_methods = [\"rustred\"]\n{key} = \"{value}\"\n"),
        );
        assert!(settings.contains(&format!("{key} = \"{value}\"")));
        let records = root.join(format!("normalisation_{index}.jsonl"));
        let (trace, dump) = (root.join(format!("trace_{index}.jsonl")), root.join(format!("dump_{index}")));
        let options = format!("--workflow-trace {} --workflow-dump g {}", trace.display(), dump.display());
        let output = run(root, &settings, &records, &options);
        let text = output_text(&output);
        assert!(text.contains("DirectNormalisationRefused"), "{key} = {value}: not refused:\n{text}");
        for (what, path) in [("trace", &trace), ("dump", &dump), ("records file", &records)] {
            assert!(fs::symlink_metadata(path).is_err(), "{key} = {value}: the {what} was created");
        }
        assert!(!root.join(format!("normalisation_{index}.jsonl.journal")).exists(), "{key} = {value}: a journal");
    }
}

/// The direct method's symbols are the model's: a symbols override is refused by name before the run, even one that
/// repeats the model's names, and no record is written; a model without the regularization block has no digest
/// (`regularization_sha256` refuses it by name).
#[test]
fn a_direct_symbols_override_is_refused_before_the_run() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let records = root.join("direct.jsonl");
    let settings = settings_text("bmhv_direct", None)
        + "\n[global.generation.uv.lorentz_scheme.bmhv]\nsymbols = { epsilon = \"eps\", dimension = \"d\", \
           hat_dimension = \"dh\", evanescent_tag = \"eta\" }\n";
    let output = run(root, &settings, &records, "");
    let text = output_text(&output);
    assert!(text.contains("DirectSymbolOverrideRefused"), "the override is not refused:\n{text}");
    assert!(fs::metadata(&records).map_or(true, |metadata| metadata.len() == 0), "no record");
    let mut value: Value = serde_json::from_str(&fs::read_to_string(repository().join(TOY_MODEL)).unwrap()).unwrap();
    value.as_object_mut().unwrap().remove("regularization");
    let undeclared = Model::from_json(&value.to_string()).unwrap();
    let error = renormalize::regularization_sha256(&undeclared).unwrap_err().to_string();
    assert!(error.contains("no regularization block"), "{error}");
}

/// The direct method runs only through the records path: `renormalize` without `--records` (the plain output path,
/// which expands the couplings after the Laurent calculation without the records path's check of the regulator and
/// the tag in the expanded couplings) is refused by name; with `--records` the same graph is evaluated. Before the
/// fix the plain path evaluated a direct graph unchecked.
#[test]
fn the_direct_scheme_without_records_is_refused() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let settings_path = root.join("settings_direct.toml");
    fs::write(&settings_path, settings_text("bmhv_direct", None)).unwrap();
    let dots = root.join("dots");
    fs::create_dir_all(&dots).unwrap();
    fs::copy(repository().join(TOY_CHILD), dots.join("toy_child.dot")).unwrap();
    let commands = format!(
        "set global file {}; import model {}; import graphs {} -p toy -i g; renormalize -p toy -i g; quit",
        settings_path.display(),
        repository().join(TOY_MODEL).display(),
        dots.display(),
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join("state_plain"))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop: {e}"));
    let text = format!("{}{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    assert!(text.contains("DirectWithoutRecords"), "the plain output path of the direct method is not refused:\n{text}");
    let records = root.join("direct.jsonl");
    let output = run(root, &settings_text("bmhv_direct", None), &records, "");
    assert_eq!(record(&records, &output)["status"], "ok", "with --records the graph is evaluated");
}

fn toy_model() -> Model {
    Model::from_json(&fs::read_to_string(repository().join(TOY_MODEL)).unwrap()).unwrap()
}

fn direct_settings() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: DirectOption::A,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings::default(),
        }),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        ..Default::default()
    }
}

/// A records file of `members` bound as a finished direct run's: its journal ends with a `finished` line that
/// carries the sha256 and the length of exactly the bytes of the file, as the writer's.
fn bind(path: &Path, members: &[&Value]) {
    let text: String = members.iter().map(|member| serde_json::to_string(member).unwrap() + "\n").collect();
    fs::write(path, &text).unwrap();
    let finished = json!({
        "event": "finished", "records_sha256": feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()),
        "records_bytes": text.len(),
    });
    // a direct run's begin line names its scheme
    let begin = json!({"event": "begin", "lorentz_scheme": "bmhv_direct"});
    fs::write(journal_path(path), format!("{begin}\n{finished}\n")).unwrap();
}

/// The group sum of direct records through THE admission and THE join. Genuine members built from the toy child's
/// complete record: a convergent zero (`zero_convergent_root`, its keys a present EMPTY array) and a pole-only member
/// (`not_requested`, its poles only). Joined: complete twice; complete beside a convergent zero is complete with the
/// complete member's VALUE (the zero adds nothing); two convergent zeros are complete and empty; two pole-only members
/// are not_requested with no `(0, 0)`. The evidence is CARRIED: a member with a retained flagged group and a member
/// whose coloured elements failed their checks give a group document that keeps the groups, the worst flagged status
/// and `coloured_elements_clean: false`. Refused by name ("no group record" and the refusal's name): incomplete; option
/// C beside A; a unanimous unknown option; pole-only beside complete; an unknown certificate; no certificate; a
/// convergent zero WITH keys and a pole-only member WITH `(0, 0)`; no keys; a key of `r = 1`; no retained list; a
/// flagged status that disagrees with the retained list; a tagged member carrying a direct field; a coloured element
/// without checks, with an empty checks object or without its retained list, a record at record level none, a record
/// without element records.
#[test]
fn the_group_sum_of_direct_records_admits_and_joins_every_member() {
    test_initialise().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let records = root.join("direct.jsonl");
    let output = run(root, &settings_text("bmhv_direct", None), &records, "");
    let member = record(&records, &output);
    assert_eq!(member["constant"], "complete");
    assert_eq!(member["constant_flagged_groups"], "no_flagged_group");
    let poles = |keys: &Value| -> Vec<Value> {
        keys.as_array().unwrap().iter().filter(|key| key["k"] != 0).cloned().collect()
    };
    assert!(!poles(&member["keys"]).is_empty(), "the toy child has poles");
    let model = toy_model();
    let settings = direct_settings();
    // The members are read from a bound records file (the binding of a finished direct run, as the writer's)
    // through the completion check
    let files = std::cell::Cell::new(0usize);
    let sum_with = |members: &[&Value], settings: &UVgenerationSettings| {
        files.set(files.get() + 1);
        let path = root.join(format!("members_{}.jsonl", files.get()));
        bind(&path, members);
        renormalize::group_sum_of_records(&path, Some(1), settings, &model)
    };
    let sum = |members: &[&Value]| sum_with(members, &settings);
    let edit = |id: &str, changes: &[(&str, Option<Value>)]| -> Value {
        let mut copy = member.clone();
        copy["id"] = id.into();
        for (field, value) in changes {
            match value {
                Some(value) => copy[*field] = value.clone(),
                None => {
                    copy.as_object_mut().unwrap().remove(*field);
                }
            }
        }
        copy
    };
    let convergent = |id: &str| edit(id, &[("constant", Some("zero_convergent_root".into())), ("keys", Some(json!([])))]);
    let pole_only =
        |id: &str| edit(id, &[("constant", Some("not_requested".into())), ("keys", Some(json!(poles(&member["keys"]))))]);
    let first = edit("a", &[]);
    let summed = sum(&[&first, &edit("b", &[])]).expect("two complete members");
    let document = summed.document();
    assert_eq!(document["direct_option"], "A");
    assert_eq!(document["constant"], "complete");
    assert_eq!(document["key_form"], "bmhv_direct/1");
    assert_eq!(document["constant_flagged_groups"], "no_flagged_group");
    assert_eq!(document["retained_constant_groups"], json!([]));
    // the group's C12 summary states its members' typed reason
    assert_eq!(document["c12"]["not_computed"], "direct_scheme", "{}", document["c12"]);
    assert_eq!(document["c12"]["with_witness"], 0);
    // Direct members are summed with the BMHV key writer; two members whose weighted keys cancel: under the direct
    // settings and under the class path's BMHV settings every key is dropped and named zero in the sum; conventional
    // settings (whose key writer keeps a zero) and another direct option are refused (`DirectSettingsMismatch`), a
    // symbols setting by name
    let mut negated = edit("b", &[]);
    for key in negated["keys"].as_array_mut().unwrap() {
        key["value"] = format!("-({})", key["value"].as_str().unwrap()).into();
    }
    for (what, settings) in [("the direct settings", settings.clone()), ("the class path's", bmhv_settings())] {
        let cancelled = sum_with(&[&first, &negated], &settings).unwrap_or_else(|error| panic!("{what}: {error:?}"));
        assert!(cancelled.keys.is_empty(), "{what}: every key cancels");
        assert!(!cancelled.keys_zero_in_sum.is_empty(), "{what}: the cancelled keys are named");
    }
    let option_c = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: DirectOption::C,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings::default(),
        }),
        ..direct_settings()
    };
    let mut with_symbols = bmhv_settings();
    with_symbols.lorentz_scheme.bmhv_settings_mut().unwrap().symbols = Some(BmhvSymbols {
        epsilon: "eps".into(),
        dimension: "d".into(),
        hat_dimension: "dh".into(),
        evanescent_tag: "eta".into(),
    });
    for (what, settings, name) in [
        ("conventional settings", UVgenerationSettings::default(), "DirectSettingsMismatch"),
        ("another direct option", option_c, "DirectSettingsMismatch"),
        ("a symbols setting", with_symbols, "DirectSymbolOverrideRefused"),
    ] {
        let refused = sum_with(&[&first, &negated], &settings);
        let text = format!("{:?}", refused.as_ref().err());
        assert!(text.contains(name), "{what}: not refused by {name}: {text}");
    }
    // The public sum refuses a raw direct record (direct records are summed from a finished run's file only); a file
    // that is not the bound one is refused by the completion check; a file without a journal declares no scheme
    // (`SchemeUndeclared`)
    let raw = group_sum(&[&first], Some(1), &settings, &model);
    assert!(format!("{:?}", raw.as_ref().err()).contains("DirectRunNotFinished"), "a raw direct member");
    let unbound = root.join("unbound.jsonl");
    fs::write(&unbound, serde_json::to_string(&first).unwrap() + "\n").unwrap();
    let edited = root.join("edited.jsonl");
    bind(&edited, &[&first]);
    fs::write(&edited, serde_json::to_string(&edit("b", &[])).unwrap() + "\n").unwrap();
    for (what, path, name) in [
        ("no journal", &unbound, "SchemeUndeclared"),
        ("a record edited after the run", &edited, "DirectRunNotFinished"),
    ] {
        let refused = renormalize::group_sum_of_records(path, Some(1), &settings, &model);
        let text = format!("{:?}", refused.as_ref().err());
        assert!(text.contains(name), "{what}: not refused by {name}: {text}");
    }
    // the join (FINAL), on genuine members
    let alone = sum(&[&first]).expect("one member").document();
    let joined = sum(&[&first, &convergent("b")])
        .expect("complete with zero_convergent_root")
        .document();
    assert_eq!(joined["constant"], "complete");
    assert_eq!(joined["keys"], alone["keys"], "the convergent zero adds nothing");
    let both = sum(&[&convergent("a"), &convergent("b")])
        .expect("zero_convergent_root twice")
        .document();
    assert_eq!(both["constant"], "complete");
    let two_poles = sum(&[&pole_only("a"), &pole_only("b")])
        .expect("two pole-only members")
        .document();
    assert_eq!(two_poles["constant"], "not_requested");
    assert!(
        two_poles["keys"].as_array().unwrap().iter().all(|key| key["k"] != 0),
        "no (0, 0) in a pole-only sum: {}",
        two_poles["keys"]
    );
    // The evidence is carried into the sum, which is then unresolved
    let group = json!({"graph": "a", "r": 0, "k": 0, "factor": "log(mUV^2)", "terms": "x", "reader_outcome": "not_zero"});
    let flagged = edit(
        "b",
        &[
            ("constant_flagged_groups", Some("unresolved".into())),
            ("retained_constant_groups", Some(json!([group.clone()]))),
        ],
    );
    let carried = sum(&[&first, &flagged]).expect("a flagged member").document();
    assert_eq!(carried["constant_flagged_groups"], "unresolved");
    assert_eq!(carried["retained_constant_groups"], json!([group]));
    // an unclean member: its coloured element's checks flag a logarithm and its aggregate says so (the aggregate
    // must agree with the element records)
    let mut unclean_elements = member["elements"].clone();
    for element in unclean_elements.as_array_mut().unwrap() {
        if element.get("checks").is_some() {
            element["checks"]["logarithm"] = true.into();
        }
    }
    assert_ne!(unclean_elements, member["elements"], "the toy child has a coloured element record");
    let unclean = edit(
        "b",
        &[("coloured_elements_clean", Some(false.into())), ("elements", Some(unclean_elements.clone()))],
    );
    let carried = sum(&[&first, &unclean]).expect("an unclean member").document();
    assert_eq!(carried["coloured_elements_clean"], false);
    // The raw record's coloured elements, changed one way at a time
    let coloured_with = |change: &dyn Fn(&mut Value)| -> Value {
        let mut elements = member["elements"].clone();
        for element in elements.as_array_mut().unwrap() {
            if element["prescription"] == "ColouredPolePart" {
                change(element);
            }
        }
        assert_ne!(elements, member["elements"], "the toy child has a coloured element");
        elements
    };
    let without_checks = coloured_with(&|element| {
        element.as_object_mut().unwrap().remove("checks");
    });
    let empty_checks = coloured_with(&|element| element["checks"] = json!({}));
    let without_retained = coloured_with(&|element| {
        element.as_object_mut().unwrap().remove("retained_constant_groups");
    });
    // The engine's coloured element disguised as PolePart (its checks and retained groups omitted), and an
    // element without its prescription
    let disguised = coloured_with(&|element| {
        element["prescription"] = "PolePart".into();
        for field in ["checks", "checks_before_mass_identification", "retained_constant_groups"] {
            element.as_object_mut().unwrap().remove(field);
        }
    });
    let without_prescription = coloured_with(&|element| {
        element.as_object_mut().unwrap().remove("prescription");
    });
    let mut overflowing = member["keys"].clone();
    overflowing.as_array_mut().unwrap().push(json!({"r": 0, "k": 4294967296u64, "value": "1"}));
    let mut doubled = member["keys"].clone();
    let repeated = doubled[0].clone();
    doubled.as_array_mut().unwrap().push(repeated);
    // a tagged member carrying a direct field (the partner too: a mix of key forms is refused before, by its form)
    let mut tagged = edit("b", &[]);
    tagged["key_form"] = "bmhv_blocks/2".into();
    let mut tagged_partner = tagged.clone();
    tagged_partner["id"] = "a".into();
    for (what, name, odd, other) in [
        ("incomplete", "IncompleteConstant", edit("b", &[("constant", Some("incomplete".into()))]), None),
        // "b" a VALID option-C member (its six fields): the mix alone is refused
        (
            "option C beside A",
            "DirectOptionMix",
            edit(
                "b",
                &[
                    ("direct_option", Some("C".into())),
                    ("fallbacks", Some(0.into())),
                    (
                        "root_channels",
                        Some(json!({"certified": 0, "pole": 0, "constant": 0, "zero_constant": 0, "fallbacks": 0,
                            "margin": 0, "empty": 0, "mixed": 0})),
                    ),
                    ("scalar_order_max", Some(Value::Null)),
                    ("root_scalar_order_max", Some(Value::Null)),
                    ("master_order_max", Some(Value::Null)),
                    ("master_depth_max", Some(Value::Null)),
                ],
            ),
            None,
        ),
        (
            "a unanimous unknown option",
            "UnknownDirectOption",
            edit("b", &[("direct_option", Some("B".into()))]),
            Some(edit("a", &[("direct_option", Some("B".into()))])),
        ),
        ("pole-only beside complete", "CertificateMix", pole_only("b"), None),
        ("an unknown certificate", "UnknownCertificate", edit("b", &[("constant", Some("maybe".into()))]), None),
        ("no certificate", "MissingDirectField", edit("b", &[("constant", None)]), None),
        (
            "a convergent zero with keys",
            "ZeroConvergentRootWithKey",
            edit("b", &[("constant", Some("zero_convergent_root".into()))]),
            Some(convergent("a")),
        ),
        (
            "a pole-only member with (0, 0)",
            "ConstantWithoutCertificate",
            edit("b", &[("constant", Some("not_requested".into()))]),
            Some(pole_only("a")),
        ),
        ("no keys", "MissingDirectField", edit("b", &[("keys", None)]), None),
        ("a key of r = 1", "InvalidDirectKey", edit("b", &[("keys", Some(json!([{"r": 1, "k": 0, "value": "1"}])))]), None),
        ("no retained list", "MissingDirectField", edit("b", &[("retained_constant_groups", None)]), None),
        (
            "a flagged status without groups",
            "InconsistentFlaggedGroups",
            edit("b", &[("constant_flagged_groups", Some("unresolved".into()))]),
            None,
        ),
        ("tagged members with a direct field", "DirectFieldOnTaggedRecord", tagged, Some(tagged_partner)),
        // A coordinate beyond u32 (before: narrowed to (0, 0) under not_requested, or over a complete member's
        // genuine constant) and a coordinate twice in one member (before: added twice)
        (
            "a pole-only member with a pole at k = 2^32",
            "InvalidDirectKey",
            edit(
                "b",
                &[
                    ("constant", Some("not_requested".into())),
                    ("keys", Some(json!([{"r": 0, "k": 4294967296u64, "value": "1"}]))),
                ],
            ),
            Some(pole_only("a")),
        ),
        ("a complete member with a key at k = 2^32", "InvalidDirectKey", edit("b", &[("keys", Some(overflowing))]), None),
        ("a key twice in one member", "duplicate_key", edit("b", &[("keys", Some(doubled))]), None),
        // Two colours (role sets) or two symbol overrides in one sum
        (
            "another insertion role set",
            "DirectInsertionRolesMix",
            edit("b", &[("insertion_roles", Some(json!(["breaking", "ct_finite"])))]),
            None,
        ),
        // No symbols override at all; the model's four symbols by their digest, one per sum and the summing
        // model's (before: two symbol overrides were compared, a model's own symbols never)
        (
            "a symbols override",
            "DirectSymbolOverrideRefused",
            edit(
                "b",
                &[(
                    "symbols",
                    Some(json!({"epsilon": "eps", "dimension": "d", "hat_dimension": "dh", "evanescent_tag": "eta"})),
                )],
            ),
            None,
        ),
        (
            "another regularization digest",
            "DirectRegularizationMix",
            edit("b", &[("regularization_sha256", Some(json!("0".repeat(64))))]),
            None,
        ),
        (
            "a regularization digest that is not the model's",
            "ForeignRegularization",
            edit("b", &[("regularization_sha256", Some(json!("0".repeat(64))))]),
            Some(edit("a", &[("regularization_sha256", Some(json!("0".repeat(64))))])),
        ),
        ("no regularization digest", "MissingDirectField", edit("b", &[("regularization_sha256", None)]), None),
        // One loop normalisation per sum: the weight (-1)^(order - loops) holds for one only; a member with another
        // one is refused at its own admission, before the join's mix check (which `join_direct_stamps`' own tests
        // reach)
        (
            "another loop normalisation",
            "DirectNormalisationRefused",
            edit(
                "b",
                &[(
                    "loop_normalisation",
                    Some(json!({"additional_normalization": "1", "loop_ratio": "1"})),
                )],
            ),
            None,
        ),
        ("no loop normalisation", "MissingDirectField", edit("b", &[("loop_normalisation", None)]), None),
        // The legacy collision (records of an older build: FMFTandMATAD and MSbar wrote the same two texts, no
        // normalization) and FMFTandMATAD itself, each on both members (no mix): refused at each member's
        // admission, and by the join
        (
            "two legacy members",
            "DirectNormalisationRefused",
            edit("b", &[("loop_normalisation", Some(json!({"additional_normalization": "-1", "loop_ratio": "-1"})))]),
            Some(edit(
                "a",
                &[("loop_normalisation", Some(json!({"additional_normalization": "-1", "loop_ratio": "-1"})))],
            )),
        ),
        (
            "two FMFTandMATAD members",
            "DirectNormalisationRefused",
            edit(
                "b",
                &[(
                    "loop_normalisation",
                    Some(json!({
                        "normalization": "FMFTandMATAD", "additional_normalization": "-1", "loop_ratio": "-1"
                    })),
                )],
            ),
            Some(edit(
                "a",
                &[(
                    "loop_normalisation",
                    Some(json!({
                        "normalization": "FMFTandMATAD", "additional_normalization": "-1", "loop_ratio": "-1"
                    })),
                )],
            )),
        ),
        (
            "a loop ratio beside another normalisation's",
            "InconsistentLoopRatio",
            edit("b", &[("loop_ratio", Some(json!("2")))]),
            None,
        ),
        // A class sum over one chunk is never summed further
        ("the constant partial", "PartialClassRecord", edit("b", &[("constant", Some("partial".into()))]), None),
        ("no insertion roles", "MissingDirectField", edit("b", &[("insertion_roles", None)]), None),
        // Every coloured element's evidence is owed on a raw record (before: an element without checks, or with an
        // empty checks object, was skipped; record level none passed)
        (
            "a coloured element without its checks",
            "UncheckedColouredElements",
            edit("b", &[("elements", Some(without_checks))]),
            None,
        ),
        ("a coloured element with empty checks", "UncheckedColouredElements", edit("b", &[("elements", Some(empty_checks))]), None),
        (
            "a coloured element without its retained list",
            "UncheckedColouredElements",
            edit("b", &[("elements", Some(without_retained))]),
            None,
        ),
        ("record level none", "UncheckedColouredElements", edit("b", &[("record_level", Some("none".into()))]), None),
        (
            "a coloured element disguised as PolePart",
            "UncheckedColouredElements",
            edit("b", &[("elements", Some(disguised))]),
            None,
        ),
        (
            "an element without its prescription",
            "UncheckedColouredElements",
            edit("b", &[("elements", Some(without_prescription))]),
            None,
        ),
        ("no element records", "UncheckedColouredElements", edit("b", &[("elements", Some(Value::Null))]), None),
        // The coloured elements' checks are owed: absent, null, or contradicted by the element records in either
        // direction, refused (before: absent and null passed as "no evidence")
        ("no coloured checks", "UncheckedColouredElements", edit("b", &[("coloured_elements_clean", None)]), None),
        (
            "null coloured checks",
            "UncheckedColouredElements",
            edit("b", &[("coloured_elements_clean", Some(Value::Null))]),
            None,
        ),
        (
            "unclean aggregate over clean element records",
            "InconsistentColouredChecks",
            edit("b", &[("coloured_elements_clean", Some(false.into()))]),
            None,
        ),
        (
            "clean aggregate over an unclean element record",
            "InconsistentColouredChecks",
            edit("b", &[("elements", Some(unclean_elements))]),
            None,
        ),
    ] {
        let partner = other.unwrap_or_else(|| first.clone());
        let refused = sum(&[&partner, &odd]);
        let text = format!("{:?}", refused.as_ref().err());
        assert!(
            refused.is_err() && text.contains("no group record") && text.contains(name),
            "{what}: not refused by {name}: {text}"
        );
    }
}
