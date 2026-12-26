//! The direct (coloured-vertex) method in the BMHV scheme, option A, through `gammaloop ... renormalize` on graphs with
//! one ghost leg, generated from the Standard Model: seven graphs (one loop, `B_gh_B` and `B_B_gh_B`, without children;
//! two loops, `B_gh_B` x3, `W_gh_W`, `B_B_gh_B`, with coloured children; open external vector indices), with one model
//! and one set of options.
//!
//! Regression: graphs whose summands could have incompatible tensor interfaces in direct A (the projection of a
//! constant whose terms carry an open external index in different spaces, and the root's sum of a pole in full slots
//! and an unembedded constant in barred slots). Asserted per graph: the record's status `ok`, the key form
//! `bmhv_direct/1`, the option `A`, the certificate `complete`, and NO open barred port outside the building blocks
//! in any graph key or element value (every `mink(4, l)` label occurs twice in its term, counted with powers: an
//! unembedded `P(i, mink(4, hedge(k)))` or `gamma(.., mink(4, hedge(k)))` fails it).

use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

use feynkit_renorm::direct_completion::journal_path;
use gammaloop_api::commands::compare_records::parse_value;
use serde_json::{json, Value};
use symbolica::atom::{AtomCore, AtomView};

mod sample_class;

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
"#;

const GRAPHS: [&str; 7] = [
    "B_B_gh_B-304a3daffa91afdd",
    "B_B_gh_B-c956089d10618e56",
    "B_gh_B-5a97e146b774ea03",
    "B_gh_B-6ad18f3de38922d3",
    "B_gh_B-7cdc1538f490f5dd",
    "B_gh_B-be9bdf798ffc6085",
    "W_gh_W-33f5f01a6a376641",
];

/// The graph of the eps-anchor fixture.
const EPS_GRAPH: &str = "W_W_gh_B-03dade8e29528c97";

/// The networks `networks` of the one graph in `dir`, as those of a class with the graphs `graphs`: what a class sum reads.
fn networks_of(networks: &Path, dir: PathBuf, graphs: &[&str]) -> PathBuf {
    sample_class::class_of(networks, "W_W_gh_B", dir, graphs)
}

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/direct_replay")
}

/// The model file, written plain into `dir`.
fn model_file(dir: &Path) -> PathBuf {
    let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let text = feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap();
    let path = dir.join("model.json");
    fs::write(&path, text).unwrap();
    path
}

/// Every `mink(4, l)` label of `term` with its multiplicity (a power counts its exponent).
fn barred_labels(view: AtomView<'_>, weight: i64, counts: &mut BTreeMap<String, i64>) {
    match view {
        AtomView::Fun(function) if function.get_symbol().get_name() == "spenso::mink" => {
            let arguments: Vec<_> = function.iter().collect();
            if arguments.len() == 2 && arguments[0].to_canonical_string() == "4" {
                *counts.entry(arguments[1].to_canonical_string()).or_insert(0) += weight;
            }
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let n = i64::try_from(exponent).unwrap_or(1);
            barred_labels(base, weight * n, counts);
        }
        AtomView::Fun(function) => {
            for argument in function.iter() {
                barred_labels(argument, weight, counts);
            }
        }
        AtomView::Mul(product) => {
            for factor in product.iter() {
                barred_labels(factor, weight, counts);
            }
        }
        AtomView::Add(sum) => {
            for term in sum.iter() {
                barred_labels(term, weight, counts);
            }
        }
        _ => {}
    }
}

/// Panics on an open barred port (a `mink(4, l)` label that does not occur exactly twice in a term) of `text`.
fn assert_no_open_barred_port(text: &str, what: &str) {
    let value = parse_value(text).unwrap_or_else(|error| panic!("{what}: not a value: {error}"));
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    for term in terms {
        let mut counts = BTreeMap::new();
        barred_labels(term, 1, &mut counts);
        if let Some((label, count)) = counts.iter().find(|(_, count)| **count != 2) {
            panic!("{what}: the barred label {label} occurs {count} time(s) in the term {term}");
        }
    }
}

#[test]
fn direct_a_on_the_replay_graphs() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let settings = root.join("settings.toml");
    fs::write(&settings, SETTINGS).unwrap();
    let model = model_file(root);
    // one process per class (a process holds the graphs of one set of legs), one records file each
    let mut commands = format!(
        "set global file {}; import model {};",
        settings.display(),
        model.display()
    );
    let classes = ["B_gh_B", "B_B_gh_B", "W_gh_W"];
    for class in classes {
        commands.push_str(&format!(
            " import graphs {} -p {class} -i g; renormalize -p {class} -i g --records {} \
             --loop-momentum-rule on --alias-loop-coefficients on --wall-limit 1800;",
            fixture().join("dots").join(class).display(),
            root.join(format!("records_{class}.jsonl")).display()
        ));
    }
    commands.push_str(" quit");
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join("state"))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop: {e}"));
    let mut lines: BTreeMap<String, Value> = BTreeMap::new();
    for class in classes {
        let records = root.join(format!("records_{class}.jsonl"));
        let text = fs::read_to_string(&records).unwrap_or_else(|error| {
            panic!(
                "no records of {class} ({error}):\n{}\n{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr)
            )
        });
        for line in text.lines() {
            let record: Value = serde_json::from_str(line).unwrap();
            lines.insert(record["id"].as_str().unwrap().to_owned(), record);
        }
    }
    assert_eq!(
        lines.keys().map(String::as_str).collect::<Vec<_>>(),
        GRAPHS,
        "one record per graph"
    );
    for (id, record) in &lines {
        assert_eq!(
            record["status"], "ok",
            "{id}: status {} ({})",
            record["status"], record["error"]
        );
        assert_eq!(record["key_form"], "bmhv_direct/1", "{id}");
        assert_eq!(record["lorentz_scheme"], "bmhv_direct", "{id}");
        assert_eq!(record["direct_option"], "A", "{id}");
        assert_eq!(record["constant"], "complete", "{id}: a ghost-one graph");
        for key in record["keys"].as_array().expect("keys") {
            assert_no_open_barred_port(
                key["value"].as_str().unwrap(),
                &format!("{id} key (r {}, k {})", key["r"], key["k"]),
            );
        }
        for element in record["elements"].as_array().expect("elements") {
            for field in ["value", "value_before_mass_identification"] {
                for key in element[field].as_array().into_iter().flatten() {
                    assert_no_open_barred_port(
                        key["value"].as_str().unwrap(),
                        &format!("{id} element {} {field} (r {}, k {})", element["support"], key["r"], key["k"]),
                    );
                }
            }
        }
        eprintln!(
            "EVIDENCE {id}: keys {:?}, elements {}",
            record["keys"]
                .as_array()
                .unwrap()
                .iter()
                .map(|key| (key["r"].as_u64().unwrap(), key["k"].as_u64().unwrap()))
                .collect::<Vec<_>>(),
            record["elements"].as_array().unwrap().len()
        );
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

/// The multiplet contraction and the class sum carry the direct stamp: the graph of `W_W_gh_B` in
/// `fixtures/eps_anchor_w_w_gh_b` (the networks, coordinates and class basis of its DOT made here) renormalized in
/// direct A, contracted and summed. The contracted line is schema `/2` with the value form `bmhv_direct/1`, the
/// option and the certificate; the class record is schema `/2` with the same three fields in its header (as
/// `ClassRecord::to_json` writes them).
/// (For the refusal of a mixed set the test puts the stamp of the tagged method on a copy of the record. That shows how a
/// stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_contraction_and_the_class_sum_carry_the_direct_stamp() {
    use gammaloop_api::commands::contract_networks::{
        class_sum, class_sum_in_parts, contract, refused_list, ClassSumInputs, ContractInputs, DIRECT_LINE_FIELDS, REFUSED_SCHEMA,
    };
    let eps_fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/eps_anchor_w_w_gh_b");
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let settings = root.join("settings.toml");
    fs::write(&settings, SETTINGS).unwrap();
    let model = model_file(root);
    let records = root.join("records.jsonl");
    let networks = sample_class::networks_of_dots(&model, "W_W_gh_B", &eps_fixture.join("dots"), root.join("networks"));
    let commands = format!(
        "set global file {}; import model {}; import graphs {} -p W_W_gh_B -i g; renormalize -p W_W_gh_B -i g \
         --records {} --loop-momentum-rule on --alias-loop-coefficients on --wall-limit 1800; quit",
        settings.display(),
        model.display(),
        eps_fixture.join("dots").display(),
        records.display()
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join("state"))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop: {e}"));
    let text = fs::read_to_string(&records).unwrap_or_else(|error| {
        panic!(
            "no records ({error}):\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    let record: Value = serde_json::from_str(text.trim()).unwrap();
    assert_eq!(record["status"], "ok", "{}", record["error"]);
    assert_eq!(record["constant"], "complete");
    let commit = feynkit_renorm::build_identity::build_commit().to_owned();
    let contracted = root.join("contracted.jsonl");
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
        "the contraction of the direct record: {outcome:?}"
    );
    // The contraction reads direct records only from a finished run's file: a copy with a line appended and a copy
    // with a record edited are refused by name (`DirectRunNotFinished`), nothing written; a copy without its
    // journal declares no scheme (`SchemeUndeclared`), nothing written
    let unbound = root.join("unbound.jsonl");
    fs::write(&unbound, &text).unwrap();
    let appended = root.join("appended.jsonl");
    fs::write(&appended, format!("{text}{text}")).unwrap();
    fs::copy(journal_path(&records), journal_path(&appended)).unwrap();
    let edited_copy = root.join("edited_copy.jsonl");
    fs::write(&edited_copy, text.replacen("\"complete\"", "\"incomplete\"", 1)).unwrap();
    fs::copy(journal_path(&records), journal_path(&edited_copy)).unwrap();
    for (what, copy, name) in [
        ("no journal", unbound, "SchemeUndeclared"),
        ("a line appended", appended, "DirectRunNotFinished"),
        ("a record edited", edited_copy, "DirectRunNotFinished"),
    ] {
        let out = root.join(format!("{}_contracted.jsonl", copy.file_stem().unwrap().to_string_lossy()));
        let outcome = contract(&ContractInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            dots: eps_fixture.join("dots"),
            records: copy,
            networks: networks.clone(),
            out: out.clone(),
            tool_commit: commit.clone(),
        });
        let refusal = format!("{:?}", outcome.as_ref().err());
        assert!(outcome.is_err() && refusal.contains(name), "{what}: not refused by {name}: {refusal}");
        assert!(!out.exists(), "{what}: a contracted file is written");
    }
    // a DIRECT chunk with a refused graph (a DOT of another class, refused while its graph is built) writes the lines
    // of the others, byte for byte the chunk of the good graph alone, an empty file when there is none, and beside it
    // the list of the refused ones; a stale file (and its .tmp, and its list) is gone. NO contracted file after an
    // error, a stale one removed as soon as the scheme is decided: a DOT that cannot be read after a graph was
    // contracted; a tagged record in a direct run's file is refused by name (`SchemeContradiction`), and a directory of
    // a direct and a tagged chunk (`MixedSchemeLoad`), a stale file removed too
    let refused_dot = "digraph feynkit {\n  graph [feynkit_name=\"B_B-0000000000000000\"];\n}\n";
    let good_dot = fs::read(eps_fixture.join("dots/W_W_gh_B-03dade8e29528c97.dot")).unwrap();
    let chunk = |name: &str, files: &[(&str, &[u8])]| -> PathBuf {
        let dots = root.join(name);
        fs::create_dir_all(&dots).unwrap();
        for (file, bytes) in files {
            fs::write(dots.join(file), bytes).unwrap();
        }
        dots
    };
    let contract_chunk = |dots: &Path, records: &Path, out: &Path| {
        contract(&ContractInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            dots: dots.to_path_buf(),
            records: records.to_path_buf(),
            networks: networks.clone(),
            out: out.to_path_buf(),
            tool_commit: commit.clone(),
        })
    };
    let stale = |out: &Path| {
        fs::write(out, "stale\n").unwrap();
        fs::write(out.with_extension("jsonl.tmp"), "stale\n").unwrap();
        fs::write(refused_list(out), "stale\n").unwrap();
    };
    // a contracted file and its list, which names no graph
    let written = |path: &Path, text: &str| {
        fs::write(path, text).unwrap();
        fs::write(refused_list(path), "").unwrap();
    };
    let gone = |out: &Path| !out.exists() && !out.with_extension("jsonl.tmp").exists() && !refused_list(out).exists();
    let mixed = chunk(
        "direct_mixed",
        &[("W_W_gh_B-03dade8e29528c97.dot", &good_dot), ("refused.dot", refused_dot.as_bytes())],
    );
    let refused_only = chunk("direct_refused", &[("refused.dot", refused_dot.as_bytes())]);
    assert_eq!(fs::read_to_string(refused_list(&contracted)).unwrap(), "", "the list of a chunk without a refusal");
    let good_line = fs::read_to_string(&contracted).unwrap();
    for (what, dots, contracted, expected) in [
        ("one graph contracted, one refused", &mixed, 1, good_line.as_str()),
        ("every graph refused", &refused_only, 0, ""),
    ] {
        let out = root.join(format!("{}.jsonl", dots.file_name().unwrap().to_string_lossy()));
        stale(&out);
        let outcome = contract_chunk(dots, &records, &out).unwrap();
        assert_eq!((outcome.contracted, outcome.refused.len()), (contracted, 1), "{what}: {outcome:?}");
        assert_eq!(fs::read_to_string(&out).unwrap(), expected, "{what}: the contracted file");
        assert!(!out.with_extension("jsonl.tmp").exists(), "{what}: the stale .tmp is left");
        let list: Value = serde_json::from_str(fs::read_to_string(refused_list(&out)).unwrap().trim()).unwrap();
        assert_eq!((&list["schema"], &list["class"]), (&json!(REFUSED_SCHEMA), &json!("W_W_gh_B")), "{what}");
        let refusal = &outcome.refused[0];
        assert_eq!(list["graph"], refusal.graph.as_str(), "{what}");
        assert_eq!(list["name"], refusal.name.as_str(), "{what}");
        assert_eq!(list["detail"], refusal.detail.as_str(), "{what}");
        assert_eq!(list["raw_line_sha256"], Value::Null, "{what}: the graph has no raw record");
    }
    // Two DOTs of one graph: it would be contracted twice, or be in the file and in the list
    let twice = chunk("direct_twice", &[("one.dot", &good_dot), ("two.dot", &good_dot)]);
    let out = root.join("direct_twice.jsonl");
    stale(&out);
    let text = format!("{:?}", contract_chunk(&twice, &records, &out).err());
    assert!(text.contains("REFUSED [TwoDots]") && text.contains("two.dot") && text.contains(EPS_GRAPH), "{text}");
    assert!(gone(&out), "two DOTs of one graph: a file is left");
    let unreadable = chunk(
        "direct_unreadable",
        &[("W_W_gh_B-03dade8e29528c97.dot", &good_dot), ("zz.dot", &[0xff, 0xfe, 0x00])],
    );
    let out = root.join("direct_unreadable.jsonl");
    stale(&out);
    assert!(contract_chunk(&unreadable, &records, &out).is_err(), "a DOT that cannot be read is an error");
    assert!(gone(&out), "a DOT that cannot be read: the stale file of the direct chunk is left");
    // the same record with the stamp of a tagged one
    let tagged_record = sample_class::as_tagged(&record);
    let tagged_records = root.join("tagged.jsonl");
    fs::write(&tagged_records, format!("{tagged_record}\n")).unwrap();
    fs::write(journal_path(&tagged_records), sample_class::TAGGED_JOURNAL).unwrap();
    let mut tagged_other = tagged_record.clone();
    tagged_other["id"] = "W_W_gh_B-0000000000000000".into();
    let mixed_records = root.join("mixed_schemes.jsonl");
    bind(&mixed_records, &[&record, &tagged_other]);
    let out = root.join("mixed_schemes_contracted.jsonl");
    stale(&out);
    let refused = contract_chunk(&eps_fixture.join("dots"), &mixed_records, &out);
    let text = format!("{:?}", refused.as_ref().err());
    assert!(refused.is_err() && text.contains("SchemeContradiction"), "a tagged record in a direct file: {text}");
    assert!(gone(&out), "a tagged record in a direct file: the stale file is left");
    let mixed_dir = root.join("mixed_dir");
    for (chunk, source) in [("c0", &records), ("c1", &tagged_records)] {
        fs::create_dir_all(mixed_dir.join(chunk)).unwrap();
        fs::copy(source, mixed_dir.join(chunk).join("records.jsonl")).unwrap();
        fs::copy(journal_path(source), journal_path(&mixed_dir.join(chunk).join("records.jsonl"))).unwrap();
    }
    let out = root.join("mixed_dir_contracted.jsonl");
    stale(&out);
    let refused = contract_chunk(&eps_fixture.join("dots"), &mixed_dir, &out);
    let text = format!("{:?}", refused.as_ref().err());
    assert!(refused.is_err() && text.contains("MixedSchemeLoad"), "a direct and a tagged chunk: {text}");
    assert!(gone(&out), "a direct and a tagged chunk: the stale file is left");
    let line: Value = serde_json::from_str(fs::read_to_string(&contracted).unwrap().trim()).unwrap();
    assert_eq!(line["contraction"]["schema"], "gamma5.multiplet.contracted/2");
    assert_eq!(line["value_form"], "bmhv_direct/1");
    assert_eq!(line["direct_option"], "A");
    assert_eq!(line["constant"], "complete");
    // The contracted line copies the raw record's typed C12 reason
    assert_eq!(line["c12"]["not_computed"], "direct_scheme");
    let sum_in = |lines: &Path, networks: &Path, chunk: bool, out: &Path| {
        class_sum(&ClassSumInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            order: 2,
            contracted: vec![lines.to_path_buf()],
            networks: networks.to_path_buf(),
            engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
            tool_commit: commit.clone(),
            row_form: Some("exact_rank".into()),
            out: out.to_path_buf(),
            chunk,
            expected: sample_class::named(root.join("graphs"), &[EPS_GRAPH]),
        })
    };
    let whole_class = networks_of(&networks, root.join("networks_of_one"), &[EPS_GRAPH]);
    let sum = |lines: &Path, out: &Path| sum_in(lines, &whole_class, false, out);
    // the contracted file that lacks a listed graph is summed neither as a class nor as a chunk: the good graph is the
    // class's whole roster here, so only the list can refuse; without the list the same file is refused, and with an empty
    // one it is summed
    let partial = root.join("direct_mixed.jsonl");
    for chunk in [false, true] {
        let out = root.join(format!("incomplete_{chunk}.json"));
        let refused = sum_in(&partial, &whole_class, chunk, &out);
        let text = format!("{:?}", refused.as_ref().err());
        assert!(
            refused.is_err() && text.contains("IncompleteContraction") && text.contains("B_B-0000000000000000"),
            "a sum over a chunk with a refused graph (--chunk {chunk}): {text}"
        );
        assert!(!out.exists(), "a record of an incomplete sum is written");
    }
    let whole = root.join("whole.jsonl");
    fs::copy(&partial, &whole).unwrap();
    let text = format!("{:?}", sum_in(&whole, &whole_class, true, &root.join("whole.json")).err());
    assert!(text.contains("REFUSED [NoListOfRefusals]"), "the same lines without their list: {text}");
    fs::write(refused_list(&whole), "").unwrap();
    sum_in(&whole, &whole_class, true, &root.join("whole.json")).expect("the same lines, an empty list");
    // a listed graph contracted later, in another file of the sum, completes it
    let listed = |name: &str, graph: &str| {
        let file = root.join(format!("{name}.jsonl"));
        fs::write(&file, "").unwrap();
        let line = json!({"schema": REFUSED_SCHEMA, "class": "W_W_gh_B", "graph": graph, "name": "n", "detail": "d",
            "raw_line_sha256": null});
        fs::write(refused_list(&file), format!("{line}\n")).unwrap();
        file
    };
    for (graph, complete) in [("W_W_gh_B-03dade8e29528c97", true), ("W_W_gh_B-0000000000000000", false)] {
        let first = listed(if complete { "repaired" } else { "missing" }, graph);
        let result = class_sum(&ClassSumInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            order: 2,
            contracted: vec![first, whole.clone()],
            networks: whole_class.clone(),
            engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
            tool_commit: commit.clone(),
            row_form: Some("exact_rank".into()),
            out: root.join("two_files.json"),
            chunk: false,
            expected: sample_class::named(root.join("graphs"), &[EPS_GRAPH]),
        });
        assert_eq!(result.is_ok(), complete, "{graph}: {:?}", result.err());
    }
    // a class is summed in parts of any size: the record is the same byte for byte, for keys that survive and for keys
    // that cancel between graphs of different parts
    let named = |id: &str, sign: &str| {
        let mut line = line.clone();
        line["id"] = json!(id);
        for key in line["keys"].as_array_mut().unwrap() {
            for value in key["by_invariant"].as_array_mut().unwrap() {
                let text = format!("{sign}({})", value["value"].as_str().unwrap());
                value["value"] = json!(symbolica::parse!(&text).expand().to_canonical_string());
            }
        }
        line.to_string()
    };
    for (name, signs, cancels) in [("cancel", vec!["", "-"], true), ("survive", vec!["", "-", "", "2*", "-"], false)] {
        let file = root.join(format!("parts_{name}.jsonl"));
        let ids: Vec<String> = (0..signs.len()).map(|n| format!("W_W_gh_B-{n:016x}")).collect();
        let ids: Vec<&str> = ids.iter().map(String::as_str).collect();
        let text: Vec<String> = ids.iter().zip(&signs).map(|(id, sign)| named(id, sign)).collect();
        written(&file, &(text.join("\n") + "\n"));
        let networks = networks_of(&networks, root.join(format!("networks_{name}")), &ids);
        let records: Vec<String> = [1, 2, 3, 256]
            .into_iter()
            .map(|lines| {
                let out = root.join(format!("parts_{name}_{lines}.json"));
                class_sum_in_parts(
                    &ClassSumInputs {
                        model: model.clone(),
                        class: "W_W_gh_B".into(),
                        order: 2,
                        contracted: vec![file.clone()],
                        networks: networks.clone(),
                        engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
                        tool_commit: commit.clone(),
                        row_form: Some("exact_rank".into()),
                        out: out.clone(),
                        chunk: true,
                        expected: sample_class::named(root.join("graphs"), &ids),
                    },
                    lines,
                )
                .unwrap();
                fs::read_to_string(&out).unwrap()
            })
            .collect();
        assert!(records.iter().all(|other| *other == records[3]), "{name}: the record depends on the parts");
        let whole: Value = serde_json::from_str(&records[3]).unwrap();
        assert_eq!(whole["graphs"].as_array().unwrap().len(), signs.len());
        assert_eq!(whole["keys"].as_array().unwrap().is_empty(), cancels, "{name}");
        assert_eq!(whole["keys_zero_in_sum"].as_array().unwrap().is_empty(), !cancels, "{name}");
    }
    let out = root.join("class_record.json");
    let returned = sum(&contracted, &out).unwrap();
    let class: Value = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
    // The returned object serialises to the document written, /2 with the stamp
    assert_eq!(returned.to_json(), class, "the returned class record is the file's");
    assert_eq!(class["schema"], "gamma5.multiplet.class/2");
    assert_eq!(class["header"]["value_form"], "bmhv_direct/1");
    assert_eq!(class["header"]["direct_option"], "A");
    assert_eq!(class["header"]["constant"], "complete");
    // The joined stamp's three flagged-group fields in the header (the empty state: an unresolved class is
    // refused); the class's C12 summary states the typed reason
    for (field, value) in feynkit_renorm::direct_admission::d21_empty() {
        assert_eq!(class["header"][field], value, "the header's {field}");
    }
    assert_eq!(class["c12"]["summary"]["not_computed"], "direct_scheme", "{}", class["c12"]);
    assert!(!class["keys"].as_array().unwrap().is_empty(), "the class keys");
    eprintln!(
        "EVIDENCE direct class record W_W_gh_B: keys {:?}",
        class["keys"].as_array().unwrap().iter().map(|key| (key["r"].clone(), key["k"].clone())).collect::<Vec<_>>()
    );
    // THE admission of the /2 class document, on the real class record and on a real chunk sum of the same
    // contracted line, with the join of the members' admitted stamps; then each refusal on an edited copy of a real
    // document (calls this function and adds no rule of its own)
    {
        use feynkit_renorm::direct_admission::{
            admit_direct_class_document, contracted_line_v1, join_direct_stamps, ClassDocumentMode, DirectStamp,
        };
        use feynkit_renorm::direct_admission::ClassDocumentMode::{ChunkSum, ClassRecord};
        use feynkit_renorm::networks::formats::ValueForm::Plain;
        let (_, stamp) = contracted_line_v1(&line).unwrap();
        let join = join_direct_stamps(&[stamp.expect("the contracted line's stamp")]).unwrap();
        admit_direct_class_document(&class, ClassRecord, &join, Plain).expect("the real class record");
        let chunk_out = root.join("chunk_sum_k1.json");
        sum_in(&contracted, &whole_class, true, &chunk_out).unwrap();
        let chunk: Value = serde_json::from_str(&fs::read_to_string(&chunk_out).unwrap()).unwrap();
        assert_eq!(chunk["header"]["constant"], "partial");
        admit_direct_class_document(&chunk, ChunkSum, &join, Plain).expect("the real chunk sum");
        let refused = |document: &Value, mode: ClassDocumentMode, join: &DirectStamp, name: &str| {
            let refusal = admit_direct_class_document(document, mode, join, Plain).expect_err(name);
            assert!(refusal.starts_with(name), "wanted {name}, got: {refusal}");
        };
        // the mode the header states
        refused(&chunk, ClassRecord, &join, "PartialClassRecord");
        refused(&class, ChunkSum, &join, "ClassStampMismatch");
        let elements = class["basis"]["elements"].as_array().unwrap().len();
        let key = class["keys"][0].clone();
        let value = key["by_invariant"][0].clone();
        let free_k = class["keys"]
            .as_array()
            .unwrap()
            .iter()
            .chain(class["keys_zero_in_sum"].as_array().unwrap())
            .map(|entry| entry["k"].as_u64().unwrap())
            .max()
            .unwrap()
            + 1;
        let edited = |document: &Value, edit: &dyn Fn(&mut Value)| {
            let mut copy = document.clone();
            edit(&mut copy);
            copy
        };
        let zero_entry = |k: u64, j: usize, factor: Value| json!({"r": 0, "k": k, "j": j, "dimension_factor": factor});
        // two invariants that both cancel at one pole: two coordinates, admitted
        let second = if elements > 1 { (1, json!({})) } else { (0, json!({"nF": 1})) };
        let two = edited(&class, &|copy| {
            let zeros = copy["keys_zero_in_sum"].as_array_mut().unwrap();
            zeros.push(zero_entry(free_k, 0, json!({})));
            zeros.push(zero_entry(free_k, second.0, second.1.clone()));
        });
        admit_direct_class_document(&two, ClassRecord, &join, Plain).expect("two invariants cancelling at one pole");
        // a true duplicate, as a zero entry and as a value
        let twice = edited(&two, &|copy| {
            copy["keys_zero_in_sum"].as_array_mut().unwrap().push(zero_entry(free_k, 0, json!({})));
        });
        refused(&twice, ClassRecord, &join, "duplicate_key");
        let twice = edited(&class, &|copy| copy["keys"][0]["by_invariant"].as_array_mut().unwrap().push(value.clone()));
        refused(&twice, ClassRecord, &join, "duplicate_key");
        // a zero entry and a value at one full coordinate
        let both = edited(&class, &|copy| {
            copy["keys_zero_in_sum"].as_array_mut().unwrap().push(json!({
                "r": key["r"], "k": key["k"], "j": value["j"], "dimension_factor": value["dimension_factor"],
            }));
        });
        refused(&both, ClassRecord, &join, "duplicate_key");
        // a basis index out of range, as a value and as a zero entry
        let out = edited(&class, &|copy| copy["keys"][0]["by_invariant"][0]["j"] = json!(elements));
        refused(&out, ClassRecord, &join, "BasisIndexOutOfRange");
        let out = edited(&class, &|copy| {
            copy["keys_zero_in_sum"].as_array_mut().unwrap().push(zero_entry(free_k, elements, json!({})));
        });
        refused(&out, ClassRecord, &join, "BasisIndexOutOfRange");
        // the outer keys: a repeat, an empty by_invariant (invalid, the class sum writes a key only for a non-zero
        // sum), a key off the direct domain
        let repeated = edited(&class, &|copy| copy["keys"].as_array_mut().unwrap().push(key.clone()));
        refused(&repeated, ClassRecord, &join, "duplicate_key");
        let empty = edited(&class, &|copy| {
            copy["keys"].as_array_mut().unwrap().push(json!({"r": 0, "k": free_k, "by_invariant": []}));
        });
        refused(&empty, ClassRecord, &join, "EmptyClassKey");
        let off = edited(&class, &|copy| copy["keys"][0]["r"] = json!(1));
        refused(&off, ClassRecord, &join, "InvalidDirectKey");
        // a constant key in an all-not_requested partial chunk: refused as a value and as a zero entry; the same
        // chunk without a constant key is admitted under the pole-only join
        let pole_only = DirectStamp { constant: "not_requested".into(), ..join.clone() };
        let without_constant = edited(&chunk, &|copy| {
            copy["keys"].as_array_mut().unwrap().retain(|entry| entry["k"] != 0);
            copy["keys_zero_in_sum"].as_array_mut().unwrap().retain(|entry| entry["k"] != 0);
        });
        admit_direct_class_document(&without_constant, ChunkSum, &pole_only, Plain).expect("a pole-only chunk, no constant");
        let constant_value = edited(&without_constant, &|copy| {
            copy["keys"].as_array_mut().unwrap().push(json!({"r": 0, "k": 0, "by_invariant": [value.clone()]}));
        });
        refused(&constant_value, ChunkSum, &pole_only, "ConstantWithoutCertificate");
        let constant_zero = edited(&without_constant, &|copy| {
            copy["keys_zero_in_sum"].as_array_mut().unwrap().push(zero_entry(0, 0, json!({})));
        });
        refused(&constant_zero, ChunkSum, &pole_only, "ConstantWithoutCertificate");
        // the header states the join: another option, an unresolved join, a header flagged-group
        // field edited
        refused(&class, ClassRecord, &DirectStamp { option: "C".into(), ..join.clone() }, "ClassStampMismatch");
        let unresolved = DirectStamp { flagged: "unresolved".into(), ..join.clone() };
        refused(&class, ClassRecord, &unresolved, "UnresolvedDirectConstant");
        let d21 = edited(&class, &|copy| copy["header"]["coloured_elements_clean"] = json!(false));
        refused(&d21, ClassRecord, &join, "ClassStampMismatch");
        // the join's loop normalisation: an older build's two texts without `normalization`, refused also when the
        // caller passes the join; the header's loop ratio is the join's
        let mut older = join.loop_normalisation.clone();
        older.as_object_mut().unwrap().remove("normalization");
        let older = DirectStamp { loop_normalisation: older, ..join.clone() };
        refused(&class, ClassRecord, &older, "DirectNormalisationRefused");
        refused(&chunk, ChunkSum, &older, "DirectNormalisationRefused");
        let ratio = edited(&class, &|copy| copy["header"]["loop_ratio"] = json!("1"));
        refused(&ratio, ClassRecord, &join, "ClassStampMismatch");
        // a /1 class document with the stamp is refused v18's name
        let tagged = edited(&class, &|copy| copy["schema"] = json!("gamma5.multiplet.class/1"));
        refused(&tagged, ClassRecord, &join, "DirectStampInSchemaV1");
    }
    // THE admission at both gates. The contraction refuses by name a direct record that is incomplete, of an unknown
    // option, or unresolved (a retained flagged group, a coloured element whose checks failed; also when the retained
    // list is absent); the class sum admits every contracted line before its direct fields are stripped and refuses
    // an unresolved one, an incomplete one, an unknown option and a tagged line carrying a direct field. Before the
    // fix each of these was contracted or summed into a class record stamped complete.
    let group = json!({"graph": "W_W_gh_B", "r": 0, "k": 0, "factor": "log(mUV^2)", "reader_outcome": "not_zero"});
    let edited = |document: &Value, changes: &[(&str, Option<Value>)]| -> Value {
        let mut copy = document.clone();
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
    let mut unclean_elements = record["elements"].clone();
    for element in unclean_elements.as_array_mut().expect("element records") {
        if element.get("checks").is_some() {
            element["checks"]["logarithm"] = true.into();
        }
    }
    assert_ne!(unclean_elements, record["elements"], "the record has a coloured element record");
    // The record's own flags and flagged terms: a logarithm in a pole key, its flag raised or not (this graph has the
    // key (0, 0) only: the pole is its constant times the logarithm)
    let mut flagged_poles = record["keys"].clone();
    let constant = record["keys"][0].clone();
    assert_eq!((record["keys"].as_array().map(Vec::len), &constant["r"], &constant["k"]), (Some(1), &json!(0), &json!(0)));
    let value = format!("log(gammalooprs::{{}}::mUV^(-2))*({})", constant["value"].as_str().expect("a value"));
    flagged_poles.as_array_mut().expect("keys").push(json!({"r": 0, "k": 1, "value": value}));
    let mut raised = record["checks"].clone();
    raised["logarithm"] = true.into();
    let unresolved: [(&str, Option<Value>); 2] =
        [("constant_flagged_groups", Some("unresolved".into())), ("retained_constant_groups", Some(json!([group])))];
    for (index, (what, name, changes)) in [
        ("incomplete", "IncompleteConstant", vec![("constant", Some(Value::from("incomplete")))]),
        ("option Z", "UnknownDirectOption", vec![("direct_option", Some(Value::from("Z")))]),
        ("a retained flagged group", "direct_flagged_constant", unresolved.to_vec()),
        (
            "coloured elements unclean (aggregate and element records)",
            "direct_flagged_constant",
            vec![("coloured_elements_clean", Some(Value::from(false))), ("elements", Some(unclean_elements.clone()))],
        ),
        // The checks owed (absent, null) or contradicted by the element records
        ("no coloured checks", "UncheckedColouredElements", vec![("coloured_elements_clean", None)]),
        ("null coloured checks", "UncheckedColouredElements", vec![("coloured_elements_clean", Some(Value::Null))]),
        (
            "an unclean aggregate over clean element records",
            "InconsistentColouredChecks",
            vec![("coloured_elements_clean", Some(Value::from(false)))],
        ),
        ("no retained list", "MissingDirectField", vec![("retained_constant_groups", None)]),
        (
            "a logarithm in a pole key, its flag raised",
            "flagged_pole_key",
            vec![("keys", Some(flagged_poles.clone())), ("checks", Some(raised.clone()))],
        ),
        ("a logarithm in a pole key under clear flags", "flagged_pole_key", vec![("keys", Some(flagged_poles))]),
        ("a raised flag without a retained group", "flag_without_retained_group", vec![("checks", Some(raised))]),
        ("no flags", "own_flags_malformed", vec![("checks", None)]),
        // The loop count gives the sign of the graph in every sum
        ("another loop count than its DOT", "loop_count", vec![("loops", Some(1.into()))]),
    ]
    .into_iter()
    .enumerate()
    {
        let odd_records = root.join(format!("odd_{index}.jsonl"));
        // bound as a finished run's, so that the admission, not the completion check, decides
        let odd = edited(&record, &changes);
        bind(&odd_records, &[&odd]);
        let odd_out = root.join(format!("odd_{index}_contracted.jsonl"));
        // a chunk whose only graph is refused: an empty contracted file, never a stale line, and the list names it
        fs::write(&odd_out, "stale\n").unwrap();
        let outcome = contract(&ContractInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            dots: eps_fixture.join("dots"),
            records: odd_records,
            networks: networks.clone(),
            out: odd_out.clone(),
            tool_commit: commit.clone(),
        });
        let text = format!("{outcome:?}");
        assert!(
            outcome.as_ref().is_ok_and(|outcome| outcome.contracted == 0) && text.contains(name),
            "the contraction of a record with {what}: not refused by {name}: {text}"
        );
        assert_eq!(fs::read_to_string(&odd_out).unwrap(), "", "the contraction of a record with {what}: a line is written");
        let list = fs::read_to_string(refused_list(&odd_out)).unwrap();
        assert!(list.contains("W_W_gh_B-03dade8e29528c97") && list.contains(name), "a record with {what}: {list}");
        let list: Value = serde_json::from_str(list.trim()).unwrap();
        let raw = feynkit_renorm::group_graphs::sha256_hex(serde_json::to_string(&odd).unwrap().as_bytes());
        assert_eq!(list["raw_line_sha256"], raw.as_str(), "a record with {what}: the record the list names");
    }
    let mut tagged_line = edited(&line, &[("direct_option", None), ("constant", None)]);
    tagged_line["value_form"] = "bmhv_blocks/2".into();
    tagged_line["contraction"]["schema"] = json!("gamma5.multiplet.contracted/1");
    for (index, (what, name, odd)) in [
        ("a retained flagged group", "UnresolvedDirectConstant", edited(&line, &unresolved)),
        ("coloured elements unclean", "UnresolvedDirectConstant", edited(&line, &[("coloured_elements_clean", Some(false.into()))])),
        ("incomplete", "IncompleteConstant", edited(&line, &[("constant", Some("incomplete".into()))])),
        ("option Z", "UnknownDirectOption", edited(&line, &[("direct_option", Some("Z".into()))])),
        ("a tagged line with a direct field", "DirectFieldOnTaggedRecord", tagged_line),
        // A contracted line copies record_level and drops the element records; one from a record at record level
        // none, or one carrying elements null, never had its coloured checks
        ("record level none", "UncheckedColouredElements", edited(&line, &[("record_level", Some("none".into()))])),
        ("elements null", "UncheckedColouredElements", edited(&line, &[("elements", Some(Value::Null))])),
        // A class sum over one chunk is never summed further
        ("the constant partial", "PartialClassRecord", edited(&line, &[("constant", Some("partial".into()))])),
    ]
    .into_iter()
    .enumerate()
    {
        let odd_lines = root.join(format!("odd_line_{index}.jsonl"));
        written(&odd_lines, &(serde_json::to_string(&odd).unwrap() + "\n"));
        let refused = sum(&odd_lines, &root.join(format!("odd_class_{index}.json")));
        let text = format!("{:?}", refused.as_ref().err());
        assert!(refused.is_err() && text.contains(name), "the class sum of a line with {what}: not refused by {name}: {text}");
    }
    // A repeated invariant coordinate (EVERY field of a contracted value but the value: `InvariantKey`) inside one
    // contracted key, valued 1 and 2, is refused by name before the flattening, in both orders AND in both methods (a
    // flattening that took the first entry would let the order of the entries choose the summed value); two entries
    // that differ in a coordinate field other than j are two coordinates, kept. The line reader refuses the repeat
    // first, by the name `duplicate_key`
    let keys = line["keys"].as_array().unwrap();
    let with_invariant = |key: &&Value| !key["by_invariant"].as_array().unwrap().is_empty();
    let at = keys
        .iter()
        .position(|key| key["r"] == 0 && key["k"] == 0 && with_invariant(&key))
        .or_else(|| keys.iter().position(|key| with_invariant(&key)))
        .expect("a key with an invariant entry");
    let entry = line["keys"][at]["by_invariant"][0].clone();
    let mut tagged = line.clone();
    for field in DIRECT_LINE_FIELDS {
        tagged.as_object_mut().unwrap().remove(field);
    }
    tagged["value_form"] = "bmhv_blocks/2".into();
    tagged["contraction"]["schema"] = json!("gamma5.multiplet.contracted/1");
    // a tagged line does not name its raw record
    tagged["contraction"].as_object_mut().unwrap().remove(feynkit_renorm::campaign::RAW_LINE_FIELD);
    for (scheme, base) in [("direct", &line), ("tagged", &tagged)] {
        for (order, values) in [("one_first", ["1", "2"]), ("two_first", ["2", "1"])] {
            let mut doubled = base.clone();
            let by_invariant = doubled["keys"][at]["by_invariant"].as_array_mut().unwrap();
            by_invariant.retain(|x| !(x["j"] == entry["j"] && x["dimension_factor"] == entry["dimension_factor"]));
            for value in values {
                let mut x = entry.clone();
                x["value"] = value.into();
                by_invariant.push(x);
            }
            let doubled_lines = root.join(format!("doubled_{scheme}_{order}.jsonl"));
            written(&doubled_lines, &(serde_json::to_string(&doubled).unwrap() + "\n"));
            let refused = sum(&doubled_lines, &root.join(format!("doubled_{scheme}_{order}_class.json")));
            let text = format!("{:?}", refused.as_ref().err());
            assert!(
                refused.is_err() && text.contains("duplicate_key"),
                "the class sum of a {scheme} key with a repeated invariant coordinate ({order}): not refused: {text}"
            );
        }
        let mut two = base.clone();
        let mut x = entry.clone();
        x["dimension_factor"] = json!({"UFO::dh": 1});
        two["keys"][at]["by_invariant"].as_array_mut().unwrap().push(x);
        let two_lines = root.join(format!("two_coordinates_{scheme}.jsonl"));
        written(&two_lines, &(serde_json::to_string(&two).unwrap() + "\n"));
        let summed = sum(&two_lines, &root.join(format!("two_coordinates_{scheme}_class.json")));
        let text = format!("{:?}", summed.as_ref().err());
        assert!(
            !text.contains("duplicate_key"),
            "two {scheme} entries that differ in the dimension factor only are refused as one coordinate: {text}"
        );
    }
    // A direct class record sums the class's whole step-1 roster (the graphs of coordinates.jsonl): a roster graph not
    // summed, or a summed graph outside the roster, is refused by name; a sum over one chunk passes --chunk and is
    // written with the constant partial (refused by every final reader: the group sum above, `ClassRecordSource::add`
    // in feynkit-renorm); --chunk on a tagged class is refused
    const ABSENT: &str = "W_W_gh_B-0000000000000000";
    for (what, graphs, name) in [
        ("a roster graph not summed", vec![EPS_GRAPH, ABSENT], "IncompleteClassRoster"),
        ("a summed graph outside the roster", vec![ABSENT], "GraphNotInRoster"),
    ] {
        let networks = networks_of(&networks, root.join(format!("roster_{}", graphs.len())), &graphs);
        let refused = sum_in(&contracted, &networks, false, &root.join(format!("roster_{}_class.json", graphs.len())));
        let text = format!("{:?}", refused.as_ref().err());
        assert!(refused.is_err() && text.contains(name), "{what}: not refused: {text}");
        if graphs.len() == 2 {
            let out = root.join("chunk_class.json");
            let chunk = sum_in(&contracted, &networks, true, &out).expect("a sum over one chunk");
            assert_eq!(chunk.to_json()["header"]["constant"], "partial");
            let written: Value = serde_json::from_str(&fs::read_to_string(&out).unwrap()).unwrap();
            assert_eq!(written["header"]["constant"], "partial");
        }
    }
    let tagged_lines = root.join("tagged_line.jsonl");
    fs::write(&tagged_lines, serde_json::to_string(&tagged).unwrap() + "\n").unwrap();
    let refused = sum_in(&tagged_lines, &whole_class, true, &root.join("tagged_chunk_class.json"));
    let text = format!("{:?}", refused.as_ref().err());
    assert!(refused.is_err() && text.contains("ChunkOfTaggedClass"), "--chunk on a tagged class: {text}");
    // A second coordinates line of the same (graph, labels), individually valid (another coefficient value), is refused
    // by name at both collection sites (the contraction's, and the class sum's join of the two files), in both orders;
    // before, the later line silently won and the order of the lines changed the result
    let coordinates = networks.join("W_W_gh_B/coordinates.jsonl");
    let original: Value = serde_json::from_str(fs::read_to_string(&coordinates).unwrap().trim()).unwrap();
    let mut other = original.clone();
    other["coordinates"][0]["value"] = "2".into();
    assert_ne!(original, other, "two different lines");
    for (order, pair) in [("original_first", [&original, &other]), ("other_first", [&other, &original])] {
        let from = networks.clone();
        let networks = root.join(format!("networks_{order}"));
        fs::create_dir_all(networks.join("W_W_gh_B")).unwrap();
        for file in ["class_bases.jsonl", "W_W_gh_B/networks.jsonl"] {
            fs::copy(from.join(file), networks.join(file)).unwrap();
        }
        let text: String = pair.iter().map(|line| serde_json::to_string(line).unwrap() + "\n").collect();
        fs::write(networks.join("W_W_gh_B/coordinates.jsonl"), text).unwrap();
        let contraction = contract(&ContractInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            dots: eps_fixture.join("dots"),
            records: records.clone(),
            networks: networks.clone(),
            out: root.join(format!("duplicate_{order}_contracted.jsonl")),
            tool_commit: commit.clone(),
        });
        let text = format!("{contraction:?}");
        assert!(
            contraction.is_err() && text.contains("DuplicateGraphLabels"),
            "the contraction with a duplicate coordinates line ({order}): not refused: {text}"
        );
        let summed = class_sum(&ClassSumInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            order: 2,
            contracted: vec![contracted.clone()],
            networks,
            engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
            tool_commit: commit.clone(),
            row_form: Some("exact_rank".into()),
            out: root.join(format!("duplicate_{order}_class.json")),
            chunk: false,
            expected: sample_class::named(root.join("graphs"), &[EPS_GRAPH]),
        });
        let text = format!("{:?}", summed.as_ref().err());
        assert!(
            summed.is_err() && text.contains("[written_join]") && text.contains("twice in coordinates.jsonl"),
            "the class sum with a duplicate coordinates line ({order}): not refused: {text}"
        );
    }
}


/// The class record and the contracted line as the programs write them (`contract` and `class_sum`, unchanged), from
/// the direct-A record of the graph of `W_W_gh_B` of
/// [`the_contraction_and_the_class_sum_carry_the_direct_stamp`], are READ by `direct-closing`'s three readers:
/// `ClassRecord::read_any`, `ClassRecordSource::add` (the reader of every binding) and `ContractedLine::read_any`.
/// Each reads the document and finds the direct stamp the writer wrote. The refusals are collected and printed
/// together.
#[test]
fn direct_closing_reads_the_class_record_and_the_contracted_line_as_written() {
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    use feynkit_renorm::networks::formats::{ClassRecord, ContractedLine};
    use gammaloop_api::commands::contract_networks::{class_sum, contract, ClassSumInputs, ContractInputs};
    let eps_fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/eps_anchor_w_w_gh_b");
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let settings = root.join("settings.toml");
    fs::write(&settings, SETTINGS).unwrap();
    let model = model_file(root);
    let records = root.join("records.jsonl");
    let networks = sample_class::networks_of_dots(&model, "W_W_gh_B", &eps_fixture.join("dots"), root.join("networks"));
    let commands = format!(
        "set global file {}; import model {}; import graphs {} -p W_W_gh_B -i g; renormalize -p W_W_gh_B -i g \
         --records {} --loop-momentum-rule on --alias-loop-coefficients on --wall-limit 1800; quit",
        settings.display(),
        model.display(),
        eps_fixture.join("dots").display(),
        records.display()
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join("state"))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop: {e}"));
    let text = fs::read_to_string(&records).unwrap_or_else(|error| {
        panic!(
            "no records ({error}):\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    let record: Value = serde_json::from_str(text.trim()).unwrap();
    assert_eq!((record["status"].as_str(), record["constant"].as_str()), (Some("ok"), Some("complete")), "{}", record["error"]);
    let commit = feynkit_renorm::build_identity::build_commit().to_owned();
    let contracted = root.join("contracted.jsonl");
    let outcome = contract(&ContractInputs {
        model: model.clone(),
        class: "W_W_gh_B".into(),
        dots: eps_fixture.join("dots"),
        records,
        networks: networks.clone(),
        out: contracted.clone(),
        tool_commit: commit.clone(),
    })
    .unwrap();
    assert_eq!(outcome.contracted, 1, "the contraction of the direct record: {outcome:?}");
    let out = root.join("class_record.json");
    class_sum(&ClassSumInputs {
        model: model.clone(),
        class: "W_W_gh_B".into(),
        order: 2,
        contracted: vec![contracted.clone()],
        networks: networks_of(&networks, root.join("networks_of_one"), &[EPS_GRAPH]),
        engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
        tool_commit: commit,
        row_form: Some("exact_rank".into()),
        out: out.clone(),
        chunk: false,
        expected: sample_class::named(root.join("graphs"), &[EPS_GRAPH]),
    })
    .unwrap();
    let line: Value = serde_json::from_str(fs::read_to_string(&contracted).unwrap().trim()).unwrap();
    let class_text = fs::read_to_string(&out).unwrap();
    let class: Value = serde_json::from_str(&class_text).unwrap();
    assert_eq!((class["schema"].as_str(), line["contraction"]["schema"].as_str()), (Some("gamma5.multiplet.class/2"), Some("gamma5.multiplet.contracted/2")), "K's /2 documents");
    let mut failures: Vec<String> = Vec::new();
    match ClassRecord::read_any(&class, feynkit_renorm::networks::formats::ValueForm::Plain) {
        Ok(read) => {
            if read.header.direct.is_none() {
                failures.push("ClassRecord::read_any: read, but without the direct stamp".into());
            }
        }
        Err(refusal) => failures.push(format!("ClassRecord::read_any: {refusal}")),
    }
    let port_model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let model_text = fs::read_to_string(&model).unwrap();
    let mut source = ClassRecordSource::new(&port_model, &model_text).unwrap();
    match source.add(&class_text) {
        Ok(_) => {
            if !source.run_form().is_direct() {
                failures.push("ClassRecordSource::add: read, but not of the direct form".into());
            }
        }
        Err(refusal) => failures.push(format!("ClassRecordSource::add: {refusal}")),
    }
    match ContractedLine::read_any(&line, feynkit_renorm::networks::formats::ValueForm::Plain) {
        Ok((_, form)) => {
            if !form.is_direct() {
                failures.push("ContractedLine::read_any: read, but not of the direct form".into());
            }
        }
        Err(refusal) => failures.push(format!("ContractedLine::read_any: {refusal}")),
    }
    assert!(failures.is_empty(), "direct-closing's readers on K's written documents:\n{}", failures.join("\n"));
}

/// The documents the contraction and class sum write, unchanged, for the direct-A record of the graph of
/// `W_W_gh_B` of [`the_contraction_and_the_class_sum_carry_the_direct_stamp`]: the raw
/// record, the contracted line, the class record and the sum over the one chunk (`--chunk`), with the model file
/// the readers read.
struct KDocuments {
    _directory: tempfile::TempDir,
    model_text: String,
    record: Value,
    line: Value,
    class_text: String,
    chunk_text: String,
}

/// [`KDocuments`], written by `gammaloop ... renormalize` (direct A), `contract` and `class_sum` (whole and `--chunk`).
fn k_documents() -> KDocuments {
    use gammaloop_api::commands::contract_networks::{class_sum, contract, ClassSumInputs, ContractInputs};
    let eps_fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/eps_anchor_w_w_gh_b");
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let settings = root.join("settings.toml");
    fs::write(&settings, SETTINGS).unwrap();
    let model = model_file(root);
    let records = root.join("records.jsonl");
    let networks = sample_class::networks_of_dots(&model, "W_W_gh_B", &eps_fixture.join("dots"), root.join("networks"));
    let commands = format!(
        "set global file {}; import model {}; import graphs {} -p W_W_gh_B -i g; renormalize -p W_W_gh_B -i g \
         --records {} --loop-momentum-rule on --alias-loop-coefficients on --wall-limit 1800; quit",
        settings.display(),
        model.display(),
        eps_fixture.join("dots").display(),
        records.display()
    );
    let output = Command::new(env!("CARGO_BIN_EXE_gammaloop"))
        .current_dir(root)
        .arg("--clean-state")
        .arg("-s")
        .arg(root.join("state"))
        .arg("-n")
        .arg("run")
        .arg("-c")
        .arg(&commands)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| panic!("spawning gammaloop: {e}"));
    let text = fs::read_to_string(&records).unwrap_or_else(|error| {
        panic!(
            "no records ({error}):\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    let record: Value = serde_json::from_str(text.trim()).unwrap();
    assert_eq!((record["status"].as_str(), record["constant"].as_str()), (Some("ok"), Some("complete")), "{}", record["error"]);
    let commit = feynkit_renorm::build_identity::build_commit().to_owned();
    let contracted = root.join("contracted.jsonl");
    let outcome = contract(&ContractInputs {
        model: model.clone(),
        class: "W_W_gh_B".into(),
        dots: eps_fixture.join("dots"),
        records,
        networks: networks.clone(),
        out: contracted.clone(),
        tool_commit: commit.clone(),
    })
    .unwrap();
    assert_eq!(outcome.contracted, 1, "the contraction of the direct record: {outcome:?}");
    let sum = |chunk: bool, out: &Path| {
        class_sum(&ClassSumInputs {
            model: model.clone(),
            class: "W_W_gh_B".into(),
            order: 2,
            contracted: vec![contracted.clone()],
            networks: networks_of(&networks, root.join("networks_of_one"), &[EPS_GRAPH]),
            engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
            tool_commit: commit.clone(),
            row_form: Some("exact_rank".into()),
            out: out.to_path_buf(),
            chunk,
            expected: sample_class::named(root.join("graphs"), &[EPS_GRAPH]),
        })
        .unwrap();
        fs::read_to_string(out).unwrap()
    };
    let class_text = sum(false, &root.join("class_record.json"));
    let chunk_text = sum(true, &root.join("chunk_sum.json"));
    let line: Value = serde_json::from_str(fs::read_to_string(&contracted).unwrap().trim()).unwrap();
    let model_text = fs::read_to_string(&model).unwrap();
    KDocuments { _directory: directory, model_text, record, line, class_text, chunk_text }
}

/// The order-2 context the qualification's `bind_graphs` reads (its parameter space and fingerprinters; it reads no
/// basis, so the context's `Q` is the order-1 counterterm basis, cheap to build).
fn q_build_context(port: &feynkit_renorm::spec::Model) -> feynkit_renorm::matching::OrderContext<'_> {
    use feynkit_renorm::{bases::counterterm_basis, exact::PrimeField, fingerprint::Fingerprinter, matching::Basis};
    let fp = Fingerprinter::new(port, PrimeField::standard(), 4).unwrap();
    let q = Basis::from_operator_basis(&counterterm_basis(port, &fp, 1).unwrap());
    feynkit_renorm::matching::OrderContext::new(port, 2, q, None, None).unwrap()
}

/// The merged state: the REAL sum over one chunk (`class_sum --chunk`, its constant `partial`) is refused by name,
/// `PartialClassRecord`, by every reader of `direct-closing`: `ClassRecord::read_any`, `ClassRecordSource::add`
/// (the reader of every binding), and the qualification's `bind_graphs`, which reads its class record through the
/// same reader.
#[test]
fn the_written_chunk_sum_is_refused_partial_class_record_by_every_reader() {
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    use feynkit_renorm::networks::formats::ClassRecord;
    let k = k_documents();
    let chunk: Value = serde_json::from_str(&k.chunk_text).unwrap();
    assert_eq!((chunk["schema"].as_str(), chunk["header"]["constant"].as_str()), (Some("gamma5.multiplet.class/2"), Some("partial")));
    let refusal = ClassRecord::read_any(&chunk, feynkit_renorm::networks::formats::ValueForm::Plain).map(|_| ()).unwrap_err().to_string();
    assert!(refusal.contains("PartialClassRecord"), "ClassRecord::read_any: {refusal}");
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let template = ClassRecordSource::new(&port, &k.model_text).unwrap();
    let refusal = template.without_records().add(&k.chunk_text).map(|_| ()).unwrap_err().to_string();
    assert!(refusal.contains("PartialClassRecord"), "ClassRecordSource::add: {refusal}");
    let ctx = q_build_context(&port);
    let lines = BTreeMap::from([(k.line["id"].as_str().unwrap().to_owned(), k.line.clone())]);
    let refusal = match feynkit_renorm::direct_qual::run::bind_graphs(&ctx, &template, &k.chunk_text, &lines) {
        Ok(_) => panic!("the chunk sum bound the graphs of a chunk sum"),
        Err(error) => error.to_string(),
    };
    assert!(refusal.contains("PartialClassRecord"), "bind_graphs: {refusal}");
}

/// `bind_graphs` on the class record and the contracted line that the contraction writes: the class is read with
/// its direct stamp, its one graph bound by the sum identity (exactly on the texts and on samples in every
/// decision field).
#[test]
fn the_qualification_binds_the_graphs_of_the_written_class() {
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    let k = k_documents();
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let template = ClassRecordSource::new(&port, &k.model_text).unwrap();
    let ctx = q_build_context(&port);
    let id = k.line["id"].as_str().unwrap().to_owned();
    assert_eq!(k.record["id"].as_str(), Some(id.as_str()), "the line of the raw record");
    let lines = BTreeMap::from([(id.clone(), k.line.clone())]);
    let bound = feynkit_renorm::direct_qual::run::bind_graphs(&ctx, &template, &k.class_text, &lines)
        .unwrap_or_else(|error| panic!("bind_graphs on the class: {error}"));
    assert_eq!(bound.ids(), vec![id.clone()]);
    assert!(bound.form().is_direct(), "the bound class is of the direct form");
    assert_eq!(bound.check()["exact_on_texts"], json!(true), "{}", bound.check());
}

/// The qualification's `bind_graphs` binds a graph only when its contracted line states the record roster's loops.
/// The writer-made pair (one graph of the class `W_W_gh_B`, evaluated in the test: L = 2 loops, weight w =
/// +1; the class writer copies the line's count into the roster) binds: the control.
///
/// The test first reads L, w and the record's order from the class record and asserts that the line states L. These
/// are PRECONDITIONS, not refusals: the first version of this test assumed L = 1, w = -1 and failed at that setup
/// assertion, before any plant reached `bind_graphs`.
///
/// Planted, each alone, against the writer-made pair:
/// - (a) the roster restated with L' loops against the line's L: L' = L + 1 when it stays within the order, else
///   L - 1 (here 1: the line above the roster), because `graph_weight` refuses a graph beyond the order before the
///   loops are compared. Its weight is -w = (-1)^(order - L'), and every class value is negated, so the class values
///   stay w times the line's and the sum identity holds. Refused `GraphsNotTheRecord`, naming both counts.
/// - (b) the line restated with L + 1 loops against the roster's L (the line above the roster; its key window only
///   widens): refused `GraphsNotTheRecord`, naming both counts.
/// - (c') the line restated with L - 1 loops against the roster's L (the line BELOW the roster), with its keys (0, k)
///   of k > L - 1 removed, at least one key kept: the line reader's own key window (`ContractedLine::read_any`, an
///   existing check apart from this one) then admits it. The contracted line holds one key, of k <= 1, so none is
///   removed (the second version of this test required one and failed at that setup assertion). Refused
///   `GraphsNotTheRecord`, naming both counts. With (a) and (b), the check is shown to read both sides and both
///   signs.
#[test]
fn fc_bind_graphs_refuses_a_line_whose_loops_are_not_the_rosters() {
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    let k = k_documents();
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let template = ClassRecordSource::new(&port, &k.model_text).unwrap();
    let ctx = q_build_context(&port);
    let id = k.line["id"].as_str().unwrap().to_owned();
    let bind = |class_text: &str, line: &Value| -> Result<Vec<String>, String> {
        let lines = BTreeMap::from([(id.clone(), line.clone())]);
        feynkit_renorm::direct_qual::run::bind_graphs(&ctx, &template, class_text, &lines)
            .map(|bound| bound.ids())
            .map_err(|error| error.to_string())
    };
    let class: Value = serde_json::from_str(&k.class_text).unwrap();
    // The roster: L loops, weight w (a sign); the writer's line states the same L
    let graph = &class["graphs"][0];
    let l = graph["loops"].as_u64().unwrap_or_else(|| panic!("the roster's loops: {graph}"));
    let w = graph["weight"].as_i64().unwrap_or_else(|| panic!("the roster's weight: {graph}"));
    assert!(l >= 1 && (w == 1 || w == -1), "the roster's graph: loops {l}, weight {w}");
    assert_eq!(k.line["loops"], json!(l), "the writer's line states the roster's loops");
    // (a)'s roster count: L + 1 within the record's order, else L - 1 (graph_weight refuses a graph beyond the order)
    let order = class["header"]["order"].as_u64().unwrap_or_else(|| panic!("the record's order: {}", class["header"]));
    let l2 = if l < order { l + 1 } else { l - 1 };
    assert!(l2 >= 1, "a roster count other than L within the order {order}");
    let wanted = |line: u64, roster: u64| {
        format!("the contracted line of graph {id} states loops {line}, the record's roster {roster} (refused)")
    };
    // the control: the writer-made pair
    assert_eq!(bind(&k.class_text, &k.line).unwrap(), vec![id.clone()], "the writer-made pair");
    // (a) the roster restated with L' loops, weight -w = (-1)^(order - L'), the class values negated (still w times
    // the line's)
    let mut roster = class.clone();
    roster["graphs"][0]["loops"] = json!(l2);
    roster["graphs"][0]["weight"] = json!(-w);
    let mut negated = 0;
    for key in roster["keys"].as_array_mut().unwrap() {
        for x in key["by_invariant"].as_array_mut().unwrap() {
            let v = x["value"].as_str().unwrap().to_owned();
            x["value"] = json!(format!("-({v})"));
            negated += 1;
        }
    }
    assert!(negated >= 1, "a class value to negate");
    let e = bind(&roster.to_string(), &k.line).unwrap_err();
    assert!(e.contains("GraphsNotTheRecord: class ") && e.contains(&wanted(l, l2)), "(a): {e}");
    // (b) the line restated with L + 1 loops
    let mut line = k.line.clone();
    line["loops"] = json!(l + 1);
    let e = bind(&k.class_text, &line).unwrap_err();
    assert!(e.contains("GraphsNotTheRecord: class ") && e.contains(&wanted(l + 1, l)), "(b): {e}");
    // (c') the line restated with L - 1 loops against the roster's L (the line below the roster), its keys beyond
    // that window removed so that the line reader's own window admits it
    assert!(l >= 2, "(c') needs a line below the roster's {l} loops");
    let below = l - 1;
    let mut line = k.line.clone();
    line["loops"] = json!(below);
    let keys = line["keys"].as_array_mut().unwrap();
    let before = keys.len();
    keys.retain(|key| key["k"].as_u64().is_some_and(|pole| pole <= below));
    assert!(!keys.is_empty(), "(c'): a key kept ({before} -> {}, {} removed)", keys.len(), before - keys.len());
    let e = bind(&k.class_text, &line).unwrap_err();
    assert!(e.contains("GraphsNotTheRecord: class ") && e.contains(&wanted(below, l)), "(c'): {e}");
}
