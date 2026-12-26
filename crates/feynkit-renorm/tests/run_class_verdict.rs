//! The class verdict of a campaign that is one run (`feynkit_renorm::run_class_verdict`): a made-up run of three
//! classes passes, and with one planted difference of each kind there is no verdict. The documents of the checks have the
//! forms that their programs write; every number and digest in them is made up.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use feynkit_renorm::campaign::records_sha256;
use feynkit_renorm::class_verdict::FileRef;
use feynkit_renorm::direct_verdict::{C12_CHECK, DIRECT_LIMITS, DIRECT_VERDICT_FORMAT};
use feynkit_renorm::exact::{PrimeField, PrimeSequence};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::group_plan::StageScope;
use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg};
use feynkit_renorm::group_plan::vertex_cut::VertexCut;
use feynkit_renorm::run_class_verdict::{
    CHECKS, CLOSURE_POINTER_SCHEMA, DROPPED_PROGRAMS, Document, FILES, FILES_COLUMNS, Gate, LIST_SCHEMA, GENERATIONS, GRAPH_CONDITIONS, RECEIPT_FORMAT, RULINGS_SCHEMA,
    RUN_CLASS_VERDICT_MALFORMED, RUN_CLASS_VERDICT_TRIAL, WRITTEN_LIST, judge,
};
use serde_json::{Value, json};

/// The classes with their graphs by loops; the last one has none.
const CLASSES: [(&str, i32, [usize; 2]); 3] = [("G_G", 0, [1, 2]), ("Q_Qbar_ghG", 1, [0, 1]), ("B_G", 0, [0, 0])];
const PROGRAM: &str = "this program";
/// The folder that the files beside a verdict would stand in.
const OUT: &str = "/verdict";

fn sha(text: &str) -> String {
    sha256_hex(text.as_bytes())
}

fn parsed(text: &str) -> Value {
    serde_json::from_str(text).unwrap()
}

/// The run of a trial, which the documents below are of.
fn trial() -> Value {
    json!({"gate_verdict_sha256": sha("the gate of a trial"), "plan_sha256": sha("the plan of a trial"), "model_sha256": sha("the model of a trial"),
        "engine_sha256": sha("the engine of a trial"), "contraction_sha256": sha("the contraction of a trial")})
}

/// The files of contracted lines of a class of the trial, 5 graphs.
fn trial_lines() -> Value {
    json!([{"name": "c0/contracted.jsonl", "sha256": sha("c0 of a trial"), "graphs": 3}, {"name": "c1/contracted.jsonl", "sha256": sha("c1 of a trial"), "graphs": 2}])
}

/// The document of the check of the contraction, for the class `D_Dbar` of a trial.
fn contraction_check() -> Value {
    json!({"schema": "gamma5.run-contraction-check/1", "class": "D_Dbar", "program_sha256": sha("check"), "run": trial(),
        "records_sha256": sha("the raw records of a trial"), "raw_digests_computed": false, "graphs": 5, "keys": 2, "mismatches": 0,
        "not_contracted": [], "primes": own_primes(), "class_record_sha256": sha("the class record of a trial"), "lines": trial_lines(),
        "value_tables": GENERATIONS.map(|n| json!({"n_g": n, "sha256": sha(&format!("the values of {n} generations"))}))})
}

/// The document of the check of the sum, for the same class.
fn sum_check() -> Value {
    json!({"schema": "gamma5.run-class-sum-check/1", "class": "D_Dbar", "program_sha256": sha("sumcheck"),
        "class_record_sha256": sha("the class record of a trial"), "run": trial(), "records_sha256": sha("the raw records of a trial"),
        "lines": trial_lines(), "graphs": 5, "keys": 2, "keys_zero": 0, "terms": 7, "equal_after_identities": 0,
        "erased_groups": {"entries": 0, "with_gate": 0, "side_files": []}, "mismatches": 0})
}

/// The document of the check of the graphs: every condition holds, and found its planted cases.
fn graph_check() -> Value {
    let of = |value: Value| GRAPH_CONDITIONS.into_iter().map(|c| (c.to_owned(), value.clone())).collect::<serde_json::Map<_, _>>();
    json!({"schema": "gamma5.graph-check/1", "verdict": "passed", "findings_total": 0, "findings": [], "program_sha256": sha("graph-check"),
        "model_sha256": sha("model"), "plan_sha256": sha("plan"), "order": 3, "stage_scope": "stages_1_2", "selection": null,
        "generation_sha256": sha("generation"), "min_vertex_loop_order": 1, "graphs": 4, "graphs_file_sha256": sha("graphs.tsv"),
        "conditions": of(json!("holds")), "model_conditions": {"M1": "holds", "M2": "holds", "M3": "holds"}, "planted": of(json!([2, 2])),
        "classes": {}})
}

/// The document `v` of a program with the members of `own`, each of which it must have.
fn with_own(mut v: Value, own: Value) -> Value {
    for (member, value) in own.as_object().unwrap() {
        *v.get_mut(member).unwrap_or_else(|| panic!("no member {member}")) = value.clone();
    }
    v
}

fn ids(class: &str, [one, two]: [usize; 2]) -> Vec<(String, usize)> {
    (0..one + two).map(|k| (format!("{class}-{k:016x}"), if k < one { 1 } else { 2 })).collect()
}

fn plan() -> Plan3 {
    let class = |(id, ghost_number, [one, two]): (&str, i32, [usize; 2])| {
        let class_fields: Vec<String> = id.split('_').map(str::to_owned).collect();
        let leg = |(leg, f): (u32, &String)| PlanLeg { leg, field: f.clone(), particle: f.clone(), antiparticle: false, slots: Vec::new() };
        let empty = one + two == 0;
        Plan3Class {
            id: id.into(),
            ghost_number,
            field_kinds: BTreeMap::new(),
            stage: Some("1".into()),
            legs: (1..).zip(&class_fields).map(leg).collect(),
            class_fields,
            graphs: Some(BTreeMap::from([(1, one), (2, two)])),
            basis: None,
            status: Some(if empty { ClassStatus::ProvedEmpty } else { ClassStatus::Generated }),
            proof: empty.then(|| json!({"route": "charge", "proof": {"charge": "Q"}})),
            refusal: None,
            before: None,
        }
    };
    Plan3 {
        header: Plan3Header {
            generated_utc: "2026-12-23T00:00:00Z".into(),
            order: 3,
            model_name: "m".into(),
            model_sha256: sha("model"),
            model_fingerprint: "fp".into(),
            index_model_sha256: "im".into(),
            port_model: "sm_ng".into(),
            tool_commit: "c".into(),
            tool_binary_sha256: "b".into(),
            max_graphs_per_chunk: 256,
            stages: json!(null),
            class_bases_sha256: Some("cb".into()),
            stage_scope: StageScope::Stages12,
            model_admission_sha256: None,
            vertex_cut: VertexCut::Counterterms,
        },
        classes: CLASSES.map(class).into(),
    }
}

/// The two smallest primes of the standard sequence that the engine does not use.
fn own_primes() -> Vec<u64> {
    PrimeSequence::standard().skip(8).take(2).map(|f: PrimeField| f.p()).collect()
}

fn commit(program: &str) -> String {
    sha(&format!("the commit of {program}"))[..40].to_owned()
}

/// The files of the run in a new folder, and the list. `change` sees every document by its name before it is written, so
/// that what comes after it states the digest of the changed one.
fn made(name: &str, change: &dyn Fn(&str, &mut Value)) -> FileRef {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("run_class_verdict").join(name);
    let _ = fs::remove_dir_all(&dir);
    let write = |name: &str, mut v: Value| {
        change(name, &mut v);
        let (path, text) = (dir.join(format!("{name}.json")), v.to_string());
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, &text).unwrap();
        FileRef { path, sha256: sha(&text) }
    };
    let with_graphs = || CLASSES.into_iter().filter(|(_, _, n)| n[0] + n[1] > 0);
    let plan = write("plan", plan().to_json());
    let frozen = write("frozen", json!({"plan_sha256": plan.sha256, "model_sha256": sha("model"), "engine_sha256": sha("engine"), "contraction_tool_sha256": sha("contraction"),
        "checked_graphs_sha256": sha("graphs.tsv")}));
    let records: BTreeMap<&str, FileRef> = with_graphs()
        .map(|(id, _, n)| {
            let graphs: Vec<Value> = ids(id, n).into_iter().map(|(id, loops)| json!({"id": id, "loops": loops, "weight": 1})).collect();
            let key = |k: usize| json!({"r": 0, "k": k});
            (id, write(&format!("record/{id}"), json!({"header": {"class": id}, "graphs": graphs, "keys": [key(0), key(1)], "keys_zero_in_sum": [key(2)]})))
        })
        .collect();
    let own = json!({"run_id": "r", "plan_sha256": plan.sha256, "barrier_sha256": sha("barrier"), "outputs_digest": sha("outputs"), "direct_option": "A"});
    let mut gate = json!({
        "format": DIRECT_VERDICT_FORMAT, "verdict": "pass", "attempt": "1", "scheme": "bmhv_direct",
        "counted": {"witnesses_computed": 0, "witnesses_not_applicable": 0, "witnesses_by_outcome": {}},
        "refusals_by_name": {}, "refusals_total": 0, "refusals": [],
        "classes": CLASSES.map(|(id, ..)| json!({"id": id, "class_record_sha256": records.get(id).map(|f| &f.sha256)})),
        "not_computed": [{"check": C12_CHECK, "not_computed": "direct_scheme"}], "limits": DIRECT_LIMITS,
        "direct_records": own.clone(), "frozen_sha256": frozen.sha256, "direct_run_evidence": {"any": 1},
    });
    for (k, x) in own.as_object().unwrap() {
        gate[k] = x.clone();
    }
    let gate = write("gate", gate);
    // the members of the receipt that the script of the gate writes
    let receipt = write("receipt", json!({"format": RECEIPT_FORMAT, "utc": "u", "kind": "campaign", "run": dir, "attempt": 1, "gate_program_sha256": sha("runner"),
        "gate_program_commit": commit("runner"), "pin_sha256": sha("pin"), "verdict": "gate/verdict.json", "verdict_sha256": gate.sha256}));
    let run = json!({"gate_verdict_sha256": gate.sha256, "plan_sha256": plan.sha256, "model_sha256": sha("model"),
        "engine_sha256": sha("engine"), "contraction_sha256": sha("contraction")});
    let tables: BTreeMap<String, Value> =
        contraction_check()["value_tables"].as_array().unwrap().iter().map(|t| (t["n_g"].to_string(), t["sha256"].clone())).collect();
    let raw = |id: &str| sha(&format!("the raw records of {id}"));
    let mut classes = json!({});
    let mut checked = json!({});
    let mut read = json!({});
    for (id, ghost_number, n) in with_graphs() {
        let graphs = n[0] + n[1];
        let lines = json!([{"name": "c0", "sha256": sha(id), "graphs": 1}, {"name": "c1", "sha256": sha("c1"), "graphs": graphs - 1}]);
        let record = &records[id];
        let of = json!({"class": id, "run": run, "records_sha256": raw(id), "class_record_sha256": record.sha256, "lines": lines, "graphs": graphs});
        let mut contraction = with_own(contraction_check(), of.clone());
        contraction["program_sha256"] = json!(sha("check"));
        let mut sum = with_own(sum_check(), of);
        for (member, value) in [("program_sha256", json!(sha("sumcheck"))), ("keys_zero", json!(1)), ("equal_after_identities", json!(3))] {
            sum[member] = value;
        }
        classes[id] = json!({"class_record": record, "contraction_check": write(&format!("contraction/{id}"), contraction), "sum_check": write(&format!("sum/{id}"), sum)});
        let dots = dir.join("dots").join(id);
        fs::create_dir_all(&dots).unwrap();
        fs::write(dots.join("graphs.json"), "{}").unwrap();
        let mut files = BTreeMap::new();
        for (graph, _) in ids(id, n) {
            fs::write(dots.join(format!("{graph}.dot")), format!("digraph {graph}")).unwrap();
            files.insert(graph.clone(), sha(&format!("digraph {graph}")));
        }
        checked[id] = json!({"ghost_number": ghost_number, "graphs": graphs, "by_loops": {"1": n[0], "2": n[1]}, "graphs_sha256": records_sha256(&files)});
        read[id] = json!({"graphs": graphs, "records_sha256": raw(id), "findings": 0});
    }
    checked["B_G"] = json!({"ghost_number": 0, "graphs": 0, "by_loops": {}, "graphs_sha256": sha("")});
    let review = write("review", json!("holds"));
    let required = write("required_second_runs", json!("the graphs that must have a second run"));
    let program = |name: &str| json!({"commit": commit(name), "sha256": sha(name), "reviews": [review]});
    let programs: BTreeMap<&str, Value> =
        ["contraction", "check", "sumcheck", "graph-check", "closed-paths"].into_iter().chain(DROPPED_PROGRAMS).map(|name| (name, program(name))).chain([("dropped-terms", program("zgrounds"))]).collect();
    let checks: BTreeMap<&str, FileRef> = CHECKS
        .into_iter()
        .map(|(name, schema)| {
            let doc = if name == "graph-check" {
                // the program's own document; of the made-up run only what it says about that run and its files
                with_own(graph_check(), json!({"program_sha256": sha(name), "model_sha256": sha("model"), "plan_sha256": plan.sha256, "graphs": 4,
                    "graphs_file_sha256": sha("graphs.tsv"), "classes": checked}))
            } else {
                let mut v = json!({"schema": schema, "program_sha256": sha(name), "run": run, "findings_total": 0, "classes": read});
                if name == "closed-paths" {
                    fs::write(dir.join("lorentz_status.tsv"), "table").unwrap();
                    v["table_sha256"] = json!(sha("table"));
                } else {
                    for class in v["classes"].as_object_mut().unwrap().values_mut() {
                        class["open"] = json!(0);
                        class["dropped_sha256"] = json!(sha("dropped"));
                    }
                    v["program_sha256"] = json!(sha("zgrounds"));
                    v["programs"] = DROPPED_PROGRAMS.map(|name| (name.to_owned(), json!(sha(name)))).into_iter().collect();
                    v["second_runs"] = json!({"rule_sha256": sha("the rule"), "required_sha256": required.sha256});
                }
                v
            };
            (name, write(name, doc))
        })
        .collect();
    let rulings = write("rulings", json!({"schema": RULINGS_SCHEMA, "utc": "u", "order": 3, "stage_scope": "stages_1_2", "run": run, "value_tables": tables,
        "programs": programs, "second_runs": {"rule_sha256": sha("the rule"), "required": required}}));
    write("list", json!({"schema": LIST_SCHEMA, "rulings": rulings, "run": dir, "gate": gate, "receipt": receipt, "plan": plan, "checks": checks, "not_run": [], "classes": classes}))
}

/// The gate that the list names.
fn gate_of(list: &FileRef) -> Gate {
    let v = parsed(&fs::read_to_string(&list.path).unwrap());
    let [verdict_sha256, receipt_sha256] = ["gate", "receipt"].map(|name| v[name]["sha256"].as_str().unwrap_or_default().to_owned());
    Gate { verdict_sha256, receipt_sha256 }
}

fn judged(list: &FileRef) -> Result<(Document, BTreeMap<String, String>), Vec<String>> {
    judge(list, &gate_of(list), Path::new(OUT), PROGRAM)
}

/// The verdict, which names the table of the files that were read and the list with the pointers.
fn passed(list: &FileRef) -> Document {
    let (d, beside) = judged(list).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!((&d.files_sha256, &d.list_sha256), (&sha(&beside[FILES]), &list.sha256));
    assert_eq!(d.list, FileRef { path: Path::new(OUT).join(WRITTEN_LIST), sha256: sha(&beside[WRITTEN_LIST]) });
    d
}

fn refused(list: &FileRef, about: &[&str]) {
    let why = judged(list).expect_err("must be refused").join("\n");
    for a in about {
        assert!(why.contains(a), "{a:?} is not named in: {why}");
    }
}

#[test]
fn a_run_whose_classes_passed_every_check_has_a_verdict() {
    let list = made("passes", &|_, _| {});
    let d = passed(&list);
    let text = serde_json::to_string(&d).unwrap();
    assert_eq!(Document::admit(text.as_bytes(), false).unwrap(), d);
    assert!(d.not_checked.is_empty() && d.checks.len() == CHECKS.len() && d.programs.len() == 10);
    let [gluon, quark, none] = ["G_G", "Q_Qbar_ghG", "B_G"].map(|id| &d.classes[id]);
    let sum = gluon.sum.as_ref().unwrap();
    assert_eq!((&gluon.graphs, sum.keys, sum.keys_zero, sum.equal_after_identities), (&BTreeMap::from([(1, 1), (2, 2)]), 2, 1, 3));
    assert_eq!((quark.ghost_number, &quark.graphs), (1, &BTreeMap::from([(2, 1)])));
    assert_eq!((&none.sum, none.proof.as_ref().unwrap()["route"].as_str(), none.graphs.len()), (&None, Some("charge"), 0));
}

/// Every file that was read stands in the table with its digest and the lines it was read for, by the numbers of
/// campaign A's verdict. The graph files of a class are one row.
#[test]
fn every_file_that_was_read_stands_in_the_table_with_its_line() {
    let list = made("files", &|_, _| {});
    let (_, beside) = judged(&list).unwrap();
    let dir = list.path.parent().unwrap();
    let mut rows = beside[FILES].lines();
    assert_eq!([rows.next(), Some(FILES_COLUMNS)], [Some("sha256\tlines\tpath"); 2]);
    let rows: BTreeMap<&str, (&str, &str)> = rows
        .map(|row| {
            let [sha256, lines, path] = row.split('\t').collect::<Vec<_>>()[..] else { panic!("{row}") };
            (path.strip_prefix(dir.to_str().unwrap()).unwrap().trim_start_matches('/'), (lines, sha256))
        })
        .collect();
    let mut want: BTreeMap<String, &str> = [
        ("list.json", "list"), ("rulings.json", "list"), ("review.json", "list"), ("plan.json", "plan"), ("gate.json", "2"), ("receipt.json", "2"), ("frozen.json", "2"),
        ("graph-check.json", "1"), ("closed-paths.json", "6"), ("lorentz_status.tsv", "6"), ("dropped-terms.json", "7"),
        ("required_second_runs.json", "7"),
    ].map(|(name, line)| (name.to_owned(), line)).into();
    for (id, _, n) in CLASSES {
        if n[0] + n[1] > 0 {
            want.extend(["record", "contraction", "sum"].map(|of| (format!("{of}/{id}.json"), "8")));
            want.insert(format!("dots/{id}"), "1");
        }
    }
    let lines: BTreeMap<String, &str> = rows.iter().map(|(path, (line, _))| ((*path).to_owned(), *line)).collect();
    assert_eq!(lines, want);
    let checked: Value = serde_json::from_slice(&fs::read(dir.join("graph-check.json")).unwrap()).unwrap();
    for (path, (_, sha256)) in rows {
        let digest = match path.strip_prefix("dots/") {
            Some(id) => checked["classes"][id]["graphs_sha256"].as_str().unwrap().to_owned(),
            None => sha(&fs::read_to_string(dir.join(path)).unwrap()),
        };
        assert_eq!(digest, sha256, "{path}");
    }
}

/// From the verdict to the closed paths of a class as in campaign A, by a digest at each step: `list` of the verdict,
/// `classes[X].closure` of the list, the pointer. Of two complete files the pointers name the one that was read. But
/// for the pointers the list is the one that was judged.
#[test]
fn the_pointers_name_the_closed_paths_that_were_read() {
    let two = |later: bool| {
        made(&format!("closures_{later}"), &|name, v| {
            if name == "list" && later {
                let first = PathBuf::from(v["checks"]["closed-paths"]["path"].as_str().unwrap());
                let second = first.with_file_name("later").join("closed-paths.json");
                fs::create_dir_all(second.parent().unwrap()).unwrap();
                fs::copy(first.with_file_name("lorentz_status.tsv"), second.with_file_name("lorentz_status.tsv")).unwrap();
                let text = fs::read_to_string(&first).unwrap() + "\n";
                fs::write(&second, &text).unwrap();
                v["checks"]["closed-paths"] = json!({"path": second, "sha256": sha(&text)});
            }
        })
    };
    let without_pointers = |text: &str| {
        let mut list: Value = serde_json::from_str(text).unwrap();
        let classes = list["classes"].as_object_mut().unwrap();
        let pointers: BTreeMap<String, Value> = classes.iter_mut().map(|(class, files)| (class.clone(), files.as_object_mut().unwrap().remove("closure").unwrap())).collect();
        (list, pointers)
    };
    for later in [false, true] {
        let list = two(later);
        let d = passed(&list);
        let (_, beside) = judged(&list).unwrap();
        let (same, pointers) = without_pointers(&beside[WRITTEN_LIST]);
        assert_eq!(same, serde_json::from_slice::<Value>(&fs::read(&list.path).unwrap()).unwrap());
        assert_eq!((pointers.keys().map(String::as_str).collect::<Vec<_>>(), beside.len()), (vec!["G_G", "Q_Qbar_ghG"], 4));
        for (class, of) in &pointers {
            let name = Path::new(of["path"].as_str().unwrap()).strip_prefix(OUT).unwrap().to_str().unwrap();
            assert_eq!((name, &of["sha256"]), (format!("closure/{class}.json").as_str(), &json!(sha(&beside[name]))));
            let pointer: Value = serde_json::from_str(&beside[name]).unwrap();
            let path = list.path.with_file_name(if later { "later/closed-paths.json" } else { "closed-paths.json" });
            assert_eq!(pointer, json!({"schema": CLOSURE_POINTER_SCHEMA, "class": class, "path": path, "sha256": d.checks["closed-paths"]}));
        }
    }
    let without = made("closures_none", &|name, v| if name == "list" { v["checks"]["closed-paths"] = Value::Null });
    let (_, beside) = judged(&without).unwrap();
    assert_eq!((beside.len(), &without_pointers(&beside[WRITTEN_LIST]).1["G_G"]), (2, &Value::Null));
    // the pointers are this program's
    let given = made("closures_given", &|name, v| if name == "list" { v["classes"]["G_G"]["closure"] = json!({"path": "x", "sha256": "x"}) });
    refused(&given, &["G_G: a pointer to closed paths in the list that is judged"]);
}

/// The dropped terms rest on four programs and on a pinned list of second runs.
#[test]
fn the_programs_and_the_second_runs_of_the_dropped_terms_are_those_of_the_rulings() {
    let without = |file: &'static str, member: &'static str| {
        made(&format!("without_{file}_{member}"), &move |name: &str, v: &mut Value| if name == file { drop(v.as_object_mut().unwrap().remove(member).unwrap()) })
    };
    refused(&without("dropped-terms", "programs"), &["the dropped terms do not name their programs"]);
    refused(&without("dropped-terms", "second_runs"), &["the dropped terms do not name the list of second runs"]);
    refused(&without("rulings", "second_runs"), &["the rulings pin no list of second runs"]);
    for program in DROPPED_PROGRAMS {
        let not_named = made("a_program_less", &|name, v| if name == "dropped-terms" { drop(v["programs"].as_object_mut().unwrap().remove(program)) });
        refused(&not_named, &["the programs of the dropped terms"]);
        let not_ruled = made("a_program_not_ruled", &|name, v| if name == "rulings" { drop(v["programs"].as_object_mut().unwrap().remove(program)) });
        refused(&not_ruled, &[&format!("no program {program} with a review")]);
        let another = made("another_program", &|name, v| if name == "dropped-terms" { v["programs"][program] = json!("0".repeat(64)) });
        refused(&another, &[&format!("the program {program}")]);
    }
    // the answers were read by another program than the one they name
    let reader = made("another_reader", &|name, v| match name {
        "dropped-terms" => v["program_sha256"] = json!(sha("another reader")),
        "rulings" => v["programs"]["dropped-terms"]["sha256"] = json!(sha("another reader")),
        _ => {}
    });
    refused(&reader, &["the program that read the answers"]);
    // the pinned list itself has another content than the rulings say
    let list = made("second_runs_changed", &|_, _| {});
    fs::write(list.path.with_file_name("required_second_runs.json"), "other graphs").unwrap();
    refused(&list, &["the list of second runs"]);
    let closed = made("closed_paths_with_programs", &|name, v| if name == "closed-paths" { v["programs"] = json!({"wz2": sha("wz2")}) });
    refused(&closed, &["of the dropped terms only"]);
}

/// The table of the closed paths is the one that their file names.
#[test]
fn another_table_of_the_closed_paths_is_refused() {
    let list = made("closed_paths_table", &|_, _| {});
    fs::write(list.path.with_file_name("lorentz_status.tsv"), "another").unwrap();
    refused(&list, &["the table of the closed paths"]);
    let none = made("no_closed_paths_table", &|name, v| if name == "closed-paths" { drop(v.as_object_mut().unwrap().remove("table_sha256")) });
    refused(&none, &["the closed paths name no table"]);
}

#[test]
fn a_missing_check_is_named_and_makes_a_trial() {
    for (missing, _) in CHECKS {
        let list = made(&format!("without_{missing}"), &|name, v| {
            if name == "list" {
                v["checks"][missing] = Value::Null;
            }
        });
        let d = passed(&list);
        assert_eq!(d.not_checked, BTreeSet::from([missing.to_owned()]));
        assert!(!d.programs.contains_key(missing));
        let text = serde_json::to_string(&d).unwrap();
        let e = Document::admit(text.as_bytes(), false).unwrap_err();
        assert!(e.starts_with(RUN_CLASS_VERDICT_TRIAL) && e.contains(missing), "{e}");
        assert_eq!(Document::admit(text.as_bytes(), true).unwrap(), d);
    }
    // a list that does not say that it is missing
    refused(&made("not_named", &|name, v| if name == "list" { drop(v["checks"].as_object_mut().unwrap().remove("closed-paths")) }), &["the checks of the list"]);
}

/// A run of a selection of the plan's classes. Every class that was left out is named, or there is no verdict.
#[test]
fn a_run_of_a_selection_is_a_trial_with_the_other_classes_named() {
    let left_out = "Q_Qbar_ghG";
    let of = |not_run: Value| move |name: &str, v: &mut Value| match name {
        "gate" => v["classes"].as_array_mut().unwrap().retain(|c| c["id"] != left_out),
        "list" => {
            v["classes"].as_object_mut().unwrap().remove(left_out).unwrap();
            v["not_run"] = not_run.clone();
        }
        "receipt" => v["kind"] = json!(if not_run == json!([]) { "campaign" } else { "trial" }),
        "graph-check" | "dropped-terms" | "closed-paths" => drop(v["classes"].as_object_mut().unwrap().remove(left_out).unwrap()),
        _ => {}
    };
    let d = passed(&made("selection", &of(json!([left_out]))));
    assert_eq!((d.not_run.iter().map(String::as_str).collect::<Vec<_>>(), d.classes.len()), (vec![left_out], 2));
    let text = serde_json::to_string(&d).unwrap();
    let e = Document::admit(text.as_bytes(), false).unwrap_err();
    assert!(e.starts_with(RUN_CLASS_VERDICT_TRIAL) && e.contains(left_out), "{e}");
    assert_eq!(Document::admit(text.as_bytes(), true).unwrap(), d);
    refused(&made("selection_not_named", &of(json!([]))), &["the classes with a record of the gate", left_out]);
    refused(&made("selection_other", &of(json!([left_out, "W_W"]))), &["W_W is named as not run"]);
    // a class that was run is not named as left out
    let too_much = |name: &str, v: &mut Value| match name {
        "list" => v["not_run"] = json!([left_out]),
        "receipt" => v["kind"] = json!("trial"),
        _ => {}
    };
    refused(&made("selection_too_much", &too_much), &[left_out]);
    // the gate of a campaign for a selection
    let campaign = |name: &str, v: &mut Value| if name == "receipt" { v["kind"] = json!("campaign") } else { of(json!([left_out]))(name, v) };
    refused(&made("selection_as_campaign", &campaign), &["form, kind and verdict of the gate's receipt"]);
}

/// The documents of a trial have the form of those of a full run. They, and a whole trial with every digest right,
/// are refused where the caller names the gate of another run.
#[test]
fn the_documents_of_a_trial_are_refused() {
    for (file, of, about) in
        [("contraction/G_G", contraction_check(), "G_G: the check of the contraction"), ("sum/G_G", sum_check(), "G_G: the check of the sum")]
    {
        // as it was written, named for this class; then with everything of this run but the run itself
        let whole = made("trial_document", &|name, v| if name == file { *v = with_own(of.clone(), json!({"class": "G_G"})) });
        refused(&whole, &["G_G: "]);
        refused(&made("trial_run", &|name, v| if name == file { v["run"] = trial() }), &[about]);
    }
    let both = made("trial_both", &|name, v| if ["contraction/G_G", "sum/G_G"].contains(&name) { v["run"] = trial() });
    refused(&both, &["G_G: the check of the contraction"]);

    let production = made("production", &|_, _| {});
    let gate = gate_of(&production);
    passed(&production);
    let another = [("gate", "/attempt", json!("2")), ("receipt", "/utc", json!("later"))].map(|(file, at, value)| {
        made(&format!("another_{file}"), &move |name: &str, v: &mut Value| if name == file { *v.pointer_mut(at).unwrap() = value.clone() })
    });
    for list in another {
        passed(&list);
        let why = judge(&list, &gate, Path::new(OUT), PROGRAM).unwrap_err().join("\n");
        assert!(why.contains("the gate of the list, and the one that the caller names"), "{why}");
    }
}

/// The contraction and its check are two programs, or one, and the rulings name both.
#[test]
fn the_programs_of_the_contraction_and_of_its_check_are_those_of_the_rulings() {
    let every = |name: &str| name.starts_with("contraction/");
    // one program for both
    let one = made("one_program", &|name, v| match name {
        "rulings" => {
            v["programs"]["check"]["commit"] = json!(commit("contraction"));
            v["programs"]["check"]["sha256"] = json!(sha("contraction"));
        }
        _ if every(name) => v["program_sha256"] = json!(sha("contraction")),
        _ => {}
    });
    passed(&one);
    // the run was contracted by a program that the rulings do not name
    let of_run = |name: &str, v: &mut Value| match name {
        "frozen" => v["contraction_tool_sha256"] = json!(sha("a third program")),
        _ if v["run"]["contraction_sha256"].is_string() => v["run"]["contraction_sha256"] = json!(sha("a third program")),
        _ => {}
    };
    refused(&made("contracted_by_another", &of_run), &["the program contraction"]);
    // the two entries exchanged
    let in_rulings = |name: &str, v: &mut Value| {
        if name == "rulings" {
            let old = v["programs"]["contraction"].take();
            v["programs"]["contraction"] = v["programs"]["check"].take();
            v["programs"]["check"] = old;
        }
    };
    refused(&made("exchanged", &in_rulings), &["the program contraction"]);
    // an older checker: the program that contracted, or one that nobody names
    for older in ["contraction", "an older checker"] {
        let list = made("older_checker", &|name, v| if every(name) { v["program_sha256"] = json!(sha(older)) });
        refused(&list, &["G_G: the program check", "Q_Qbar_ghG: the program check"]);
    }
}

/// One changed member of one document; every digest that states the document is that of the changed one.
#[test]
fn one_planted_difference_of_each_kind_is_refused() {
    let other = json!("0".repeat(64));
    let standard: Vec<u64> = PrimeSequence::standard().take(1).map(|f: PrimeField| f.p()).chain(own_primes().into_iter().take(1)).collect();
    let plants: Vec<(&str, &str, Value, &str)> = vec![
        // the run
        ("gate", "/plan_sha256", other.clone(), "plan_sha256"),
        ("gate", "/frozen_sha256", other.clone(), "the frozen identity"),
        ("frozen", "/engine_sha256", other.clone(), "the run"),
        ("rulings", "/run/gate_verdict_sha256", other.clone(), "the gate's verdict"),
        ("rulings", "/order", json!(2), "order and stages of the plan"),
        ("rulings", "/stage_scope", json!("full"), "order and stages of the plan"),
        ("rulings", "/programs/sumcheck/reviews", json!([]), "no program sumcheck with a review"),
        ("rulings", "/programs/contraction/sha256", other.clone(), "the program contraction"),
        ("rulings", "/programs/check/reviews", json!([]), "no program check with a review"),
        ("contraction/G_G", "/program_sha256", other.clone(), "G_G: the program check"),
        ("rulings", "/value_tables/4", other.clone(), "the tables of values"),
        ("rulings", "/value_tables", json!({"1": other, "2": other, "3": other}), "the numbers of generations in the rulings"),
        // the class record
        ("record/G_G", "/graphs/0/loops", json!(2), "G_G: the graphs of the class record"),
        ("record/G_G", "/graphs/1/id", json!("G_G-0000000000000000"), "G_G: the graphs of the class record"),
        ("record/G_G", "/keys_zero_in_sum", json!([]), "G_G: the keys of both checks"),
        ("sum/G_G", "/erased_groups/entries", json!(1), "G_G: the groups that were taken out"),
        // the receipt of the gate
        ("receipt", "/verdict_sha256", other.clone(), "form, kind and verdict of the gate's receipt"),
        ("receipt", "/kind", json!("trial"), "form, kind and verdict of the gate's receipt"),
        ("receipt", "/format", json!("gamma5.run-b-gate-receipt/2"), "form, kind and verdict of the gate's receipt"),
        ("list", "/receipt/sha256", other.clone(), "the gate's receipt"),
        // the check of the contraction
        ("contraction/G_G", "/class", json!("Q_Qbar_ghG"), "G_G: the check of the contraction"),
        ("contraction/G_G", "/run/plan_sha256", other.clone(), "G_G: the check of the contraction"),
        ("contraction/G_G", "/run/gate_verdict_sha256", other.clone(), "G_G: the check of the contraction"),
        ("contraction/G_G", "/class_record_sha256", other.clone(), "G_G: the check of the contraction"),
        ("contraction/G_G", "/lines/0/sha256", other.clone(), "G_G: the lines"),
        ("contraction/G_G", "/graphs", json!(2), "G_G: the graphs of both checks"),
        ("contraction/G_G", "/keys", json!(1), "G_G: the keys of both checks"),
        ("contraction/G_G", "/mismatches", json!(1), "G_G: the mismatches"),
        ("contraction/G_G", "/not_contracted", json!(["G_G-0000000000000000"]), "G_G: the mismatches"),
        ("contraction/G_G", "/primes", json!(standard), "two primes are needed"),
        ("contraction/G_G", "/primes", json!([own_primes()[0], own_primes()[0]]), "two primes are needed"),
        ("contraction/G_G", "/value_tables/3/n_g", json!(3), "the tables of values"),
        ("contraction/G_G", "/value_tables", json!([]), "the tables of values"),
        ("contraction/G_G", "/raw_digests_computed", json!(true), "G_G: whether the check of the contraction made the digests"),
        ("contraction/G_G", "/schema", json!("gamma5.contraction-check/3"), "gamma5.contraction-check/3"),
        ("contraction/G_G", "/records_sha256", other.clone(), "G_G: the raw records"),
        // the check of the sum
        ("sum/G_G", "/run/engine_sha256", other.clone(), "G_G: the check of the sum"),
        // a trial's sums do not say that they are: the gate's verdict in them does
        ("sum/G_G", "/run/gate_verdict_sha256", other.clone(), "G_G: the check of the sum"),
        ("sum/G_G", "/class_record_sha256", other.clone(), "G_G: the check of the sum"),
        ("sum/G_G", "/lines/1/graphs", json!(1), "G_G: the lines"),
        ("sum/G_G", "/mismatches", json!(2), "G_G: the mismatches"),
        ("sum/G_G", "/program_sha256", other.clone(), "the program sumcheck"),
        ("sum/G_G", "/schema", json!("gamma5.class-sum-check/2"), "gamma5.class-sum-check/2"),
        // the readings of the raw records
        ("dropped-terms", "/findings_total", json!(1), "the findings of dropped-terms"),
        ("dropped-terms", "/classes/G_G/findings", json!(1), "G_G: graphs, raw records and findings of dropped-terms"),
        ("dropped-terms", "/classes/G_G/open", json!(1), "G_G: what dropped-terms left open"),
        ("dropped-terms", "/classes/G_G/open", Value::Null, "G_G: what dropped-terms left open"),
        ("dropped-terms", "/classes/G_G/dropped_sha256", Value::Null, "G_G: what dropped-terms left open"),
        ("dropped-terms", "/second_runs/rule_sha256", other.clone(), "rule and list of the second runs"),
        ("dropped-terms", "/second_runs/required_sha256", other.clone(), "rule and list of the second runs"),
        ("rulings", "/second_runs/rule_sha256", other.clone(), "rule and list of the second runs"),
        ("closed-paths", "/classes/G_G/records_sha256", other.clone(), "G_G: graphs, raw records and findings of closed-paths"),
        ("closed-paths", "/run/gate_verdict_sha256", other.clone(), "the run of closed-paths"),
        // the closed paths of a trial are a document of another schema: whole and without a finding, they are still refused
        ("closed-paths", "/schema", json!("gamma5.run-closed-paths-of-a-trial/1"), "gamma5.run-closed-paths-of-a-trial/1"),
        // the check of the graphs
        ("graph-check", "/verdict", json!("refused"), "the graph check"),
        ("graph-check", "/findings_total", json!(1), "the graph check"),
        ("graph-check", "/conditions/V10", json!("not_run"), "the conditions of the graph check"),
        ("graph-check", "/planted/V3", json!([2, 1]), "the planted cases"),
        ("graph-check", "/planted/D0", json!([0, 0]), "the planted cases"),
        ("graph-check", "/conditions/V11", json!("not_run"), "the conditions of the graph check"),
        ("graph-check", "/planted/V11", json!([0, 0]), "the planted cases"),
        ("graph-check", "/planted/V11", json!([3, 2]), "the planted cases"),
        ("graph-check", "/order", json!(2), "order and cut of the graph check"),
        ("graph-check", "/graphs_file_sha256", other.clone(), "the table of the graph files"),
        ("frozen", "/checked_graphs_sha256", other.clone(), "the table of the graph files"),
        ("frozen", "/checked_graphs_sha256", Value::Null, "no checked_graphs_sha256 is stated"),
        ("graph-check", "/plan_sha256", other.clone(), "model and plan of the graph check"),
        ("graph-check", "/classes/B_G/graphs", json!(1), "B_G: ghost number and graphs in the graph check"),
        ("graph-check", "/classes/G_G/by_loops", json!({"1": 2, "2": 1}), "G_G: ghost number and graphs in the graph check"),
        ("graph-check", "/classes/Q_Qbar_ghG/ghost_number", json!(0), "Q_Qbar_ghG: ghost number and graphs"),
        ("graph-check", "/classes/G_G/graphs_sha256", other.clone(), "G_G: the graph files"),
        // the list
        ("list", "/classes/G_G/sum_check/sha256", other.clone(), "G_G: "),
        ("list", "/plan/sha256", other, "the plan"),
    ];
    for (n, (file, at, value, about)) in plants.into_iter().enumerate() {
        let list = made(&format!("plant_{n}"), &|name, v| {
            if name == file {
                *v.pointer_mut(at).unwrap_or_else(|| panic!("{file} {at}")) = value.clone();
            }
        });
        refused(&list, &[about]);
    }
    // another record than the gate's
    let list = made("another_record", &|name, v| if name == "gate" { v["classes"][0]["class_record_sha256"] = json!("0".repeat(64)) });
    refused(&list, &["G_G: the class record"]);
    // a class that one file lacks
    for file in ["dropped-terms", "closed-paths", "graph-check", "list"] {
        let list = made(&format!("less_{file}"), &|name, v| if name == file { drop(v["classes"].as_object_mut().unwrap().remove("Q_Qbar_ghG")) });
        refused(&list, &["Q_Qbar_ghG"]);
    }
    // an empty class without a proof: the plan is not complete then, or says nothing of why
    let list = made("no_proof", &|name, v| if name == "plan" { v["groups"][2]["proof"] = Value::Null });
    refused(&list, &["groups[2]"]);
}

/// The conditions of the graph check are these and no others.
#[test]
fn a_graph_check_with_a_condition_less_or_more_is_refused() {
    let [conditions, planted] = ["the conditions of the graph check", "the planted cases of the graph check"];
    for (n, (members, about)) in [(&["conditions", "planted"][..], conditions), (&["conditions"], conditions), (&["planted"], planted)].into_iter().enumerate() {
        let of = |name: &str, change: &dyn Fn(&mut serde_json::Map<String, Value>, &str)| {
            made(&format!("{name}_{n}"), &|name, v| {
                if name == "graph-check" {
                    members.iter().for_each(|m| change(v[*m].as_object_mut().unwrap(), m));
                }
            })
        };
        refused(&of("without_v11", &|map, _| drop(map.remove("V11").unwrap())), &[about]);
        let more = |map: &mut serde_json::Map<String, Value>, m: &str| drop(map.insert("V12".into(), if m == "planted" { json!([1, 1]) } else { json!("holds") }));
        refused(&of("with_v12", &more), &[about]);
    }
}

/// For a run nothing checks a second time what the contraction took out, so no class record may name such a group.
#[test]
fn a_class_record_with_a_group_that_was_taken_out_is_refused() {
    let with = |name: &str, groups: Value, counted: Value| {
        made(name, &|name, v| match name {
            "record/G_G" => v["header"]["erased_groups"] = groups.clone(),
            "sum/G_G" => v["erased_groups"] = counted.clone(),
            _ => {}
        })
    };
    let group = "G_G-0000000000000001/record/(0,0)/identified/0123456789abcdef";
    let both = json!([{"group": group, "terms_sha256": sha("terms"), "deciders": {"exact_reduction": "zero", "second_decider": "zero"},
        "identity": {"side_file_sha256": sha("side file")}}]);
    // both deciders say zero, and the check of the sum counts it too
    refused(&with("taken_out", both, json!({"entries": 1, "with_gate": 0, "side_files": [{"entries": 1, "sha256": sha("side file")}]})), &["G_G: the contraction took out 1", group]);
    passed(&with("none_taken_out", json!([]), json!({"entries": 0, "with_gate": 0, "side_files": []})));
}

/// A verdict of the gate without its receipt does not count.
#[test]
fn a_gate_without_its_receipt_is_refused() {
    let unnamed = made("receipt_unnamed", &|name, v| if name == "list" { drop(v.as_object_mut().unwrap().remove("receipt").unwrap()) });
    refused(&unnamed, &["the list", "receipt"]);
    let gone = made("receipt_gone", &|_, _| {});
    fs::remove_file(gone.path.with_file_name("receipt.json")).unwrap();
    refused(&gone, &["the gate's receipt"]);
}

/// The graph files are read again: one that was changed, that is missing or that came after the check is seen.
#[test]
fn graph_files_that_are_not_the_checked_ones_are_refused() {
    let list = made("dots", &|_, _| {});
    let dots = list.path.with_file_name("dots").join("G_G");
    let one = dots.join("G_G-0000000000000001.dot");
    let good = fs::read(&one).unwrap();
    fs::write(&one, "digraph other").unwrap();
    refused(&list, &["G_G: the graph files"]);
    fs::remove_file(&one).unwrap();
    refused(&list, &["G_G", "2 graph files, not those of the 3 graphs"]);
    fs::write(&one, &good).unwrap();
    passed(&list);
    let more = dots.join("G_G-00000000000000ff.dot");
    fs::write(&more, "digraph more").unwrap();
    refused(&list, &["4 graph files"]);
    fs::remove_file(&more).unwrap();
    fs::write(dots.join("notes.txt"), "").unwrap();
    refused(&list, &["is no graph file"]);
}

#[test]
fn an_edited_verdict_is_refused_by_its_reader() {
    let d = passed(&made("edited", &|_, _| {}));
    let good = serde_json::to_value(&d).unwrap();
    let changes: [(&str, &dyn Fn(&mut Value)); 8] = [
        ("files_sha256", &|v| drop(v.as_object_mut().unwrap().remove("files_sha256"))),
        ("list", &|v| drop(v.as_object_mut().unwrap().remove("list"))),
        ("G_G was run and was not", &|v| v["not_run"] = json!(["G_G"])),
        ("of the form", &|v| v["schema"] = json!("gamma5.class-verdict/2")),
        ("of the checks it names", &|v| drop(v["checks"].as_object_mut().unwrap().remove("graph-check"))),
        ("G_G has not a sum", &|v| v["classes"]["G_G"]["sum"] = Value::Null),
        ("B_G has not a sum", &|v| v["classes"]["B_G"]["proof"] = Value::Null),
        ("passed", &|v| v["passed"] = json!(true)),
    ];
    for (about, change) in changes {
        let mut v = good.clone();
        change(&mut v);
        let e = Document::admit(v.to_string().as_bytes(), true).unwrap_err();
        assert!(e.starts_with(RUN_CLASS_VERDICT_MALFORMED) && e.contains(about), "{e}");
    }
}
