//! Which contracted lines a class sum takes (`gammaloop_api::commands::contract_networks::class_sum`), on the line of a
//! one-loop graph of G_G (`fixtures/class_sum_members/PROVENANCE.md`; every sha256 checked before reading).
//!
//! The same line as an engine without the check would leave it, with a logarithm and an auxiliary mass in its poles. The
//! sum refuses it: alone, as the repair of a graph that another file names as refused, with its flags cleared, and beside
//! a line that would cancel it. The line itself is summed.
//!
//! A sum takes the graphs it is told, each once, and knows of every contracted file which graphs it does not hold: the
//! lists of refusals and of expected graphs that are missing, short or contradict the files are refused.
//!
//! The retained and erased groups of a line are of its own graph: two lines that hold each other's are refused, where the
//! list of both would name every group once.
//!
//! A row label in the text of an erased group enters no sum: the values are those of the lines without the groups.

use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::group_graphs::sha256_hex;
use gammaloop_api::commands::contract_networks::erasure::second_decider_sha256;
use gammaloop_api::commands::contract_networks::{
    ClassSum, ClassSumInputs, Expected, REFUSED_SCHEMA, class_sum, refused_list,
};
use serde_json::{Value, json};

mod sample_class;

const G: &str = "G_G-16bb3fe864d081ad";
/// A second graph of the class, a copy of [`G`].
const OTHER: &str = "G_G-0000000000000000";
/// The fixtures: the file, its place, the sha256 of its bytes.
const FILES: [(&str, &str, &str); 3] = [
    ("class_sum_parts/model.json.gz", "model.json", "1d60ac401bbd49990a6808a0b1732f500675c0e6178c919ee82d086c7ee0a3bc"),
    ("class_sum_members/line.jsonl", "line.jsonl", "3c3f018ac86cec6684ed4d2d8b4dfde4cb64c69d57b8e5508e949471f683afb2"),
    ("class_sum_members/graph.dot", "dots/graph.dot", "0590b68c1c01f061fa7b5fc9da4a9e18de1e77c32a038cb41e85235addb1a15f"),
];

fn write(path: &Path, text: impl AsRef<[u8]>) {
    std::fs::create_dir_all(path.parent().expect("a folder")).expect("created");
    std::fs::write(path, text).expect("written");
}

fn read(path: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(path).expect("read")).expect("one line of JSON")
}

/// The class G_G: the graph of the fixture, and copies of it under other names.
struct Class {
    dir: tempfile::TempDir,
}

impl Class {
    fn new() -> Self {
        gammalooprs::initialisation::test_initialise().expect("the engine");
        let dir = tempfile::tempdir().expect("a folder");
        for (name, place, sha256) in FILES {
            let mut bytes = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)).expect("the fixture");
            if name.ends_with(".gz") {
                let packed = std::mem::take(&mut bytes);
                flate2::read::GzDecoder::new(packed.as_slice()).read_to_end(&mut bytes).expect("gzip");
            }
            assert_eq!(sha256_hex(&bytes), sha256, "{name}: the bytes of the provenance");
            write(&dir.path().join(place), bytes);
        }
        let at = |name: &str| dir.path().join(name);
        sample_class::networks_of_dots(&at("model.json"), "G_G", &at("dots"), at("networks"));
        Class { dir }
    }

    /// The contracted line of [`G`].
    fn line(&self) -> Value {
        read(&self.path("line.jsonl"))
    }

    /// The line as an engine without the check would leave it: every pole once more, times a logarithm of the auxiliary
    /// mass, and the flags that say so.
    fn with_a_logarithm(&self) -> Value {
        let mut line = self.line();
        for key in line["keys"].as_array_mut().expect("keys") {
            assert_ne!(key["k"], 0, "a pole");
            for value in key["by_invariant"].as_array_mut().expect("values") {
                let text = value["value"].as_str().expect("a value");
                value["value"] = json!(format!("{text}+({text})*log(gammalooprs::{{}}::mUV^(-2))"));
            }
        }
        for flag in ["logarithm", "auxiliary_mass"] {
            line["checks"][flag] = json!(true);
        }
        line
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    /// A folder of networks in which the class has the graphs `graphs`, each with the network of [`G`].
    fn networks(&self, name: &str, graphs: &[&str]) -> PathBuf {
        sample_class::class_of(&self.path("networks"), "G_G", self.path(name), graphs)
    }

    /// A contracted file with the lines `lines` and the list of refusals `refused`.
    fn contracted(&self, name: &str, lines: &[&Value], refused: &[Value]) -> PathBuf {
        let path = self.path(name);
        write(&path, lines.iter().map(|line| format!("{line}\n")).collect::<String>());
        write(&refused_list(&path), refused.iter().map(|line| format!("{line}\n")).collect::<String>());
        path
    }

    /// The sum of the lines in the files `contracted`, all of the engine that wrote the line `engine`, for the graphs
    /// `graphs`.
    fn sum(&self, networks: PathBuf, engine: &Value, contracted: Vec<PathBuf>, graphs: &[&str]) -> eyre::Result<ClassSum> {
        class_sum(&self.inputs(networks, engine, contracted, sample_class::named(self.path("graphs"), graphs)))
    }

    fn inputs(&self, networks: PathBuf, engine: &Value, contracted: Vec<PathBuf>, expected: Expected) -> ClassSumInputs {
        ClassSumInputs {
            model: self.path("model.json"),
            class: "G_G".into(),
            order: 1,
            contracted,
            networks,
            engine_commit: engine["gammaloop_id"].as_str().expect("the engine's build").into(),
            tool_commit: feynkit_renorm::build_identity::build_commit().to_owned(),
            row_form: Some("exact_rank".into()),
            out: self.path("class.json"),
            chunk: false,
            expected,
        }
    }
}

fn refused(outcome: eyre::Result<ClassSum>, name: &str) {
    let why = format!("{:#}", outcome.expect_err(name));
    eprintln!("EVIDENCE {name}: {why}");
    assert!(why.contains(&format!("REFUSED [{name}] ")), "not {name}: {why}");
}

/// The line of [`G`] in a list of refusals.
fn refusal() -> Value {
    json!({"schema": REFUSED_SCHEMA, "class": "G_G", "graph": G, "name": "flagged_pole_key", "detail": "(0, 1)",
        "raw_line_sha256": null})
}

#[test]
fn a_logarithm_in_a_pole_is_never_summed() {
    let class = Class::new();
    let one = class.networks("one", &[G]);
    let (old, new) = (class.with_a_logarithm(), class.line());
    let good = class.contracted("good.jsonl", &[&new], &[]);
    let good = class.sum(one.clone(), &new, vec![good], &[G]).expect("the line without a logarithm");
    assert_eq!((good.graphs.len(), good.keys.len()), (1, 1));

    assert!(old["checks"]["logarithm"] == true && old["checks"]["auxiliary_mass"] == true);
    let mut cleared = old.clone();
    for flag in ["logarithm", "auxiliary_mass"] {
        cleared["checks"][flag] = json!(false);
    }
    // a file without the graph, and the list that names it
    let without = class.contracted("without.jsonl", &[], &[refusal()]);
    for (file, line, name) in [("raised.jsonl", &old, "UncleanLine"), ("cleared.jsonl", &cleared, "flagged_pole_key")] {
        let file = class.contracted(file, &[line], &[]);
        refused(class.sum(one.clone(), &old, vec![file.clone()], &[G]), name);
        refused(class.sum(one.clone(), &old, vec![without.clone(), file], &[G]), name);
    }
    // a second graph with the opposite values: every key would vanish in the sum
    let mut opposite = cleared.clone();
    opposite["id"] = json!(OTHER);
    for key in opposite["keys"].as_array_mut().expect("keys") {
        for value in key["by_invariant"].as_array_mut().expect("values") {
            value["value"] = json!(format!("-({})", value["value"].as_str().expect("a value")));
        }
    }
    let both = class.contracted("both.jsonl", &[&cleared, &opposite], &[]);
    refused(class.sum(class.networks("two", &[G, OTHER]), &old, vec![both], &[G, OTHER]), "flagged_pole_key");
}

#[test]
fn a_file_without_its_whole_list_of_refusals_is_refused() {
    let class = Class::new();
    let one = class.networks("one", &[G]);
    let mut new = class.line();
    let raw = "1".repeat(64);
    new["contraction"]["raw_line_sha256"] = json!(raw);
    let good = class.contracted("good.jsonl", &[&new], &[]);
    let sum = |files: &[&PathBuf]| class.sum(one.clone(), &new, files.iter().map(|file| (*file).clone()).collect(), &[G]);
    sum(&[&good]).expect("one file, nothing refused");

    // no list: beside a line, and beside no line at all
    for (name, lines) in [("alone.jsonl", vec![&new]), ("nothing.jsonl", vec![])] {
        let file = class.contracted(name, &lines, &[]);
        std::fs::remove_file(refused_list(&file)).expect("removed");
        refused(if lines.is_empty() { sum(&[&good, &file]) } else { sum(&[&file]) }, "NoListOfRefusals");
    }
    // the graph both contracted and refused in one file; refused twice
    refused(sum(&[&class.contracted("both.jsonl", &[&new], &[refusal()])]), "ContractedAndRefused");
    refused(sum(&[&good, &class.contracted("twice.jsonl", &[], &[refusal(), refusal()])]), "RefusedTwice");
    // a line of another class, of the form before this one, without a member of this one, or with one more
    let edited = |change: &dyn Fn(&mut Value)| {
        let mut line = refusal();
        change(&mut line);
        sum(&[&good, &class.contracted("edited.jsonl", &[], &[line])])
    };
    refused(edited(&|l| l["class"] = json!("G_gh_G")), "RefusalLine");
    refused(edited(&|l| l["schema"] = json!("gamma5.multiplet.contraction_refused/1")), "RefusalLine");
    refused(edited(&|l| drop(l.as_object_mut().expect("it").remove("raw_line_sha256"))), "RefusalLine");
    refused(edited(&|l| l["another"] = json!(1)), "RefusalLine");
    // a repair is the contraction of the record that was refused, or of any when there was none; in another file, and once
    edited(&|_| {}).expect("the repair of a graph that had no record");
    edited(&|l| l["raw_line_sha256"] = json!(raw)).expect("the repair of the same record");
    refused(edited(&|l| l["raw_line_sha256"] = json!("2".repeat(64))), "RepairOfAnotherRecord");
    refused(edited(&|l| l["graph"] = json!(OTHER)), "IncompleteContraction");
    let again = class.contracted("again.jsonl", &[&new], &[]);
    let why = sum(&[&good, &again]).expect_err("contracted twice").to_string();
    assert!(why.contains("two contracted records"), "{why}");
}

#[test]
fn a_sum_takes_the_graphs_it_is_told_each_once() {
    let class = Class::new();
    let two = class.networks("two", &[G, OTHER]);
    let new = class.line();
    let mut copy = new.clone();
    copy["id"] = json!(OTHER);
    let (first, second) = (class.contracted("first.jsonl", &[&new], &[]), class.contracted("second.jsonl", &[&copy], &[]));
    let sum = |files: &[&PathBuf], graphs: &[&str]| {
        class.sum(two.clone(), &new, files.iter().map(|file| (*file).clone()).collect(), graphs)
    };
    assert_eq!(sum(&[&first, &second], &[G, OTHER]).expect("the class").graphs.len(), 2);
    // a file that was left out, a file too many, and a list that is itself short of the class
    refused(sum(&[&first], &[G, OTHER]), "GraphNotSummed");
    refused(sum(&[&first, &second], &[G]), "GraphNotExpected");
    refused(sum(&[&first], &[G]), "IncompleteClassRoster");
    // a list without a graph, with one twice, of another class, with an empty line
    for graphs in [&[][..], &[G, OTHER, G], &["G_gh_G-0000000000000000"], &[G, ""]] {
        refused(sum(&[&first, &second], graphs), "ExpectedGraphs");
    }
    // the sum over a part is one of the graphs it is told too, and says that it is a part
    let part = |files: Vec<PathBuf>, graphs: &[&str]| {
        let expected = sample_class::named(class.path("graphs"), graphs);
        class_sum(&ClassSumInputs { chunk: true, ..class.inputs(two.clone(), &new, files, expected) })
    };
    refused(part(vec![first.clone()], &[G, OTHER]), "GraphNotSummed");
    let probe = part(vec![first], &[G]).expect("a part").to_json();
    assert_eq!(probe["header"]["constant"], "partial");
}

#[test]
fn a_line_resolves_its_own_groups_and_no_others() {
    let class = Class::new();
    let two = class.networks("two", &[G, OTHER]);
    let new = class.line();
    let terms = "x*log(y)";
    let sha256 = sha256_hex(terms.as_bytes());
    // the group of the record of `graph`, as a line retains it and as it states its erasure by both deciders
    let retained = |graph: &str| {
        json!({"graph": graph, "r": 0, "k": 0, "mass_state": "identified", "factor": "log(y)", "terms": terms,
            "reader_outcome": "zero"})
    };
    let erased = |graph: &str, location: &str| {
        json!({"group": format!("{graph}/{location}/(0,0)/identified/{}", &sha256[..16]), "terms_sha256": sha256,
            "deciders": {"exact_reduction": "zero", "second_decider": "zero"},
            "identity": {"engine_commit": new["gammaloop_id"], "contraction_tool_commit": new["contraction"]["tool_commit"],
                "second_decider_sha256": second_decider_sha256(), "side_file_sha256": "4".repeat(64)}})
    };
    let line = |id: &str, own: Vec<Value>, erased: Vec<Value>| {
        let mut line = new.clone();
        line["id"] = json!(id);
        line["constant_flagged_groups"] = json!(if own.is_empty() { "no_flagged_group" } else { "flagged_all_resolved" });
        line["retained_constant_groups"] = json!(own);
        line["erased_groups"] = json!(erased);
        line
    };
    let sum = |first: Value, second: Value| {
        let both = class.contracted("both.jsonl", &[&first, &second], &[]);
        class.sum(two.clone(), &new, vec![both], &[G, OTHER])
    };
    let of_itself = |id: &str| line(id, vec![retained(id)], vec![erased(id, "record")]);
    let joined = sum(of_itself(G), of_itself(OTHER)).expect("each line with its own group").to_json();
    assert_eq!(joined["header"]["erased_groups"], json!([erased(OTHER, "record"), erased(G, "record")]));

    // each line states the erasure of the other's group; one line without any, the other with both
    let crossed = |id: &str, of: &str| line(id, vec![retained(id)], vec![erased(of, "record")]);
    refused(sum(crossed(G, OTHER), crossed(OTHER, G)), "UnresolvedDirectConstant");
    let mut none = of_itself(G);
    none.as_object_mut().expect("a line").remove("erased_groups");
    let both = line(OTHER, vec![retained(OTHER)], vec![erased(OTHER, "record"), erased(G, "record")]);
    refused(sum(none, both), "UnresolvedDirectConstant");
    // an erasure with another second decider, of another engine or by another contraction; by a gate, where none is
    for (field, other) in [("second_decider_sha256", "3".repeat(64)), ("engine_commit", "1".repeat(40)), ("contraction_tool_commit", "2".repeat(40))] {
        let mut first = of_itself(G);
        first["erased_groups"][0]["identity"][field] = json!(other);
        refused(sum(first, of_itself(OTHER)), "OtherErasure");
    }
    let mut by_gate = of_itself(G);
    by_gate["erased_groups"][0]["gate"] = json!({"verdict_sha256": "5".repeat(64), "way": "terms alone"});
    refused(sum(by_gate, of_itself(OTHER)), "OtherGate");
    // a line that holds the neighbour's group and its erasure, of the record and of a coloured element
    refused(sum(line(G, vec![retained(OTHER)], vec![erased(OTHER, "record")]), of_itself(OTHER)), "GroupOfAnotherGraph");
    let element = |id: &str, of: &str| line(id, vec![], vec![erased(of, "element:1")]);
    sum(element(G, G), element(OTHER, OTHER)).expect("the groups of elements");
    refused(sum(element(G, OTHER), of_itself(OTHER)), "GroupOfAnotherGraph");
}

/// Through the whole sum: the lines, the members that they are flattened to and the engine's own `group_sum` ask
/// `admit_record` each. With a row label in the text of an erased group of both graphs the class and the chunk are
/// summed, to the values of the lines without a group; with a label in a key, or an entry for another text, neither is.
#[test]
fn a_row_label_in_an_erased_group_enters_no_sum() {
    let class = Class::new();
    let two = class.networks("two", &[G, OTHER]);
    let new = class.line();
    let plain = |id: &str| {
        let mut line = new.clone();
        line["id"] = json!(id);
        line
    };
    // the group of the record with `terms`, erased by both deciders in the entry for the text `named`
    let with = |id: &str, terms: &str, named: &str| {
        let sha256 = sha256_hex(named.as_bytes());
        let mut line = plain(id);
        line["constant_flagged_groups"] = json!("flagged_all_resolved");
        line["retained_constant_groups"] = json!([{"graph": id, "r": 0, "k": 0, "mass_state": "identified",
            "factor": "log(y)", "terms": terms, "reader_outcome": "zero"}]);
        line["erased_groups"] = json!([{"group": format!("{id}/record/(0,0)/identified/{}", &sha256[..16]),
            "terms_sha256": sha256, "deciders": {"exact_reduction": "zero", "second_decider": "zero"},
            "identity": {"engine_commit": new["gammaloop_id"], "contraction_tool_commit": new["contraction"]["tool_commit"],
                "second_decider_sha256": second_decider_sha256(), "side_file_sha256": "4".repeat(64)}}]);
        line
    };
    let sum = |first: &Value, second: &Value, chunk: bool| {
        let both = class.contracted("both.jsonl", &[first, second], &[]);
        let expected = sample_class::named(class.path("graphs"), &[G, OTHER]);
        class_sum(&ClassSumInputs { chunk, ..class.inputs(two.clone(), &new, vec![both], expected) })
    };
    // zero only when it is expanded: the admission reads a text that cancels term by term as one without a label
    let labelled = "UFO::{}::lab(18,3)*x*((y+z)^2-y^2-2*y*z-z^2)*log(y)";
    for chunk in [false, true] {
        let before = sum(&plain(G), &plain(OTHER), chunk).expect("lines without a group").to_json();
        assert!(before["keys"].as_array().is_some_and(|keys| !keys.is_empty()));
        let lines = [with(G, labelled, labelled), with(OTHER, labelled, labelled)];
        let mut after = sum(&lines[0], &lines[1], chunk).expect("labels").to_json();
        assert_eq!(after["keys"], before["keys"], "chunk {chunk}");
        assert_eq!(after["header"]["erased_groups"].as_array().map(Vec::len), Some(2));
        let stated = after["header"]["retained_constant_groups"].take();
        let stated = stated.as_array().expect("the groups of the lines");
        assert_eq!(stated.len(), 2);
        assert!(lines.iter().all(|line| stated.contains(&line["retained_constant_groups"][0])), "as in the lines");
        assert!(!after.to_string().contains("lab("), "no label beside the stated groups");

        refused(sum(&with(G, labelled, "x*log(y)"), &plain(OTHER), chunk), "LabelHead");
        let mut key = with(G, labelled, labelled);
        let value = &mut key["keys"][0]["by_invariant"][0]["value"];
        *value = json!(format!("UFO::{{}}::lab(18,3)*({})", value.as_str().expect("a value")));
        refused(sum(&key, &plain(OTHER), chunk), "LabelHead");
    }
}
