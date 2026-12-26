//! The networks of a sample written as those of a whole class, for the tests of the class sum: the sum compares the
//! graphs in the files with the numbers the class line states, and a fixture holds one graph of many.
#![allow(dead_code)] // no test needs all of it

use std::path::{Path, PathBuf};

use feynkit_renorm::direct_admission::DIRECT_FIELDS;
use feynkit_renorm::direct_completion::journal_path;
use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::networks::dotonly::{ClassTexts, Options, run_texts};
use gammaloop_api::commands::contract_networks::Expected;
use serde_json::{Value, json};

/// The journal of a run of the tagged method: its first line names no scheme.
pub const TAGGED_JOURNAL: &str = "{\"event\":\"begin\",\"graphs\":1,\"resume\":false}\n";

/// The record `direct` with the stamp of the tagged method, for the readers that tell the two methods apart. Its keys stay
/// those of the direct one.
pub fn as_tagged(direct: &Value) -> Value {
    let mut record = direct.clone();
    let fields = record.as_object_mut().expect("a record");
    DIRECT_FIELDS.iter().for_each(|field| drop(fields.remove(*field)));
    record["lorentz_scheme"] = json!("bmhv");
    record["key_form"] = json!("bmhv_blocks/2");
    record
}

/// A graph of the class W_W_gh_B at one loop, whose constant holds a Levi-Civita tensor (`fixtures/eps_anchor_one_loop`).
pub const ONE_LOOP_GRAPH: &str = "W_W_gh_B-0811b30f002f8172";

/// A file of that graph.
pub fn one_loop_file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/eps_anchor_one_loop").join(name)
}

/// The record of that graph as the engine wrote it, of the direct method.
pub fn one_loop_record() -> Value {
    serde_json::from_str(&std::fs::read_to_string(one_loop_file("record.jsonl")).expect("read")).expect("one line of JSON")
}

/// Writes the tagged run of the one record `record` to the file `records`, with its journal.
pub fn tagged_run(records: &Path, record: &Value) {
    std::fs::write(records, format!("{record}\n")).expect("written");
    std::fs::write(journal_path(records), TAGGED_JOURNAL).expect("written");
}

/// Writes the DOT texts of several graphs, which stand one after the other in `joined`, to a file each in the folder `dots`.
pub fn graph_files(joined: &str, dots: &Path) {
    const HEAD: &str = "digraph feynkit {";
    std::fs::create_dir_all(dots).expect("a folder");
    for (n, graph) in joined.split(HEAD).skip(1).enumerate() {
        std::fs::write(dots.join(format!("{n}.dot")), format!("{HEAD}{graph}")).expect("written");
    }
}

/// Writes below `to` the networks, the coordinates and the class line of the graphs in the folder `dots`, all of the class
/// `class`, as `feynkit-group-graphs networks` does with the model file `model`.
pub fn networks_of_dots(model: &Path, class: &str, dots: &Path, to: PathBuf) -> PathBuf {
    let read = |path: &Path| std::fs::read_to_string(path).expect("read");
    let mut files: Vec<PathBuf> = std::fs::read_dir(dots).expect("a folder").map(|file| file.expect("a file").path()).collect();
    files.sort();
    let options =
        Options { dots: PathBuf::new(), out: to.clone(), classes: Vec::new(), concrete_model: None, record_primes: false };
    let texts = |_: &str| {
        let texts: Vec<String> = files.iter().map(|file| read(file)).collect();
        Ok(ClassTexts { pieces: 1, read: Box::new(move |_| Ok(texts.clone())) })
    };
    let lines = run_texts(&NetModel::from_text(&read(model)).expect("the model"), &options, vec![class.to_owned()], &texts)
        .expect("the networks");
    assert!(lines.len() == 1 && lines[0].refusal.is_none() && lines[0].counts.graphs == files.len() as u64, "{lines:?}");
    to
}

/// The graphs `graphs`, named in the file `list`, which is written.
pub fn named<S: AsRef<str>>(list: PathBuf, graphs: &[S]) -> Expected {
    std::fs::write(&list, graphs.iter().map(|graph| format!("{}\n", graph.as_ref())).collect::<String>()).expect("written");
    Expected::List(list)
}

/// Writes below `to` the class `class` with the graphs `graphs`: its line of the folder `from` with their number, and for
/// each graph the one line that `from` has of a graph in `networks.jsonl` and in `coordinates.jsonl`, under the graph's name.
pub fn class_of(from: &Path, class: &str, to: PathBuf, graphs: &[&str]) -> PathBuf {
    let read = |name: &str| -> Value {
        serde_json::from_str(&std::fs::read_to_string(from.join(name)).expect("read")).expect("one line of JSON")
    };
    std::fs::create_dir_all(to.join(class)).expect("a folder");
    let mut bases = read("class_bases.jsonl");
    for count in ["graphs", "decorations"] {
        bases["counts"][count] = json!(graphs.len());
    }
    std::fs::write(to.join("class_bases.jsonl"), format!("{bases}\n")).expect("written");
    for file in ["networks.jsonl", "coordinates.jsonl"] {
        let mut line = read(&format!("{class}/{file}"));
        let of = |graph: &&str| {
            line["graph"] = json!(graph);
            format!("{line}\n")
        };
        std::fs::write(to.join(class).join(file), graphs.iter().map(of).collect::<String>()).expect("written");
    }
    to
}
