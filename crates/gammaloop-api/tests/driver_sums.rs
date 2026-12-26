//! The sums that the forest driver asks for, by the contraction program of this tree: a stand-in does not show that the
//! driver's arguments and the program fit.
//!
//! Data: the seven contracted lines of `tests/fixtures/class_sum_parts` (B_Q_Qbar, one loop).

use std::path::Path;

use feynkit_renorm::build_identity::build_commit;
use gammaloop_renorm_forest::multiplet::{run_tool, sum_args};
use serde_json::{Value, json};

mod sample_class;

const CLASS: &str = "B_Q_Qbar";
/// The engine build of the seven lines.
const ENGINE: &str = "20b81be5e8d63b9e88f111cf0db509b6e3cdc13e";

/// The sum of a chunk and of the whole class of the graphs named, as the driver calls it: both add the seven graphs, and
/// both refuse, by name and without a record, a list with a graph left out, with one too many, and with one twice.
#[test]
fn the_contraction_program_adds_what_the_driver_names() {
    let tool = Path::new(env!("CARGO_BIN_EXE_gammaloop-contract-networks"));
    let directory = tempfile::tempdir().expect("a folder");
    let root = directory.path();
    for file in ["class_sum_parts/model.json", "class_sum_parts/contracted.jsonl", "campaign/graphs.dot"] {
        let packed = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/fixtures/{file}.gz"));
        let mut plain = flate2::read::GzDecoder::new(std::fs::File::open(packed).expect("the fixture"));
        let place = root.join(Path::new(file).file_name().expect("a name"));
        std::io::copy(&mut plain, &mut std::fs::File::create(place).expect("a file")).expect("unpacked");
    }
    sample_class::graph_files(&std::fs::read_to_string(root.join("graphs.dot")).expect("read"), &root.join("dots"));
    sample_class::networks_of_dots(&root.join("model.json"), CLASS, &root.join("dots"), root.join("networks"));
    // `contract` writes the list of its refusals beside the lines; here there is none
    std::fs::write(root.join("contracted.refused.jsonl"), "").expect("written");
    let lines = std::fs::read_to_string(root.join("contracted.jsonl")).expect("read");
    let id = |line: &str| serde_json::from_str::<Value>(line).expect("JSON")["id"].as_str().expect("an id").to_owned();
    let ids: Vec<String> = lines.lines().map(id).collect();
    assert_eq!(ids.len(), 7);
    let frozen = json!({"engine_commit": ENGINE, "contraction_tool_commit": build_commit(), "row_form": "exact_rank"});
    let sum = |name: &str, ids: &[String], chunk: bool| -> Result<Value, String> {
        let out = root.join(format!("{name}_{chunk}.json"));
        let contracted = [root.join("contracted.jsonl")];
        let mut args = sum_args(&root.join("model.json"), CLASS, 1, &contracted, &root.join("networks"), &frozen, ids, &out)
            .expect("the arguments");
        if chunk {
            args.push("--chunk".into());
        }
        let log = out.with_extension("log");
        let used = run_tool(&[], tool, &args, &log).expect("the program runs");
        assert_eq!(out.exists(), used.rc == Some(0), "{name}: a record is written, or not");
        let said = std::fs::read_to_string(&log).expect("read");
        eprintln!("EVIDENCE {name}, chunk {chunk}: code {:?}: {}", used.rc, said.trim().replace(&root.display().to_string(), ""));
        if used.rc != Some(0) {
            return Err(said);
        }
        Ok(serde_json::from_str(&std::fs::read_to_string(&out).expect("read")).expect("JSON"))
    };
    let foreign = [&ids[..], &[format!("{CLASS}-0000000000000000")]].concat();
    let twice = [&ids[..], &ids[..1]].concat();
    for chunk in [true, false] {
        let record = sum("all", &ids, chunk).expect("the sum");
        assert_eq!(record["graphs"].as_array().map(Vec::len), Some(7));
        assert_eq!(record["header"]["constant"] == json!("partial"), chunk, "{}", record["header"]["constant"]);
        for (name, ids, why) in [
            ("one_left_out", &ids[1..], "[GraphNotExpected]"),
            ("one_too_many", &foreign[..], "[GraphNotSummed]"),
            ("one_twice", &twice[..], "[ExpectedGraphs]"),
        ] {
            let said = sum(name, ids, chunk).expect_err(name);
            assert!(said.contains(why), "{name}, chunk {chunk}: not refused by {why}: {said}");
        }
    }
}
