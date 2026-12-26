//! A class summed in parts (`gammaloop_api::commands::contract_networks::class_sum_in_parts`) on the contracted lines of
//! B_Q_Qbar at one loop, some of whose graphs were given an epsilon at a vertex
//! (`fixtures/class_sum_parts/PROVENANCE.md`; every sha256 checked before reading).
//!
//! The key of this class holds an open spinor line beside a Levi-Civita tensor, whose canonical form is not the only
//! text of its value (`renormalize`'s KEY_MEANING, EQUAL TEXT). So the record is compared twice: summed in one part,
//! its texts are those of the tool that knew no parts; summed in more, every value is equal by [`values_equal`], whose
//! last rule is the exact reduction on the Dirac basis.
//!
//! The same lines with one graph, one network or one loop count that step (1) does not state are refused: the sum
//! compares what it adds with the numbers of the class line, the decorations and their networks.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::group_graphs::sha256_hex;
use gammaloop_api::commands::compare_records::{Verdict, bmhv_settings, load_model, parse_value, values_equal};
use gammaloop_api::commands::contract_networks::{ClassSumInputs, class_sum, class_sum_in_parts, refused_list};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomView};

mod sample_class;

const CLASS: &str = "B_Q_Qbar";
/// The fixtures: the file, its place, the sha256 of its bytes.
const FILES: [(&str, &str, &str); 3] = [
    ("class_sum_parts/model.json.gz", "model.json", "1d60ac401bbd49990a6808a0b1732f500675c0e6178c919ee82d086c7ee0a3bc"),
    ("class_sum_parts/contracted.jsonl.gz", "contracted.jsonl", "8b42d5b79b11ef3d46f24151aae3865072ed99684933f11e8d6c2a64b67ed1fb"),
    ("campaign/graphs.dot.gz", "graphs.dot", "1b92c325b3dac91268f0064f7801d97270f53bd5fec9fff11a3a370176cb7dcd"),
];
/// The engine build of the seven lines.
const ENGINE: &str = "20b81be5e8d63b9e88f111cf0db509b6e3cdc13e";
/// The sha256 of every value's text in the class sum of an earlier build: `(r, k)`, the flavour factor, the digest.
const WITHOUT_PARTS: [((u32, u32), &str, &str); 3] = [
    ((0, 1), "[1]_(0,0)", "c80288a3f9701acd088fe26ca3cfe5d17b1f5fa110e2e70723b4534b19500658"),
    ((0, 1), "[y_d y_d^dag]_(0,0)", "b130fb0a9f49f9fca1f7926b1c49908a9910d5890c5967f2ef017f393906b4eb"),
    ((0, 1), "[y_u y_u^dag]_(0,0)", "2ba956e3de75b61ed5dd2dd0a90b5e9f89c0ae47bc61cb6f855354d8d3e13425"),
];

/// A value's place in the class record: the key and the flavour factor's text (the class has one basis element).
type Place = ((u32, u32), String);

/// The fixture, unpacked.
fn unpacked() -> tempfile::TempDir {
    let directory = tempfile::tempdir().expect("a directory");
    let root = directory.path();
    for (name, place, sha256) in FILES {
        let packed = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)).expect("the fixture");
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(packed.as_slice()).read_to_end(&mut bytes).expect("gzip");
        assert_eq!(sha256_hex(&bytes), sha256, "{name}: the bytes of the provenance");
        std::fs::write(root.join(place), bytes).expect("written");
    }
    sample_class::graph_files(&std::fs::read_to_string(root.join("graphs.dot")).expect("read"), &root.join("dots"));
    sample_class::networks_of_dots(&root.join("model.json"), CLASS, &root.join("dots"), root.join("networks"));
    directory
}

/// The sum of the lines `contracted` below `root`, none refused, into `out`: of the graphs that the lines have.
fn inputs(root: &Path, contracted: &str, out: String, chunk: bool) -> ClassSumInputs {
    std::fs::write(refused_list(&root.join(contracted)), "").expect("written");
    let id = |line: &str| serde_json::from_str::<Value>(line).expect("JSON")["id"].as_str().expect("an id").to_owned();
    let text = std::fs::read_to_string(root.join(contracted)).expect("read");
    let ids: Vec<String> = text.lines().map(id).collect();
    ClassSumInputs {
        model: root.join("model.json"),
        class: CLASS.into(),
        order: 1,
        contracted: vec![root.join(contracted)],
        networks: root.join("networks"),
        engine_commit: ENGINE.into(),
        tool_commit: feynkit_renorm::build_identity::build_commit().to_owned(),
        row_form: Some("exact_rank".into()),
        out: root.join(out),
        chunk,
        expected: sample_class::named(root.join("graphs"), &ids),
    }
}

#[test]
fn a_class_with_an_epsilon_on_a_spinor_line_has_the_same_values_in_any_parts() {
    let directory = unpacked();
    let root = directory.path();
    let sum = |lines: Option<usize>| -> BTreeMap<Place, String> {
        let inputs = inputs(root, "contracted.jsonl", format!("sum_{lines:?}.json"), true);
        let record = match lines {
            None => class_sum(&inputs),
            Some(lines) => class_sum_in_parts(&inputs, lines),
        }
        .expect("the sum");
        assert_eq!(record.graphs.len(), 7);
        assert!(record.keys_zero_in_sum.is_empty());
        let values = record.keys.iter().flat_map(|key| {
            key.by_invariant.iter().map(|x| {
                assert_eq!(x.j, 0);
                (((key.r, key.k), x.flavour.clone().unwrap_or_default()), x.value.clone())
            })
        });
        values.collect()
    };
    let whole = sum(None);
    let digests: Vec<_> = whole.iter().map(|((key, flavour), text)| (*key, flavour.as_str(), sha256_hex(text.as_bytes()))).collect();
    let expected: BTreeMap<_, _> = WITHOUT_PARTS.iter().map(|(key, flavour, sha256)| ((*key, *flavour), *sha256)).collect();
    assert_eq!(digests.len(), expected.len());
    for (key, flavour, sha256) in &digests {
        assert_eq!(expected.get(&(*key, *flavour)), Some(&sha256.as_str()), "{key:?} {flavour}: the text of one part");
    }
    let (settings, model) = (bmhv_settings(), load_model(&root.join("model.json")).expect("the model"));
    let compared = |a: &Atom, b: &Atom| values_equal(&settings, &model, a, b).expect("compared");
    for lines in [1, 2, 3, 6] {
        let parts = sum(Some(lines));
        assert!(parts.keys().eq(whole.keys()), "{lines} lines a part: other places");
        for (place, text) in &parts {
            let verdict = compared(&parse_value(text).expect("read"), &parse_value(&whole[place]).expect("read"));
            assert!(verdict.is_equal(), "{lines} lines a part, {place:?}: another value");
            eprintln!(
                "EVIDENCE {CLASS}, {lines} lines a part, {place:?}: {}",
                if *text == whole[place] { "same text" } else { verdict.as_str() }
            );
        }
    }
    // the comparison sees a wrong value: a term counted twice
    for (place, text) in &whole {
        let value = parse_value(text).expect("read");
        let term = match value.as_view() {
            AtomView::Add(sum) => sum.iter().next().expect("a term").to_owned(),
            single => single.to_owned(),
        };
        assert_eq!(compared(&(&value + &term), &value), Verdict::Different, "{place:?}: a term counted twice");
    }
}

#[test]
fn a_sum_that_does_not_fit_the_class_line_is_refused() {
    let directory = unpacked();
    let root = directory.path();
    let of = |name: &str| root.join("networks").join(CLASS).join(name);
    let read = |path: PathBuf| -> Vec<String> {
        std::fs::read_to_string(path).expect("read").split_inclusive('\n').map(str::to_owned).collect()
    };
    let (networks, coordinates) = (read(of("networks.jsonl")), read(of("coordinates.jsonl")));
    let contracted = read(root.join("contracted.jsonl"));
    let put = |networks: &[String], coordinates: &[String]| {
        std::fs::write(of("networks.jsonl"), networks.concat()).expect("written");
        std::fs::write(of("coordinates.jsonl"), coordinates.concat()).expect("written");
    };
    let sum = |name: &str, lines: &[String]| {
        std::fs::write(root.join(name), lines.concat()).expect("written");
        [false, true].map(|chunk| {
            let inputs = inputs(root, name, format!("{name}.{chunk}.json"), chunk);
            let sum = class_sum(&inputs).map(|record| record.graphs.len()).map_err(|why| format!("{why:#}"));
            assert_eq!(sum.is_ok(), inputs.out.exists(), "{name}: a record is written, or not");
            sum
        })
    };
    assert_eq!(sum("whole", &contracted), [Ok(7), Ok(7)]);
    let refused = |name: &str, lines: &[String], why: &str| {
        for outcome in sum(name, lines) {
            eprintln!("EVIDENCE {name}: {outcome:?}");
            assert!(outcome.as_ref().is_err_and(|said| said.contains(why)), "{name}: not refused by {why}: {outcome:?}");
        }
    };
    // the last graph cut from the coordinates and from the contracted lines alike; from the networks too
    put(&networks, &coordinates[..6]);
    refused("cut_in_two_files", &contracted[..6], "without its coordinates line");
    put(&networks[..6], &coordinates[..6]);
    refused("cut_in_three_files", &contracted[..6], "6 decorations of 6 graphs written, the class line counts 7 of 7");
    put(&networks, &coordinates);
    // the last line with another decoration, another network, another loop count
    let edited = |change: &dyn Fn(&mut Value)| {
        let mut lines = contracted.clone();
        let mut line: Value = serde_json::from_str(&lines[6]).expect("JSON");
        change(&mut line);
        lines[6] = format!("{line}\n");
        lines
    };
    refused("other_labels", &edited(&|l| l["decorations"][0]["labels"] = json!([[1, 1]])), "OtherDecorations");
    refused("no_decoration", &edited(&|l| l["decorations"] = json!([])), "OtherDecorations");
    refused("other_network", &edited(&|l| l["decorations"][0]["network_sha256"] = json!("0".repeat(64))), "OtherDecorations");
    refused("other_loops", &edited(&|l| l["loops"] = json!(2)), "OtherLoopCount");
}
