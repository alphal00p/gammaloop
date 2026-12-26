//! `feynkit-group-graphs networks-verify` with nothing, or less than was asked for, to verify: an exit code other than
//! 0. The class is B_Q_Qbar with N_g generations, its seven graphs of the fixtures of `gammaloop-api` (every sha256
//! checked before reading).

use std::io::Read;
use std::path::Path;
use std::process::Command;

use feynkit_renorm::group_graphs::sha256_hex;
use serde_json::{Value, json};

const VALUES: &str = "9be8b4e530b302a8d6398fd5a73ae0d51dd373150a023e57d67156126a570797";
const CLASS: &str = "B_Q_Qbar";
/// The fixtures: the file, its place, the sha256 of its bytes.
const FILES: [(&str, &str, &str); 3] = [
    ("class_sum_parts/model.json.gz", "model.json", "1d60ac401bbd49990a6808a0b1732f500675c0e6178c919ee82d086c7ee0a3bc"),
    ("campaign/graphs.dot.gz", "graphs.dot", "1b92c325b3dac91268f0064f7801d97270f53bd5fec9fff11a3a370176cb7dcd"),
    ("campaign/sm_ng_n2.values.json", "values.json", VALUES),
];

/// Writes the networks of the class below `dir` with the program itself, from the DOT texts in `dir/graphs.dot`.
fn networks(dir: &Path) {
    const HEAD: &str = "digraph feynkit {";
    let dots = dir.join("dots").join(CLASS);
    std::fs::create_dir_all(&dots).expect("a folder");
    let joined = std::fs::read_to_string(dir.join("graphs.dot")).expect("read");
    for (n, graph) in joined.split(HEAD).skip(1).enumerate() {
        std::fs::write(dots.join(format!("{n}.dot")), format!("{HEAD}{graph}")).expect("written");
    }
    let done = Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs"))
        .arg("networks")
        .arg("--model")
        .arg(dir.join("model.json"))
        .arg("--dots")
        .arg(dir.join("dots"))
        .arg("--out")
        .arg(dir.join("networks"))
        .output()
        .expect("the program runs");
    assert!(done.status.success(), "{}", String::from_utf8_lossy(&done.stderr));
}

/// The exit code and the output of `networks-verify` on `dir` with the options `more`.
fn verify(dir: &Path, more: &[&str]) -> (Option<i32>, String) {
    let done = Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs"))
        .arg("networks-verify")
        .arg("--model")
        .arg(dir.join("model.json"))
        .arg("--out")
        .arg(dir.join("networks"))
        .arg("--flavour-values")
        .arg(dir.join("values.json"))
        .args(["--flavour-values-sha256", VALUES])
        .args(more)
        .output()
        .expect("the program runs");
    let text = String::from_utf8_lossy(&done.stdout).into_owned() + &*String::from_utf8_lossy(&done.stderr);
    (done.status.code(), text)
}

#[test]
fn a_class_that_is_not_verified_is_an_error() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("networks_verify_{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a folder");
    for (name, place, sha256) in FILES {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../gammaloop-api/tests/fixtures").join(name);
        let mut bytes = std::fs::read(path).expect("the fixture");
        if name.ends_with(".gz") {
            let packed = std::mem::take(&mut bytes);
            flate2::read::GzDecoder::new(packed.as_slice()).read_to_end(&mut bytes).expect("gzip");
        }
        assert_eq!(sha256_hex(&bytes), sha256, "{name}: the bytes of the provenance");
        std::fs::write(dir.join(place), bytes).expect("written");
    }
    networks(&dir);
    let bases = dir.join("networks/class_bases.jsonl");
    let good = std::fs::read_to_string(&bases).expect("read");
    let line: Value = serde_json::from_str(&good).expect("one class");
    let (code, text) = verify(&dir, &["--class", CLASS]);
    assert!(code == Some(0) && text.contains("networks-verify: 1 classes verified, 0 refused, 0 without graphs"), "{text}");

    // the same class with another status or without its basis, beside one that is verified and alone; `REFUSED` names it
    let of = |change: &dyn Fn(&mut Value)| {
        let mut other = line.clone();
        other["class"] = json!("Q_B_Qbar");
        other["basis"] = Value::Null;
        change(&mut other);
        format!("{other}\n")
    };
    let refused = of(&|l| {
        l["status"] = json!("refused");
        l["refusal"] = json!({"name": "a_name", "graph": null, "labels": null, "detail": "a detail"});
    });
    let without_basis = of(&|_| {});
    let empty = |l: &mut Value| {
        l["status"] = json!("no_graphs");
        l["counts"]["graphs"] = json!(0);
        l["counts"]["decorations"] = json!(0);
    };
    let no_graphs = of(&empty);
    // said to have no graphs, and the line or the folder tells otherwise
    let counted = of(&|l| {
        empty(l);
        l["counts"]["graphs"] = json!(7);
    });
    let mut with_basis = line.clone();
    empty(&mut with_basis);
    let of_another_model = of(&|l| {
        empty(l);
        l["index_model_sha256"] = json!("0".repeat(64));
    });
    let with_files = of(&empty).replace("Q_B_Qbar", CLASS);
    let cases: [(&str, String, &[&str], &str); 10] = [
        ("no graphs, and counted ones", good.clone() + counted.as_str(), &[], "the status no_graphs, 7 graphs"),
        ("no graphs, and a basis", format!("{with_basis}\n"), &[], "the status no_graphs, 0 graphs, 0 decorations and a basis"),
        ("no graphs, of another model", good.clone() + of_another_model.as_str(), &[], "class Q_B_Qbar: REFUSED [written_model]"),
        ("no graphs, and their networks", with_files, &[], "no graphs, and there is "),
        ("two lines of a class", good.clone() + good.as_str(), &[], "REFUSED [two_class_lines] class B_Q_Qbar"),
        ("refused, beside a good one", good.clone() + refused.as_str(), &[], "the status refused, a_name: a detail"),
        ("without a basis, beside a good one", good.clone() + without_basis.as_str(), &[], "the status generated, no basis"),
        ("no class with graphs", no_graphs.clone(), &[], "no class was verified"),
        ("no class at all", String::new(), &[], "no class was verified"),
        ("a named class without a line", good.clone(), &["--class", CLASS, "--class", "Z_Z"], "class Z_Z has no line"),
    ];
    for (what, text, more, why) in cases {
        std::fs::write(&bases, text).expect("written");
        let (code, said) = verify(&dir, more);
        eprintln!("EVIDENCE {what}: {code:?} {}", said.lines().last().unwrap_or_default());
        assert!(code.is_some_and(|code| code != 0) && said.contains(why), "{what}: {code:?} {said}");
    }
    // a class without graphs beside a verified one is passed over
    std::fs::write(&bases, good + no_graphs.as_str()).expect("written");
    let (code, text) = verify(&dir, &[]);
    assert!(code == Some(0) && text.contains("1 classes verified, 0 refused, 1 without graphs"), "{text}");
    std::fs::remove_dir_all(&dir).expect("removed");
}
