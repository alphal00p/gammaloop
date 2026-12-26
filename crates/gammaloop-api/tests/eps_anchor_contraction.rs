//! The sign of the Levi-Civita tensor through the multiplet CONTRACTION and the CLASS SUM, on a graph of the engine
//! (the engine-to-readout anchor without these two steps is `gammalooprs/tests/eps_anchor.rs`).
//!
//! Data (`tests/fixtures/eps_anchor_one_loop/`): a graph of `W_W_gh_B` with one loop, its record and the line that an
//! earlier build contracts it to; the networks, the coordinates and the class line are made here from its DOT text, with
//! the model file `feynkit-renorm/tests/fixtures/multiplet`. The record is given the stamp of the tagged method, and its
//! run a journal of that method: without the journal the records are refused `SchemeUndeclared` by every reader
//! (`the_records_without_their_journal_are_refused_by_every_reader`).
//!
//! 1. The engine's record through THE contraction (`contract_networks::contract`): its contracted keys are those of the
//!    earlier build, `levi_civita` included; through THE class sum (`class_sum`, at order 1: the weight
//!    `(-1)^(order - loops) = 1` and the engine's key writer once more) into a class record of order 1 that THE
//!    class-record reader admits and translates. Its `levi_civita` stands in the finite part, which that reader leaves
//!    out; the same term at a simple pole goes the same way and is read, not zero.
//! 2. The known trace `T = g^2 pi^-2 tr[gamma^(e1) gamma^(e2) p0slash p1slash gamma5]` (the two `W` legs' slots, the
//!    two independent momenta) planted as the graph's raw key `(0, 1)`, once as THE engine key writer writes it
//!    (`-4 i levi_civita`, through `feynkit_model::levi_civita::idenso_factor`) and once unsimplified, each through
//!    the contraction and the class sum (which writes the unsimplified one through the key writer itself), read and
//!    evaluated by the readout (`D = 4, 6`).
//! 3. The anchor: the class record of 2 with each value replaced by `weight x c_j x T` UNSIMPLIFIED (`c_j` the
//!    graph's coordinate from `coordinates.jsonl`, the weight from the class record's graph entry): the reader turns
//!    its gamma matrices and `gamma5` into the port's explicit matrices, no Levi-Civita tensor, no conversion. Both
//!    pipeline values equal the anchor (relative sign +1) and are not zero; a flip of `idenso_factor` makes them
//!    `-1` times the anchor, named.

use std::path::{Path, PathBuf};

use feynkit_renorm::{
    exact::PrimeField, fingerprint::Fingerprinter, forest_keys::class_records::ClassRecordSource,
    networks::formats::CoordinatesLine, spec::Model as PortModel,
};
use gammaloop_api::commands::{
    compare_records::{bmhv_settings, load_model, load_records},
    contract_networks::{ClassSumInputs, ContractInputs, class_sum, contract},
};
use serde_json::Value;
use symbolica::atom::{Atom, AtomCore};

mod sample_class;
use sample_class::{as_tagged, one_loop_file, one_loop_record, tagged_run};

const CLASS: &str = "W_W_gh_B";
const GRAPH: &str = sample_class::ONE_LOOP_GRAPH;
const IDENSO: &str = "THE algebra-library factor feynkit-model/src/levi_civita.rs idenso_factor (the engine's key writer, \
    gammalooprs/src/uv/blocks.rs convert_idenso_levi_civita, run here by the key writer and by the class sum)";

/// The networks of the class of the one graph, written into `dir` with the model file `model`.
fn networks(dir: &Path, model: &Path) -> PathBuf {
    sample_class::networks_of_dots(model, CLASS, &one_loop_file("dots"), dir.join("networks"))
}

fn journal(records: &Path) -> PathBuf {
    feynkit_renorm::direct_completion::journal_path(records)
}

/// The record of the graph with the stamp of the tagged method, read through its journal (THE records reader,
/// `load_records`).
fn tagged_record() -> Value {
    let dir = scratch("record");
    let records = dir.join("records.jsonl");
    tagged_run(&records, &as_tagged(&one_loop_record()));
    let loaded = load_records(&records).expect("the records");
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(loaded.scheme, feynkit_renorm::direct_completion::RecordsScheme::Tagged);
    assert_eq!(loaded.records.len(), 1, "one record");
    loaded.records.into_values().next().unwrap()
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "eps_anchor_contraction_{}_{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The model file, written plain into `dir`.
fn model_file(dir: &Path) -> (PathBuf, String) {
    let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let text = feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap();
    let p = dir.join("model.json");
    std::fs::write(&p, &text).unwrap();
    (p, text)
}

/// The raw record through the contraction and the class sum: (the contracted line, the class record).
fn pipeline(name: &str, record: &Value) -> (Value, Value) {
    let dir = scratch(name);
    let (model, _) = model_file(&dir);
    let records = dir.join("records.jsonl");
    tagged_run(&records, record);
    let networks = networks(&dir, &model);
    let commit = feynkit_renorm::build_identity::build_commit().to_owned();
    let contracted = dir.join("contracted.jsonl");
    let outcome = contract(&ContractInputs {
        model: model.clone(),
        class: CLASS.into(),
        dots: one_loop_file("dots"),
        records,
        networks: networks.clone(),
        out: contracted.clone(),
        tool_commit: commit.clone(),
    })
    .unwrap();
    assert!(
        outcome.contracted == 1 && outcome.refused.is_empty() && outcome.not_ok.is_empty(),
        "{name}: the contraction: {outcome:?}"
    );
    let line: Value =
        serde_json::from_str(std::fs::read_to_string(&contracted).unwrap().trim()).unwrap();
    let class = class_sum(&ClassSumInputs {
        model,
        class: CLASS.into(),
        order: 1,
        contracted: vec![contracted],
        networks,
        engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
        tool_commit: commit,
        row_form: Some("exact_rank".into()),
        out: dir.join("class_record.json"),
        chunk: false,
        expected: sample_class::named(dir.join("graphs"), &[GRAPH]),
    })
    .unwrap()
    .to_json();
    let _ = std::fs::remove_dir_all(&dir);
    (line, class)
}

/// The readout of key `key` of a class record (`D = 4, 6`), through THE class-record reader.
fn readout_key(
    port: &PortModel,
    model_text: &str,
    class_record: &Value,
    key: (i32, i32),
) -> Vec<u64> {
    let mut src = ClassRecordSource::new(port, model_text).unwrap();
    let class = src.add(&class_record.to_string()).unwrap();
    let mut out = Vec::new();
    for d in [4, 6] {
        let fp = Fingerprinter::new(port, PrimeField::standard(), d).unwrap();
        let samples = fp.samples(&class, 6, 0x0e97).unwrap();
        let (order, atoms) = src.class_atoms(&class, samples.legs()).unwrap();
        assert_eq!(order, 1, "an order-1 record");
        let atom = atoms.get(&key).cloned().unwrap_or(Atom::Zero);
        out.extend(fp.evaluate(&atom, &samples).unwrap());
    }
    out
}

fn readout(port: &PortModel, model_text: &str, class_record: &Value) -> Vec<u64> {
    readout_key(port, model_text, class_record, (0, 1))
}

fn relative_sign(a: &[u64], b: &[u64]) -> i32 {
    let p = PrimeField::standard().p();
    if a == b {
        1
    } else if a.iter().zip(b).all(|(x, y)| (*x + *y) % p == 0) {
        -1
    } else {
        0
    }
}

/// `T` unsimplified, in the engine's vocabulary (the record's own: full slots `mink(dim, hedge(h, 1))` of the two
/// `W` legs, the momenta `P(0)`, `P(1)`; `P(2)` is the record's eliminated momentum).
fn the_trace() -> Atom {
    let text = "UFO::g^2*𝜋^(-2)*spenso::gamma(spenso::bis(4,eps_anchor::i0),spenso::bis(4,eps_anchor::i1),spenso::mink(gammalooprs::dim,gammalooprs::hedge(0,1)))\
        *spenso::gamma(spenso::bis(4,eps_anchor::i1),spenso::bis(4,eps_anchor::i2),spenso::mink(gammalooprs::dim,gammalooprs::hedge(1,1)))\
        *spenso::gamma(spenso::bis(4,eps_anchor::i2),spenso::bis(4,eps_anchor::i3),spenso::mink(gammalooprs::dim,eps_anchor::a))\
        *gammalooprs::P(0,spenso::mink(gammalooprs::dim,eps_anchor::a))\
        *spenso::gamma(spenso::bis(4,eps_anchor::i3),spenso::bis(4,eps_anchor::i4),spenso::mink(gammalooprs::dim,eps_anchor::b))\
        *gammalooprs::P(1,spenso::mink(gammalooprs::dim,eps_anchor::b))\
        *spenso::gamma5(spenso::bis(4,eps_anchor::i4),spenso::bis(4,eps_anchor::i0))";
    Atom::parse(text, "eps_anchor", Default::default()).unwrap()
}

fn with_key(record: &Value, value: &Atom) -> Value {
    let mut r = record.clone();
    let text = value.to_canonical_string();
    r["keys"] = serde_json::json!([{"r": 0, "k": 1, "value": text, "value_symbolic_colour": text}]);
    r
}

/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_levi_civita_sign_survives_the_contraction_and_the_class_sum() {
    gammalooprs::initialisation::test_initialise().unwrap();
    let port = PortModel::builtin("sm_one_family").unwrap();
    let dir = scratch("model");
    let (model_path, model_text) = model_file(&dir);
    let record = tagged_record();
    assert_eq!(record["loops"], 1, "a one-loop graph");
    assert!(
        record.to_string().contains("::levi_civita("),
        "its raw key holds levi_civita"
    );

    // 1. the engine's record: the contracted keys of the earlier build reproduced; an order-1 class record read
    let (line, class) = pipeline("engine", &record);
    let earlier: Value = serde_json::from_str(
        std::fs::read_to_string(one_loop_file("contracted.jsonl"))
            .unwrap()
            .trim(),
    )
    .unwrap();
    assert_eq!(
        line["keys"], earlier["keys"],
        "the contracted keys are those of the earlier build"
    );
    // A line of a graph below three loops carries no evidence member (written only when non-empty)
    assert!(line.get("master_constants_found").is_none() && earlier.get("master_constants_found").is_none());
    assert_eq!(class["header"]["order"], 1);
    // the graph's own levi_civita stands in its finite part (0, 0), which the reader of a tagged record leaves out
    let lc_keys: Vec<(i32, i32)> = class["keys"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|k| k.to_string().contains("levi_civita"))
        .map(|k| {
            (
                k["r"].as_i64().unwrap() as i32,
                k["k"].as_i64().unwrap() as i32,
            )
        })
        .collect();
    assert_eq!(lc_keys, [(0, 0)], "the class record holds levi_civita");
    // the same term, as the engine wrote it, in the place of a simple pole: read and not zero
    let finite = &record["keys"][0];
    assert_eq!((&finite["r"], &finite["k"]), (&serde_json::json!(0), &serde_json::json!(0)));
    let terms: Vec<&str> = finite["value"].as_str().unwrap().split('+').filter(|t| t.contains("::levi_civita(")).collect();
    assert_eq!(terms.len(), 1, "one term with levi_civita");
    let own = Atom::parse(terms[0], "eps_anchor", Default::default()).unwrap();
    let (_, class_own) = pipeline("own", &with_key(&record, &own));
    let own = readout(&port, &model_text, &class_own);
    println!("the graph's own levi_civita term, at (0, 1): {own:?}");
    assert!(own.iter().any(|v| *v != 0), "the levi_civita term reads as zero");

    // 2. the known trace, planted as the raw key, written by the engine and unsimplified
    let engine_model = load_model(&model_path).unwrap();
    let raw = the_trace();
    let written = gammalooprs::uv::blocks::keys_in_building_blocks(
        &bmhv_settings(),
        &engine_model,
        &std::collections::BTreeMap::from([((0, 1), raw.clone())]),
    )
    .unwrap()
    .remove(&(0, 1))
    .expect("the engine's key is not zero");
    let written_text = written.to_canonical_string();
    println!("the engine's key: {written_text}");
    assert!(written_text.contains("::levi_civita(") && !written_text.contains("::gamma5("));
    let (_, class_written) = pipeline("written", &with_key(&record, &written));
    let (_, class_raw) = pipeline("raw", &with_key(&record, &raw));

    // 3. the anchor: weight x c_j x T unsimplified in the class record, read directly
    let coords = CoordinatesLine::read(
        &serde_json::from_str(
            std::fs::read_to_string(networks(&dir, &model_path).join(CLASS).join("coordinates.jsonl"))
                .unwrap()
                .trim(),
        )
        .unwrap(),
        // the model has no flavour group: the /1 form
        feynkit_renorm::networks::formats::ValueForm::Plain,
    )
    .unwrap();
    let weight = class_written["graphs"][0]["weight"].as_i64().unwrap();
    assert_eq!(weight, 1, "order 1, one loop: (-1)^(order - loops) = 1");
    let mut anchor = class_written.clone();
    let by: Vec<Value> = coords
        .coordinates
        .iter()
        .map(|c| {
            let cj = Atom::num(c.value.re.clone()) + Atom::num(c.value.im.clone()) * Atom::i();
            let v = (Atom::num(weight) * cj * &raw).to_canonical_string();
            serde_json::json!({"j": c.j, "dimension_factor": {}, "value": v, "terms": 1})
        })
        .collect();
    anchor["keys"] = serde_json::json!([{"r": 0, "k": 1, "by_invariant": by}]);
    let a = readout(&port, &model_text, &anchor);
    assert!(
        a.iter().any(|v| *v != 0),
        "the anchor vanishes on the samples: no test"
    );
    let (w, r) = (
        readout(&port, &model_text, &class_written),
        readout(&port, &model_text, &class_raw),
    );
    let (sw, sr) = (relative_sign(&w, &a), relative_sign(&r, &a));
    println!(
        "anchor {a:?}\nrelative sign: engine-written key {sw:+}, unsimplified key (written by the class sum) {sr:+}"
    );
    let _ = std::fs::remove_dir_all(&dir);
    for (s, what) in [(sw, "the engine-written key"), (sr, "the unsimplified key")] {
        assert!(
            s == 1,
            "the Levi-Civita sign is WRONG through the contraction and the class sum ({what}, relative sign {s}): \
             at {IDENSO}"
        );
    }
}

/// A DOT that is refused while its graph is built, before any record is looked up: a graph of another class.
const REFUSED_DOT: &str = "digraph feynkit {\n  graph [feynkit_name=\"B_B-0000000000000000\"];\n}\n";

/// The three chunks of the tagged tests in `dir`: the graph alone, the graph beside a refused DOT, and the
/// refused DOT alone; then a chunk whose second DOT cannot be read (not UTF-8).
fn tagged_chunks(dir: &Path) -> [PathBuf; 4] {
    let good = std::fs::read(one_loop_file(&format!("dots/{GRAPH}.dot"))).unwrap();
    let chunk = |name: &str, files: &[(&str, &[u8])]| -> PathBuf {
        let dots = dir.join(name);
        std::fs::create_dir_all(&dots).unwrap();
        for (file, bytes) in files {
            std::fs::write(dots.join(file), bytes).unwrap();
        }
        dots
    };
    [
        chunk("good", &[("graph.dot", &good)]),
        chunk("mixed", &[("graph.dot", &good), ("refused.dot", REFUSED_DOT.as_bytes())]),
        chunk("refused", &[("refused.dot", REFUSED_DOT.as_bytes())]),
        chunk("unreadable", &[("graph.dot", &good), ("zz.dot", &[0xff, 0xfe, 0x00])]),
    ]
}

/// THE numeric check of the contraction (`contract_networks::check`) on the engine's record and the contracted line of
/// the earlier build: no mismatch in two primes; a number changed on either side, a contracted value given to the wrong
/// key and a contracted key left out are mismatches.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_contraction_check_passes_the_engines_line_and_finds_planted_differences() {
    use gammaloop_api::commands::contract_networks::check::{CheckInputs, Plant, check};
    gammalooprs::initialisation::test_initialise().unwrap();
    let dir = scratch("contraction_check");
    let (model, _) = model_file(&dir);
    let networks = networks(&dir, &model);
    let records = dir.join("records.jsonl");
    tagged_run(&records, &tagged_record());
    let run = |contracted: PathBuf, plant: Option<Plant>| {
        check(&CheckInputs {
            model: model.clone(),
            class: CLASS.into(),
            records: records.clone(),
            networks: networks.clone(),
            contracted,
            values: None,
            plant,
        })
        .unwrap()
    };
    let real = one_loop_file("contracted.jsonl");
    let clean = run(real.clone(), None);
    assert_eq!((clean.graphs, clean.mismatches, clean.not_contracted.len()), (1, 0, 0), "{clean:?}");
    assert!(clean.identities > 0 && clean.primes.len() >= 2, "{clean:?}");
    for plant in [Plant::ContractedSign, Plant::RawTerm] {
        assert!(run(real.clone(), Some(plant)).mismatches > 0, "{plant:?} is not found");
    }
    let line: Value = serde_json::from_str(std::fs::read_to_string(&real).unwrap().trim()).unwrap();
    let written = |name: &str, line: &Value| {
        let path = dir.join(name);
        std::fs::write(&path, format!("{line}\n")).unwrap();
        path
    };
    let mut moved = line.clone();
    moved["keys"][0]["k"] = 9.into();
    assert!(run(written("moved.jsonl", &moved), None).mismatches > 0, "a value at the wrong key");
    let mut lost = line.clone();
    lost["keys"].as_array_mut().unwrap().remove(0);
    assert!(run(written("lost.jsonl", &lost), None).mismatches > 0, "a key left out");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A TAGGED chunk (the removal rule is direct only). One graph contracted beside one refused (a DOT of another class,
/// refused while its graph is built): the contracted file holds the one line, byte for byte the chunk of the good graph
/// alone; every graph refused: an EMPTY contracted file, replacing a stale one; both outcomes name the refusal (the
/// binary exits 1). A DOT that cannot be read is an error that leaves a stale file in place, as before. The scheme is
/// the journal's.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn a_tagged_chunk_writes_its_contracted_lines_whatever_is_refused() {
    gammalooprs::initialisation::test_initialise().unwrap();
    let dir = scratch("tagged_chunks");
    let (model, _) = model_file(&dir);
    let records = dir.join("records.jsonl");
    tagged_run(&records, &tagged_record());
    let networks = networks(&dir, &model);
    let [good, mixed, refused, unreadable] = tagged_chunks(&dir);
    let run = |dots: &Path, out: &Path| {
        contract(&ContractInputs {
            model: model.clone(),
            class: CLASS.into(),
            dots: dots.to_path_buf(),
            records: records.clone(),
            networks: networks.clone(),
            out: out.to_path_buf(),
            tool_commit: feynkit_renorm::build_identity::build_commit().to_owned(),
        })
    };
    let alone = dir.join("alone.jsonl");
    let outcome = run(&good, &alone).unwrap();
    assert_eq!((outcome.contracted, outcome.refused.len()), (1, 0), "{outcome:?}");
    for (what, dots, contracted, expected) in [
        ("one graph contracted, one refused", &mixed, 1, std::fs::read(&alone).unwrap()),
        ("every graph refused", &refused, 0, Vec::new()),
    ] {
        let out = dir.join(format!("{}.jsonl", dots.file_name().unwrap().to_string_lossy()));
        std::fs::write(&out, "stale\n").unwrap();
        let outcome = run(dots, &out).unwrap();
        assert_eq!((outcome.contracted, outcome.refused.len()), (contracted, 1), "{what}: {outcome:?}");
        assert_eq!(std::fs::read(&out).unwrap(), expected, "{what}: the contracted file");
    }
    let out = dir.join("unreadable.jsonl");
    std::fs::write(&out, "stale\n").unwrap();
    assert!(run(&unreadable, &out).is_err(), "a DOT that cannot be read is an error");
    assert_eq!(std::fs::read_to_string(&out).unwrap(), "stale\n", "the tagged chunk leaves the file as before");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The records WITHOUT their journal are refused `SchemeUndeclared` by EACH reader: THE records reader
/// (`load_records`), the contraction
/// (`contract_networks::contract`) and its binary (`gammaloop-contract-networks contract`, exit 2); no contracted file
/// is left (a stale one removed). The same records WITH the journal are read.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_records_without_their_journal_are_refused_by_every_reader() {
    gammalooprs::initialisation::test_initialise().unwrap();
    let dir = scratch("no_journal");
    let (model, _) = model_file(&dir);
    let records = dir.join("records.jsonl");
    let record = tagged_record();
    std::fs::write(&records, format!("{record}\n")).unwrap();
    assert!(!journal(&records).exists());
    let networks = networks(&dir, &model);
    let undeclared = |what: &str, text: &str| {
        assert!(text.contains("REFUSED SchemeUndeclared: "), "{what}: not refused SchemeUndeclared: {text}");
        assert!(text.contains("no journal"), "{what}: {text}");
    };
    // THE records reader
    let error = load_records(&records).err().expect("refused");
    undeclared("load_records", &format!("{error:#}"));
    // the contraction
    let out = dir.join("contracted.jsonl");
    std::fs::write(&out, "stale\n").unwrap();
    let inputs = ContractInputs {
        model: model.clone(),
        class: CLASS.into(),
        dots: one_loop_file("dots"),
        records: records.clone(),
        networks: networks.clone(),
        out: out.clone(),
        tool_commit: feynkit_renorm::build_identity::build_commit().to_owned(),
    };
    let error = contract(&inputs).err().expect("refused");
    undeclared("contract", &format!("{error:#}"));
    assert!(!out.exists(), "contract: a contracted file is left");
    // its binary
    std::fs::write(&out, "stale\n").unwrap();
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gammaloop-contract-networks"))
        .arg("contract")
        .arg("--model")
        .arg(&model)
        .args(["--class", CLASS])
        .arg("--dots")
        .arg(one_loop_file("dots"))
        .arg("--records")
        .arg(&records)
        .arg("--networks")
        .arg(&networks)
        .arg("--out")
        .arg(&out)
        .args(["--tool-commit", feynkit_renorm::build_identity::build_commit()])
        .output()
        .unwrap_or_else(|error| panic!("spawning gammaloop-contract-networks: {error}"));
    assert_eq!(output.status.code(), Some(2), "the binary's exit status");
    undeclared("the binary", &String::from_utf8_lossy(&output.stderr));
    assert!(!out.exists(), "the binary: a contracted file is left");
    // with the journal: read, contracted
    tagged_run(&records, &record);
    assert_eq!(load_records(&records).unwrap().records.len(), 1);
    let outcome = contract(&inputs).unwrap();
    assert_eq!((outcome.contracted, outcome.refused.len()), (1, 0), "{outcome:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The engine's record through THE contraction, then its contracted line planted, each plant refused by
/// name by `class_sum`, never summed, dropped or a panic: a key `(r, k)` repeated and a value key repeated with another
/// value (the `dupvalue`): `duplicate_key`; the line in schema `/2` under the one-family model (no flavour group):
/// `SchemaV2WithoutDirectStamp`; a value with a `flavour` key there: `flavour_schema`; the record with one class leg
/// less: `class_legs`. The clean line is admitted, and its sum has the sign of its order: the one-loop line has the
/// weight 1 at order 1 and -1 at order 2, and every value of order 2 is minus the one of order 1.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_class_sum_refuses_planted_contracted_lines_by_name() {
    gammalooprs::initialisation::test_initialise().unwrap();
    let record = tagged_record();
    let dir = scratch("anchor");
    let (model, _) = model_file(&dir);
    let records = dir.join("records.jsonl");
    tagged_run(&records, &record);
    let networks = networks(&dir, &model);
    let commit = feynkit_renorm::build_identity::build_commit().to_owned();
    let contracted = dir.join("contracted.jsonl");
    let outcome = contract(&ContractInputs {
        model: model.clone(),
        class: CLASS.into(),
        dots: one_loop_file("dots"),
        records,
        networks: networks.clone(),
        out: contracted.clone(),
        tool_commit: commit.clone(),
    })
    .unwrap();
    assert_eq!(outcome.contracted, 1, "{outcome:?}");
    let line: Value =
        serde_json::from_str(std::fs::read_to_string(&contracted).unwrap().trim()).unwrap();
    let summed = |name: &str, v: &Value, order: i64| {
        let p = dir.join(format!("{name}.jsonl"));
        std::fs::write(&p, format!("{v}\n")).unwrap();
        class_sum(&ClassSumInputs {
            model: model.clone(),
            class: CLASS.into(),
            order,
            contracted: vec![p],
            networks: networks.clone(),
            engine_commit: record["gammaloop_id"].as_str().unwrap().to_owned(),
            tool_commit: commit.clone(),
            row_form: Some("exact_rank".into()),
            out: dir.join(format!("{name}.json")),
            chunk: false,
            expected: sample_class::named(dir.join("graphs"), &[GRAPH]),
        })
    };
    let sum = |name: &str, v: &Value| -> String {
        match summed(name, v, 2) {
            Ok(_) => "admitted".to_owned(),
            Err(e) => format!("{e:#}"),
        }
    };
    // the weight (-1)^(order - loops), in the roster and in the values, which the sum writes apart from each other
    let [first, second] = [1, 2].map(|order| {
        let class = summed(&format!("clean_{order}"), &line, order).expect("the clean line is admitted").to_json();
        let graphs = class["graphs"].as_array().unwrap();
        assert_eq!((graphs.len(), graphs[0]["loops"].as_i64()), (1, Some(1)), "order {order}: one graph of one loop");
        let mut values = std::collections::BTreeMap::new();
        for key in class["keys"].as_array().unwrap() {
            for x in key["by_invariant"].as_array().unwrap() {
                let value = Atom::parse(x["value"].as_str().unwrap(), "eps_anchor", Default::default()).unwrap();
                assert!(value != Atom::Zero && x["dimension_factor"] == serde_json::json!({}), "order {order}: {x}");
                let at = format!("r {} k {} j {}", key["r"].as_i64().unwrap(), key["k"].as_i64().unwrap(), x["j"]);
                assert!(values.insert(at, value).is_none(), "order {order}: a coordinate twice: {x}");
            }
        }
        (graphs[0]["weight"].as_i64(), values)
    });
    assert_eq!((first.0, second.0), (Some(1), Some(-1)), "the weights of a one-loop graph at the orders 1 and 2");
    assert!(!first.1.is_empty() && first.1.keys().eq(second.1.keys()), "{:?} against {:?}", first.1, second.1);
    for (at, value) in &first.1 {
        let total = (value + &second.1[at]).expand();
        assert_eq!(total, Atom::Zero, "key {at}: order 2 is not minus order 1");
    }
    let mut d = line.clone();
    let k = d["keys"][0].clone();
    d["keys"].as_array_mut().unwrap().push(k);
    let e = sum("dup_key", &d);
    assert!(e.contains("duplicate_key"), "{e}");
    let mut d = line.clone();
    let mut x = d["keys"][0]["by_invariant"][0].clone();
    x["value"] = serde_json::json!("12345");
    d["keys"][0]["by_invariant"].as_array_mut().unwrap().push(x);
    let e = sum("dup_value", &d);
    assert!(e.contains("duplicate_key"), "{e}");
    let mut d = line.clone();
    d["contraction"]["schema"] = serde_json::json!("gamma5.multiplet.contracted/2");
    let e = sum("schema2", &d);
    // a /2 line without the direct stamp under a plain model: the version rule's name
    assert!(e.contains("SchemaV2WithoutDirectStamp"), "{e}");
    let mut d = line.clone();
    d["keys"][0]["by_invariant"][0]["flavour"] = serde_json::json!("1");
    let e = sum("flavour_key", &d);
    assert!(e.contains("flavour_schema"), "{e}");
    let mut d = line.clone();
    d["class_legs"].as_array_mut().unwrap().pop();
    let e = sum("one_leg_less", &d);
    assert!(e.contains("[class_legs]"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The contraction route: the graph's OWN raw key is checked before the contraction
/// (`contract_networks::contract_graph`), whatever its flags say, under its own loop count. The one-loop graph
/// with the trace `T` planted at `(0, 1)` is contracted (control); with `T (1 + zeta(3))` it is refused by name
/// (`graph_key`): the constant is not admitted at `(0, 1)` at L = 1. In an earlier version the witness is contracted
/// and reaches the class sum, where a sum of order 3 admits the constant at `(0, 1)`.
/// (The record is made up: a one-loop record of the direct method with the stamp of the tagged method put on it. The
/// test shows how a stamp is read; no calculation with the tagged method was run.)
#[test]
fn the_contraction_checks_the_graphs_own_key_before_contracting() {
    gammalooprs::initialisation::test_initialise().unwrap();
    let record = tagged_record();
    assert_eq!(record["loops"], 1, "a one-loop graph");
    let t = the_trace();
    let factor = Atom::parse("1+symbolica::zeta(3)", "eps_anchor", Default::default()).unwrap();
    for (name, value, refused) in [
        ("control: T", t.clone(), false),
        ("the witness: T (1 + zeta(3)) at L = 1", &t * &factor, true),
    ] {
        let dir = scratch(&format!("b1_{refused}"));
        let (model, _) = model_file(&dir);
        let records = dir.join("records.jsonl");
        tagged_run(&records, &with_key(&record, &value));
        let networks = networks(&dir, &model);
        let outcome = contract(&ContractInputs {
            model,
            class: CLASS.into(),
            dots: one_loop_file("dots"),
            records,
            networks,
            out: dir.join("contracted.jsonl"),
            tool_commit: feynkit_renorm::build_identity::build_commit().to_owned(),
        })
        .unwrap();
        if refused {
            assert!(outcome.contracted == 0 && outcome.refused.len() == 1, "{name}: {outcome:?}");
            let r = &outcome.refused[0];
            assert_eq!(r.name, "graph_key", "{name}: {r:?}");
            assert!(
                r.detail.contains(
                    "the graph's own key (0, 1) before any sum: the constant zeta3 at the engine key (r, k) = (0, 1) of a \
                     tagged record"
                ) && r.detail.contains("L = 1"),
                "{name}: {}",
                r.detail
            );
        } else {
            assert!(
                outcome.contracted == 1 && outcome.refused.is_empty() && outcome.not_ok.is_empty(),
                "{name}: {outcome:?}"
            );
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
