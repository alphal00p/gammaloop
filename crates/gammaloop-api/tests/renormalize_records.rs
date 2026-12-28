//! `renormalize --records`: the forest's counterterm of every imported graph
//! as one JSON line per graph, for the Python package's loop back-end.
//!
//! The graphs are FeynKit diagrams written as DOT by the Python module
//! (`tests/resources/renormalize_records/make_dots.py`, which also writes each
//! diagram's complete JSON form and `manifest.json` with the provenance):
//! the report's two-loop toy (graph (a), the contact graph (c'), and graphs
//! with a coupling that holds a power of epsilon, refused under BMHV) and one
//! diagram of several ghost-number-1 classes of the committed one-family
//! model, all with split Lorentz spaces, `projector = 1` and
//! `numerator_prefactor = 1`.
//!
//! - DOT fidelity: a diagram read back from its DOT by `import graphs` gives
//!   the GammaLoop graph of its complete JSON form, field by field (name,
//!   overall factor with the Wick sign, prefactor, projector, every vertex
//!   rule and numerator, every edge, the momentum basis).
//! - The toy through the binary: the records hold the keys that
//!   `evaluate_forest` gives in process for the same graphs, and graph (a)
//!   equals the hand-written DOT graph (a) of the forest's own toy tests
//!   (`crates/gammalooprs/tests/uv_bmhv_toy.rs`) times the product of its four
//!   couplings, the relation those tests check against the oracle.
//! - The loop normalisation and the rule for inserted couplings (written in
//!   `docs/products/gammaloop/content/dot-input.typ`): the records of graph (a), the contact graph (c'), the toy's child
//!   and its calibration bubble equal `N_L` times the exact oracle
//!   (`toy_values.json`) and the hand-written graphs of the forest's tests
//!   times their coupling products; with the remainder's coupling at
//!   `i/(16 pi^2) x 1/6` the physical sum of (a) and (c'), each record taken
//!   with its own `N_L`, is the report's `eta/(72 eps^2) - 5 eta/(432 eps)`,
//!   and the wrong couplings and a wrong sign are seen.
//! - Resume and failures: a second run computes nothing; a run killed in the
//!   middle and resumed writes the same bytes as an uninterrupted run; two
//!   processes over two halves of the DOT set write the same records as one;
//!   a graph the scheme refuses is recorded `refused` with the named error, a
//!   graph whose evaluation fails is recorded `failed`, and each ends its
//!   process behind its record: a later graph is evaluated by a new process,
//!   which starts with empty stores; a graph whose process was killed is
//!   evaluated again at `--resume`, with the bytes of an uninterrupted run; a
//!   graph that started twice without a record is recorded `failed`.
//! - The capabilities and the refusals of the options: a coupling whose
//!   expansion holds the tag (refused by name), `--symbolic-couplings` under BMHV (refused); a records file
//!   another process writes.
//! - The wall limit: a graph still running after it is recorded `timed_out`
//!   and the process ends; `--resume` continues; a graph whose record was
//!   deleted is evaluated again.

use std::{
    collections::BTreeMap,
    fs,
    os::unix::process::ExitStatusExt,
    path::{Path, PathBuf},
    process::{Command, ExitStatus, Output, Stdio},
    sync::Arc,
    time::{Duration, Instant},
};

use feynkit_graph::FeynmanDiagram;
use gammaloop_api::commands::{
    import::Import,
    renormalize::{self, canonical_dummies},
};
use gammalooprs::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::{parse::IntoFinalizedRuntimeGraph, Graph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        evaluation::{evaluate_forest, ForestRequest, KeyForm, LaurentKeys, RecordLevel},
        settings::VakintSettings,
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
    },
};
use serde_json::Value;
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    symbol,
};

#[path = "../../gammalooprs/tests/helpers/by_value.rs"]
mod by_value;

const TOY_MODEL: &str = "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json";
const TOY_DOT_GRAPH_A: &str = "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/graph_a.dot";
const TOY_VALUES: &str = "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_values.json";
const TOY_DOTS: &str = "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop";

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn fixtures() -> PathBuf {
    repository().join("tests/resources/renormalize_records")
}

fn read_json(path: &Path) -> Value {
    serde_json::from_str(
        &fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// A model path of the manifest: relative to the fixture directory, else to
/// the repository.
fn model_path(directory: &Path, name: &str) -> PathBuf {
    let local = directory.join(name);
    if local.exists() {
        local
    } else {
        repository().join(name)
    }
}

fn load_model(path: &Path) -> Model {
    Model::from_json(&fs::read_to_string(path).unwrap())
        .unwrap_or_else(|e| panic!("{}: {e:?}", path.display()))
}

// ------------------------------------------------------------------ DOT fidelity

fn canonical(atom: &Atom) -> String {
    atom.to_canonical_string()
}

/// The two graphs agree in every field that the forest reads.
fn assert_same_graph(direct: &Graph, via_dot: &Graph, what: &str) {
    assert_eq!(direct.name, via_dot.name, "{what}: name");
    assert_eq!(
        canonical(&direct.overall_factor),
        canonical(&via_dot.overall_factor),
        "{what}: overall factor"
    );
    assert_eq!(
        canonical(&direct.global_prefactor.num),
        canonical(&via_dot.global_prefactor.num),
        "{what}: numerator prefactor"
    );
    assert_eq!(
        canonical(&direct.global_prefactor.projector),
        canonical(&via_dot.global_prefactor.projector),
        "{what}: projector"
    );
    let vertices = |graph: &Graph| {
        graph
            .underlying
            .iter_nodes()
            .map(|(node, _, vertex)| {
                (
                    usize::from(node),
                    vertex.vertex_rule,
                    canonical(&vertex.num.value),
                )
            })
            .collect::<Vec<_>>()
    };
    let (a, b) = (vertices(direct), vertices(via_dot));
    assert_eq!(a.len(), b.len(), "{what}: vertex count");
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.0, y.0, "{what}: vertex order");
        assert_eq!(x.1, y.1, "{what}: vertex rule of vertex {}", x.0);
        assert!(x.1.is_some(), "{what}: vertex {} has no rule", x.0);
        assert_eq!(x.2, y.2, "{what}: numerator of vertex {}", x.0);
    }
    let edges = |graph: &Graph| {
        graph
            .underlying
            .iter_edges()
            .map(|(pair, edge, data)| {
                (
                    usize::from(edge),
                    format!("{pair:?}"),
                    format!("{:?}", data.data.particle),
                    canonical(&data.data.num.value),
                    data.data.is_dummy,
                )
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(edges(direct), edges(via_dot), "{what}: edges");
    assert_eq!(
        format!(
            "{:?} {:?}",
            direct.loop_momentum_basis.loop_edges, direct.loop_momentum_basis.ext_edges
        ),
        format!(
            "{:?} {:?}",
            via_dot.loop_momentum_basis.loop_edges, via_dot.loop_momentum_basis.ext_edges
        ),
        "{what}: momentum basis"
    );
}

/// Every diagram of the manifest in `directory`: `import graphs` of its DOT
/// equals the GammaLoop graph of its complete JSON form. Returns the number
/// of diagrams and of those with a hatted slot.
fn assert_dot_fidelity(directory: &Path) -> (usize, usize) {
    test_initialise().unwrap();
    let manifest = read_json(&directory.join("manifest.json"));
    let mut models: BTreeMap<String, Model> = BTreeMap::new();
    let (mut count, mut split) = (0, 0);
    for entry in manifest["graphs"].as_array().expect("a list of graphs") {
        let model_name = entry["model"].as_str().unwrap().to_owned();
        let model = models
            .entry(model_name.clone())
            .or_insert_with(|| load_model(&model_path(directory, &model_name)));
        let part = entry["part"].as_str().unwrap();
        let name = entry["name"].as_str().unwrap();
        let base = directory.join(part).join(name);
        let json = fs::read_to_string(base.with_extension("json")).unwrap();
        let direct = FeynmanDiagram::from_json(Arc::new(model.clone()), &json)
            .unwrap_or_else(|e| panic!("{name}: from_json: {e:?}"))
            .to_gamma_loop_graph(None, true)
            .unwrap_or_else(|e| panic!("{name}: to_gamma_loop_graph: {e:?}"));
        let mut via_dot = Import::load_graphs(&base.with_extension("dot"), model)
            .unwrap_or_else(|e| panic!("{name}: import graphs: {e:?}"));
        assert_eq!(via_dot.len(), 1, "{name}: one diagram per DOT file");
        assert_same_graph(&direct, &via_dot.remove(0), name);
        count += 1;
        let text = fs::read_to_string(base.with_extension("dot")).unwrap();
        if text.contains("mink(UFO::{}::dh") {
            split += 1;
        }
    }
    (count, split)
}

/// The committed fixtures: the toy's diagrams and one diagram of twelve
/// ghost-number-1 classes of the one-family model; every one-family diagram
/// carries a hatted slot.
#[test]
fn dot_fidelity_of_the_committed_diagrams() {
    let (count, split) = assert_dot_fidelity(&fixtures());
    let manifest = read_json(&fixtures().join("manifest.json"));
    let one_family = manifest["graphs"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|entry| entry["part"] == "one_family")
        .count();
    assert!(one_family >= 10, "{one_family} one-family diagrams");
    assert_eq!(count, manifest["graphs"].as_array().unwrap().len());
    assert!(split >= one_family, "{split} diagrams with a hatted slot");
}

// ------------------------------------------------------------------ the binary

const BMHV_SETTINGS: &str = r#"[global.generation.uv]
generate_integrated = true

[global.generation.uv.lorentz_scheme]
scheme = "bmhv"

[global.generation.uv.vakint]
evaluation_methods = ["rustred"]

[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
"#;

/// The settings file of a conventional run: [`BMHV_SETTINGS`] without the Lorentz scheme.
const CONVENTIONAL_SETTINGS: &str = r#"[global.generation.uv]
generate_integrated = true

[global.generation.uv.vakint]
evaluation_methods = ["rustred"]

[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
"#;

/// The settings of the conventional binary runs, in process.
fn conventional() -> UVgenerationSettings {
    UVgenerationSettings {
        generate_integrated: true,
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

/// The settings of the binary runs, in process.
fn bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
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
        generate_integrated: true,
        ..Default::default()
    }
}

/// A scratch directory with the settings file and the toy's DOT files under
/// the ids the adapter would give them (`feynkit_name`).
struct Workspace {
    _directory: tempfile::TempDir,
    root: PathBuf,
    model: PathBuf,
}

/// The toy's graphs for the binary: graph (a), the contact graph (c') and,
/// with `refused`, the graph whose singular counterterm coupling holds a
/// power of epsilon (`V_D_EPS`).
fn toy_graphs(refused: bool) -> Vec<(String, PathBuf)> {
    let manifest = read_json(&fixtures().join("manifest.json"));
    let mut graphs = Vec::new();
    for entry in manifest["graphs"].as_array().unwrap() {
        let part = entry["part"].as_str().unwrap();
        let name = entry["name"].as_str().unwrap();
        let vertices: Vec<&str> = entry["vertices"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_str().unwrap())
            .collect();
        let id = match part {
            "toy" if vertices.contains(&"V_D") => "toy_a",
            "toy" if vertices.contains(&"V_HATDELTA1") => "toy_c_prime",
            "toy_refused" if refused && vertices.contains(&"V_D_EPS") => "toy_refused_eps",
            _ => continue,
        };
        graphs.push((
            id.to_owned(),
            fixtures().join(part).join(format!("{name}.dot")),
        ));
    }
    graphs.sort();
    assert_eq!(graphs.len(), if refused { 3 } else { 2 }, "{graphs:?}");
    graphs
}

/// The toy's one-loop graphs: the child of graph (a) (`toy_child`) and the
/// calibration bubble (`toy_bubble`).
fn toy_one_loop_graphs() -> Vec<(String, PathBuf)> {
    let manifest = read_json(&fixtures().join("manifest.json"));
    let mut graphs: Vec<(String, PathBuf)> = manifest["graphs"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|entry| entry["part"] == "toy_one_loop")
        .map(|entry| {
            let name = entry["name"].as_str().unwrap();
            let id = if name.starts_with("toy_child") {
                "toy_child"
            } else {
                "toy_bubble"
            };
            (
                id.to_owned(),
                fixtures().join("toy_one_loop").join(format!("{name}.dot")),
            )
        })
        .collect();
    graphs.sort();
    assert_eq!(
        graphs.iter().map(|(id, _)| id.as_str()).collect::<Vec<_>>(),
        ["toy_bubble", "toy_child"]
    );
    graphs
}

impl Workspace {
    fn new() -> Self {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path().to_path_buf();
        fs::write(root.join("settings.toml"), BMHV_SETTINGS).unwrap();
        Self {
            _directory: directory,
            root,
            model: repository().join(TOY_MODEL),
        }
    }

    /// Write `graphs` into `<root>/<name>/`, each under its id, in the order
    /// of the ids (file names `<id>.dot`, read in sorted order).
    fn dots(&self, name: &str, graphs: &[(String, PathBuf)]) -> PathBuf {
        let directory = self.root.join(name);
        fs::create_dir_all(&directory).unwrap();
        for (id, source) in graphs {
            let text = fs::read_to_string(source).unwrap();
            let start = text.find("feynkit_name=\"").expect("a diagram name") + 14;
            let end = start + text[start..].find('"').unwrap();
            let text = format!("{}{}{}", &text[..start], id, &text[end..]);
            fs::write(directory.join(format!("{id}.dot")), text).unwrap();
        }
        directory
    }

    fn command(&self, state: &str, commands: &str) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_gammaloop"));
        command
            .current_dir(&self.root)
            .arg("--clean-state")
            .arg("-s")
            .arg(self.root.join(state))
            .arg("-n")
            .arg("run")
            .arg("-c")
            .arg(commands)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        command
    }

    fn records_commands(&self, dots: &Path, records: &Path, options: &str) -> String {
        format!(
            "set global file {}; import model {}; import graphs {} -p toy -i graphs; \
             renormalize -p toy -i graphs --records {} {options}; quit",
            self.root.join("settings.toml").display(),
            self.model.display(),
            dots.display(),
            records.display()
        )
    }

    /// Run `renormalize --records` over `dots` to completion: every graph has a record. The last line of the journal
    /// counts the records of the file that have no value, also those of an earlier process, and the exit status is 0 only
    /// if there is none, else 123.
    fn records(&self, dots: &Path, records: &Path, options: &str) -> Output {
        let state = format!("state_{}", records.file_stem().unwrap().to_string_lossy());
        let output = self
            .command(&state, &self.records_commands(dots, records, options))
            .output()
            .unwrap();
        assert!(
            finished(records),
            "the run did not finish:\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let written = lines(records);
        let count = |status: &str| written.iter().filter(|line| line["status"] == status).count();
        let last = lines(&journal(records)).pop().unwrap();
        for status in ["refused", "failed"] {
            assert_eq!(last[status], count(status), "{status}: {last}");
        }
        assert_eq!(last["timed_out"].as_u64().unwrap_or(0), count("timed_out") as u64, "{last}");
        let status = if count("ok") == written.len() { 0 } else { 123 };
        assert_eq!(output.status.code(), Some(status), "{last}");
        assert_eq!(early_traces(&output), ["0 texts asked, 0 refused"], "the toy has no Dirac matrix");
        output
    }

    /// Run `renormalize --records` over `dots` to a graph without a value, whose record is returned: the process ends
    /// behind it with the exit status of its end, and the journal's last line is `stopped` and names the graph.
    fn ended(&self, dots: &Path, records: &Path, options: &str) -> Value {
        let state = format!("state_{}", records.file_stem().unwrap().to_string_lossy());
        let output = self
            .command(&state, &self.records_commands(dots, records, options))
            .output()
            .unwrap();
        let text = format!(
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let record = lines(records).pop().unwrap_or_else(|| panic!("no record:\n{text}"));
        let (status, reason) = end_of(&record);
        assert_eq!(output.status.code(), Some(status), "{record}\n{text}");
        let last = lines(&journal(records)).pop().unwrap();
        assert_eq!(last["event"], "stopped", "{last}");
        assert_eq!(last["id"], record["id"], "{last}");
        assert_eq!(last["reason"], reason, "{last}");
        record
    }

    /// Start `renormalize --records` over `dots` and kill the process as soon as `reached` holds. A process that ends
    /// before that is no error here: its status says whether it was killed or ended by itself. With it, what the
    /// process printed.
    fn killed(
        &self,
        dots: &Path,
        records: &Path,
        options: &str,
        reached: impl Fn() -> bool,
    ) -> (ExitStatus, String) {
        let name = records.file_stem().unwrap().to_string_lossy().into_owned();
        // Into a file: nobody reads a pipe while the process runs, and a full one would stop it (the toy's two-loop
        // graph alone writes about 40 kB of log lines before its record).
        let log = self.root.join(format!("{name}.log"));
        let printed = fs::File::create(&log).unwrap();
        let mut child = self
            .command(
                &format!("state_{name}"),
                &self.records_commands(dots, records, options),
            )
            .stdout(printed.try_clone().unwrap())
            .stderr(printed)
            .spawn()
            .unwrap();
        let begun = Instant::now();
        let mut in_time = true;
        while in_time && !reached() && child.try_wait().unwrap().is_none() {
            std::thread::sleep(Duration::from_millis(1));
            in_time = begun.elapsed() < Duration::from_secs(600);
        }
        // no error if the process has ended
        child.kill().unwrap();
        let status = child.wait().unwrap();
        let printed = String::from_utf8_lossy(&fs::read(&log).unwrap()).into_owned();
        assert!(in_time, "not at the point of the kill after 600 s:\n{printed}");
        (status, printed)
    }
}

/// What the log of a process says about the closed traces before the integration, without the words in front of it.
fn early_traces(output: &Output) -> Vec<String> {
    let text = [&output.stdout, &output.stderr].map(|text| String::from_utf8_lossy(text)).concat();
    text.lines()
        .filter_map(|line| line.split_once("Early closed traces: "))
        .map(|(_, said)| said.trim_end().to_owned())
        .collect()
}

/// The signal of `Child::kill`.
const SIGKILL: i32 = 9;

/// How the process ends behind a graph without a value: its exit status and the `reason` of the journal's last line.
fn end_of(record: &Value) -> (i32, &'static str) {
    match record["status"].as_str() {
        Some("refused") => (120, "refused"),
        Some("failed") if record["error"].as_str().unwrap().starts_with("panic: ") => {
            (122, "panicked")
        }
        Some("failed") => (121, "failed"),
        _ => panic!("not a graph without a value: {record}"),
    }
}

fn lines(path: &Path) -> Vec<Value> {
    fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}

/// The complete lines of a file that a process is writing or was killed at: a last line without its newline is left
/// out.
fn complete_lines(path: &Path) -> Vec<Value> {
    let bytes = fs::read(path).unwrap_or_default();
    let end = bytes.iter().rposition(|byte| *byte == b'\n').map_or(0, |at| at + 1);
    bytes[..end]
        .split_inclusive(|byte| *byte == b'\n')
        .map(|line| serde_json::from_slice(line).unwrap())
        .collect()
}

/// The number of complete `started` lines in the journal of `records`.
fn starts(records: &Path) -> usize {
    complete_lines(&journal(records))
        .iter()
        .filter(|line| line["event"] == "started")
        .count()
}

fn journal(records: &Path) -> PathBuf {
    PathBuf::from(format!("{}.journal", records.display()))
}

/// The journal's last line is `finished`.
fn finished(records: &Path) -> bool {
    lines(&journal(records))
        .last()
        .is_some_and(|line| line["event"] == "finished")
}

fn events(records: &Path, event: &str) -> Vec<Value> {
    lines(&journal(records))
        .into_iter()
        .filter(|line| line["event"] == event)
        .collect()
}

/// The keys of a record (or of an element record) as atoms.
fn record_keys(keys: &Value) -> LaurentKeys {
    keys.as_array()
        .expect("a list of keys")
        .iter()
        .map(|key| {
            let value = Atom::parse(
                key["value"].as_str().unwrap(),
                "renormalize_records",
                Default::default(),
            )
            .unwrap();
            (
                (
                    key["r"].as_u64().unwrap() as u32,
                    key["k"].as_u64().unwrap() as u32,
                ),
                value,
            )
        })
        .collect()
}

/// Equal keys as values; dummy labels are compared after the canonical
/// renaming the records apply.
fn assert_same_keys(actual: &LaurentKeys, expected: &LaurentKeys, what: &str) {
    assert_eq!(
        actual.keys().collect::<Vec<_>>(),
        expected.keys().collect::<Vec<_>>(),
        "{what}: keys"
    );
    for (key, value) in actual {
        let difference = (canonical_dummies(value) - canonical_dummies(&expected[key])).expand();
        assert!(
            difference.is_zero(),
            "{what} {key:?}: {value} against {}",
            expected[key]
        );
    }
}

fn ufo(name: &str) -> Atom {
    Atom::var(symbol!(format!("UFO::{name}")))
}

/// `Z(G)` from its keys, with the squares of the external momentum `P(0)` in
/// `4 + dh` (barred plus hatted), as the forest's toy tests write it.
fn assemble(keys: &LaurentKeys) -> Atom {
    let epsilon = Atom::var(GS.dim_epsilon);
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in keys {
        value += coefficient * ufo("eta").pow(*r as i64) / epsilon.pow(*k as i64);
    }
    let square = |dimension: Atom| {
        let p = symbolica::function!(GS.external_mom, 0, Minkowski {}.to_symbolic([dimension]));
        symbolica::function!(SPENSO_TAG.dot, &p, &p)
    };
    let (hat, bar) = (
        Atom::var(symbol!("renormalize_records::ph2")),
        Atom::var(symbol!("renormalize_records::pb2")),
    );
    value
        .replace(square(Atom::var(GS.dim)))
        .with(&bar + &hat)
        .replace(square(ufo("dh")))
        .with(hat)
        .replace(square(Atom::num(4)))
        .with(bar)
        .expand()
}

/// The hand-written DOT graph (a) of the forest's toy tests, with the vertex
/// rules its `int_id`s name (GammaLoop's DOT reader keeps an explicit `num`
/// and drops the `int_id`; those tests restore it the same way).
fn dot_graph_a(model: &Model) -> Graph {
    dot_graph(model, &repository().join(TOY_DOT_GRAPH_A))
}

/// A hand-written DOT graph of the forest's toy tests (see [`dot_graph_a`]).
fn dot_graph(model: &Model, path: &Path) -> Graph {
    let dot = fs::read_to_string(path).unwrap();
    let mut graphs: Vec<Graph> = dot.as_str().into_finalized_runtime_graph(model).unwrap();
    let mut graph = graphs.remove(0);
    let mut rules = BTreeMap::new();
    for line in dot.lines().map(str::trim) {
        let (Some(open), Some(start)) = (line.find(" ["), line.find("int_id=\"")) else {
            continue;
        };
        if line[..open].contains("->") {
            continue;
        }
        let rest = &line[start + 8..];
        rules.insert(
            line[..open].trim().to_owned(),
            rest[..rest.find('"').unwrap()].to_owned(),
        );
    }
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        if let Some(rule) = rules.get(&vertex.name.value) {
            vertex.vertex_rule = Some(model.vertex_rule_id(rule).unwrap());
        }
    }
    graph
}

/// (ii) The toy through the binary: the records equal the in-process forest
/// of the same graphs, element by element; graph (a) equals the forest's
/// hand-written DOT graph (a) times the product of its four couplings.
#[test]
fn records_of_the_toy_are_the_forest_keys() {
    test_initialise().unwrap();
    let workspace = Workspace::new();
    let graphs = toy_graphs(false);
    let dots = workspace.dots("dots", &graphs);
    let records_path = workspace.root.join("records.jsonl");
    workspace.records(&dots, &records_path, "");
    let records = lines(&records_path);
    assert_eq!(records.len(), 2);

    let model = load_model(&repository().join(TOY_MODEL));
    for (record, (id, dot)) in records.iter().zip(&graphs) {
        assert_eq!(record["schema"], renormalize::RECORD_SCHEMA);
        assert_eq!(record["id"], id.as_str());
        assert_eq!(record["status"], "ok", "{record}");
        assert_eq!(
            record["loops"],
            if id == "toy_a" { 2 } else { 1 },
            "{id}: the graph's loop count"
        );
        assert_eq!(record["gammaloop_id"], renormalize::gammaloop_id());
        assert_eq!(record["lorentz_scheme"], "bmhv");
        assert_eq!(record["record_level"], "elements");
        assert_eq!(record["couplings"], "input_parameters");
        assert!(record.get("symbolic_couplings").is_none());
        // The evidence is written only when non-empty; an order-1 or order-2 record holds no master constant, so no
        // `master_constants_found` member anywhere (the record and its elements)
        assert!(record.get("master_constants_found").is_none(), "{id}");
        for element in record["elements"].as_array().into_iter().flatten() {
            assert!(element.get("master_constants_found").is_none(), "{id}: {element}");
            assert!(element.get("master_constants_found_before_mass_identification").is_none(), "{id}: {element}");
        }
        // The forest's key form under BMHV, written through (its keys not
        // renamed). A FORMAT pin on purpose: the record names its key form.
        assert_eq!(record["key_form"], "bmhv_blocks/2");
        assert_eq!(
            record["key_form"],
            renormalize::record_key_form(KeyForm::BMHV_BLOCKS)
        );
        let legs = record["legs"].as_array().unwrap();
        assert_eq!(legs.len(), 2);
        assert_eq!(
            (legs[0]["momentum"].clone(), legs[0]["particle"].clone()),
            (Value::from(0), Value::from("G"))
        );
        assert_eq!(legs[1]["particle"], "E");

        let mut graph = Import::load_graphs(dot, &model).unwrap().remove(0);
        let in_process = evaluate_forest(
            &mut graph,
            &model,
            &bmhv(),
            &ForestRequest {
                records: RecordLevel::Elements,
            },
        )
        .unwrap();
        assert_same_keys(&record_keys(&record["keys"]), &in_process.keys, id);
        // the witness C12 of the graph, as the engine computed it
        assert_eq!(
            record["c12"],
            renormalize::c12_json(&in_process.c12),
            "{id}: c12"
        );
        assert_eq!(record["c12"]["computed"], true, "{id}: c12 computed");
        let elements = record["elements"].as_array().unwrap();
        assert_eq!(elements.len(), in_process.elements.len(), "{id}: elements");
        for (element, expected) in elements.iter().zip(&in_process.elements) {
            assert_eq!(element["support"], serde_json::json!(expected.support));
            assert_eq!(element["loops"], expected.loops);
            assert_eq!(element["dod"], expected.dod);
            assert_eq!(element["ghost_number"], expected.ghost_number);
            assert_eq!(
                element["ct_identifier"],
                serde_json::to_value(&expected.ct_identifier).unwrap()
            );
            match &expected.value {
                Some(value) => assert_same_keys(&record_keys(&element["value"]), value, id),
                None => assert!(element["value"].is_null()),
            }
        }
        assert!(
            elements.iter().any(|element| !element["value"].is_null()),
            "{id}: a subtracted element"
        );
    }

    // Graph (a) against the forest's own toy graph (a).
    let values = read_json(&repository().join(TOY_VALUES));
    let ratio = Atom::parse(
        values["feynkit_graph_a_over_dot_graph_a"].as_str().unwrap(),
        "UFO",
        Default::default(),
    )
    .unwrap();
    let mut graph_a = dot_graph_a(&model);
    let dot_a = evaluate_forest(&mut graph_a, &model, &bmhv(), &ForestRequest::default()).unwrap();
    // By value: the ratio is a product of `UFO::GC_*` symbols, which the
    // engine writes in the model's input parameters (`by_value`).
    by_value::assert_keys(
        &bmhv(),
        &model,
        &record_keys(&records[0]["keys"]),
        &dot_a
            .keys
            .iter()
            .map(|(key, value)| (*key, (&ratio * value).expand()))
            .collect(),
        &format!("graph (a) against {ratio} x the DOT graph (a)"),
    );
}

// ------------------------------------------------------------------ the loop normalisation

/// `c`: Vakint's `MSbar` over `FMFTandMATAD` normalisation at one loop and
/// `mu = 1`, its `eps^0` coefficient, times GammaLoop's additional
/// normalisation, all read from GammaLoop's own Vakint settings (the
/// `per_loop_factor` of the forest's toy tests, written again for this crate:
/// no new dependency).
fn per_loop_factor() -> Atom {
    let expression = |name: &str| {
        let settings = VakintSettings {
            normalization: name.into(),
            ..Default::default()
        };
        settings
            .true_settings()
            .integral_normalization_factor
            .to_expression()
    };
    let parse = |text: &str| Atom::parse(text, "vakint", Default::default()).unwrap();
    let bind = |atom: Atom| {
        atom.replace(parse("n_loops"))
            .with(Atom::num(1))
            .replace(parse("log_mu_sq"))
            .with(Atom::Zero)
    };
    let ratio = bind(parse(&expression("MSbar"))) / bind(parse(&expression("FMFTandMATAD")));
    let epsilon = parse("eps");
    let AtomView::Var(epsilon) = epsilon.as_view() else {
        unreachable!()
    };
    let series = ratio.series(epsilon.get_symbol(), Atom::Zero, 2).unwrap();
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading * parse(&VakintSettings::default().additional_normalization)).expand()
}

/// `N_L = -i^(1-L) c^L`.
fn loop_normalisation(c: &Atom, loops: i64) -> Atom {
    (-(Atom::i().pow(1 - loops) * c.pow(loops))).expand()
}

fn invariant(name: &str) -> Atom {
    Atom::var(symbol!(format!("renormalize_records::{name}")))
}

/// A value of `toy_values.json` in the variables of [`assemble`]: `pb2`,
/// `ph2`, and the child's external squares `k2 = pb2 + ph2`, `kh2 = ph2`.
fn oracle(values: &Value, key: &str) -> Atom {
    let (bar, hat) = (invariant("pb2"), invariant("ph2"));
    let mut value = Atom::parse(
        values[key].as_str().unwrap(),
        "renormalize_records_oracle",
        Default::default(),
    )
    .unwrap();
    for (name, atom) in [
        ("eta", ufo("eta")),
        ("eps", Atom::var(GS.dim_epsilon)),
        ("pb2", bar.clone()),
        ("ph2", hat.clone()),
        ("k2", &bar + &hat),
        ("kh2", hat),
    ] {
        value = value
            .replace(Atom::var(symbol!(format!(
                "renormalize_records_oracle::{name}"
            ))))
            .with(atom);
    }
    value.expand()
}

/// The physical projection: `phat -> 0`.
fn physical(value: &Atom) -> Atom {
    value.replace(invariant("ph2")).with(Atom::Zero).expand()
}

/// Equal BY VALUE through the engine's functions (`by_value`: a coupling
/// symbol `UFO::GC_*` of the expected side written in the toy model's input
/// parameters, the difference zero in the engine's canonical form).
fn assert_equal(actual: &Atom, expected: &Atom, what: &str) {
    let model = load_model(&repository().join(TOY_MODEL));
    by_value::assert_value(&bmhv(), &model, actual, expected, what);
}

/// `value` with the couplings `couplings` set BY VALUE
/// (`by_value::set_couplings`: through the coupling as the engine writes it
/// in the toy model's input parameters).
fn with_couplings(value: &Atom, couplings: &[(&str, Atom)]) -> Atom {
    let model = load_model(&repository().join(TOY_MODEL));
    by_value::set_couplings(&model, value, couplings)
}

/// (ii) The loop normalisation and the rule for inserted couplings (CONTRACT
/// 3.1), absolute, on records of the binary against the exact oracle of the
/// toy (`toy_values.json`, computed with sympy by the oracle scripts named in
/// its provenance) and against the hand-written graphs of the forest's toy
/// tests (another author, another route into the forest):
/// - `c = -i/(16 pi^2)`, computed from Vakint's normalisation strings;
/// - graph (a), two loops: `N_2 x i^(L-1) x oracle`; the contact graph (c'),
///   one loop: `N_1 x 6 GC_HATDELTA1 x oracle` (the model's `SU_HAT = khat^2`
///   against the oracle's remainder `khat^2/6`); the child and the
///   calibration bubble, one loop: `N_1` times the oracle times their
///   coupling products and symmetry factors;
/// - the rule: with the remainder's coupling `i (16 pi^2)^-1 x 1/6`, every
///   record divided by its own `N_L` and multiplied by `(16 pi^2)^l` (`l` the
///   loop order of its inserted vertex), the physical sum of (a) and (c') is
///   `i x pb2 (eta/(72 eps^2) - 5 eta/(432 eps))` (the toy's
///   `1/72`, `-5/432` in the report's normalisation `i^(n-1) x oracle`);
/// - negative controls: the coupling `c` (what the forest's test sets for its
///   hand-written (c'), which carries the `1/6` itself), the coupling `c/6`
///   (right only for the other bookkeeping, every graph of order `n` divided
///   by `-(c^n)`, also checked) and the sign of graph (a) flipped are seen.
#[test]
fn records_carry_the_loop_normalisation_and_the_inserted_coupling_rule() {
    test_initialise().unwrap();
    let workspace = Workspace::new();
    // One integrand holds graphs with one set of external legs: G -> E, G -> F and F -> F apart.
    let one_loop = toy_one_loop_graphs();
    let mut records: BTreeMap<String, Value> = BTreeMap::new();
    for (name, graphs) in [
        ("toy", toy_graphs(false)),
        ("child", one_loop[1..].to_vec()),
        ("bubble", one_loop[..1].to_vec()),
    ] {
        let dots = workspace.dots(name, &graphs);
        let path = workspace.root.join(format!("{name}.jsonl"));
        workspace.records(&dots, &path, "");
        records.extend(
            lines(&path)
                .into_iter()
                .map(|record| (record["id"].as_str().unwrap().to_owned(), record)),
        );
    }
    let keys = |id: &str| -> Atom {
        assert_eq!(records[id]["status"], "ok", "{id}");
        assemble(&record_keys(&records[id]["keys"]))
    };
    let loops: BTreeMap<&str, i64> = records
        .iter()
        .map(|(id, record)| (id.as_str(), record["loops"].as_i64().unwrap()))
        .collect();
    assert_eq!(
        loops,
        BTreeMap::from([
            ("toy_a", 2),
            ("toy_bubble", 1),
            ("toy_c_prime", 1),
            ("toy_child", 1)
        ])
    );
    let values = read_json(&repository().join(TOY_VALUES));
    let c = per_loop_factor();
    let sixteen_pi_squared = Atom::num(16) * Atom::var(Symbol::PI).pow(2);
    assert_equal(&c, &(-Atom::i() / &sixteen_pi_squared), "c = -i/(16 pi^2)");
    let n = |l: i64| loop_normalisation(&c, l);
    let one = |names: &[&'static str]| -> Vec<(&'static str, Atom)> {
        names.iter().map(|name| (*name, Atom::one())).collect()
    };

    let a = with_couplings(&keys("toy_a"), &one(&["GC_A", "GC_B", "GC_D", "GC_DELTA"]));
    assert_equal(
        &a,
        &(n(2) * Atom::i() * oracle(&values, "graph_a")),
        "graph (a) = N_2 x i x oracle",
    );
    let c_prime = with_couplings(&keys("toy_c_prime"), &one(&["GC_A", "GC_B"]));
    assert_equal(
        &c_prime,
        &(n(1) * Atom::num(6) * ufo("GC_HATDELTA1") * oracle(&values, "graph_c_prime")),
        "graph (c') = N_1 x 6 GC_HATDELTA1 x oracle",
    );
    assert_equal(
        &keys("toy_child"),
        &(n(1) * ufo("GC_D") * ufo("GC_DELTA") * oracle(&values, "child")),
        "the child = N_1 x GC_D GC_DELTA x oracle",
    );
    assert_equal(
        &keys("toy_bubble"),
        &(n(1) * ufo("GC_D").pow(2) * Atom::num((1, 2)) * oracle(&values, "calibration_bubble")),
        "the calibration bubble = N_1 x GC_D^2/2 x oracle",
    );

    // The rule for inserted couplings: the remainder of loop order 1 carries i (16 pi^2)^-1 times its coefficient 1/6.
    let rule = (Atom::i() / &sixteen_pi_squared * Atom::num((1, 6))).expand();
    assert_equal(&rule, &(-&c * Atom::num((1, 6))), "i/(96 pi^2) = -c/6");
    let order_two = |coupling: &Atom, sign_of_a: i64| -> Atom {
        let inserted = with_couplings(&c_prime, &[("GC_HATDELTA1", coupling.clone())]);
        let report = (&a * Atom::num(sign_of_a)) / n(2) + &sixteen_pi_squared * inserted / n(1);
        physical(&(report / Atom::i()))
    };
    let (pb2, eta, eps) = (invariant("pb2"), ufo("eta"), Atom::var(GS.dim_epsilon));
    let report = &pb2
        * (&eta / (Atom::num(72) * eps.pow(2)) - Atom::num(5) * &eta / (Atom::num(432) * &eps));
    let sum_physical = oracle(&values, "sum_physical");
    assert_equal(&sum_physical, &report, "toy_values' sum is the report's");
    assert_equal(
        &order_two(&rule, 1),
        &sum_physical,
        "(a) + (c') by the rule: 1/72, -5/432",
    );
    for (what, coupling, sign) in [
        ("coupling c", c.clone(), 1),
        ("coupling c/6", (&c * Atom::num((1, 6))).expand(), 1),
        ("graph (a) with the opposite sign", rule.clone(), -1),
    ] {
        assert!(
            !(order_two(&coupling, sign) - &sum_physical)
                .expand()
                .is_zero(),
            "the negative control '{what}' gives the report's sum"
        );
    }
    let per_order = physical(
        &((&a
            + with_couplings(
                &c_prime,
                &[("GC_HATDELTA1", (&c * Atom::num((1, 6))).expand())],
            ))
            / -(&c * &c)),
    );
    assert_equal(
        &per_order,
        &sum_physical,
        "the per-order bookkeeping of the forest's toy tests (coupling c/6, every graph / -(c^2))",
    );

    // The hand-written graphs, in process, times the coupling products of the model's vertex rules.
    let model = load_model(&repository().join(TOY_MODEL));
    for (id, file, ratio) in [
        (
            "toy_c_prime",
            "graph_c_prime.dot",
            Atom::num(6) * ufo("GC_A") * ufo("GC_B"),
        ),
        ("toy_child", "child.dot", ufo("GC_D") * ufo("GC_DELTA")),
        (
            "toy_bubble",
            "bubble_cal.dot",
            ufo("GC_D").pow(2) * Atom::num((1, 2)),
        ),
    ] {
        let mut graph = dot_graph(&model, &repository().join(TOY_DOTS).join(file));
        let hand = evaluate_forest(&mut graph, &model, &bmhv(), &ForestRequest::default()).unwrap();
        assert_equal(
            &keys(id),
            &(ratio * assemble(&hand.keys)),
            &format!("{id} against {file}"),
        );
    }
}

/// Under the BMHV scheme the forest writes every coupling in the model's input
/// parameters before its split into the keys, so a coupling whose expression
/// holds the evanescent tag (the remainder's `GC_HATDELTA1 = gX (1 + eta)`)
/// would have its `eta` counted in the key index `r`: the graph is recorded
/// REFUSED by name (`CouplingWithForestSymbol`, naming the coupling and the
/// tag) until the treatment of such couplings is defined (fail closed), and the
/// records say how couplings are written (`couplings` = `input_parameters`).
/// `--symbolic-couplings` has no meaning under BMHV and is refused by name
/// before any graph runs: no record, no journal, exit status 1.
#[test]
fn records_refuse_a_tagged_coupling_and_the_symbolic_flag() {
    test_initialise().unwrap();
    let mut workspace = Workspace::new();
    let mut definition = read_json(&repository().join(TOY_MODEL));
    for coupling in definition["couplings"].as_array_mut().unwrap() {
        if coupling["name"] == "GC_HATDELTA1" {
            coupling["expression"] = Value::from("gX*(1+eta)");
        }
    }
    let model = workspace.root.join("toy_model_tagged.json");
    fs::write(&model, serde_json::to_string(&definition).unwrap()).unwrap();
    let fingerprint = load_model(&model).fingerprint().to_string();
    let graphs: Vec<_> = toy_graphs(false)
        .into_iter()
        .filter(|(id, _)| id == "toy_c_prime")
        .collect();
    let dots = workspace.dots("dots", &graphs);
    // The DOT names the model it was generated from by its fingerprint.
    let file = dots.join("toy_c_prime.dot");
    let mut text = fs::read_to_string(&file).unwrap();
    let start = text.find("model_fingerprint=\"").unwrap() + 19;
    let end = start + text[start..].find('"').unwrap();
    text.replace_range(start..end, &fingerprint);
    fs::write(&file, text).unwrap();
    workspace.model = model;

    let refused = workspace.root.join("refused.jsonl");
    let record = &workspace.ended(&dots, &refused, "");
    assert_eq!(record["status"], "refused", "{record}");
    assert_eq!(record["refusal"], "CouplingWithForestSymbol", "{record}");
    assert_eq!(record["couplings"], "input_parameters", "{record}");
    assert!(record.get("symbolic_couplings").is_none(), "{record}");
    let error = record["error"].as_str().unwrap();
    assert!(
        error.contains("GC_HATDELTA1") && error.contains("'eta'"),
        "the refusal names the coupling and the tag: {error}"
    );

    let symbolic = workspace.root.join("symbolic.jsonl");
    let output = workspace
        .command(
            "state_symbolic",
            &workspace.records_commands(&dots, &symbolic, "--symbolic-couplings"),
        )
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("--symbolic-couplings is refused under the BMHV scheme"),
        "{stderr}"
    );
    assert_eq!(
        output.status.code(),
        Some(1),
        "a refused option fails the run"
    );
    assert!(!symbolic.exists() && !journal(&symbolic).exists());
}

/// `--wall-limit`: a graph still running after the limit is recorded
/// `timed_out` with the limit (no value), the journal says so, and the process
/// ends with status 124 before the next graph; `--resume` skips the timed-out
/// graph and finishes the run; a graph whose record is deleted is evaluated
/// again from its first attempt.
#[test]
fn records_with_a_wall_limit() {
    let workspace = Workspace::new();
    let dots = workspace.dots("dots", &toy_graphs(false));
    let records = workspace.root.join("limited.jsonl");
    let output = workspace
        .command(
            "state_limited",
            &workspace.records_commands(&dots, &records, "--wall-limit 0.01"),
        )
        .output()
        .unwrap();
    assert_eq!(
        output.status.code(),
        Some(124),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(early_traces(&output).len(), 1, "the line stands in the log at the wall limit too");
    let written = lines(&records);
    assert_eq!(written.len(), 1);
    assert_eq!(
        (
            written[0]["id"].clone(),
            written[0]["status"].clone(),
            written[0]["wall_limit"].clone(),
            written[0]["loops"].clone()
        ),
        (
            Value::from("toy_a"),
            Value::from("timed_out"),
            Value::from(0.01),
            Value::from(2)
        )
    );
    assert!(written[0].get("keys").is_none() && written[0].get("refusal").is_none());
    assert!(!finished(&records));
    let journal_lines = lines(&journal(&records));
    let kinds: Vec<&str> = journal_lines
        .iter()
        .map(|line| line["event"].as_str().unwrap())
        .collect();
    assert_eq!(kinds, ["begin", "started", "done", "stopped"]);
    assert_eq!(journal_lines[2]["status"], "timed_out");

    workspace.records(&dots, &records, "--resume");
    let after: Vec<(String, String)> = lines(&records)
        .iter()
        .map(|r| {
            (
                r["id"].as_str().unwrap().to_owned(),
                r["status"].as_str().unwrap().to_owned(),
            )
        })
        .collect();
    assert_eq!(
        after,
        [
            ("toy_a".to_owned(), "timed_out".to_owned()),
            ("toy_c_prime".to_owned(), "ok".to_owned())
        ]
    );

    // Deleting the timed-out record lets the graph run again, from its first attempt.
    let kept: String = fs::read_to_string(&records)
        .unwrap()
        .lines()
        .filter(|line| !line.contains("\"id\":\"toy_a\""))
        .map(|line| format!("{line}\n"))
        .collect();
    fs::write(&records, kept).unwrap();
    workspace.records(&dots, &records, "--resume");
    let last = lines(&records).pop().unwrap();
    assert_eq!(
        (last["id"].as_str(), last["status"].as_str()),
        (Some("toy_a"), Some("ok"))
    );
    let starts: Vec<u64> = events(&records, "started")
        .iter()
        .filter(|line| line["id"] == "toy_a")
        .map(|line| line["attempt"].as_u64().unwrap())
        .collect();
    assert_eq!(starts, [1, 1]);
}

/// The toy's contact graph (c') under the id `id` in `directory`, with its
/// `V_A` vertex numerator (and the diagram's numerator) multiplied by the
/// time component of the loop momentum, which the vacuum integration does not
/// take: the forest fails with an error that is not a refusal of the scheme
/// (an injected failing graph).
fn write_failing_graph(directory: &Path, id: &str) {
    let source = toy_graphs(false)
        .into_iter()
        .find(|(name, _)| name == "toy_c_prime")
        .unwrap()
        .1;
    let mut text = fs::read_to_string(source).unwrap();
    let start = text.find("feynkit_name=\"").expect("a diagram name") + 14;
    let end = start + text[start..].find('"').unwrap();
    text.replace_range(start..end, id);
    let component = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,\
                     spenso::tensor-label:q}::Q(3,spenso::cind(0))";
    for marker in [" numerator=\"", "interaction=\"V_A\", numerator=\""] {
        let start = text.find(marker).expect(marker) + marker.len();
        let end = start + text[start..].find('"').unwrap();
        let factor = format!("({})*{component}", &text[start..end]);
        text.replace_range(start..end, &factor);
    }
    fs::write(directory.join(format!("{id}.dot")), text).unwrap();
}

/// The toy's contact graph (c') under the id `id` with two rules that sum over an index: `q3(x) (q3(x) + q1(x))` in the
/// insertion and `q1(y) (q3(y) + q1(y))` in `V_A`, where `y` is a name of its own or, with `shared`, `x` again.
fn graph_with_two_sums(id: &str, shared: bool) -> String {
    let source = toy_graphs(false).into_iter().find(|(name, _)| name == "toy_c_prime").unwrap().1;
    let text = fs::read_to_string(source).unwrap();
    let q = |edge: u32, space: &str, vertex: u32| {
        format!(
            "gammalooprs::{{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:q}}\
             ::Q({edge},spenso::{{spenso::representation,spenso::self_dual}}::mink(UFO::{{}}::{space},gammalooprs::\
             {{spenso::index,spenso::index-label:v}}::vertex({vertex},1)))"
        )
    };
    let [q1, q3] = [1, 3].map(|edge| move |vertex| q(edge, "d", vertex));
    let y = if shared { 0 } else { 2 };
    let rules = [
        (format!("({})^2", q(3, "dh", 0)), format!("{0}*({0}+{1})", q3(0), q1(0))),
        (format!("{}*{}", q1(2), q3(2)), format!("({0}*{1}+{0}*{0})", q1(y), q3(y))),
        ("feynkit_name=\"D0\"".to_owned(), format!("feynkit_name=\"{id}\"")),
    ];
    rules.iter().fold(text, |text, (old, new)| {
        // a rule stands at its vertex and in the numerator of the diagram
        assert_eq!(text.matches(old.as_str()).count(), if old.starts_with("feynkit") { 1 } else { 2 }, "{old}");
        text.replace(old.as_str(), new)
    })
}

/// `renormalize` without `--records` keeps no record that could hold a refusal, so the refusal of a guard ends it: one
/// name for the sums of two rules is refused, and no text is written for the graph. With two names it has a value.
#[test]
fn the_plain_output_ends_on_the_refusal_of_a_guard() {
    let workspace = Workspace::new();
    for (id, shared) in [("two_names", false), ("one_name", true)] {
        let (dots, parts) = (workspace.root.join(id), workspace.root.join(format!("parts_{id}")));
        fs::create_dir_all(&dots).unwrap();
        fs::write(dots.join("graph.dot"), graph_with_two_sums(id, shared)).unwrap();
        let commands = format!(
            "set global file {}; import model {}; import graphs {} -p toy -i graphs; \
             renormalize -p toy -i graphs -o {}; quit",
            workspace.root.join("settings.toml").display(),
            workspace.model.display(),
            dots.display(),
            parts.display()
        );
        let output = workspace.command(&format!("state_{id}"), &commands).output().unwrap();
        let text = [&output.stdout, &output.stderr].map(|text| String::from_utf8_lossy(text)).concat();
        let written = fs::read_dir(&parts).unwrap().count();
        if shared {
            assert_eq!(output.status.code(), Some(1), "{text}");
            assert!(text.contains("split_product_inside"), "{text}");
            assert_eq!(written, 0);
        } else {
            assert_eq!(output.status.code(), Some(0), "{text}");
            assert_eq!(written, 2, "the part as text and as Typst source");
        }
    }
}

/// (iii) The status of every graph: the refused graph (a coupling with a
/// power of epsilon, refused by the BMHV admission) is `refused` with the
/// named error, the injected failing graph is `failed`, each after one
/// attempt, and each ends its process: the next one goes on with `--resume`.
/// A run with `--resume` over graphs that all have a record computes no graph
/// and leaves the records as they are; a graph that started twice without a
/// record is recorded `failed` without a third attempt, and ends its process
/// too.
#[test]
fn records_resume_and_failures() {
    let workspace = Workspace::new();
    let dots = workspace.dots("dots", &toy_graphs(true));
    write_failing_graph(&dots, "toy_zz_failing");
    let records = workspace.root.join("full.jsonl");
    let refused = workspace.ended(&dots, &records, "");
    assert_eq!(refused["id"], "toy_refused_eps");
    assert_eq!(lines(&records).len(), 3, "the graph behind the refused one has no record");
    let failing = workspace.ended(&dots, &records, "--resume");
    assert_eq!(failing["id"], "toy_zz_failing");
    let written = lines(&records);
    let attempts: BTreeMap<String, Value> = events(&records, "done")
        .iter()
        .map(|done| {
            (
                done["id"].as_str().unwrap().to_owned(),
                done["attempts"].clone(),
            )
        })
        .collect();
    let status: Vec<_> = written
        .iter()
        .map(|r| {
            (
                r["id"].as_str().unwrap().to_owned(),
                r["status"].as_str().unwrap().to_owned(),
                attempts[r["id"].as_str().unwrap()].as_u64().unwrap(),
                r["loops"].as_u64().unwrap(),
            )
        })
        .collect();
    let expected = [
        ("toy_a", "ok", 1, 2),
        ("toy_c_prime", "ok", 1, 1),
        ("toy_refused_eps", "refused", 1, 2),
        ("toy_zz_failing", "failed", 1, 1),
    ]
    .map(|(id, status, attempts, loops)| (id.to_owned(), status.to_owned(), attempts, loops));
    assert_eq!(status, expected);
    assert_eq!(written[2]["refusal"], "CouplingWithEpsilon");
    let error = written[2]["error"].as_str().unwrap();
    assert!(error.contains("power of epsilon"), "{error}");
    assert!(written[3].get("refusal").is_none(), "{}", written[3]);
    let error = written[3]["error"].as_str().unwrap();
    assert!(error.contains("unsupported slot argument on loop momentum"), "{error}");
    for record in &written[2..] {
        assert!(
            record.get("keys").is_none() && record.get("elements").is_none(),
            "no value in {record}"
        );
    }
    assert_eq!(events(&records, "started").len(), 4);
    assert!(events(&records, "finished").is_empty());

    let bytes = fs::read(&records).unwrap();
    workspace.records(&dots, &records, "--resume");
    let end = events(&records, "finished");
    assert_eq!(
        (
            end[0]["ok"].clone(),
            end[0]["failed"].clone(),
            end[0]["refused"].clone(),
            end[0]["skipped"].clone()
        ),
        (
            Value::from(0),
            Value::from(1),
            Value::from(1),
            Value::from(4)
        ),
        "every graph has a record of an earlier run, one failed and one refused"
    );
    assert_eq!(
        fs::read(&records).unwrap(),
        bytes,
        "resume rewrote a record"
    );
    assert_eq!(
        events(&records, "started").len(),
        4,
        "resume started a graph"
    );
    assert_eq!(events(&records, "skipped").len(), 3 + 4, "the second run and the third");

    // A crash, twice, on the second graph: two `started` lines, no record.
    let crashed = workspace.root.join("crashed.jsonl");
    let first: Vec<String> = bytes
        .split(|b| *b == b'\n')
        .take(1)
        .map(|line| String::from_utf8(line.to_vec()).unwrap())
        .collect();
    fs::write(&crashed, format!("{}\n", first[0])).unwrap();
    // (a tagged run's journal begins with its `begin` line)
    fs::write(
        journal(&crashed),
        "{\"event\":\"begin\"}\n\
         {\"event\":\"started\",\"id\":\"toy_c_prime\",\"attempt\":1}\n\
         {\"event\":\"started\",\"id\":\"toy_c_prime\",\"attempt\":2}\n",
    )
    .unwrap();
    for id in ["toy_c_prime", "toy_refused_eps", "toy_zz_failing"] {
        assert_eq!(workspace.ended(&dots, &crashed, "--resume")["id"], id);
    }
    let after = lines(&crashed);
    assert_eq!(after.len(), 4);
    assert_eq!(after[1]["id"], "toy_c_prime");
    assert_eq!(after[1]["status"], "failed");
    assert_eq!(after[1]["loops"], 1);
    assert!(
        after[1].get("attempts").is_none(),
        "no attempt count in a record"
    );
    assert_eq!(after[1]["error"], "no record after 2 attempts");
    assert_eq!(after[2], written[2], "the refused graph");
    // (The error text of a failure may name process-dependent dummy labels: only its status is compared.)
    assert_eq!(
        (after[3]["id"].clone(), after[3]["status"].clone()),
        (Value::from("toy_zz_failing"), Value::from("failed"))
    );
    let started: Vec<String> = events(&crashed, "started")
        .iter()
        .map(|e| e["id"].as_str().unwrap().to_owned())
        .collect();
    assert_eq!(
        started,
        [
            "toy_c_prime",
            "toy_c_prime",
            "toy_refused_eps",
            "toy_zz_failing"
        ],
        "no third start of the crashed graph; one start of each other graph"
    );

    // The `failed` record of the crashed graph deleted: it is evaluated again, from its first attempt (the starts
    // before its last record are spent), not recorded `failed` again.
    let kept: String = fs::read_to_string(&crashed)
        .unwrap()
        .lines()
        .filter(|line| !line.contains("\"id\":\"toy_c_prime\""))
        .map(|line| format!("{line}\n"))
        .collect();
    fs::write(&crashed, kept).unwrap();
    workspace.records(&dots, &crashed, "--resume");
    let retried = lines(&crashed).pop().unwrap();
    assert_eq!(retried["id"], "toy_c_prime");
    assert_eq!(retried["status"], "ok", "{retried}");
    let starts: Vec<u64> = events(&crashed, "started")
        .iter()
        .filter(|line| line["id"] == "toy_c_prime")
        .map(|line| line["attempt"].as_u64().unwrap_or(0))
        .collect();
    assert_eq!(starts, [1, 2, 1], "one fresh start after the deletion");
}

/// (iii) A list right, wrong, right: the process ends behind the second graph, the third one is not started, and the
/// next process gives it the bytes it has in a run of its own. The wrong graph is the refused one, then the failing
/// one.
#[test]
fn a_run_ends_at_the_first_graph_without_a_value() {
    let workspace = Workspace::new();
    let graphs = toy_graphs(true);
    // the contact graph (c') under an id behind both wrong ones
    let third = [("toy_zz_right".to_owned(), graphs[1].1.clone())];
    let alone = workspace.root.join("alone.jsonl");
    workspace.records(&workspace.dots("alone", &third), &alone, "");
    let alone = fs::read_to_string(&alone).unwrap();
    for (name, id, status) in [
        ("refused", "toy_refused_eps", "refused"),
        ("failing", "toy_failing", "failed"),
    ] {
        let dots = workspace.dots(name, &[graphs[0].clone(), third[0].clone()]);
        if status == "refused" {
            workspace.dots(name, &graphs[2..]);
        } else {
            write_failing_graph(&dots, id);
        }
        let records = workspace.root.join(format!("{name}.jsonl"));
        let wrong = workspace.ended(&dots, &records, "");
        assert_eq!(wrong["id"], id, "{wrong}");
        assert_eq!(wrong["status"], status, "{wrong}");
        let written = fs::read_to_string(&records).unwrap();
        let right = lines(&records);
        assert_eq!(right.len(), 2, "{name}: the third graph has no record");
        assert_eq!(right[0]["id"], "toy_a", "{name}");
        assert_eq!(right[0]["status"], "ok", "{name}");
        let kinds: Vec<Value> = lines(&journal(&records))
            .iter()
            .map(|line| line["event"].clone())
            .collect();
        assert_eq!(
            kinds,
            ["begin", "started", "done", "started", "done", "stopped"],
            "{name}: the third graph is not started"
        );
        // the third graph has a value, and the run does not end like one in which every graph has one
        let output = workspace.records(&dots, &records, "--resume");
        assert_eq!(output.status.code(), Some(123), "{name}");
        let last = events(&records, "finished").pop().unwrap();
        assert_eq!((&last["ok"], &last[status]), (&Value::from(1), &Value::from(1)), "{name}: {last}");
        assert_eq!(
            fs::read_to_string(&records).unwrap(),
            written + alone.as_str(),
            "{name}: the third graph's record"
        );
    }
}

/// A resumed run with `--group-record` names the graphs of the run that have no value, status 1, and writes no group file.
/// If the graph without a value is in the records file and not in the run, the group file is written, and the status says
/// that the file holds such a record.
#[test]
fn a_group_record_beside_a_graph_without_a_value() {
    let workspace = Workspace::new();
    let graphs = toy_graphs(true);
    let (all, right) = (workspace.dots("all", &graphs), workspace.dots("right", &graphs[..2]));
    let records = workspace.root.join("records.jsonl");
    let group = workspace.root.join("group.json");
    let options = format!("--resume --group-record {}", group.display());
    assert_eq!(workspace.ended(&all, &records, "")["id"], "toy_refused_eps");
    let output = workspace
        .command("state_group", &workspace.records_commands(&all, &records, &options))
        .output()
        .unwrap();
    let text = [output.stdout, output.stderr].map(|bytes| String::from_utf8_lossy(&bytes).into_owned()).concat();
    assert_eq!(output.status.code(), Some(1), "{text}");
    for words in ["no group record", "1 of 3 graphs", "toy_refused_eps"] {
        assert!(text.contains(words), "{words}: {text}");
    }
    assert!(!group.exists());
    let output = workspace.records(&right, &records, &options);
    assert_eq!(output.status.code(), Some(123));
    assert_eq!(read_json(&group)["graphs"].as_array().unwrap().len(), 2);
}

/// (iii) A graph whose process was killed has a start and no record: `--resume` evaluates it again, and the records
/// have the bytes of an uninterrupted run. The bound: a graph whose process was killed twice is recorded `failed`
/// without a third start and ends its process, and the next process goes on with the graph behind it.
#[test]
fn a_killed_graph_is_evaluated_again_at_resume() {
    let workspace = Workspace::new();
    let dots = workspace.dots("dots", &toy_graphs(false));
    let full = workspace.root.join("full.jsonl");
    workspace.records(&dots, &full, "");
    let uninterrupted = fs::read_to_string(&full).unwrap();
    let written = lines(&full);
    assert_eq!(written.len(), 2);
    assert_eq!(written[0]["status"], "ok", "{}", written[0]);
    assert_eq!(written[1]["status"], "ok", "{}", written[1]);
    // Run and kill the process while it evaluates the first graph, whose start is the journal's start number `number`.
    // Nothing holds the process there: a kill that came after the graph's record is made again from the same files.
    let kill = |records: &Path, options: &str, number: usize| {
        let files = [records.to_path_buf(), journal(records)];
        let before = files.each_ref().map(|file| fs::read(file).ok());
        for _ in 0..20 {
            for (file, bytes) in files.iter().zip(&before) {
                match bytes {
                    Some(bytes) => fs::write(file, bytes).unwrap(),
                    None if file.exists() => fs::remove_file(file).unwrap(),
                    None => {}
                }
            }
            let (status, printed) =
                workspace.killed(&dots, records, options, || starts(records) >= number);
            if complete_lines(records).is_empty() {
                assert_eq!(
                    status.signal(),
                    Some(SIGKILL),
                    "the run ended by itself: {status}\n{printed}"
                );
                assert_eq!(starts(records), number);
                return;
            }
        }
        panic!("20 kills after the start of the first graph, and each time it had a record");
    };
    let attempts = |records: &Path| -> Vec<(String, u64)> {
        events(records, "started")
            .iter()
            .map(|line| {
                (
                    line["id"].as_str().unwrap().to_owned(),
                    line["attempt"].as_u64().unwrap(),
                )
            })
            .collect()
    };
    let start = |id: &str, attempt: u64| (id.to_owned(), attempt);

    let once = workspace.root.join("once.jsonl");
    kill(&once, "", 1);
    workspace.records(&dots, &once, "--resume");
    assert_eq!(fs::read_to_string(&once).unwrap(), uninterrupted, "killed once");
    assert_eq!(
        attempts(&once),
        [start("toy_a", 1), start("toy_a", 2), start("toy_c_prime", 1)]
    );

    let again = workspace.root.join("again.jsonl");
    kill(&again, "", 1);
    kill(&again, "--resume", 2);
    let failed = workspace.ended(&dots, &again, "--resume");
    assert_eq!(failed["id"], "toy_a", "{failed}");
    assert_eq!(failed["status"], "failed", "{failed}");
    assert_eq!(failed["error"], "no record after 2 attempts", "{failed}");
    assert_eq!(attempts(&again), [start("toy_a", 1), start("toy_a", 2)], "no third start");
    workspace.records(&dots, &again, "--resume");
    let records = lines(&again);
    assert_eq!(records.len(), 2);
    assert_eq!(records[0], failed, "the failed record stays");
    assert_eq!(records[1], written[1], "the graph behind it");
    assert_eq!(
        attempts(&again),
        [start("toy_a", 1), start("toy_a", 2), start("toy_c_prime", 1)]
    );
}

/// (iii) A start of a graph ended from OUTSIDE the engine (an `interrupted` journal line directly after
/// the graph's `started` line, as an existing journal may hold one; the supervisor itself writes none) is
/// not an attempt: two stops during one graph leave it to be evaluated, with the record of an
/// uninterrupted run. An interruption that does not follow the graph's start, and every one beyond the
/// third of a graph, counts as an attempt (a graph cannot escape the two attempts by taking its
/// supervisor down).
#[test]
fn interruptions_are_not_attempts() {
    let workspace = Workspace::new();
    let dots = workspace.dots("dots", &toy_graphs(false));
    let full = workspace.root.join("full.jsonl");
    workspace.records(&dots, &full, "");
    let written = lines(&full);
    assert_eq!(written[1]["id"], "toy_c_prime");
    let first = fs::read_to_string(&full)
        .unwrap()
        .lines()
        .next()
        .unwrap()
        .to_owned();
    let started = "{\"event\":\"started\",\"id\":\"toy_c_prime\",\"attempt\":1}\n";
    let interrupted = |n: usize| {
        format!("{{\"event\":\"interrupted\",\"id\":\"toy_c_prime\",\"attempt\":\"host-unit-{n}-0\"}}\n")
    };
    let begin = "{\"event\":\"begin\"}\n";
    // `value`: the graph is evaluated and the run finishes; else the graph's `failed` record ends the process
    let resumed = |name: &str, value: bool, journal_text: String| {
        let records = workspace.root.join(name);
        fs::write(&records, format!("{first}\n")).unwrap();
        fs::write(journal(&records), journal_text).unwrap();
        if value {
            workspace.records(&dots, &records, "--resume");
        } else {
            workspace.ended(&dots, &records, "--resume");
        }
        lines(&records)
    };
    // two stops during the same graph: evaluated, the record of the uninterrupted run
    let two = resumed(
        "two_stops.jsonl",
        true,
        format!("{begin}{started}{}{begin}{started}{}", interrupted(1), interrupted(2)),
    );
    assert_eq!(two[1]["status"], "ok", "{}", two[1]);
    assert_eq!(two[1], written[1], "the record of an uninterrupted run");
    // three stops and one crash: one attempt left, evaluated
    let three = resumed(
        "three_stops_one_crash.jsonl",
        true,
        format!(
            "{begin}{started}{}{begin}{started}{}{begin}{started}{}{begin}{started}",
            interrupted(1),
            interrupted(2),
            interrupted(3)
        ),
    );
    assert_eq!(three[1]["status"], "ok", "{}", three[1]);
    // five stops: three discounted, two counted: recorded failed without a start
    let five = resumed(
        "five_stops.jsonl",
        false,
        (1..=5)
            .map(|n| format!("{begin}{started}{}", interrupted(n)))
            .collect(),
    );
    // (the guard that kills the graph's worker EVERY time: three starts taken back, then the graph fails BY NAME,
    // the reason counting the interrupted starts and those not counted)
    assert_eq!(five[1]["status"], "failed", "{}", five[1]);
    assert_eq!(
        five[1]["error"],
        "no record after 2 attempts (5 start(s) interrupted from outside the engine, 3 of them not counted, at most 3)"
    );
    // a start interrupted from outside, then two crashes of the ENGINE while its worker lived (no `interrupted`
    // line: the worker wrote its ledger line): the crashes count, the interruption does not: failed after 2 attempts
    let crashes = resumed(
        "interrupted_then_two_crashes.jsonl",
        false,
        format!("{begin}{started}{}{begin}{started}{begin}{started}", interrupted(1)),
    );
    assert_eq!(crashes[1]["status"], "failed", "{}", crashes[1]);
    assert_eq!(
        crashes[1]["error"],
        "no record after 2 attempts (1 start(s) interrupted from outside the engine, 1 of them not counted, at most 3)"
    );
    // an interruption that does not directly follow the graph's start (another process began in between) is no
    // discount: two starts, recorded failed
    let late = resumed(
        "late_note.jsonl",
        false,
        format!("{begin}{started}{begin}{started}{begin}{}", interrupted(1)),
    );
    assert_eq!(late[1]["status"], "failed", "{}", late[1]);
}

/// (iii) A run killed in the middle and resumed writes the same bytes as an
/// uninterrupted run: at seven places where a kill can fall, cut by hand into
/// the files of the uninterrupted run, and after a real kill; two processes
/// over two halves of the DOT set write the same records as one. The last
/// graph of the set is the refused one, which ends its process.
#[test]
fn records_after_a_kill_and_over_two_halves() {
    let workspace = Workspace::new();
    // the slow two-loop graph in the middle: a kill after the first record falls into its evaluation
    let [two_loops, (_, contact), refused] =
        <[(String, PathBuf); 3]>::try_from(toy_graphs(true)).unwrap();
    let graphs = [("toy_0_contact".to_owned(), contact), two_loops, refused];
    let dots = workspace.dots("dots", &graphs);
    let whole = workspace.root.join("whole.jsonl");
    assert_eq!(workspace.ended(&dots, &whole, "")["id"], "toy_refused_eps");
    let bytes = fs::read(&whole).unwrap();
    let journaled = fs::read(journal(&whole)).unwrap();

    // Without a clock: the two files as a kill at each of these places leaves them.
    let ends = |bytes: &[u8]| -> Vec<usize> {
        let newlines = bytes.iter().enumerate().filter(|(_, byte)| **byte == b'\n');
        newlines.map(|(at, _)| at + 1).collect()
    };
    let (record, line) = (ends(&bytes), ends(&journaled));
    assert_eq!(record.len(), graphs.len());
    let events_written: Vec<Value> = lines(&journal(&whole))
        .iter()
        .map(|line| line["event"].clone())
        .collect();
    assert_eq!(
        events_written,
        ["begin", "started", "done", "started", "done", "started", "done", "stopped"]
    );
    let cuts = [
        (record[0], line[1], "between the first record and its done line"),
        (
            record[0],
            (line[1] + line[2]) / 2,
            "in the write of the first done line",
        ),
        (
            (record[0] + record[1]) / 2,
            line[3],
            "in the write of the second record",
        ),
        (record[1], line[5], "in the evaluation of the refused graph"),
        (record[2], line[5], "between the last record and its done line"),
        (record[2], line[6], "before the stopped line"),
        (record[2], line[7], "after the stopped line"),
    ];
    for (index, (kept, kept_of_the_journal, place)) in cuts.into_iter().enumerate() {
        let cut = workspace.root.join(format!("cut_{index}.jsonl"));
        fs::write(&cut, &bytes[..kept]).unwrap();
        fs::write(journal(&cut), &journaled[..kept_of_the_journal]).unwrap();
        if kept < bytes.len() {
            let last = workspace.ended(&dots, &cut, "--resume");
            assert_eq!(last["id"], "toy_refused_eps", "killed {place}");
        } else {
            // every graph has its record: no graph is started, and the run ends with `finished`. The refused record is
            // counted there, also if the kill fell between it and its done line, and the status is not 0
            let before = starts(&cut);
            let commands = workspace.records_commands(&dots, &cut, "--resume");
            let output = workspace
                .command(&format!("state_cut_{index}"), &commands)
                .output()
                .unwrap();
            let begins = events(&cut, "begin").len();
            assert_eq!(begins, 2, "killed {place}: no second run: {output:?}");
            assert_eq!(starts(&cut), before, "killed {place}: a graph was started");
            assert!(finished(&cut), "killed {place}: the second run did not finish: {output:?}");
            assert_eq!(output.status.code(), Some(123), "killed {place}: {output:?}");
            assert_eq!(events(&cut, "finished")[0]["refused"], 1, "killed {place}");
        }
        assert!(fs::read(&cut).unwrap() == bytes, "killed {place}: other bytes");
    }
    // Before the begin line is written both files are empty and no scheme is known: `--resume` is refused by name, and
    // without it the run starts.
    let empty = workspace.root.join("cut_empty.jsonl");
    fs::write(&empty, "").unwrap();
    fs::write(journal(&empty), "").unwrap();
    let commands = workspace.records_commands(&dots, &empty, "--resume");
    let output = workspace
        .command("state_cut_empty", &commands)
        .output()
        .unwrap();
    let printed = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(printed.contains("REFUSED SchemeUndeclared"), "{printed}");
    assert_eq!(workspace.ended(&dots, &empty, "")["id"], "toy_refused_eps");
    assert!(fs::read(&empty).unwrap() == bytes, "started without a begin line: other bytes");

    // A real kill, on a new path each time until one falls between the first record and the last.
    let mut late = 0;
    let (killed, recorded_before) = loop {
        assert!(
            late < 20,
            "20 kills after the first record, and each time all records were written"
        );
        let records = workspace.root.join(format!("killed_{late}.jsonl"));
        let (status, printed) = workspace.killed(&dots, &records, "", || {
            !complete_lines(&records).is_empty()
        });
        let recorded = complete_lines(&records).len();
        assert!(
            recorded > 0,
            "the run ended without a record: {status}\n{printed}"
        );
        if recorded < graphs.len() {
            assert_eq!(
                status.signal(),
                Some(SIGKILL),
                "the run ended by itself after {recorded} records: {status}\n{printed}"
            );
            break (records, recorded);
        }
        late += 1;
    };
    assert_eq!(workspace.ended(&dots, &killed, "--resume")["id"], "toy_refused_eps");
    assert!(
        fs::read(&killed).unwrap() == bytes,
        "resumed after {recorded_before} records: other bytes"
    );

    let first = workspace.dots("first", &graphs[..1]);
    let second = workspace.dots("second", &graphs[1..]);
    let (a, b) = (
        workspace.root.join("first.jsonl"),
        workspace.root.join("second.jsonl"),
    );
    let mut runs: Vec<_> = [(&first, &a), (&second, &b)]
        .into_iter()
        .map(|(dots, records)| {
            workspace
                .command(
                    &format!("state_{}", records.file_stem().unwrap().to_string_lossy()),
                    &workspace.records_commands(dots, records, ""),
                )
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()
                .unwrap()
        })
        .collect();
    let ends: Vec<Option<i32>> = runs.iter_mut().map(|run| run.wait().unwrap().code()).collect();
    assert_eq!(ends, [Some(0), Some(120)], "the second half ends at the refused graph");
    assert!(finished(&a) && !finished(&b));
    let mut halves = fs::read_to_string(&a).unwrap() + fs::read_to_string(&b).unwrap().as_str();
    let mut one = fs::read_to_string(&whole).unwrap();
    let sorted = |text: &mut String| {
        let mut lines: Vec<&str> = text.lines().collect();
        lines.sort();
        lines.join("\n")
    };
    assert_eq!(sorted(&mut halves), sorted(&mut one));
}

/// (iv) The capabilities name the build identity and the record schema.
#[test]
fn capabilities_of_the_binary() {
    let workspace = Workspace::new();
    let path = workspace.root.join("capabilities.json");
    let output = workspace
        .command(
            "state",
            &format!("renormalize --capabilities {}; quit", path.display()),
        )
        .output()
        .unwrap();
    assert!(path.exists(), "{}", String::from_utf8_lossy(&output.stderr));
    let capabilities = read_json(&path);
    assert_eq!(capabilities, renormalize::capabilities());
    assert_eq!(capabilities["schema"], renormalize::CAPABILITIES_SCHEMA);
    assert_eq!(capabilities["record_schema"], renormalize::RECORD_SCHEMA);
    assert_eq!(capabilities["gammaloop_id"], renormalize::gammaloop_id());
}

/// `--resume` reads the scheme of the path from its journal's `begin` line ONLY, under the journal's lock, before any
/// record is read: a records file without a journal, a 0-byte journal, a torn or unparseable first line and a first
/// line that is not `begin` are refused `SchemeUndeclared`; a journal that begins a direct run is refused
/// `SchemeContradiction` (a direct run is never resumed); the records file and the journal are left as they were. A
/// fresh path starts a run under `--resume`; a tagged run's `begin` line names no scheme.
#[test]
fn resume_reads_the_scheme_from_the_begin_line() {
    let workspace = Workspace::new();
    let dots = workspace.dots("dots", &toy_graphs(false));
    let full = workspace.root.join("full.jsonl");
    workspace.records(&dots, &full, "");
    let begin = lines(&journal(&full)).remove(0);
    assert_eq!(begin["event"], "begin");
    assert_eq!(begin.get("lorentz_scheme"), None, "the tagged begin line names no scheme");
    let first = fs::read_to_string(&full).unwrap().lines().next().unwrap().to_owned() + "\n";
    let started = "{\"event\":\"started\",\"id\":\"toy_c_prime\",\"attempt\":1}\n";
    let cases: [(&str, Option<String>, &str); 6] = [
        ("no journal", None, "REFUSED SchemeUndeclared"),
        ("a 0-byte journal", Some(String::new()), "REFUSED SchemeUndeclared"),
        ("a torn first line", Some("{\"event\":\"beg".into()), "REFUSED SchemeUndeclared"),
        ("an unparseable first line", Some(format!("not json\n{started}")), "REFUSED SchemeUndeclared"),
        ("a first line that is not begin", Some(started.into()), "REFUSED SchemeUndeclared"),
        (
            "a direct run's journal",
            Some("{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv_direct\"}\n".into()),
            "REFUSED SchemeContradiction",
        ),
    ];
    for (index, (what, journal_text, name)) in cases.into_iter().enumerate() {
        let records = workspace.root.join(format!("resumed_{index}.jsonl"));
        fs::write(&records, &first).unwrap();
        if let Some(text) = &journal_text {
            fs::write(journal(&records), text).unwrap();
        }
        let output = workspace
            .command(
                &format!("state_resumed_{index}"),
                &workspace.records_commands(&dots, &records, "--resume"),
            )
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&output.stderr).to_string()
            + String::from_utf8_lossy(&output.stdout).as_ref();
        assert!(text.contains(name), "{what}: not refused {name}:\n{text}");
        assert_eq!(fs::read_to_string(&records).unwrap(), first, "{what}: the records file changed");
        if let Some(text) = &journal_text {
            assert_eq!(&fs::read_to_string(journal(&records)).unwrap(), text, "{what}: the journal changed");
        }
    }
    let fresh = workspace.root.join("fresh.jsonl");
    workspace.records(&dots, &fresh, "--resume");
    assert_eq!(fs::read(&fresh).unwrap(), fs::read(&full).unwrap(), "a fresh path under --resume");
}

/// The option refusals: a non-empty records file without `--resume`; two
/// graphs with one name; `--resume` of a file written with other options;
/// `--resume` without `--records`.
#[test]
fn records_refusals() {
    let workspace = Workspace::new();
    let graphs = toy_graphs(false);
    let dots = workspace.dots("dots", &graphs);
    let records = workspace.root.join("existing.jsonl");
    fs::write(&records, "{\"id\":\"toy_a\"}\n").unwrap();
    let output = workspace
        .command(
            "state_existing",
            &workspace.records_commands(&dots, &records, ""),
        )
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("pass --resume"), "{stderr}");
    assert!(!journal(&records).exists());

    let twins = workspace.dots("twins", &[]);
    for (index, (_, source)) in graphs.iter().enumerate() {
        fs::copy(source, twins.join(format!("{index}.dot"))).unwrap();
    }
    let records = workspace.root.join("twins.jsonl");
    let output = workspace
        .command(
            "state_twins",
            &workspace.records_commands(&twins, &records, ""),
        )
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("are named"), "{stderr}");
    assert!(lines(&records).is_empty());

    // A records file of a run with other run fields (here the open-slot threshold) is not continued.
    let mixed = workspace.root.join("mixed.jsonl");
    workspace.records(&dots, &mixed, "");
    let before = fs::read(&mixed).unwrap();
    let output = workspace
        .command(
            "state_mixed",
            &workspace.records_commands(&dots, &mixed, "--open-slot-threshold 0 --resume"),
        )
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("was written with open_slot_threshold = 5"),
        "{stderr}"
    );
    assert_eq!(fs::read(&mixed).unwrap(), before);

    // Nor is one whose records name a setting that changes a value and that this run does not have.
    for (field, value) in [
        ("barred_line_indices", Value::from(true)),
        ("external_space", Value::from("four_dimensional")),
    ] {
        let named = workspace.root.join(format!("{field}.jsonl"));
        let mut records = lines(&mixed);
        for record in &mut records {
            record[field] = value.clone();
        }
        let text: String = records.iter().map(|record| format!("{record}\n")).collect();
        fs::write(&named, &text).unwrap();
        fs::copy(journal(&mixed), journal(&named)).unwrap();
        let output = workspace
            .command(
                &format!("state_{field}"),
                &workspace.records_commands(&dots, &named, "--resume"),
            )
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains(&format!("was written with {field} = {value}, this run has none")),
            "{stderr}"
        );
        assert_eq!(fs::read_to_string(&named).unwrap(), text);
    }

    // A records file whose journal another process holds is refused (one records file per process).
    let busy = workspace.root.join("busy.jsonl");
    let held = fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(journal(&busy))
        .unwrap();
    held.lock().unwrap();
    let output = workspace
        .command("state_busy", &workspace.records_commands(&dots, &busy, ""))
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("is locked"), "{stderr}");
    assert!(lines(&busy).is_empty());
    drop(held);
    workspace.records(&dots, &busy, "");
    assert_eq!(lines(&busy).len(), 2);

    let output = workspace
        .command("state_resume", "renormalize --resume; quit")
        .output()
        .unwrap();
    let text = String::from_utf8_lossy(&output.stderr).to_string()
        + String::from_utf8_lossy(&output.stdout).as_ref();
    assert!(text.contains("--records"), "{text}");
}

/// (iv) The vacuum loop counts the loaded data reach: three with the data
/// shipped in Vakint (the four-loop data are not loaded by this binary).
#[test]
fn capabilities_name_the_vacuum_loop_counts() {
    let capabilities = renormalize::capabilities();
    assert_eq!(capabilities["max_vacuum_loops"], 3);
    assert!(capabilities["record_levels"]
        .as_array()
        .unwrap()
        .contains(&Value::from("numerators")));
}

/// `--record-level numerators` and `--depth-margin`: the numerator records
/// at tag zero, the check flags and the keys before the mass identification
/// equal the forest's in process; margin 1 gives the pole keys of margin 0
/// (the depth-convergence check through the command).
#[test]
fn records_with_numerators_and_a_depth_margin() {
    test_initialise().unwrap();
    let workspace = Workspace::new();
    let graphs = toy_graphs(false);
    let dots = workspace.dots("dots", &graphs);
    let numerators = workspace.root.join("numerators.jsonl");
    workspace.records(&dots, &numerators, "--record-level numerators");
    let margin = workspace.root.join("margin.jsonl");
    workspace.records(&dots, &margin, "--depth-margin 1");
    let model = load_model(&repository().join(TOY_MODEL));
    assert_eq!(lines(&numerators).len(), graphs.len());
    assert_eq!(lines(&margin).len(), graphs.len());
    for ((record, at_margin), (id, dot)) in lines(&numerators)
        .iter()
        .zip(lines(&margin).iter())
        .zip(&graphs)
    {
        assert_eq!(record["record_level"], "numerators");
        assert_eq!(record["depth_margin"], 0);
        assert_eq!(at_margin["depth_margin"], 1);
        let mut graph = Import::load_graphs(dot, &model).unwrap().remove(0);
        let in_process = evaluate_forest(
            &mut graph,
            &model,
            &bmhv(),
            &ForestRequest {
                records: RecordLevel::ElementsAndNumerators,
            },
        )
        .unwrap();
        let numerator_records = record["numerators_at_tag_zero"].as_array().unwrap();
        assert_eq!(
            numerator_records.len(),
            in_process.numerators_at_tag_zero.len(),
            "{id}"
        );
        assert!(!numerator_records.is_empty(), "{id}: the graph's numerator");
        for (written, (support, numerator)) in numerator_records
            .iter()
            .zip(&in_process.numerators_at_tag_zero)
        {
            assert_eq!(written["support"], serde_json::json!(support));
            let value = Atom::parse(
                written["value"].as_str().unwrap(),
                "renormalize_records",
                Default::default(),
            )
            .unwrap();
            assert!((value - numerator).expand().is_zero(), "{id}: numerator");
        }
        for flag in ["auxiliary_mass", "logarithm", "master_constant", "float"] {
            assert_eq!(record["checks"][flag], false, "{id}: {flag}");
        }
        match &in_process.keys_before_mass_identification {
            Some(keys) => assert_same_keys(
                &record_keys(&record["keys_before_mass_identification"]),
                keys,
                id,
            ),
            None => assert!(record["keys_before_mass_identification"].is_null()),
        }
        let poles = |keys: LaurentKeys| -> LaurentKeys {
            keys.into_iter().filter(|((_, k), _)| *k >= 1).collect()
        };
        assert_same_keys(
            &poles(record_keys(&at_margin["keys"])),
            &poles(record_keys(&record["keys"])),
            &format!("{id}: margin 1 against margin 0"),
        );
    }
}

/// The capabilities name the engine defects whose fix is in this tree (`fixed_defects`), each only together with
/// the regression test of its fix, which must be a test in the tree; the scheme's request options are listed.
#[test]
fn capabilities_name_the_fixed_defects_with_their_regression_tests() {
    let capabilities = renormalize::capabilities();
    let labels: Vec<&str> = capabilities["fixed_defects"]
        .as_array()
        .expect("fixed_defects is a list")
        .iter()
        .map(|label| label.as_str().expect("a label is a string"))
        .collect();
    assert_eq!(
        labels,
        renormalize::FIXED_DEFECTS
            .iter()
            .map(|(label, _, _)| *label)
            .collect::<Vec<_>>()
    );
    for (label, file, test) in renormalize::FIXED_DEFECTS {
        let text = fs::read_to_string(repository().join(file)).unwrap_or_else(|error| {
            panic!("{label}: the file of its regression test {file}: {error}")
        });
        let at = text
            .find(&format!("fn {test}("))
            .unwrap_or_else(|| panic!("{label}: no regression test {test} in {file}"));
        assert!(
            text[..at]
                .lines()
                .rev()
                .take(4)
                .any(|line| line.trim_start().starts_with("#[test]")),
            "{label}: {test} in {file} is not a test"
        );
    }
    let options: Vec<&str> = capabilities["options"]
        .as_array()
        .unwrap()
        .iter()
        .map(|option| option.as_str().unwrap())
        .collect();
    assert!(options.contains(&"loop-momentum-rule"), "{options:?}");
    assert!(options.contains(&"max-split-gammas"), "{options:?}");
}

/// `--loop-momentum-rule` and `--max-split-gammas` reach the BMHV scheme of a records run: every record names the
/// values used (the settings' own without the options: the rule off, the limit 12), and the toy's records with
/// the rule on and off equal those of the default run by value. A control for `barred_line_indices`: the setting is off here,
/// so the test passes too if no record ever names it.
#[test]
fn records_name_the_loop_momentum_rule_and_the_split_limit() {
    test_initialise().unwrap();
    let workspace = Workspace::new();
    let graphs = toy_graphs(false);
    let dots = workspace.dots("dots", &graphs);
    let run = |name: &str, options: &str| -> Vec<Value> {
        let path = workspace.root.join(format!("{name}.jsonl"));
        workspace.records(&dots, &path, options);
        lines(&path)
    };
    let default = run("default", "");
    let on = run("on", "--loop-momentum-rule on --max-split-gammas 40");
    let off = run("off", "--loop-momentum-rule off");
    assert_eq!(default.len(), graphs.len());
    for (records, rule, limit) in [(&default, false, 12), (&on, true, 40), (&off, false, 12)] {
        assert_eq!(records.len(), graphs.len());
        for record in records.iter() {
            assert_eq!(record["status"], "ok", "{record}");
            assert_eq!(record["loop_momentum_rule"], rule, "{record}");
            assert_eq!(record["max_split_gammas"], limit, "{record}");
            assert_eq!(record.get("barred_line_indices"), None, "{record}");
        }
    }
    for ((base, with_rule), without_rule) in default.iter().zip(&on).zip(&off) {
        let id = base["id"].as_str().unwrap();
        assert_eq!(with_rule["id"], id);
        assert_eq!(without_rule["id"], id);
        let keys = record_keys(&base["keys"]);
        assert_same_keys(
            &record_keys(&with_rule["keys"]),
            &keys,
            &format!("{id}, rule on"),
        );
        assert_same_keys(
            &record_keys(&without_rule["keys"]),
            &keys,
            &format!("{id}, rule off"),
        );
    }
}

/// The capabilities' schema name and shape go together: `capabilities/2` has `key_form` as an object with one
/// entry per Lorentz scheme of `lorentz_schemes` (in `capabilities/1` it was the string `raw_dummies_renamed/1`)
/// and `fixed_defects` as a list of labels.
#[test]
fn capabilities_name_their_shape() {
    let capabilities = renormalize::capabilities();
    assert_eq!(
        renormalize::CAPABILITIES_SCHEMA,
        "gammaloop.renormalize.capabilities/2"
    );
    assert_eq!(capabilities["schema"], renormalize::CAPABILITIES_SCHEMA);
    let key_form = capabilities["key_form"]
        .as_object()
        .expect("capabilities/2: key_form is an object per Lorentz scheme");
    let schemes = capabilities["lorentz_schemes"].as_array().unwrap();
    assert_eq!(key_form.len(), schemes.len(), "{key_form:?}");
    for scheme in schemes {
        assert!(
            key_form[scheme.as_str().unwrap()].is_string(),
            "the key form of {scheme}: {key_form:?}"
        );
    }
    assert_eq!(key_form["conventional"], renormalize::KEY_FORM);
    // A FORMAT pin on purpose: the capabilities name the key form.
    assert_eq!(key_form["bmhv"], "bmhv_blocks/2");
    assert!(capabilities["fixed_defects"].is_array());
}

/// A record of the conventional scheme: its keys are the forest's raw keys with the command's renaming of dummy
/// labels (`key_form` `raw_dummies_renamed/1`; the forest's own form is `KeyForm::Raw`) and equal the forest's in
/// process; the BMHV options are recorded as not applying (`null`), and given under this scheme they are refused
/// before any record. The graph: the toy's calibration bubble (F -> F through an H bubble, scalars only).
#[test]
fn a_conventional_record_names_its_raw_key_form() {
    test_initialise().unwrap();
    let workspace = Workspace::new();
    fs::write(workspace.root.join("settings.toml"), CONVENTIONAL_SETTINGS).unwrap();
    let graphs: Vec<(String, PathBuf)> = toy_one_loop_graphs()
        .into_iter()
        .filter(|(id, _)| id == "toy_bubble")
        .collect();
    assert_eq!(graphs.len(), 1);
    let dots = workspace.dots("dots", &graphs);
    let path = workspace.root.join("records.jsonl");
    workspace.records(&dots, &path, "--symbolic-couplings");
    let records = lines(&path);
    assert_eq!(records.len(), 1);
    let record = &records[0];
    assert_eq!(record["status"], "ok", "{record}");
    assert_eq!(record["lorentz_scheme"], "conventional");
    assert_eq!(record["key_form"], "raw_dummies_renamed/1");
    assert_eq!(
        record["key_form"],
        renormalize::record_key_form(KeyForm::Raw)
    );
    assert_eq!(record["loop_momentum_rule"], Value::Null);
    assert_eq!(record["max_split_gammas"], Value::Null);
    assert!(!record["keys"].as_array().unwrap().is_empty(), "{record}");

    let model = load_model(&repository().join(TOY_MODEL));
    let mut graph = Import::load_graphs(&graphs[0].1, &model).unwrap().remove(0);
    let in_process = evaluate_forest(
        &mut graph,
        &model,
        &conventional(),
        &ForestRequest {
            records: RecordLevel::Elements,
        },
    )
    .unwrap();
    assert_eq!(in_process.key_form, KeyForm::Raw);
    assert_same_keys(
        &record_keys(&record["keys"]),
        &in_process.keys,
        "toy_bubble, conventional",
    );

    let refused = workspace.root.join("refused.jsonl");
    let output = workspace
        .command(
            "state_refused",
            &workspace.records_commands(&dots, &refused, "--loop-momentum-rule on"),
        )
        .output()
        .unwrap();
    assert!(lines(&refused).is_empty(), "a record of a refused run");
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(text.contains("are options of the BMHV scheme"), "{text}");
}
