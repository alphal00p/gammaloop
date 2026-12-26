//! A class under the verdict of its campaign (`contract_networks::gated`, `Expected::Gate`, `check::check_class`), on
//! raw records of B_Q_Qbar at one loop, some of whose graphs were given an epsilon at a vertex
//! (`fixtures/campaign/PROVENANCE.md`; every sha256 checked before reading).
//!
//! The packs are written by the drive's own writer (`packed::container::build`) and the verdict and the reconciliation in
//! the drive's own types: six graphs have their value in the two packs of the run; the seventh is open there and has it
//! in the pack of a cut, as a graph of the supplement does.
//!
//! Three graphs of gh_W_L_Lbar stand for a class whose retained groups the gate let go (`contract_networks::held`); one
//! of them has an element whose marked terms in a pole cancel only on its momentum conservation
//! (`contract_networks::momenta`). An engine finds that at an element inside a larger graph, from two loops on; here such
//! an element is written by hand into a record of one loop, and so are the gate's lines on the groups.

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::campaign::{CAMPAIGN_FIELD, CLOSED_ELEMENTS_FIELD, RAW_LINE_FIELD, VALUES_OF_FIELD};
use feynkit_renorm::exact::PrimeSequence;
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::build_identity::{build_commit, is_full_commit};
use gammaloop_api::commands::contract_networks::check::{ClassCheck, ClassCheckInputs, check_class};
use gammaloop_api::commands::contract_networks::closed::{CLOSED_SCHEMA, ClosedInClass, Counts, closed_list};
use gammaloop_api::commands::contract_networks::erasure::{Source, Words, engine_model, erase_retained, second_decider_sha256};
use gammaloop_api::commands::contract_networks::gated::{GateFiles, PASSED_PACKS};
use gammaloop_api::commands::contract_networks::held::HeldGroups;
use gammaloop_api::commands::contract_networks::{
    ClassSumInputs, ContractInputs, ContractOutcome, Expected, REFUSED_SCHEMA, class_sum, contract, contract_with, refused_list,
};
use gammaloop_renorm::packed::closing::HELD_GROUPS;
use gammaloop_renorm::packed::container::{GraphState, PackParts, PackedGraph, Span, build};
use gammaloop_renorm::packed::element::ZERO_BY_CONSERVATION;
use gammaloop_renorm::packed::gate::{GATE_SCHEMA, RunVerdict, Verdict};
use gammaloop_renorm::packed::reconcile::{ClassCount, Outside, RECONCILIATION_SCHEMA, Reconciliation, Scope};
use gammaloop_renorm::packed::supplement::{Named, SupplementNamed};
use serde_json::{Value, json};

mod sample_class;

const CLASS: &str = "B_Q_Qbar";
/// The engine build of the seven records.
const ENGINE: &str = "20b81be5e8d63b9e88f111cf0db509b6e3cdc13e";
/// The model file, which the run froze as its input `rules`.
const MODEL: &str = "1d60ac401bbd49990a6808a0b1732f500675c0e6178c919ee82d086c7ee0a3bc";
/// The four value tables, N_g = 1 to 4.
const VALUES: [(&str, &str); 4] = [
    ("n1.json", "42a88f6a912a2f352a386ca33f16343b3c816431992b0742a40db8a5d1ff2f3e"),
    ("n2.json", "9be8b4e530b302a8d6398fd5a73ae0d51dd373150a023e57d67156126a570797"),
    ("n3.json", "7a94f2004553e177047fdeee6813479498534fce0aeffc71cc2d3bec9108a973"),
    ("n4.json", "519fdd2ef1a953f07cae3c28ef38cf268beede2a16279166b346a2c2ec1a312f"),
];
/// The fixtures: the file, its place, the sha256 of its bytes.
const FILES: [(&str, &str, &str); 8] = [
    ("class_sum_parts/model.json.gz", "model.json", MODEL),
    ("campaign/records.jsonl.gz", "records.jsonl", "65dfa16b0500be1e4462814a7b556270fdc93598a19e45058097ec67aa13c157"),
    ("campaign/journals.jsonl.gz", "journals.jsonl", "c810b9ff087ac47c62ac803ae09bae46b8f0509c6fde16dd8a845f8b0d99bba5"),
    ("campaign/graphs.dot.gz", "graphs.dot", "1b92c325b3dac91268f0064f7801d97270f53bd5fec9fff11a3a370176cb7dcd"),
    ("campaign/sm_ng_n1.values.json", VALUES[0].0, VALUES[0].1),
    ("campaign/sm_ng_n2.values.json", VALUES[1].0, VALUES[1].1),
    ("campaign/sm_ng_n3.values.json", VALUES[2].0, VALUES[2].1),
    ("campaign/sm_ng_n4.values.json", VALUES[3].0, VALUES[3].1),
];
/// The run's packs and the cut's: the run, the unit, the graphs with a value, the open ones.
const PACKS: [Packed; 3] = [
    (0, "B_Q_Qbar#0", &[0, 1, 2, 3], &[]),
    (0, "B_Q_Qbar#1", &[4, 5], &[6]),
    (1, "B_Q_Qbar#0", &[6], &[]),
];

/// Three graphs of gh_W_L_Lbar at one loop: one with two retained groups of its own constant and four at its element,
/// whose terms add up to zero; one without a group; one with four groups at an element, which are zero only with the
/// conservation of its momenta. The first has a planted numerator; the element of the last is written by [`Class::held`].
const HELD: &str = "gh_W_L_Lbar";
const OWN: usize = 0;
const CLEAN: usize = 1;
const ELEMENT: usize = 2;
const HELD_FILES: [(&str, &str, &str); 8] = [
    ("class_sum_parts/model.json.gz", "model.json", MODEL),
    ("held_class/records.jsonl.gz", "records.jsonl", "c01eb745e09616f8e3735dcadff8bd42726b2d33b69bf72eb562ff7f9104ccdb"),
    ("held_class/journals.jsonl.gz", "journals.jsonl", "9970fab1b02ff30ba1301a1e0ee01a10c4ffbb41f69f273fb7eaac69757edfb6"),
    ("held_class/graphs.dot.gz", "graphs.dot", "6464c7ec5cf2cf71c96914d04b33d8e1a39b18133cfdcfd7288c270a8a8b2ecc"),
    ("campaign/sm_ng_n1.values.json", VALUES[0].0, VALUES[0].1),
    ("campaign/sm_ng_n2.values.json", VALUES[1].0, VALUES[1].1),
    ("campaign/sm_ng_n3.values.json", VALUES[2].0, VALUES[2].1),
    ("campaign/sm_ng_n4.values.json", VALUES[3].0, VALUES[3].1),
];
/// The conservation of the element of the last one.
const RELATION: &str = "Q(5) = P(0)+P(1)-Q(4)";
const HELD_PACKS: [Packed; 1] = [(0, "gh_W_L_Lbar#0", &[0, 1, 2], &[])];

/// The commit of a contraction, where a test states it itself.
const TOOL: &str = "0123456789abcdef0123456789abcdef01234567";

/// Whether this build knows its commit (`GAMMALOOP_ID`, set when it is built). An erasure states the full commit of the
/// contraction that made it, so a build without one erases no group: it refuses the graph as [`NOT_RESOLVED`].
fn identified() -> bool {
    is_full_commit(build_commit())
}
const NOT_RESOLVED: &str = "erasure_not_resolved";

type Packed = (usize, &'static str, &'static [usize], &'static [usize]);

/// A term as the engine writes it: the momentum of the line `edge` on the spinor line of the two external fermions, in the
/// hatted part of the dimensions.
fn hatted(number: &str, factor: &str, edge: usize) -> String {
    const SLOT: &str = "spenso::{spenso::representation,spenso::self_dual}::";
    const DUMMY: &str = "spenso::{spenso::dummy-index}::d_";
    let spinor = |of: &str| format!("{SLOT}bis(4,{of})");
    let (leg, inner) = (|n: usize| spinor(&format!("gammalooprs::{{spenso::index}}::hedge({n},1)")), spinor(&format!("{DUMMY}1")));
    let hat = format!("{SLOT}mink(UFO::{{}}::dh,{DUMMY}0)");
    format!(
        "{number}*UFO::{{}}::g^3*gammalooprs::{{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,\
         spenso::tensor-label:q}}::Q({edge},{hat})*{factor}*spenso::{{linear,spenso::tensor}}::gamma({},{inner},{hat})*\
         spenso::{{spenso::tensor}}::projm({inner},{})*𝜋^(-2)",
        leg(2),
        leg(1)
    )
}

/// The class: its records, and one contracted line of each.
struct Class {
    name: &'static str,
    dir: tempfile::TempDir,
    ids: Vec<String>,
    records: Vec<String>,
    journals: Vec<String>,
    lines: Vec<String>,
    /// The engine's build, which the records name.
    engine: String,
    /// The gate's table of retained groups; empty: it has none.
    held: String,
    gates: Cell<usize>,
}

fn write(path: &Path, bytes: impl AsRef<[u8]>) {
    std::fs::create_dir_all(path.parent().expect("a folder")).expect("created");
    std::fs::write(path, bytes).expect("written");
}

impl Class {
    /// B_Q_Qbar, contracted.
    fn new() -> Self {
        let mut class = Self::read(CLASS, &FILES);
        let done = contract(&class.contraction("contracted.jsonl")).expect("contracted");
        assert_eq!((done.contracted, done.refused.len(), done.not_ok.len()), (7, 0, 0), "{done:?}");
        let text = |name: &str| std::fs::read_to_string(class.path(name)).expect("read");
        assert_eq!(text("contracted.refused.jsonl"), "", "the list of a file without a refusal");
        let contracted: Vec<String> = text("contracted.jsonl").split_inclusive('\n').map(str::to_owned).collect();
        // each line names its raw record: the digest of the record's line without the newline
        for (n, line) in contracted.iter().enumerate() {
            let line: Value = serde_json::from_str(line).expect("json");
            assert_eq!(line["id"], class.ids[n]);
            assert_eq!(line["contraction"][RAW_LINE_FIELD], sha256_hex(class.records[n].trim_end().as_bytes()));
        }
        class.lines = contracted;
        class
    }

    /// The class `name` of the fixtures `files`, not contracted yet.
    fn read(name: &'static str, files: &[(&str, &str, &str)]) -> Self {
        gammalooprs::initialisation::test_initialise().expect("the engine");
        let dir = tempfile::tempdir().expect("a folder");
        let root = dir.path();
        for (name, place, sha256) in files {
            let mut bytes = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)).expect("the fixture");
            if name.ends_with(".gz") {
                let packed = std::mem::take(&mut bytes);
                flate2::read::GzDecoder::new(packed.as_slice()).read_to_end(&mut bytes).expect("gzip");
            }
            assert_eq!(sha256_hex(&bytes), *sha256, "{name}: the bytes of the provenance");
            write(&root.join(place), bytes);
        }
        let text = |name: &str| std::fs::read_to_string(root.join(name)).expect("read");
        let lines = |text: &str| text.split_inclusive('\n').map(str::to_owned).collect::<Vec<_>>();
        let records = lines(&text("records.jsonl"));
        let journals: Vec<String> = lines(&text("journals.jsonl")).chunks(4).map(<[String]>::concat).collect();
        let of = |record: &String, field: &str| {
            serde_json::from_str::<Value>(record).expect("json")[field].as_str().expect("a text").to_owned()
        };
        let ids: Vec<String> = records.iter().map(|record| of(record, "id")).collect();
        let engine = of(&records[0], "gammaloop_id");
        const HEAD: &str = "digraph feynkit {";
        let dots = text("graphs.dot");
        let dots: Vec<&str> = dots.split(HEAD).skip(1).collect();
        assert!(!ids.is_empty() && journals.len() == ids.len() && dots.len() == ids.len());
        for (n, id) in ids.iter().enumerate() {
            write(&root.join(format!("dots/{id}.dot")), format!("{HEAD}{}", dots[n]));
            write(&root.join(format!("raw/{id}/records.jsonl")), &records[n]);
            write(&root.join(format!("raw/{id}/records.jsonl.journal")), &journals[n]);
        }
        sample_class::networks_of_dots(&root.join("model.json"), name, &root.join("dots"), root.join("networks"));
        Class { name, engine, ids, records, journals, lines: Vec::new(), held: String::new(), gates: Cell::new(0), dir }
    }

    /// The class [`HELD`] with its third record as an engine would write it for an element inside a larger graph, and
    /// with the gate's table of the retained groups. The element is given the line 3 of its graph alone. In both mass
    /// states it holds the four terms `(Q(5) + Q(4))` times a logarithm at (0, 1), and at (0, 0) as retained groups. What
    /// flows into the element is `P(0) + P(1)`, what flows out `Q(4) + Q(5)`, and in a four-dimensional external space the
    /// hatted `P(0)` and `P(1)` are zero.
    fn held() -> Self {
        let mut class = Self::read(HELD, &HELD_FILES);
        let mut record: Value = serde_json::from_str(&class.records[ELEMENT]).expect("json");
        let factors = ["log(gammalooprs::{}::mUV^(-2))", "log(gammalooprs::{}::μᵣ²)"];
        let sum = |factor: &str| format!("{}+{}", hatted("-1/256", factor, 5), hatted("-1/256", factor, 4));
        let mut groups = Vec::new();
        let element = &mut record["elements"][0];
        element["support"] = json!([3]);
        for (state, value) in [("identified", "value"), ("before_mass_identification", "value_before_mass_identification")] {
            for factor in factors {
                groups.push(json!({"graph": class.ids[ELEMENT], "r": 0, "k": 0, "mass_state": state, "factor": factor,
                    "terms": sum(factor), "reader_outcome": "not_zero"}));
            }
            let both = factors.map(sum).join("+");
            let constant = format!("{}+{both}", element[value][0]["value"].as_str().expect("a text"));
            element[value] = json!([{"r": 0, "k": 0, "value": constant}, {"r": 0, "k": 1, "value": both}]);
        }
        element["retained_constant_groups"] = json!(groups);
        for checks in ["checks", "checks_before_mass_identification"] {
            element[checks]["logarithm"] = json!(true);
            element[checks]["auxiliary_mass"] = json!(true);
        }
        record["coloured_elements_clean"] = json!(false);
        class.replace(ELEMENT, format!("{record}\n"));
        class.held = format!("{HELD_GROUPS}{}{}", class.rows(OWN), class.rows(ELEMENT));
        class
    }

    /// The record of the graph `n` replaced by the line `record`, in its file too, and in the run's journal, which names the
    /// bytes of that file.
    fn replace(&mut self, n: usize, record: String) {
        let of = |text: &str| [format!("\"records_bytes\":{},", text.len()), sha256_hex(text.as_bytes())];
        let (old, new) = (of(&self.records[n]), of(&record));
        let journal = old.iter().zip(&new).fold(self.journals[n].clone(), |journal, (old, new)| {
            assert!(journal.contains(old), "{old}: {journal}");
            journal.replace(old, new)
        });
        let path = |file: &str| self.path(&format!("raw/{}/{file}", self.ids[n]));
        write(&path("records.jsonl"), &record);
        write(&path("records.jsonl.journal"), &journal);
        (self.records[n], self.journals[n]) = (record, journal);
    }

    /// The gate's lines on the retained groups of the graph `n`: those of a graph with a group of its own constant are zero
    /// for the second decider by their terms alone, the others with the conservation of their element.
    fn rows(&self, n: usize) -> String {
        let record: Value = serde_json::from_str(&self.records[n]).expect("json");
        let list = |of: &Value| of["retained_constant_groups"].as_array().expect("groups").clone();
        let own = !list(&record).is_empty();
        let words = if own { ["own_constant", "zero", "-"] } else { ["element_not_zero", "refused Head", ZERO_BY_CONSERVATION] };
        let mut rows = String::new();
        for (location, groups) in [("record", list(&record)), ("element:0", list(&record["elements"][0]))] {
            for group in groups {
                let text = |field: &str| group[field].as_str().expect("a text");
                let terms = sha256_hex(text("terms").as_bytes());
                let record = sha256_hex(self.records[n].as_bytes());
                let [state, second, conservation] = words;
                rows += &[self.name, &self.ids[n], location, text("mass_state"), &group["r"].to_string(), &group["k"].to_string(),
                    text("factor"), &terms, &record, state, second, conservation, "run"].join("\t");
                rows.push('\n');
            }
        }
        rows
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    /// The contraction of the raw records into the file `out`.
    fn contraction(&self, out: &str) -> ContractInputs {
        ContractInputs {
            model: self.path("model.json"),
            class: self.name.into(),
            dots: self.path("dots"),
            records: self.path("raw"),
            networks: self.path("networks"),
            out: self.path(out),
            tool_commit: build_commit().to_owned(),
        }
    }

    /// The pack of one unit, as the drive writes it.
    fn pack(&self, (_, unit, ok, open): Packed) -> PackParts {
        let mut members: BTreeMap<String, Vec<u8>> = BTreeMap::new();
        let mut graphs = Vec::new();
        for (place, (n, state)) in
            ok.iter().map(|n| (*n, GraphState::Ok)).chain(open.iter().map(|n| (*n, GraphState::TimedOut))).enumerate()
        {
            let mut add = |name: &str, text: &str| {
                let member = members.entry(name.to_owned()).or_default();
                let span = Span(member.len() as u64, text.len() as u64);
                member.extend_from_slice(text.as_bytes());
                span
            };
            let has = state == GraphState::Ok;
            graphs.push(PackedGraph {
                id: self.ids[n].clone(),
                content_sha256: sha256_hex(self.ids[n].as_bytes()),
                state,
                detail: if has { String::new() } else { "the wall limit".to_owned() },
                attempts: 1,
                pass: 1,
                process: 0,
                place,
                seconds: 1.0,
                peak_rss_mb: 100.0,
                records: has.then(|| add("records", &self.records[n])),
                journal: has.then(|| add("journals", &self.journals[n])),
                receipts: None,
            });
        }
        PackParts { unit: unit.to_owned(), class: self.name.to_owned(), chunk: 0, repair: 0, identity: BTreeMap::new(), members, graphs }
    }

    /// A gate's folder and the reconciliation of it, about the packs `packs`: `parts` changes a pack before it is
    /// written, `verdict` and `said` a document.
    fn gate(
        &self,
        packs: &[Packed],
        parts: impl Fn(&mut PackParts),
        verdict: impl Fn(&mut Verdict),
        said: impl Fn(&mut Reconciliation),
    ) -> GateFiles {
        self.gates.set(self.gates.get() + 1);
        let dir = self.path(&format!("gate{}", self.gates.get()));
        let digest = |name: &str| sha256_hex(name.as_bytes());
        let runs = ["run", "cut"].map(|run| dir.join(run));
        let mut table = "class\trun\tunit\tpack\tsha256\tvalues_of\n".to_owned();
        table.push_str("G_G\t/elsewhere\tG_G#0\tpacks/G_G/0.pack.zst\t-\tmax_vertex_loop_order=0; order=1\n");
        for packed in packs {
            let mut of = self.pack(*packed);
            parts(&mut of);
            let (bytes, _) = build(&of).expect("a pack");
            let (run, unit, file) = (&runs[packed.0], packed.1, format!("packs/{}/{}.pack.zst", self.name, packed.1.replace('#', ".")));
            table.push_str(&format!("{}\t{}\t{unit}\t{file}\t{}\tmax_vertex_loop_order=0; order=1\n", self.name, run.display(), sha256_hex(&bytes)));
            write(&run.join(file), bytes);
        }
        write(&dir.join("gate").join(PASSED_PACKS), &table);
        let mut files = BTreeMap::from([(PASSED_PACKS.to_owned(), sha256_hex(table.as_bytes()))]);
        if !self.held.is_empty() {
            write(&dir.join("gate/held_groups.tsv"), &self.held);
            files.insert("held_groups.tsv".to_owned(), sha256_hex(self.held.as_bytes()));
        }
        let inputs: BTreeMap<String, String> =
            [("engine", digest("engine")), ("plan", digest("plan")), ("rules", MODEL.to_owned())].map(|(k, v)| (k.to_owned(), v)).into();
        let named = Named {
            class: self.name.into(),
            graph: self.ids.last().expect("a graph").clone(),
            dot_sha256: digest("dot"),
            switches: BTreeMap::new(),
            reason: "the wall limit".into(),
        };
        let mut document = Verdict {
            schema: GATE_SCHEMA.into(),
            utc: "2026-12-23T00:00:00Z".into(),
            program_sha256: digest("gate"),
            values_of: [("max_vertex_loop_order", "0"), ("order", "1")].map(|(k, v)| (k.to_owned(), v.to_owned())).into(),
            trial: None,
            runs: runs
                .iter()
                .map(|run| RunVerdict {
                    run: run.clone(),
                    phase: "run".into(),
                    plan_hash: digest("hash"),
                    files: BTreeMap::new(),
                    inputs: inputs.clone(),
                    judged_by: BTreeMap::new(),
                    seal_sha256: digest(&format!("the seal of {}", run.file_name().expect("a name").to_string_lossy())),
                    chunk_table_sha256: digest("table"),
                    cut_from: None,
                    units: BTreeMap::new(),
                    foreign_packs: Vec::new(),
                    set_aside: 0,
                    same_host: BTreeMap::new(),
                    checks: BTreeMap::new(),
                    notes: BTreeMap::new(),
                })
                .collect(),
            checkers: BTreeMap::new(),
            second_decider: None,
            conservation: None,
            sealed_graphs: None,
            supplement: Some(SupplementNamed {
                sha256: digest("supplement"),
                inputs: inputs.clone(),
                evidence: Vec::new(),
                graphs: vec![named],
                without_a_value: Vec::new(),
            }),
            held: BTreeMap::new(),
            clean: BTreeMap::from([(self.name.to_owned(), self.ids.len())]),
            passed: 1,
            empty: 0,
            not_passed: BTreeMap::from([("B_B".to_owned(), 2)]),
            taken_over_unchecked: Vec::new(),
            files,
            accepted: true,
        };
        verdict(&mut document);
        let text = serde_json::to_string_pretty(&document).expect("json") + "\n";
        let mut of = Reconciliation {
            schema: RECONCILIATION_SCHEMA.into(),
            utc: "2026-12-23T00:00:00Z".into(),
            program_sha256: digest("gate"),
            verdict_sha256: sha256_hex(text.as_bytes()),
            passed_packs_sha256: document.files[PASSED_PACKS].clone(),
            store_list_sha256: digest("list"),
            scope: Scope {
                kit_sha256: digest("kit"),
                seal_sha256: document.runs[0].seal_sha256.clone(),
                chunk_table_sha256: digest("table"),
                plan_sha256: digest("plan"),
                stages: vec!["s".into()],
                classes: vec![self.name.into()],
            },
            classes: BTreeMap::from([(self.name.to_owned(), ClassCount { graphs: self.ids.len(), packs: packs.len(), archives: 2, from_supplement: 1 })]),
            outside: Outside::default(),
            partial: false,
            omitted: BTreeMap::new(),
            from_supplement: 1,
            supplement_sha256: document.supplement.as_ref().map(|s| s.sha256.clone()),
            exceptions: Vec::new(),
            complete: true,
        };
        said(&mut of);
        let said = serde_json::to_string_pretty(&of).expect("json") + "\n";
        let place = |name: &str, text: &str| {
            let path = dir.join("gate").join(name);
            write(&path, text);
            (path, sha256_hex(text.as_bytes()))
        };
        GateFiles { verdict: place("verdict.json", &text), reconciliation: place("reconciliation.json", &said) }
    }

    /// The contraction with the words of `gate` on the retained groups.
    fn contracted_under(&self, gate: &GateFiles, out: &str) -> eyre::Result<ContractOutcome> {
        let held = HeldGroups::read(&gate.verdict, self.name)?;
        contract_with(&self.contraction(out), Some(Source::Gate(&held)))
    }

    fn good(&self) -> GateFiles {
        self.gate(&PACKS, |_| {}, |_| {}, |_| {})
    }

    /// A contracted file with the lines `lines`, none refused.
    fn contracted(&self, name: &str, lines: &[String]) -> PathBuf {
        let path = self.path(name);
        write(&path, lines.concat());
        write(&refused_list(&path), "");
        path
    }

    fn sum(&self, contracted: Vec<PathBuf>, expected: Expected, out: &str) -> ClassSumInputs {
        ClassSumInputs {
            model: self.path("model.json"),
            class: self.name.into(),
            order: 1,
            contracted,
            networks: self.path("networks"),
            engine_commit: self.engine.clone(),
            tool_commit: build_commit().to_owned(),
            row_form: Some("exact_rank".into()),
            out: self.path(out),
            chunk: false,
            expected,
        }
    }

    fn check(&self, contracted: Vec<PathBuf>, gate: GateFiles, class_record: PathBuf, out: &str) -> ClassCheckInputs {
        ClassCheckInputs {
            model: self.path("model.json"),
            class: self.name.into(),
            order: 1,
            networks: self.path("networks"),
            contracted,
            gate,
            class_record,
            values: VALUES.map(|(name, sha256)| (self.path(name), sha256.to_owned())).into(),
            out: self.path(out),
        }
    }

    /// The sum of all lines under `gate` is refused by `name`, and nothing is written.
    fn refuses(&self, gate: &GateFiles, name: &str) {
        self.refuses_lines(gate, vec![self.path("contracted.jsonl")], name);
    }

    fn refuses_lines(&self, gate: &GateFiles, contracted: Vec<PathBuf>, name: &str) {
        let inputs = self.sum(contracted, Expected::Gate(gate.clone()), "refused.json");
        let why = format!("{:#}", class_sum(&inputs).expect_err(name));
        eprintln!("EVIDENCE {name}: {why}");
        assert!(why.starts_with(&format!("REFUSED [{name}] ")), "not {name}: {why}");
        assert!(!inputs.out.exists(), "{name}: a class record is written");
    }
}

/// The sum under the gate has the values of the sum without it, and its header the ten members and the values' meaning.
/// The check reads the raw records out of the packs, holds, and finds a changed value and a missing line.
#[test]
fn a_class_that_passed_is_summed_and_checked_from_its_packs() {
    let class = Class::new();
    let gate = class.good();
    // the lines in two files, as chunks leave them
    let files = vec![class.contracted("one.jsonl", &class.lines[..3]), class.contracted("two.jsonl", &class.lines[3..])];
    let ids = sample_class::named(class.path("graphs"), &class.ids);
    let plain = class_sum(&class.sum(files.clone(), ids, "plain.json")).expect("the sum without a gate").to_json();
    let inputs = class.sum(files.clone(), Expected::Gate(gate.clone()), "class.json");
    let record = class_sum(&inputs).expect("the sum").to_json();
    let mut same = record.clone();
    let header = same["header"].as_object_mut().expect("a header");
    let campaign = header.remove(CAMPAIGN_FIELD).expect("the member");
    let values_of = header.remove(VALUES_OF_FIELD).expect("what the values are");
    assert_eq!(same, plain, "the gate changes a value");
    assert_eq!(values_of, json!({"order": "1", "max_vertex_loop_order": "0"}));
    let digest = |name: &str| sha256_hex(name.as_bytes());
    let program = sha256_hex(&std::fs::read(std::env::current_exe().expect("this program")).expect("read"));
    let list: String =
        class.ids.iter().zip(&class.records).map(|(id, r)| format!("{id}\t{}\n", sha256_hex(r.trim_end().as_bytes()))).collect();
    let table = std::fs::read(gate.verdict.0.with_file_name(PASSED_PACKS)).expect("the table");
    let member = json!({
        "gate_verdict_sha256": gate.verdict.1, "reconciliation_sha256": gate.reconciliation.1,
        "passed_packs_sha256": sha256_hex(&table), "seal_sha256": digest("the seal of run"), "plan_sha256": digest("plan"),
        "engine_sha256": digest("engine"), "contract_sha256": program, "graphs": 7, "packs": 3, "records_sha256": digest(&list),
    });
    assert_eq!(campaign, member);
    // what tells the whole sum of a class from another: all of it stands in the record
    let header = &record["header"];
    assert_eq!((&header["class"], &header["order"], &header["engine_commit"]), (&json!(CLASS), &json!(1), &json!(ENGINE)));
    assert_eq!((&header["model_file_sha256"], &header["value_form"]), (&json!(MODEL), &json!("bmhv_direct/1")));
    assert_eq!((&record["schema"], &header["constant"]), (&json!("gamma5.multiplet.class/2"), &json!("not_requested")));
    let graphs: Vec<&Value> = record["graphs"].as_array().expect("graphs").iter().map(|g| &g["id"]).collect();
    assert_eq!(graphs, class.ids.iter().map(|id| json!(id)).collect::<Vec<_>>().iter().collect::<Vec<_>>());

    let (said, outcomes) = check_class(&class.check(files.clone(), gate.clone(), inputs.out.clone(), "check.json")).expect("the check");
    eprintln!("EVIDENCE {said:?} {outcomes:?}");
    let written: ClassCheck = serde_json::from_slice(&std::fs::read(class.path("check.json")).expect("written")).expect("its form");
    assert_eq!(written, said);
    assert_eq!((said.graphs, said.packs, said.mismatches, said.not_contracted.len()), (7, 3, 0, 0));
    assert_eq!(said.keys, record["keys"].as_array().expect("keys").len(), "the keys of the class record");
    assert_eq!((&said.program_sha256, &said.passed_packs_sha256), (&program, &sha256_hex(&table)));
    assert!(outcomes.len() == 4 && outcomes.iter().all(|o| o.evaluations > 0 && o.keys >= said.keys), "{outcomes:?}");
    // what was read: the class record, the two files with their graphs, the four tables
    let bytes = |path: &Path| sha256_hex(&std::fs::read(path).expect("read"));
    assert_eq!(said.class_record_sha256, bytes(&inputs.out));
    let lines: Vec<_> = said.lines.iter().map(|f| (f.name.as_str(), f.sha256.clone(), f.graphs)).collect();
    assert_eq!(lines, [("one.jsonl", bytes(&files[0]), 3), ("two.jsonl", bytes(&files[1]), 4)]);
    let tables: Vec<_> = said.value_tables.iter().map(|t| (t.n_g, t.sha256.as_str())).collect();
    assert_eq!(tables, [(1, VALUES[0].1), (2, VALUES[1].1), (3, VALUES[2].1), (4, VALUES[3].1)]);
    // At least two primes, none of them of the first eight of the standard sequence
    let first: BTreeSet<u64> = PrimeSequence::standard().take(8).map(|field| field.p()).collect();
    let primes: BTreeSet<u64> = said.primes.iter().copied().collect();
    assert!(primes.len() >= 2 && primes.is_disjoint(&first), "{primes:?}");

    // a changed value: the document is written and says so
    let mut lines = class.lines.clone();
    let mut line: Value = serde_json::from_str(&lines[6]).expect("json");
    let value = &mut line["keys"][0]["by_invariant"][0]["value"];
    *value = json!(format!("2*({})", value.as_str().expect("a value")));
    lines[6] = format!("{line}\n");
    let changed = vec![class.contracted("changed.jsonl", &lines)];
    let (said, _) = check_class(&class.check(changed, gate.clone(), inputs.out.clone(), "changed.json")).expect("the check");
    assert!(said.mismatches > 0 && class.path("changed.json").exists(), "{said:?}");
    // a line that leaves a group of its constant unresolved
    let mut line: Value = serde_json::from_str(&class.lines[6]).expect("json");
    line["constant_flagged_groups"] = json!("unresolved");
    line["retained_constant_groups"] = json!([{"graph": class.ids[6]}]);
    lines[6] = format!("{line}\n");
    let open = vec![class.contracted("open.jsonl", &lines)];
    let why = check_class(&class.check(open, gate.clone(), inputs.out.clone(), "open.json")).expect_err("open").to_string();
    assert!(why.contains(&format!("REFUSED [UnresolvedDirectConstant] graph {}", class.ids[6])), "{why}");
    // a missing line: named
    let short = vec![class.contracted("short.jsonl", &class.lines[..6])];
    let (said, _) = check_class(&class.check(short, gate.clone(), inputs.out.clone(), "short.json")).expect("the check");
    assert_eq!((said.graphs, said.mismatches, &said.not_contracted), (6, 0, &vec![class.ids[6].clone()]));

    // the class record of another verdict, of other keys, of one chunk
    let refused = |name: &str, change: &dyn Fn(&mut Value)| {
        let mut other = record.clone();
        change(&mut other);
        let path = class.path(name);
        write(&path, other.to_string());
        let why = check_class(&class.check(files.clone(), gate.clone(), path, "refused.json")).expect_err(name).to_string();
        eprintln!("EVIDENCE {name}: {why}");
        assert!(why.starts_with("REFUSED [OtherSum] ") && !class.path("refused.json").exists(), "{name}: {why}");
    };
    refused("another_verdict", &|r| r["header"][CAMPAIGN_FIELD]["gate_verdict_sha256"] = json!(digest("another")));
    refused("no_campaign", &|r| *r = plain.clone());
    refused("another_key", &|r| r["keys"][0]["k"] = json!(7));
    refused("another_model", &|r| r["header"]["model_file_sha256"] = json!(digest("another")));
    refused("other_values", &|r| r["header"][VALUES_OF_FIELD]["max_vertex_loop_order"] = json!("1"));
    refused("one_chunk", &|r| r["header"]["constant"] = json!("partial"));
}

/// The class check admits its lines and its networks as the class sum does: a line with a raised flag, of another index
/// model or on another basis, a list of coordinates that lacks one, two lines of the class, networks of another model.
#[test]
fn a_class_check_takes_no_line_and_no_network_that_the_sum_refuses() {
    let class = Class::new();
    let gate = class.good();
    let files = vec![class.path("contracted.jsonl")];
    let sum = class.sum(files.clone(), Expected::Gate(gate.clone()), "class.json");
    class_sum(&sum).expect("the sum");
    let refused = |lines: Vec<PathBuf>, what: &str| {
        let call = class.check(lines, gate.clone(), sum.out.clone(), "check.json");
        let why = format!("{:#}", check_class(&call).expect_err(what));
        eprintln!("EVIDENCE {what}: {why}");
        assert!(why.contains(what) && !call.out.exists(), "{what}: {why}");
    };
    let edited = |change: &dyn Fn(&mut Value)| {
        let mut lines = class.lines.clone();
        let mut line: Value = serde_json::from_str(&lines[2]).expect("json");
        change(&mut line);
        lines[2] = format!("{line}\n");
        vec![class.contracted("edited.jsonl", &lines)]
    };
    refused(edited(&|l| l["checks"]["logarithm"] = json!(true)), "REFUSED [UncleanLine]");
    refused(edited(&|l| l["index_model"]["sha256"] = json!("0".repeat(64))), "REFUSED [ForeignIndexModel]");
    refused(edited(&|l| l["contraction"]["basis_sha256"] = json!("0".repeat(64))), "on another basis");
    let place = |name: &str| class.path("networks").join(name);
    let with = |name: &str, change: &dyn Fn(&str) -> String, what: &str| {
        let good = std::fs::read_to_string(place(name)).expect("read");
        write(&place(name), change(&good));
        refused(files.clone(), what);
        write(&place(name), good);
    };
    let less = |text: &str| text.split_inclusive('\n').skip(1).collect::<String>();
    with("B_Q_Qbar/coordinates.jsonl", &less, "written_join");
    with("class_bases.jsonl", &|text| text.repeat(2), "REFUSED [TwoClassLines]");
    with("class_bases.jsonl", &|text| text.replace(MODEL, &"0".repeat(64)), "REFUSED [OtherModel]");
}

/// A class is checked under the four tables, each once, and these have to fix every flavour factor; the document
/// says which class record and which files of lines were compared, so that a crossed pair shows.
#[test]
fn a_class_is_checked_under_four_tables_that_fix_its_factors() {
    let class = Class::new();
    let gate = class.good();
    let files = vec![class.path("contracted.jsonl")];
    let inputs = class.sum(files.clone(), Expected::Gate(gate.clone()), "class.json");
    class_sum(&inputs).expect("the sum");
    let call = |lines: Vec<PathBuf>, record: &Path| class.check(lines, gate.clone(), record.to_owned(), "check.json");
    let refused = |call: ClassCheckInputs, name: &str| {
        let why = check_class(&call).expect_err(name).to_string();
        eprintln!("EVIDENCE {why}");
        assert!(why.starts_with(&format!("REFUSED [{name}] ")) && !call.out.exists(), "{name}: {why}");
        why
    };
    // N_g = 1 alone, four times N_g = 1, three of the four, N_g = 4 in the place of 3
    for tables in [vec![0], vec![0; 4], vec![0, 1, 3], vec![0, 1, 3, 3]] {
        let mut some = call(files.clone(), &inputs.out);
        some.values = tables.iter().map(|n| (class.path(VALUES[*n].0), VALUES[*n].1.to_owned())).collect();
        refused(some, "ValueTables");
    }
    let mut another = call(files.clone(), &inputs.out);
    another.values[0].1 = VALUES[1].1.to_owned();
    refused(another, "OtherFile");

    // an error (N_g - 1)(N_g - 2)(N_g - 3)(N_g - 4) times a value is zero under all four tables: refused by its power
    let times = |factors: &[(u32, i64)]| {
        let mut line: Value = serde_json::from_str(&class.lines[5]).expect("json");
        let values = line["keys"][0]["by_invariant"].as_array_mut().expect("values");
        let one = values[0].clone();
        let (value, chain) = (one["value"].as_str().expect("a value"), one["flavour"].as_str().expect("a factor"));
        assert!(!chain.contains("N_g") && values.iter().filter(|v| v["j"] == one["j"]).count() == 1, "{values:?}");
        *values = values.iter().skip(1).cloned().collect();
        for (power, number) in factors {
            let mut added = one.clone();
            added["value"] = json!(format!("{number}*({value})"));
            added["flavour"] = json!(if *power == 0 { chain.to_owned() } else { format!("N_g^{power} {chain}") });
            values.push(added);
        }
        let mut lines = class.lines.clone();
        lines[5] = format!("{line}\n");
        vec![class.contracted("wrong.jsonl", &lines)]
    };
    let why = refused(call(times(&[(0, 25), (1, -50), (2, 35), (3, -10), (4, 1)]), &inputs.out), "ValueReach");
    assert!(why.contains("N_g^4") && why.contains(&class.ids[5]), "{why}");
    // one of the power three is found by the comparison itself
    let (said, outcomes) = check_class(&call(times(&[(0, -5), (1, 11), (2, -6), (3, 1)]), &inputs.out)).expect("a check");
    assert!(outcomes[..3].iter().all(|o| o.mismatches == 0) && outcomes[3].mismatches > 0, "{outcomes:?}");
    assert_eq!(said.mismatches, outcomes[3].mismatches);

    // crossed: the lines with the last one written anew, against the record summed from the others; the document names both
    let mut lines = class.lines.clone();
    let line: Value = serde_json::from_str(&lines[6]).expect("json");
    lines[6] = format!("{}\n", serde_json::to_string_pretty(&line).expect("json").replace('\n', " "));
    let crossed = vec![class.contracted("crossed.jsonl", &lines)];
    let first = check_class(&call(files.clone(), &inputs.out)).expect("a check").0;
    let second = check_class(&call(crossed.clone(), &inputs.out)).expect("a check").0;
    assert_eq!((first.mismatches, second.mismatches), (0, 0));
    assert_eq!(first.class_record_sha256, second.class_record_sha256);
    assert_ne!(first.lines[0].sha256, second.lines[0].sha256);
    assert_eq!(second.lines[0].sha256, sha256_hex(&std::fs::read(&crossed[0]).expect("read")));
}

/// A pack of the run in which every graph is open, all their values in the pack of a cut: the gate's list names both, the
/// lines come from the packs that hold values, and the class is summed and checked as from any other packs.
#[test]
fn a_pack_with_every_graph_open_does_not_stop_the_class() {
    let class = Class::new();
    let gate = class.gate(&[PACKS[0], (0, "B_Q_Qbar#1", &[], &[4, 5, 6]), (1, "B_Q_Qbar#1", &[4, 5, 6], &[])], |_| {}, |_| {}, |_| {});
    let files = vec![class.contracted("run.jsonl", &class.lines[..4]), class.contracted("cut.jsonl", &class.lines[4..])];
    let sum = class.sum(files.clone(), Expected::Gate(gate.clone()), "class.json");
    let record = class_sum(&sum).expect("the sum").to_json();
    let (said, _) = check_class(&class.check(files, gate, sum.out.clone(), "check.json")).expect("the check");
    assert_eq!(record["header"][CAMPAIGN_FIELD]["packs"], 3);
    assert_eq!((said.graphs, said.packs, said.mismatches, said.not_contracted.len()), (7, 3, 0, 0));
}

/// The gate of [`HELD`], with the two programs whose words its table has.
fn held_gate(class: &Class, change: &dyn Fn(&mut Verdict)) -> GateFiles {
    let judged = |v: &mut Verdict| {
        v.second_decider = Some(second_decider_sha256());
        v.conservation = Some(sha256_hex(b"conserve"));
        change(v);
    };
    class.gate(&HELD_PACKS, |_| {}, judged, |_| {})
}

/// What a contracted line states of its element 0, with the lines `support`: in both mass states `terms` marked terms at
/// (0, 1), which cancel with `relation`.
fn closed_of(support: &[usize], relation: &str, terms: usize) -> Value {
    let closed = ["identified", "before_mass_identification"]
        .map(|state| json!({"mass_state": state, "r": 0, "k": 1, "terms": terms, "reduced": false}));
    json!([{"element": 0, "support": support, "relations": [relation], "closed": closed}])
}

/// The retained groups of a class go by the words of the gate that let it pass, also those that are zero only with the
/// momentum conservation of their element, and the contracted line says so of each. The sum and the check hold, and
/// take no line whose groups another gate erased.
#[test]
fn the_retained_groups_of_a_class_go_by_the_words_of_its_gate() {
    let class = Class::held();
    let gate = held_gate(&class, &|_| {});
    // without the words: the two graphs with groups are refused
    let done = contract(&class.contraction("none.jsonl")).expect("a chunk");
    let refused: Vec<_> = done.refused.iter().map(|r| (r.graph.as_str(), r.name.as_str())).collect();
    assert_eq!(refused, [OWN, ELEMENT].map(|n| (class.ids[n].as_str(), "direct_flagged_constant")));
    let done = class.contracted_under(&gate, "contracted.jsonl").expect("contracted");
    if !identified() {
        // with the words, but by a build without a commit: refused too, for that reason
        let refused: Vec<_> =
            done.refused.iter().filter(|r| r.detail.contains(NOT_RESOLVED)).map(|r| r.graph.as_str()).collect();
        assert_eq!((done.contracted, refused), (1, [OWN, ELEMENT].map(|n| class.ids[n].as_str()).to_vec()), "{done:?}");
        eprintln!("NOT TESTED: the erased groups, their sum and their check need a build with GAMMALOOP_ID (a full commit)");
        return;
    }
    assert_eq!((done.contracted, done.refused.len(), done.not_ok.len()), (3, 0, 0), "{done:?}");
    let text = std::fs::read_to_string(class.path("contracted.jsonl")).expect("read");
    let lines: Vec<Value> = text.lines().map(|line| serde_json::from_str(line).expect("json")).collect();
    let erased: Vec<Vec<Value>> =
        lines.iter().map(|line| line["erased_groups"].as_array().cloned().unwrap_or_default()).collect();
    let word = |deciders: [&str; 2], way: &str| {
        let deciders: BTreeMap<&str, &str> = deciders.map(|d| (d, "zero")).into();
        json!({"deciders": deciders, "gate": {"verdict_sha256": gate.verdict.1, "way": way}})
    };
    let element = word(["graph_checker", "second_decider"], "with the conservation of the element");
    let own = word(["exact_reduction", "second_decider"], "terms alone");
    for (entries, (count, word)) in erased.iter().zip([(6, &own), (0, &own), (4, &element)]) {
        assert_eq!(entries.len(), count);
        for entry in entries {
            assert_eq!(json!({"deciders": entry["deciders"], "gate": entry["gate"]}), *word, "{entry}");
            assert_eq!(entry["identity"]["side_file_sha256"], sha256_hex(class.held.as_bytes()));
            assert_eq!(entry["identity"]["second_decider_sha256"], second_decider_sha256());
        }
    }
    // The marked terms in the pole of an element, by the conservation of its momenta
    let closed: BTreeMap<String, Value> = lines
        .iter()
        .filter_map(|line| Some((line["id"].as_str()?.to_owned(), line["contraction"].get(CLOSED_ELEMENTS_FIELD)?.clone())))
        .collect();
    eprintln!("EVIDENCE closed {closed:?}");
    assert_eq!(json!(done.closed), json!(closed));
    assert_eq!(json!(closed), json!({&class.ids[ELEMENT]: closed_of(&[3], RELATION, 4)}));

    let files = vec![class.path("contracted.jsonl")];
    let sum = class.sum(files.clone(), Expected::Gate(gate.clone()), "class.json");
    let summed = class_sum(&sum).expect("the sum");
    let record = summed.to_json();
    assert_eq!(record["header"]["erased_groups"].as_array().map(Vec::len), Some(10));
    // the list beside the class record names them; the record itself does not
    let read = |path: &Path| std::fs::read(path).expect("read");
    let list: ClosedInClass = serde_json::from_slice(&read(&closed_list(&sum.out))).expect("the list");
    assert_eq!((list.schema.as_str(), list.class.as_str()), (CLOSED_SCHEMA, HELD));
    assert_eq!(list.class_record_sha256, sha256_hex(&read(&sum.out)));
    assert_eq!(json!(list.graphs), json!(closed));
    assert_eq!((list.counts, summed.closed()), (Counts::of(&done.closed), Counts::of(&done.closed)));
    assert!(!String::from_utf8_lossy(&read(&sum.out)).contains(CLOSED_ELEMENTS_FIELD));
    let (said, outcomes) = check_class(&class.check(files.clone(), gate.clone(), sum.out.clone(), "check.json")).expect("the check");
    eprintln!("EVIDENCE {said:?} {outcomes:?}");
    assert_eq!((said.graphs, said.mismatches, said.not_contracted.len()), (3, 0, 0));
    assert!(outcomes.iter().all(|o| o.erased_groups == 2 && o.evaluations > 0), "{outcomes:?}");

    // another gate with the same table: its class takes only lines contracted under it; a sum without a gate takes none
    let other = held_gate(&class, &|v| v.utc = "2026-12-23T00:00:01Z".into());
    class.refuses(&other, "OtherGate");
    let ids = sample_class::named(class.path("graphs"), &class.ids);
    let why = class_sum(&class.sum(files.clone(), ids, "none.json")).expect_err("no gate").to_string();
    assert!(why.starts_with("REFUSED [OtherGate] "), "{why}");
    let check = class.check(files, other, sum.out, "refused.json");
    let why = check_class(&check).expect_err("the lines of another gate").to_string();
    assert!(why.starts_with("REFUSED [Other") && !check.out.exists(), "{why}");
}

/// One line of the gate's table for every group of the record, none missing, none twice, none that the record does not
/// hold, both programs' zero of each; a group of a graph's own constant never goes by the conservation of an element.
#[test]
fn a_group_without_both_words_of_the_gate_is_not_erased() {
    let mut class = Class::held();
    let table = class.held.clone();
    let [clean, element, own] = [CLEAN, ELEMENT, OWN].map(|n| class.ids[n].clone());
    let record_sha256 = |class: &Class, n: usize| sha256_hex(class.records[n].as_bytes());
    type Rows = Vec<Vec<String>>;
    let edited = |change: &dyn Fn(&mut Rows)| -> String {
        let mut rows: Rows = table.lines().map(|row| row.split('\t').map(str::to_owned).collect()).collect();
        change(&mut rows);
        rows.iter().map(|row| row.join("\t") + "\n").collect()
    };
    // the columns, and the first line of a graph
    const GRAPH: usize = 1;
    const TERMS: usize = 7;
    const RECORD: usize = 8;
    const STATE: usize = 9;
    const SECOND: usize = 10;
    const CONSERVATION: usize = 11;
    let first = |rows: &Rows, graph: &str| rows.iter().position(|row| row[GRAPH] == graph).expect("a line");
    // of one graph: the other two are contracted, those with groups only by a build that knows its commit
    let refused = |class: &mut Class, graph: &str, why: &str, change: &dyn Fn(&mut Rows)| {
        class.held = edited(change);
        let done = class.contracted_under(&held_gate(class, &|_| {}), "plant.jsonl").expect("a chunk");
        eprintln!("EVIDENCE {why}: {:?}", done.refused);
        let (planted, rest): (Vec<_>, Vec<_>) = done.refused.iter().partition(|r| r.graph == graph);
        let others = if identified() { 0 } else { [&element, &own].iter().filter(|id| **id != graph).count() };
        assert_eq!((done.contracted, planted.len(), rest.len()), (2 - others, 1, others), "{why}: {done:?}");
        let r = planted[0];
        assert!(r.name == "direct_flagged_constant" && r.detail.contains(why), "{why}: {r:?}");
        assert!(rest.iter().all(|r| r.detail.contains(NOT_RESOLVED)), "{why}: {rest:?}");
    };
    for graph in [&element, &own] {
        refused(&mut class, graph, "gate_group_missing", &|rows| drop(rows.remove(first(rows, graph))));
        refused(&mut class, graph, "gate_graph_missing", &|rows| rows.retain(|row| row[GRAPH] != *graph));
        refused(&mut class, graph, "gate_group_foreign", &|rows| {
            let mut more = rows[first(rows, graph)].clone();
            more[TERMS] = "0".repeat(64);
            rows.push(more);
        });
        refused(&mut class, graph, "gate_not_zero", &|rows| {
            let at = first(rows, graph);
            rows[at][SECOND] = "nonzero".into();
            rows[at][CONSERVATION] = "refused".into();
        });
        refused(&mut class, graph, "gate_other_record", &|rows| {
            rows.iter_mut().filter(|row| row[GRAPH] == *graph).for_each(|row| row[RECORD] = "0".repeat(64));
        });
    }
    // a group of the table in a graph whose record holds none
    let record = record_sha256(&class, CLEAN);
    refused(&mut class, &clean, "gate_group_foreign", &|rows| {
        let mut more = rows[first(rows, &element)].clone();
        (more[GRAPH], more[RECORD]) = (clean.clone(), record.clone());
        rows.push(more);
    });
    // an own constant with a zero by conservation only, and one in a graph that passed by the words on its elements
    refused(&mut class, &own, "gate_own_group", &|rows| {
        let at = first(rows, &own);
        rows[at][SECOND] = "refused Head".into();
        rows[at][CONSERVATION] = ZERO_BY_CONSERVATION.into();
    });
    refused(&mut class, &own, "gate_own_group", &|rows| {
        rows.iter_mut().filter(|row| row[GRAPH] == own).for_each(|row| row[STATE] = "element_zero".into());
    });
    // the other word of an own constant is the reader's, in the record
    let other = class.records[OWN].replacen("\"reader_outcome\":\"zero\"", "\"reader_outcome\":\"nonzero\"", 1);
    assert_ne!(class.records[OWN], other);
    class.replace(OWN, other);
    let record = record_sha256(&class, OWN);
    refused(&mut class, &own, "reader_not_zero", &|rows| {
        rows.iter_mut().filter(|row| row[GRAPH] == own).for_each(|row| row[RECORD] = record.clone());
    });

    // the whole table or verdict
    let unread = |class: &mut Class, held: String, name: &str, change: &dyn Fn(&mut Verdict)| {
        class.held = held;
        let why = class.contracted_under(&held_gate(class, change), "unread.jsonl").expect_err(name).to_string();
        eprintln!("EVIDENCE {why}");
        assert!(why.starts_with(&format!("REFUSED [{name}] ")) && !class.path("unread.jsonl").exists(), "{name}: {why}");
    };
    unread(&mut class, edited(&|rows| rows.push(rows[1].clone())), "HeldGroups", &|_| {});
    unread(&mut class, edited(&|rows| rows[0][GRAPH] = "graphs".into()), "HeldGroups", &|_| {});
    unread(&mut class, edited(&|rows| drop(rows[1].pop())), "HeldGroups", &|_| {});
    unread(&mut class, table.clone(), "HeldGroups", &|v| v.conservation = None);
    unread(&mut class, table.clone(), "OtherDecider", &|v| v.second_decider = Some("0".repeat(64)));
    unread(&mut class, table.clone(), "OtherDecider", &|v| v.second_decider = None);
    unread(&mut class, table.clone(), "TrialVerdict", &|v| v.trial = Some("a sample".into()));
    unread(&mut class, table.clone(), "ClassNotPassed", &|v| v.clean.clear());
    unread(&mut class, table.clone(), "ClassNotPassed", &|v| v.not_passed.extend([(HELD.to_owned(), 1)]));
    unread(&mut class, table.clone(), "OtherFile", &|v| v.files.extend([("held_groups.tsv".to_owned(), "0".repeat(64))]));
    unread(&mut class, String::new(), "OtherForm", &|_| {});
}

/// An element whose marked terms in a pole do not cancel on its momentum conservation refuses the graph, whatever is
/// wrong: the direction of a line, a coefficient, a hatted external momentum that is not zero, a marked term at another
/// key or in no retained group, the DOT file of another graph.
#[test]
fn a_marked_term_of_an_element_must_cancel_on_its_momenta() {
    let class = Class::held();
    let gate = held_gate(&class, &|_| {});
    let held = HeldGroups::read(&gate.verdict, HELD).expect("the gate's words");
    let read = |name: &str| std::fs::read_to_string(class.path(name)).expect("read");
    let model = engine_model(&class.path("model.json"), &read("model.json"), MODEL).expect("the model");
    let good: Value = serde_json::from_str(&class.records[ELEMENT]).expect("json");
    let dot = read(&format!("dots/{}.dot", class.ids[ELEMENT]));
    // the gate's words go by the graph and its record's digest: here the good record's, so that the step after them decides
    let record_sha256 = sha256_hex(class.records[ELEMENT].as_bytes());
    let erased = |record: &Value, dot: &str| {
        let words = Words::Gate { held: &held, record_sha256: &record_sha256, dot };
        erase_retained(record, words, TOOL, &model)
    };
    let copy = erased(&good, &dot).expect("the good graph");
    assert_eq!(copy[CLOSED_ELEMENTS_FIELD], closed_of(&[3], RELATION, 4));

    let refused = |plant: &str, whys: &[&str], record: &Value, dot: &str| {
        let why = erased(record, dot).expect_err(plant);
        eprintln!("EVIDENCE {plant}: {why}");
        assert!(whys.iter().all(|part| why.contains(part)), "{plant}: {why}");
    };
    // the value of the element at `(0, k)`, its first term, which is marked at (0, 1), and a changed text of it
    let value = |k: usize| good["elements"][0]["value"][k]["value"].as_str().expect("a text").to_owned();
    assert!((0..2).all(|k| good["elements"][0]["value"][k]["k"] == json!(k)), "the keys (0, 0), (0, 1)");
    let pole = value(1);
    let marked = pole.split("+").next().expect("a term");
    assert!(marked.starts_with("-1/256*") && marked.contains("log(") && marked.contains("::Q(5,"), "{marked}");
    let with = |k: usize, text: String| {
        let mut record = good.clone();
        record["elements"][0]["value"][k] = json!({"r": 0, "k": k, "value": text});
        record
    };
    let left = "elements_unclean_after_erasure: the coloured element element:0 in the mass state identified";

    let turned = dot.replacen("v1 -> v2 [id=5,", "v2 -> v1 [id=5,", 1);
    assert_ne!(turned, dot);
    refused("the direction of a line", &[left, "marked terms at (0, 1)", "left with Q(5) = -P(0)-P(1)+Q(4)"], &good, &turned);
    let doubled = with(1, pole.replacen("-1/256*", "-1/128*", 1));
    refused("a coefficient", &[left, "of 4 marked terms at (0, 1) 1 are left"], &doubled, &dot);
    // in the full number of dimensions, that of a class of ghost number zero, the hatted momenta P(0) and P(1) of the legs stay
    let mut full = good.clone();
    assert_eq!(full["external_space"], json!("four_dimensional"));
    full["external_space"] = json!("d_dimensional");
    refused("a hatted external momentum", &[left, "marked terms at (0, 1)", &format!("left with {RELATION}")], &full, &dot);
    let mut at_0_2 = good.clone();
    at_0_2["elements"][0]["value"].as_array_mut().expect("keys").push(json!({"r": 0, "k": 2, "value": marked}));
    refused("a marked term at (0, 2)", &[left, "of 1 marked terms at (0, 2) 1 are left"], &at_0_2, &dot);
    refused("a marked term in no group", &[left, "1 marked terms at (0, 0) are in no retained group"], &with(0, format!("{}+{marked}*UFO::{{}}::g", value(0))), &dot);
    let another = read(&format!("dots/{}.dot", class.ids[CLEAN]));
    refused("the DOT file of another graph", &["element_momenta_refused: the DOT file: it is of the graph"], &good, &another);
    let renamed = another.replace(&class.ids[CLEAN], &class.ids[ELEMENT]);
    refused("the lines of another graph", &[left, "of 4 marked terms at (0, 1)", "left with Q(5) = -P(1)+Q(4)"], &good, &renamed);
    // lines that reach every vertex: nothing flows between the element and the rest
    let mut whole = good.clone();
    whole["elements"][0]["support"] = json!([3, 4]);
    refused("an element with every vertex", &[left, "of 4 marked terms at (0, 1)", "left with no relation"], &whole, &dot);
    // what only the contraction may write
    let mut stated = good.clone();
    stated[CLOSED_ELEMENTS_FIELD] = copy[CLOSED_ELEMENTS_FIELD].clone();
    refused("a raw record with closed elements", &["retained_group_malformed", CLOSED_ELEMENTS_FIELD], &stated, &dot);
}

/// Networks with a planted error (`networks --plant`) are read by no step that makes or checks a value.
#[test]
fn planted_networks_are_refused() {
    let class = Class::new();
    let gate = class.good();
    let files = vec![class.path("contracted.jsonl")];
    let sum = class.sum(files.clone(), Expected::Gate(gate.clone()), "class.json");
    class_sum(&sum).expect("the sum");
    write(&class.path("networks").join("PLANT"), "drop_power\n");
    let contraction = class.contraction("planted.jsonl");
    let again = class.sum(files.clone(), Expected::Gate(gate.clone()), "planted.json");
    let check = class.check(files, gate, sum.out.clone(), "check.json");
    for (step, error) in [
        ("contract", contract(&contraction).map(|_| ()).expect_err("planted")),
        ("class-sum", class_sum(&again).map(|_| ()).expect_err("planted")),
        ("check-class", check_class(&check).map(|_| ()).expect_err("planted")),
    ] {
        assert!(error.to_string().starts_with("REFUSED [PlantedNetworks] "), "{step}: {error}");
    }
    assert!(!contraction.out.exists() && !again.out.exists() && !check.out.exists(), "a file is written");
}

/// The ways in which a graph, a pack or a line is not the class's.
#[test]
fn a_graph_without_exactly_one_passed_value_is_refused() {
    let class = Class::new();
    let same = |_: &mut PackParts| {};
    // 1. a graph of the class in no pack: open in the run and in no cut; or not named at all
    let without_cut = class.gate(&PACKS[..2], same, |_| {}, |_| {});
    class.refuses(&without_cut, "GraphInNoPack");
    let not_named: [Packed; 2] = [PACKS[0], (0, "B_Q_Qbar#1", &[4, 5], &[])];
    class.refuses(&class.gate(&not_named, same, |_| {}, |_| {}), "GraphInNoPack");
    // 2. a graph in two packs of the run
    let twice: [Packed; 3] = [PACKS[0], (0, "B_Q_Qbar#1", &[3, 4, 5], &[6]), PACKS[2]];
    class.refuses(&class.gate(&twice, same, |_| {}, |_| {}), "GraphInTwoPacks");
    // 3. a graph of the supplement with a value in the pack of the run and in the cut's
    let both: [Packed; 3] = [PACKS[0], (0, "B_Q_Qbar#1", &[4, 5, 6], &[]), PACKS[2]];
    class.refuses(&class.gate(&both, same, |_| {}, |_| {}), "GraphInTwoPacks");
    // 4. a graph of the class on the list without a value; one of another class does not matter
    let without = |graph: String| {
        class.gate(&PACKS, same, |v| v.supplement.as_mut().expect("one").without_a_value.push(graph.clone()), |_| {})
    };
    class.refuses(&without(class.ids[6].clone()), "GraphWithoutValue");
    let of = |gate: GateFiles, out: &str| class.sum(vec![class.path("contracted.jsonl")], Expected::Gate(gate), out);
    class_sum(&of(without("W_L-0000000000000000".to_owned()), "other_class.json")).expect("a graph of another class");

    // more graphs than the seal has; a line of a graph that no listed pack holds; a graph without a line
    let six = |r: &mut Reconciliation| r.classes.get_mut(CLASS).expect("it").graphs = 6;
    class.refuses(&class.gate(&PACKS, same, |_| {}, six), "GraphNotSealed");
    class.refuses(&class.gate(&not_named, same, |_| {}, six), "GraphInNoPack");
    let good = class.good();
    class.refuses_lines(&good, vec![class.contracted("short.jsonl", &class.lines[..6])], "GraphNotSummed");
    // the line of another record, of another program, or of one that did not name its record
    let edited = |name: &str, change: &dyn Fn(&mut Value)| {
        let mut lines = class.lines.clone();
        let mut line: Value = serde_json::from_str(&lines[2]).expect("json");
        change(&mut line["contraction"]);
        lines[2] = format!("{line}\n");
        vec![class.contracted(name, &lines)]
    };
    let other = edited("record.jsonl", &|c| c[RAW_LINE_FIELD] = json!(sha256_hex(b"another")));
    class.refuses_lines(&good, other, "OtherRecord");
    class.refuses_lines(&good, edited("program.jsonl", &|c| c["tool_commit"] = json!("0".repeat(40))), "OtherContraction");
    let unnamed = |c: &mut Value| c.as_object_mut().expect("it").retain(|field, _| field != RAW_LINE_FIELD);
    class.refuses_lines(&good, edited("unnamed.jsonl", &unnamed), "NoRawDigest");
    // a chunk has no verdict
    let chunk = ClassSumInputs { chunk: true, ..of(good.clone(), "chunk.json") };
    let why = class_sum(&chunk).expect_err("a chunk").to_string();
    assert!(why.starts_with("REFUSED [CampaignMember] ") && !chunk.out.exists(), "{why}");
    // a graph that a file refused is summed when another file holds the contraction of the record that passed
    let refused = class.contracted("refused.jsonl", &class.lines[..6]);
    let line = json!({"schema": REFUSED_SCHEMA, "class": CLASS, "graph": class.ids[6], "name": "a_name", "detail": "",
        "raw_line_sha256": sha256_hex(class.records[6].trim_end().as_bytes())});
    write(&refused_list(&refused), format!("{line}\n"));
    class.refuses_lines(&good, vec![refused.clone()], "IncompleteContraction");
    let files = vec![refused, class.contracted("repair.jsonl", &class.lines[6..])];
    class_sum(&class.sum(files, Expected::Gate(good), "repaired.json")).expect("the repair");
}

/// Verdicts, reconciliations and packs that are not those of the class, each by its name.
#[test]
fn a_verdict_or_a_pack_that_is_not_the_class_s_is_refused() {
    let class = Class::new();
    let verdict = |change: &dyn Fn(&mut Verdict), name: &str| class.refuses(&class.gate(&PACKS, |_| {}, change, |_| {}), name);
    let said = |change: &dyn Fn(&mut Reconciliation), name: &str| class.refuses(&class.gate(&PACKS, |_| {}, |_| {}, change), name);
    let another = || sha256_hex(b"another");
    // the form before this one, a trial, a file that is not the one named
    verdict(&|v| v.schema = "gammaloop-renorm.gate/6".into(), "OtherForm");
    said(&|r| r.schema = "gammaloop-renorm.reconciliation/2".into(), "OtherForm");
    verdict(&|v| v.trial = Some("a sample: 4 graphs".into()), "TrialVerdict");
    let mut named = class.good();
    named.verdict.1 = another();
    class.refuses(&named, "OtherFile");
    // a member twice
    let mut twice = class.good();
    let text = std::fs::read_to_string(&twice.verdict.0).expect("read").replacen('{', "{\"accepted\": true,", 1);
    write(&twice.verdict.0, &text);
    twice.verdict.1 = sha256_hex(text.as_bytes());
    class.refuses(&twice, "OtherForm");
    // the class or the values are not those that passed
    verdict(&|v| v.not_passed.extend([(CLASS.to_owned(), 1)]), "ClassNotPassed");
    verdict(&|v| v.values_of.extend([("order".into(), "2".into())]), "OtherValues");
    verdict(&|v| v.values_of.extend([("sample".into(), "4 graphs".into())]), "OtherValues");
    verdict(&|v| v.runs.iter_mut().for_each(|r| r.inputs.extend([("rules".into(), another())])), "OtherModel");
    verdict(&|v| v.runs[1].inputs.extend([("engine".into(), another())]), "OtherRun");
    verdict(&|v| v.runs.truncate(1), "PassedPacks");
    // the reconciliation
    said(&|r| r.exceptions.push("an archive too few".into()), "Exceptions");
    said(&|r| r.classes.clear(), "ClassNotReconciled");
    said(&|r| r.classes.get_mut(CLASS).expect("it").packs = 4, "PackMissing");
    said(&|r| r.verdict_sha256 = another(), "OtherReconciliation");
    said(&|r| r.passed_packs_sha256 = another(), "OtherReconciliation");
    said(&|r| r.scope.seal_sha256 = another(), "OtherReconciliation");
    said(&|r| r.scope.chunk_table_sha256 = another(), "OtherReconciliation");
    said(&|r| r.scope.plan_sha256 = another(), "OtherReconciliation");
    said(&|r| r.supplement_sha256 = None, "OtherReconciliation");
    // the table: another one than the verdict's, a pack in it twice
    let table = class.good();
    let path = table.verdict.0.with_file_name(PASSED_PACKS);
    let text = std::fs::read_to_string(&path).expect("read");
    write(&path, text.replace("order=1", "order=4"));
    class.refuses(&table, "OtherFile");
    class.refuses(&class.gate(&[PACKS[0], PACKS[0], PACKS[1], PACKS[2]], |_| {}, |_| {}, |_| {}), "PassedPacks");
    // the packs: another one in the place, of another unit or class, a record of two lines, one that is gone
    let changed = class.good();
    let cut = changed.verdict.0.parent().and_then(Path::parent).expect("the folder").join("cut/packs/B_Q_Qbar/B_Q_Qbar.0.pack.zst");
    let mut parts = class.pack(PACKS[2]);
    parts.graphs[0].seconds = 2.0;
    write(&cut, build(&parts).expect("a pack").0);
    class.refuses(&changed, "PackChanged");
    std::fs::remove_file(&cut).expect("removed");
    let inputs = class.sum(vec![class.path("contracted.jsonl")], Expected::Gate(changed), "gone.json");
    let why = format!("{:#}", class_sum(&inputs).expect_err("a pack that is gone"));
    assert!(why.contains("B_Q_Qbar.0.pack.zst") && !inputs.out.exists(), "{why}");
    let parts = |change: &dyn Fn(&mut PackParts), name: &str| class.refuses(&class.gate(&PACKS, change, |_| {}, |_| {}), name);
    parts(&|p| p.unit = "B_Q_Qbar#5".into(), "PackOfAnother");
    parts(&|p| p.class = "Q_Qbar".into(), "PackOfAnother");
    parts(
        &|p| {
            p.members.get_mut("records").expect("it").push(b'\n');
            let last = p.graphs.iter_mut().filter_map(|g| g.records.as_mut()).last().expect("a record");
            last.1 += 1;
        },
        "RecordLine",
    );
}
