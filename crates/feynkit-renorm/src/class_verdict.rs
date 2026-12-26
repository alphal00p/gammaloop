//! The class verdict of campaign A of an order, as the join and the closing read it.
//!
//! The program `class-verdict` reads the results of every other program about a campaign of packs and says of each class
//! whether it passed, waits or is refused, by the lines of its order. For campaign A it stands where the gate verdict of a
//! single run stands ([`crate::direct_verdict`]):
//!
//! - [`ClassVerdict::admit`] takes it only if every class of its scope passed by every line, and no trial.
//! - [`Gate::read`] follows its digests to the verdict of the gate and gives, for each class, the graphs that take the
//!   place of the check C1 of a run's evidence ("every coloured element is clean"): a graph passes without it only if a
//!   line of the class verdict names it. The clean graphs that the gate counted and the named ones must be all graphs
//!   of the class. The gate must state its number; nothing is inferred here.
//!
//! Every file is read by the digest that a file before it states ([`read_verified`]).

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use serde::de::DeserializeOwned;
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::{Value, json};

use crate::build_identity::is_full_commit;
use crate::group_plan::StageScope;
use crate::group_plan::plan3::is_sha256_hex;
use crate::mu_ladder::binding::{Verified, read_verified};

/// The forms of the verdict that are read here, of its list, and of the gate's verdict that the list names. The second form of
/// the verdict has the member `equal_after_identities` in every class, the first one in none.
pub const CLASS_VERDICT_SCHEMAS: [&str; 2] = ["gamma5.class-verdict/1", "gamma5.class-verdict/2"];
pub const LIST_SCHEMA: &str = "gamma5.class-verdict.list/2";
pub const GATE_SCHEMA: &str = "gammaloop-renorm.gate/7";

/// The refusal of a verdict that cannot be read, or whose parts do not agree.
pub const CLASS_VERDICT_MALFORMED: &str = "ClassVerdictMalformed";
/// The refusal of a verdict in which a class waits or is refused, of an interim one, and of a trial; also of the gate.
pub const CLASS_VERDICT_NOT_PASSED: &str = "ClassVerdictNotPassed";
/// The refusal of a file behind the verdict that is not there, not the one that was named, or not of the form it should be.
pub const CLASS_VERDICT_CHAIN: &str = "ClassVerdictChain";
/// The refusal of a gate that does not say how many graphs of a class are clean.
pub const CLEAN_GRAPHS_NOT_STATED: &str = "CleanGraphsNotStated";
/// The refusal of a class whose clean and named graphs are not all its graphs.
pub const CLEAN_GRAPHS_NOT_ALL: &str = "CleanGraphsNotAll";

/// A refusal by its name.
pub type Refusal = (&'static str, String);

/// A file and its digest.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FileRef {
    pub path: PathBuf,
    pub sha256: String,
}

impl FileRef {
    /// The bytes of the file, which `stated_by` names.
    ///
    /// # Errors
    ///
    /// [`CLASS_VERDICT_CHAIN`].
    pub fn read(&self, what: &str, stated_by: &str) -> Result<Vec<u8>, Refusal> {
        let names = Verified { missing: "not there", mismatch: "another file", what, stated_by };
        read_verified(&self.path, &self.sha256, &names).map_err(|e| (CLASS_VERDICT_CHAIN, e))
    }
}

/// The document. [`ClassVerdict`] is one whose classes all passed.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Document {
    pub schema: String,
    pub program_sha256: String,
    pub list: FileRef,
    pub rulings: FileRef,
    pub rulings_utc: String,
    #[serde(deserialize_with = "Option::deserialize")]
    pub trial: Option<String>,
    pub scope: Scope,
    pub counts: BTreeMap<String, usize>,
    pub interim: Vec<String>,
    pub classes: BTreeMap<String, Class>,
    pub programs: BTreeMap<String, Program>,
    /// What it leaves to another program, each with that program.
    pub taken_over: Vec<(String, String)>,
    pub files: BTreeMap<String, String>,
}

/// What campaign the verdict is about.
#[derive(Clone, Debug, PartialEq, Eq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Scope {
    pub order: u32,
    pub max_vertex_loop_order: u32,
    pub stages: Vec<String>,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    pub plan_sha256: String,
    pub model_sha256: String,
    pub engine_commit: String,
    pub engine_sha256: String,
}

/// A program whose results count.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Program {
    pub sha256: String,
    pub reviews: Vec<FileRef>,
}

/// What the verdict says of one class.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Class {
    pub state: String,
    pub stage: String,
    pub ghost_number: u8,
    pub graphs: usize,
    pub packs: usize,
    pub retained: Retained,
    /// For the report only, like the three members after the next one.
    pub from_supplement: Vec<Value>,
    pub dropped: Value,
    pub graphs_without_a_final_key: Value,
    #[serde(deserialize_with = "Option::deserialize")]
    pub joined_reading_since_the_interim_one: Option<String>,
    pub pole_identities: Vec<String>,
    /// The coordinates of the class sum that agree with the sum of the lines only after identities of the four-dimensional
    /// gammas; `null` for a class without a graph. `None`: the member is not there.
    #[serde(default, deserialize_with = "there")]
    pub equal_after_identities: Option<Option<usize>>,
    #[serde(deserialize_with = "Option::deserialize")]
    pub class_record: Option<FileRef>,
    /// By line: why it does not hold.
    pub lines: BTreeMap<String, Vec<Value>>,
}

/// A member that is there, `null` or not.
fn there<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Option<usize>>, D::Error> {
    Option::deserialize(d).map(Some)
}

/// The graphs with retained groups that pass because every group is zero for two programs.
#[derive(Clone, Debug, PartialEq, Eq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Retained {
    /// With a group in the graph's own constant (line 4).
    pub held: usize,
    /// With groups in elements only (line 5), but for those of `by_conservation`.
    pub elements: usize,
    pub by_conservation: Vec<String>,
}

/// The lines of a class with graphs, and of one whose emptiness the plan proves.
const LINES: [&str; 13] = ["1", "2", "3", "4", "5", "6", "7a", "7b", "7c", "7d", "7e", "8", "9"];
const LINES_OF_AN_EMPTY_CLASS: [&str; 2] = ["9", "plan"];

/// A class verdict by which every class of its scope passed.
#[derive(Clone, Debug)]
pub struct ClassVerdict {
    document: Document,
    stage_scope: StageScope,
}

/// A JSON document of one of the forms `schemas`, without a repeated name.
pub(crate) fn json_of<T: DeserializeOwned>(what: &str, schemas: &[&str], bytes: &[u8]) -> Result<T, String> {
    let value = json_strict::parse_bytes(bytes).map_err(|e| format!("{what}: {e} (refused)"))?;
    // the form first: nothing in a file of another one is read
    if !value["schema"].as_str().is_some_and(|s| schemas.contains(&s)) {
        return Err(format!("{what} is of the form {}, what is read is {schemas:?} (refused)", value["schema"]));
    }
    serde_json::from_value(value).map_err(|e| format!("{what}: {e} (refused)"))
}

impl ClassVerdict {
    /// The one constructor (module documentation).
    ///
    /// # Errors
    ///
    /// [`CLASS_VERDICT_MALFORMED`], [`CLASS_VERDICT_NOT_PASSED`].
    pub fn admit(bytes: &[u8]) -> Result<Self, Refusal> {
        let document: Document = json_of("the class verdict", &CLASS_VERDICT_SCHEMAS, bytes).map_err(|e| (CLASS_VERDICT_MALFORMED, e))?;
        let open = document.open();
        if !open.is_empty() {
            let text = format!("{} reasons, first: {:?} (refused)", open.len(), &open[..open.len().min(5)]);
            return Err((CLASS_VERDICT_NOT_PASSED, text));
        }
        let stage_scope = document.check().map_err(|e| (CLASS_VERDICT_MALFORMED, format!("{e} (refused)")))?;
        Ok(Self { document, stage_scope })
    }

    /// The document.
    #[must_use]
    pub fn document(&self) -> &Document {
        &self.document
    }

    /// The scope of the stages that it names.
    #[must_use]
    pub fn stage_scope(&self) -> StageScope {
        self.stage_scope
    }

    /// The digest of the program that contracted and summed the class records.
    #[must_use]
    pub fn contraction_tool_sha256(&self) -> &str {
        &self.document.programs["contract"].sha256
    }
}

impl Document {
    /// By class with graphs: the coordinates of its sum that agree only after identities. The first form of the verdict was
    /// made with a check that knows none, so it stands for 0.
    #[must_use]
    pub fn equal_after_identities(&self) -> BTreeMap<&str, usize> {
        let with_graphs = self.classes.iter().filter(|(_, c)| c.graphs > 0);
        with_graphs.map(|(id, c)| (id.as_str(), c.equal_after_identities.flatten().unwrap_or(0))).collect()
    }

    /// Why it is not one by which everything passed.
    fn open(&self) -> Vec<String> {
        let mut open: Vec<String> = self.trial.iter().map(|t| format!("a trial: {t}")).collect();
        open.extend(self.interim.iter().map(|c| format!("{c} is an interim result")));
        for (id, c) in &self.classes {
            let lines: Vec<&String> = c.lines.iter().filter(|(_, why)| !why.is_empty()).map(|(line, _)| line).collect();
            if c.state != "passed" || !lines.is_empty() {
                open.push(format!("{id} is {}, lines {lines:?}", c.state));
            }
        }
        open
    }

    /// The parts of a verdict by which everything passed agree with each other.
    fn check(&self) -> Result<StageScope, String> {
        let s = &self.scope;
        let stages: BTreeSet<&str> = s.stages.iter().map(String::as_str).collect();
        let of = |x: &StageScope| x.stages().iter().copied().eq(stages.iter().copied()) && stages.len() == s.stages.len();
        let scope = StageScope::ALL.into_iter().find(of).ok_or_else(|| format!("the stages {:?} are no scope of a run", s.stages))?;
        let contract = self.programs.get("contract").map_or("", |p| &p.sha256);
        let records = self.classes.values().filter_map(|c| c.class_record.as_ref()).map(|f| &f.sha256);
        let digests = [&s.seal_sha256, &s.chunk_table_sha256, &s.plan_sha256, &s.model_sha256, &s.engine_sha256, &self.program_sha256, &self.list.sha256, &self.rulings.sha256];
        if let Some(d) = digests.into_iter().chain(records).map(String::as_str).chain([contract]).find(|d| !is_sha256_hex(d)) {
            return Err(format!("{d:?} is no sha256"));
        }
        if s.max_vertex_loop_order != 0 || !is_full_commit(&s.engine_commit) {
            return Err(format!("vertices up to the loop order {} by the engine {:?}: not campaign A", s.max_vertex_loop_order, s.engine_commit));
        }
        let all = self.classes.len();
        if all == 0 || self.counts != BTreeMap::from([("passed", all), ("refused", 0), ("waiting", 0)].map(|(k, n)| (k.to_owned(), n))) {
            return Err(format!("{all} classes passed, counted are {:?}", self.counts));
        }
        for (id, c) in &self.classes {
            let lines: &[&str] = if c.graphs > 0 { &LINES } else { &LINES_OF_AN_EMPTY_CLASS };
            if !c.lines.keys().eq(lines) {
                return Err(format!("{id} with {} graphs is judged by the lines {:?}", c.graphs, c.lines.keys()));
            }
            if (c.class_record.is_some(), c.packs > 0) != (c.graphs > 0, c.graphs > 0) || !stages.contains(c.stage.as_str()) || c.ghost_number > 1 {
                return Err(format!("{id} of the stage {} and ghost number {}: {} graphs in {} packs, class record {:?}", c.stage, c.ghost_number, c.graphs, c.packs, c.class_record));
            }
            match (self.schema == CLASS_VERDICT_SCHEMAS[1], c.equal_after_identities) {
                (false, None) => {}
                (true, Some(n)) if n.is_some() == (c.graphs > 0) => {}
                (_, n) => return Err(format!("{id} with {} graphs has equal_after_identities {n:?} in the form {:?}", c.graphs, self.schema)),
            }
        }
        Ok(scope)
    }
}

/// The list that the verdict was made from: where the files are, with their digests.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct List {
    pub schema: String,
    pub rulings: FileRef,
    pub seal: FileRef,
    pub chunk_table: FileRef,
    pub plan: FileRef,
    pub vertex_check: FileRef,
    pub gate: FileRef,
    pub reconciliations: Vec<FileRef>,
    pub classes: BTreeMap<String, ClassFiles>,
}

/// The files of a class. The verdict holds each of them against the class; here only the record counts.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClassFiles {
    /// closure-join's pointer.
    pub closure: Option<FileRef>,
    pub dropped: Option<FileRef>,
    pub class_record: Option<FileRef>,
    pub contraction_check: Option<FileRef>,
    pub sum_check: Option<FileRef>,
}

impl List {
    /// The list of the verdict, held against the scope and the records that the verdict states itself.
    ///
    /// # Errors
    ///
    /// [`CLASS_VERDICT_CHAIN`].
    pub fn read(verdict: &ClassVerdict) -> Result<Self, Refusal> {
        let d = verdict.document();
        let list: Self = json_of("the list of the class verdict", &[LIST_SCHEMA], &d.list.read("the list", "the class verdict")?).map_err(|e| (CLASS_VERDICT_CHAIN, e))?;
        let s = &d.scope;
        let named = [(&list.seal, &s.seal_sha256), (&list.chunk_table, &s.chunk_table_sha256), (&list.plan, &s.plan_sha256), (&list.rulings, &d.rulings.sha256)];
        if let Some((file, want)) = named.into_iter().find(|(file, want)| file.sha256 != **want) {
            return Err((CLASS_VERDICT_CHAIN, format!("the list names {} with {}, the verdict {want} (refused)", file.path.display(), file.sha256)));
        }
        let of_the_verdict = d.classes.iter().filter_map(|(id, c)| Some((id, c.class_record.as_ref()?)));
        if !list.classes.iter().filter_map(|(id, c)| Some((id, c.class_record.as_ref()?))).eq(of_the_verdict) {
            return Err((CLASS_VERDICT_CHAIN, "the list and the verdict do not name the same class records (refused)".into()));
        }
        Ok(list)
    }
}

/// A run that the gate judged, by the names of its files.
#[derive(Clone, Debug, Deserialize)]
pub struct Run {
    /// Its folder.
    pub run: PathBuf,
    /// Its files with their digests, `frozen.json` and `config.toml` among them.
    pub files: BTreeMap<String, String>,
    /// The digests of its inputs by name.
    pub inputs: BTreeMap<String, String>,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    /// The seal and the chunk table that those of a part of the campaign were cut from.
    pub cut_from: Option<[String; 2]>,
}

impl Run {
    /// Whether it ran on the graphs, the model and the plan of the scope.
    fn is_of(&self, s: &Scope) -> bool {
        let own = [self.seal_sha256.clone(), self.chunk_table_sha256.clone()];
        let input = |name: &str| self.inputs.get(name).map(String::as_str);
        *self.cut_from.as_ref().unwrap_or(&own) == [&*s.seal_sha256, &*s.chunk_table_sha256]
            && (input("rules"), input("plan")) == (Some(&*s.model_sha256), Some(&*s.plan_sha256))
    }
}

/// The parts of the gate's verdict that are read here.
#[derive(Deserialize)]
struct GateDocument {
    #[serde(deserialize_with = "Option::deserialize")]
    trial: Option<String>,
    /// By class: how many reasons there are.
    not_passed: BTreeMap<String, usize>,
    clean: Option<BTreeMap<String, usize>>,
    files: BTreeMap<String, String>,
    runs: Vec<Run>,
}

/// The graphs of a class as the gate and the class verdict divide them: every graph once, one with retained groups with
/// their number.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Divided {
    /// Every coloured element clean in both mass states, and no retained group.
    pub clean: usize,
    /// Named by line 4: a retained group in the graph's own constant.
    pub own_constant: BTreeMap<String, usize>,
    /// Named by line 5: retained groups in elements only, each zero by its terms alone.
    pub element_zero: BTreeMap<String, usize>,
    /// Named by line 5: retained groups in elements only, zero with the momentum conservation of the element.
    pub element_not_zero: BTreeMap<String, usize>,
}

impl Divided {
    /// The graphs with retained groups, and the number of these.
    pub fn named(&self) -> impl Iterator<Item = (&String, &usize)> {
        self.own_constant.iter().chain(&self.element_zero).chain(&self.element_not_zero)
    }
}

/// The gate's verdict behind a class verdict.
#[derive(Clone, Debug)]
pub struct Gate {
    pub sha256: String,
    pub runs: Vec<Run>,
    /// By class, for every class with graphs.
    pub graphs: BTreeMap<String, Divided>,
}

const HELD_GRAPHS: &str = "held_graphs.tsv";
const HELD_COLUMNS: &str = "class\tstate\tgroups\trun\tgraph\trecord_sha256";

impl Gate {
    /// Reads the gate's verdict and its table of the graphs with retained groups, and divides the graphs of each class.
    ///
    /// # Errors
    ///
    /// [`CLASS_VERDICT_NOT_PASSED`]: a gate on trial, or one that a class did not pass; [`CLASS_VERDICT_CHAIN`], also for a
    /// run of another campaign; [`CLEAN_GRAPHS_NOT_STATED`]; [`CLEAN_GRAPHS_NOT_ALL`], naming the classes.
    pub fn read(verdict: &ClassVerdict, list: &List) -> Result<Self, Refusal> {
        let broken = |e: String| (CLASS_VERDICT_CHAIN, e);
        let gate: GateDocument =
            json_of("the gate's verdict", &[GATE_SCHEMA], &list.gate.read("the gate's verdict", "the list of the class verdict")?).map_err(broken)?;
        let d = verdict.document();
        let not_passed: Vec<&String> = gate.not_passed.keys().filter(|c| d.classes.contains_key(*c)).collect();
        if gate.trial.is_some() || !not_passed.is_empty() {
            return Err((CLASS_VERDICT_NOT_PASSED, format!("the gate's verdict: trial {:?}, not passed {not_passed:?} (refused)", gate.trial)));
        }
        let foreign: Vec<&PathBuf> = gate.runs.iter().filter(|r| !r.is_of(&d.scope)).map(|r| &r.run).collect();
        if gate.runs.is_empty() || !foreign.is_empty() {
            return Err(broken(format!("of {} runs of the gate these are of other graphs, another model or plan: {foreign:?} (refused)", gate.runs.len())));
        }
        let sha256 = gate.files.get(HELD_GRAPHS).ok_or_else(|| broken(format!("the gate's verdict names no {HELD_GRAPHS} (refused)")))?;
        let table = FileRef { path: list.gate.path.with_file_name(HELD_GRAPHS), sha256: sha256.clone() }.read("the table of the held graphs", "the gate's verdict")?;
        let table = String::from_utf8(table).map_err(|e| broken(format!("{HELD_GRAPHS}: {e} (refused)")))?;
        let clean = gate.clean.ok_or_else(|| (CLEAN_GRAPHS_NOT_STATED, "the gate's verdict has no member clean (refused)".to_owned()))?;
        let graphs = divide(d, &clean, &table)?;
        Ok(Self { sha256: list.gate.sha256.clone(), runs: gate.runs, graphs })
    }

    /// What a report says of the graphs that take the place of C1: the named ones by class.
    #[must_use]
    pub fn report(&self) -> Value {
        let named = |of: fn(&Divided) -> Vec<&BTreeMap<String, usize>>| {
            let graphs = |d| of(d).into_iter().flat_map(BTreeMap::keys).collect::<Vec<_>>();
            self.graphs.iter().map(|(class, d)| (class, graphs(d))).filter(|(_, g)| !g.is_empty()).collect::<BTreeMap<_, _>>()
        };
        json!({"gate_sha256": self.sha256, "clean": self.graphs.values().map(|d| d.clean).sum::<usize>(),
            "retained_in_elements_only (line 5)": named(|d| vec![&d.element_zero, &d.element_not_zero]),
            "of these by momentum conservation": named(|d| vec![&d.element_not_zero]), "retained_in_their_own_constant (line 4)": named(|d| vec![&d.own_constant])})
    }
}

/// Divides the graphs of every class: `clean` as the gate counts them, `table` its table of the graphs with retained groups.
fn divide(d: &Document, clean: &BTreeMap<String, usize>, table: &str) -> Result<BTreeMap<String, Divided>, Refusal> {
    let broken = |line: &str| (CLASS_VERDICT_CHAIN, format!("{HELD_GRAPHS}: {line:?} (refused)"));
    let mut lines = table.lines();
    let head = lines.next().unwrap_or_default();
    if head != HELD_COLUMNS {
        return Err(broken(head));
    }
    let mut out = BTreeMap::new();
    for (id, _) in d.classes.iter().filter(|(_, c)| c.graphs > 0) {
        let clean = *clean.get(id).ok_or_else(|| (CLEAN_GRAPHS_NOT_STATED, format!("the gate does not say how many graphs of {id} are clean (refused)")))?;
        out.insert(id.as_str(), Divided { clean, ..Divided::default() });
    }
    for line in lines {
        let [class, state, groups, _, graph, _] = line.split('\t').collect::<Vec<_>>()[..] else { return Err(broken(line)) };
        let of = out.get_mut(class).ok_or_else(|| broken(line))?;
        let groups = groups.parse::<usize>().ok().filter(|n| *n > 0).ok_or_else(|| broken(line))?;
        if [&of.own_constant, &of.element_zero, &of.element_not_zero].iter().any(|named| named.contains_key(graph)) {
            return Err(broken(line));
        }
        let into = match state {
            "own_constant" => &mut of.own_constant,
            "element_zero" => &mut of.element_zero,
            "element_not_zero" => &mut of.element_not_zero,
            _ => return Err(broken(line)),
        };
        into.insert(graph.to_owned(), groups);
    }
    let wrong = |(id, x): (&&str, &Divided)| {
        let (c, held) = (&d.classes[*id], [x.own_constant.len(), x.element_zero.len(), x.element_not_zero.len()]);
        let by_the_verdict = [c.retained.held, c.retained.elements, c.retained.by_conservation.len()];
        let conserved: BTreeSet<&String> = c.retained.by_conservation.iter().collect();
        let all = held.into_iter().try_fold(x.clean, usize::checked_add);
        (held != by_the_verdict || !conserved.into_iter().eq(x.element_not_zero.keys()) || all != Some(c.graphs)).then(|| {
            format!("{id}: {} clean; own constant, elements, elements by conservation {held:?}, by the class verdict {by_the_verdict:?}; of {} graphs", x.clean, c.graphs)
        })
    };
    let wrong: Vec<String> = out.iter().filter_map(wrong).collect();
    if !wrong.is_empty() {
        return Err((CLEAN_GRAPHS_NOT_ALL, format!("{} (refused)", wrong.join("; "))));
    }
    Ok(out.into_iter().map(|(id, x)| (id.to_owned(), x)).collect())
}
