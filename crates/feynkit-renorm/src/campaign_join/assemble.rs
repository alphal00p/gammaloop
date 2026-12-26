//! The join's checks put together: two bound campaigns in, the document ([`Join`]) or the first refusal out.
//!
//! [`pair_plans`] says that the two plans split one order: the same classes, one plan with the graphs without a
//! counterterm vertex, one with the others. [`match_classes`] runs check (b) and gives every graph of campaign A its
//! partner on the final model; the drawn part of that list ([`Matched::drawn`]) is what the engine computes on the
//! final model for the sample. [`assemble`] runs everything and writes the document.

use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;
use std::sync::Arc;
use std::sync::Mutex;

use feynkit_model::Model;
use serde::Deserialize;
use serde_json::Value;

use super::bind::{Bound, JOIN_INPUT_NOT_BOUND};
use super::class_bases::{JOIN_CLASS_BASIS_DIFFERS, compare_class_basis};
use super::computation::{Pair, pairs_text};
use super::graphs::{ClassGraphs, JOIN_GRAPH_LIST_NOT_AS, JOIN_GRAPHS_DIFFER, compare_graphs};
use super::rules::compare_used_rules;
use super::sample::{
    JOIN_SAMPLE_NOT_DRAWN, PairOutcome, SAMPLE_COMPARISON_FORMAT, SampleComparison, check_sample, draw,
    other_counts_sha256,
};
use super::{
    ClassCount, EngineDecision, JOIN_ENGINE_DIFFERS, JOIN_FORMAT, Join, OtherCounts, SampleCount, compare_runs,
};
use crate::group_graphs::{GroupRequest, Legs, Scheme, sha256_hex};
use crate::group_plan::plan3::{ClassStatus, Plan3, Plan3Class};
use crate::group_plan::vertex_cut::VertexCut;
use crate::native_enumeration::dot_sha256;
use crate::run_class_verdict;

/// The refusal of two plans that do not split one order of the same classes.
pub const JOIN_CLASSES_DIFFER: &str = "JoinClassesDiffer";

/// A class both plans hold, with the number of graphs in each.
#[derive(Clone, Debug)]
pub struct PairedClass<'p> {
    /// The class as campaign A plans it.
    pub class: &'p Plan3Class,
    /// Graphs in campaign A.
    pub a: usize,
    /// Graphs in campaign B.
    pub b: usize,
}

fn no_class(t: String) -> String {
    format!("{JOIN_CLASSES_DIFFER}: {t} (refused)")
}

/// The graphs a complete plan counts for the class `c`.
fn graphs_of(c: &Plan3Class, side: &str) -> Result<usize, String> {
    match (c.status, &c.graphs) {
        (Some(ClassStatus::Generated | ClassStatus::ProvedEmpty), Some(g)) => Ok(g.values().sum()),
        // no component tuple, so nothing to count: the proof stands in the plan
        (Some(ClassStatus::ProvedEmpty), None) => Ok(0),
        _ => Err(no_class(format!("the class {} of {side} is refused or not counted", c.id))),
    }
}

/// A plan that must be the half `cut` of its order, complete.
fn require_half(plan: &Plan3, side: &str, cut: VertexCut) -> Result<(), String> {
    if plan.header.vertex_cut != cut {
        return Err(no_class(format!("{side} is a plan with {}, not {}", plan.header.vertex_cut.describe(), cut.describe())));
    }
    plan.require_complete().map_err(|e| no_class(format!("{side}: {e}")))
}

/// The classes of campaign A alone, for the draw of the sample before campaign B has a plan.
///
/// # Errors
///
/// [`JOIN_CLASSES_DIFFER`]: a plan that is not campaign A's half or is not complete.
pub fn classes_of_a(a: &Plan3) -> Result<Vec<PairedClass<'_>>, String> {
    require_half(a, "campaign A", VertexCut::LoopOrderZero)?;
    a.classes
        .iter()
        .filter(|c| a.header.needs(c))
        .map(|c| Ok(PairedClass { class: c, a: graphs_of(c, "campaign A")?, b: 0 }))
        .collect()
}

/// The classes of the two plans' stage scope, each in both.
///
/// # Errors
///
/// [`JOIN_CLASSES_DIFFER`]: a plan that is not the half it should be or is not complete, another scope or order, a class
/// that one plan lacks, defines otherwise or refuses.
pub fn pair_plans<'p>(a: &'p Plan3, b: &Plan3) -> Result<Vec<PairedClass<'p>>, String> {
    let no = no_class;
    require_half(a, "campaign A", VertexCut::LoopOrderZero)?;
    require_half(b, "campaign B", VertexCut::Counterterms)?;
    if (a.header.order, a.header.stage_scope) != (b.header.order, b.header.stage_scope) {
        return Err(no("the plans have different orders or stage scopes".into()));
    }
    let in_scope = |p: &'_ Plan3| -> BTreeSet<String> {
        p.classes.iter().filter(|c| p.header.needs(c)).map(|c| c.id.clone()).collect()
    };
    let (ids_a, ids_b) = (in_scope(a), in_scope(b));
    if ids_a != ids_b {
        return Err(no(format!(
            "classes of one campaign only: A {:?}, B {:?}",
            ids_a.difference(&ids_b).collect::<Vec<_>>(),
            ids_b.difference(&ids_a).collect::<Vec<_>>()
        )));
    }
    let of_b: BTreeMap<&str, &Plan3Class> = b.classes.iter().map(|c| (c.id.as_str(), c)).collect();
    let mut out = Vec::new();
    for x in a.classes.iter().filter(|c| ids_a.contains(&c.id)) {
        let y = of_b[x.id.as_str()];
        if (&x.class_fields, x.ghost_number, &x.stage, &x.legs) != (&y.class_fields, y.ghost_number, &y.stage, &y.legs) {
            return Err(no(format!("the class {} has other fields, legs or another stage in campaign B", x.id)));
        }
        out.push(PairedClass { class: x, a: graphs_of(x, "campaign A")?, b: graphs_of(y, "campaign B")? });
    }
    if out.iter().all(|c| c.a == 0) {
        return Err(no("campaign A has no graph".into()));
    }
    Ok(out)
}

/// What the frozen networks of one class say, or for a campaign of packs its record and its sealed graph files: its
/// graphs and the rules they name.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FrozenClass {
    /// The graph IDs.
    pub graphs: BTreeSet<String>,
    /// The vertex rules.
    pub rules: BTreeSet<String>,
}

impl FrozenClass {
    /// Reads `networks.jsonl` of the class `class` (one line per decoration of a graph).
    ///
    /// # Errors
    ///
    /// [`JOIN_GRAPH_LIST_NOT_AS`]: a line that cannot be read, is of another class or names no vertex rule.
    pub fn read(class: &str, file: impl BufRead) -> Result<Self, String> {
        #[derive(Deserialize)]
        struct Line {
            class: String,
            graph: String,
            occurrences: Vec<Occurrence>,
        }
        #[derive(Deserialize)]
        struct Occurrence {
            rule: String,
        }
        let mut out = Self::default();
        for (n, line) in file.lines().enumerate() {
            let bad = |t: String| format!("{JOIN_GRAPH_LIST_NOT_AS}: networks of {class}, line {}: {t} (refused)", n + 1);
            let line = line.map_err(|e| bad(e.to_string()))?;
            if line.trim().is_empty() {
                continue;
            }
            let l: Line = serde_json::from_str(&line).map_err(|e| bad(e.to_string()))?;
            if l.class != class || l.occurrences.is_empty() {
                return Err(bad(format!("of the class {}, {} vertices", l.class, l.occurrences.len())));
            }
            for o in l.occurrences {
                if !out.rules.contains(&o.rule) {
                    out.rules.insert(o.rule);
                }
            }
            if !out.graphs.contains(&l.graph) {
                out.graphs.insert(l.graph);
            }
        }
        Ok(out)
    }
}

/// Check (b) of all classes, with what the later checks need of campaign A's frozen networks.
#[derive(Clone, Debug)]
pub struct Matched {
    /// Per class of campaign A's plan (also without graphs).
    pub classes: BTreeMap<String, ClassGraphs>,
    /// Every rule a graph of campaign A names.
    pub rules: BTreeSet<String>,
}

impl Matched {
    /// The drawn graphs of every class with graphs.
    #[must_use]
    pub fn drawn(&self, plan_a_sha256: &str) -> Vec<Pair> {
        self.classes
            .iter()
            .flat_map(|(class, g)| {
                let pair = move |a: String| Pair { class: class.clone(), final_model: g.partner[&a].clone(), a };
                draw(plan_a_sha256, g.partner.keys()).into_iter().map(pair)
            })
            .collect()
    }

    /// The DOT on the final model of every drawn graph, by its ID there ([`match_classes`] with `dots_of_plan`).
    #[must_use]
    pub fn dot(&self, class: &str, id: &str) -> Option<&str> {
        self.classes.get(class)?.dots.get(id).map(String::as_str)
    }
}

/// A model file as the generator reads it.
///
/// # Errors
///
/// [`JOIN_GRAPHS_DIFFER`]: a file that the generator's entry does not load.
pub fn generator(model: &[u8], side: &str) -> Result<(Arc<Model>, Scheme), String> {
    let no = |e: String| format!("{JOIN_GRAPHS_DIFFER}: the model of {side}: {e} (refused)");
    let text = std::str::from_utf8(model).map_err(|e| no(e.to_string()))?;
    let scheme = Scheme::from_text(text).map_err(|e| no(e.to_string()))?;
    let model = Model::from_json(text).map_err(|e| no(e.to_string()))?;
    scheme.check_model(&model).map_err(|e| no(e.to_string()))?;
    Ok((Arc::new(model), scheme))
}

/// Check (b) of every class, `jobs` classes at a time. `frozen` gives the graphs of a class of campaign A. With the digest
/// of campaign A's plan as `dots_of_plan` the DOTs of the drawn graphs on the final model are kept ([`Matched::dot`]).
///
/// # Errors
///
/// The first refusal in the order of the classes: of `frozen`, or of [`compare_graphs`]; a class whose networks do not
/// hold the number of graphs the plan counts.
pub fn match_classes(
    classes: &[PairedClass],
    order: usize,
    models: [&[u8]; 2],
    jobs: usize,
    frozen: GraphsOf,
    dots_of_plan: Option<&str>,
) -> Result<Matched, String> {
    let (a, b) = (generator(models[0], "campaign A")?, generator(models[1], "campaign B")?);
    // the largest first, so that no large class is left alone at the end
    let mut todo: Vec<&PairedClass> = classes.iter().collect();
    todo.sort_by_key(|c| c.a);
    let (todo, done) = (Mutex::new(todo), Mutex::new(BTreeMap::new()));
    let one = |c: &PairedClass| -> Result<(ClassGraphs, BTreeSet<String>), String> {
        let id = &c.class.id;
        if c.class.legs.is_empty() && c.a + c.b == 0 {
            // no component tuple in the model of either plan (equal legs), so there is nothing to generate
            return Ok((ClassGraphs { class: id.clone(), graphs: 0, partner: BTreeMap::new(), dots: BTreeMap::new() }, BTreeSet::new()));
        }
        let f = if c.a == 0 { FrozenClass::default() } else { frozen(id)? };
        if f.graphs.len() != c.a {
            return Err(format!(
                "{JOIN_GRAPH_LIST_NOT_AS}: the class {id}: {} graphs in the frozen networks, the plan counts {} (refused)",
                f.graphs.len(),
                c.a
            ));
        }
        let request = GroupRequest {
            order,
            legs: Legs::ClassTuple { fields: c.class.class_fields.clone(), particles: c.class.tuple() },
            empty_reason: Some("a class without graphs in campaign A must have none on the final model".into()),
            one_particle_irreducible: true,
        };
        let dots_of = dots_of_plan.map_or_else(BTreeSet::new, |plan| draw(plan, &f.graphs));
        let g = compare_graphs(id, (&a.0, &a.1), (&b.0, &b.1), &request, &f.graphs, &dots_of)?;
        Ok((g, f.rules))
    };
    std::thread::scope(|s| {
        for _ in 0..jobs.max(1) {
            s.spawn(|| {
                loop {
                    // the lock is released before the class is compared
                    let next = todo.lock().expect("no thread panics with the list").pop();
                    let Some(c) = next else { break };
                    let r = one(c);
                    done.lock().expect("no thread panics with the results").insert(c.class.id.clone(), r);
                }
            });
        }
    });
    let mut out = Matched { classes: BTreeMap::new(), rules: BTreeSet::new() };
    for (id, r) in done.into_inner().expect("no thread panics with the results") {
        let (g, rules) = r?;
        out.rules.extend(rules);
        out.classes.insert(id, g);
    }
    Ok(out)
}

/// The lines of `class_bases.jsonl` by class.
fn basis_lines(text: &[u8], side: &str) -> Result<BTreeMap<String, Value>, String> {
    let no = |t: String| format!("{JOIN_CLASS_BASIS_DIFFERS}: class_bases of {side}: {t} (refused)");
    let mut out = BTreeMap::new();
    for line in text.split(|b| *b == b'\n').filter(|l| !l.iter().all(u8::is_ascii_whitespace)) {
        let v: Value = serde_json::from_slice(line).map_err(|e| no(e.to_string()))?;
        let class = v["class"].as_str().ok_or_else(|| no("a line without a class".into()))?.to_owned();
        if out.insert(class.clone(), v).is_some() {
            return Err(no(format!("the class {class} twice")));
        }
    }
    Ok(out)
}

/// The files of a campaign that the checks read, as bytes ([`bind`](super::bind::bind) checked them).
#[derive(Clone, Copy, Debug)]
pub struct Contents<'a> {
    /// The run model.
    pub model: &'a [u8],
    /// The rank table. `None`: campaign A computes without one ([`super::packs`]).
    pub rank_table: Option<&'a [u8]>,
    /// `class_bases.jsonl`.
    pub class_bases: &'a [u8],
}

/// The graphs of a class of campaign A by its name; asked for the classes with graphs only.
pub type GraphsOf<'a> = &'a (dyn Fn(&str) -> Result<FrozenClass, String> + Sync);
/// For a class and some of its graphs the sha256 of each one's record.
pub type RecordsOf<'a> = &'a dyn Fn(&str, &BTreeSet<String>) -> Result<BTreeMap<String, String>, String>;

/// Campaign A.
#[derive(Clone, Copy)]
pub struct CampaignA<'a> {
    pub bound: &'a Bound,
    pub contents: Contents<'a>,
    pub graphs: GraphsOf<'a>,
    /// The records that count, for a campaign whose files list them: the sample must be of these. `None`: of the records
    /// of the sample only the engine is compared with the run's.
    pub records: Option<RecordsOf<'a>>,
}

/// The refusal of a class verdict that is not of campaign B.
pub const JOIN_CLASS_VERDICT_OTHER: &str = "JoinClassVerdictOther";

/// The class verdict `d` is about campaign B's plan and programs, and it has judged exactly the classes of the plan's
/// scope, those without a graph too: each with the ghost number and the graphs by loops of the plan, and with the class
/// record of the gate, or with the plan's proof that it has no graph.
fn check_judged(d: &run_class_verdict::Document, b: &Bound) -> Result<(), String> {
    fn same<T: PartialEq + std::fmt::Debug>(what: &str, have: &T, want: &T) -> Result<(), String> {
        if have == want { Ok(()) } else { Err(format!("{JOIN_CLASS_VERDICT_OTHER}: {what}: it has {have:?}, campaign B {want:?} (refused)")) }
    }
    let (h, engine) = (&b.plan.header, &b.run.engine);
    same("the order", &d.order, &h.order)?;
    same("the stage scope", &d.stage_scope.as_str(), &h.stage_scope.label())?;
    same("the engine", &d.run.engine_sha256, &engine.engine_sha256)?;
    same("the contraction", &d.run.contraction_sha256, &engine.contraction_tool_sha256)?;
    let planned: BTreeMap<&String, &Plan3Class> = b.plan.classes.iter().filter(|c| h.needs(c)).map(|c| (&c.id, c)).collect();
    let judged: BTreeSet<&String> = d.classes.keys().collect();
    let one_side: Vec<_> = judged.symmetric_difference(&planned.keys().copied().collect()).copied().collect();
    if !one_side.is_empty() {
        return Err(format!("{JOIN_CLASS_VERDICT_OTHER}: these classes are in it or in campaign B's plan only: {one_side:?} (refused)"));
    }
    d.classes.iter().try_for_each(|(id, have)| {
        let (want, graphs) = (planned[id], run_class_verdict::counted(&have.graphs));
        same(&format!("the ghost number of {id}"), &have.ghost_number, &want.ghost_number)?;
        same(&format!("the graphs of {id} by loops"), &graphs, &want.graphs.as_ref().map(run_class_verdict::counted).unwrap_or_default())?;
        if graphs.is_empty() {
            return same(&format!("the proof that {id} has no graph"), &have.proof, &want.proof);
        }
        let record = have.sum.as_ref().map(|s| &s.class_record_sha256);
        same(&format!("the class record of {id}"), &record, &b.class_records.get(id))
    })
}

/// The class verdict of campaign B, the sample and the engine decision, each with the bytes its digest is of.
#[derive(Clone, Copy, Debug)]
pub struct Statements<'a> {
    /// Campaign B's class verdict ([`crate::run_class_verdict`]), also one that names missing checks.
    pub class_verdict_b: &'a [u8],
    /// The comparison of the drawn pairs.
    pub sample: &'a [u8],
    /// The decision on two engines, if there is one.
    pub engine_decision: Option<&'a [u8]>,
    /// Which of them the caller accepted.
    pub accepted: Accepted<'a>,
}

/// What the caller accepted, by its digests: neither statement says of itself that it is the one that this
/// program made, so the caller names it.
#[derive(Clone, Copy, Debug)]
pub struct Accepted<'a> {
    /// sha256 of campaign B's class verdict.
    pub class_verdict_b: &'a str,
    /// sha256 of the comparison of the drawn pairs.
    pub sample: &'a str,
    /// Commit and sha256 of the program that made the comparison.
    pub sample_tool_commit: &'a str,
    pub sample_program: &'a str,
}

impl Accepted<'_> {
    fn is(what: &str, have: &str, want: &str) -> Result<(), String> {
        if have == want { Ok(()) } else { Err(format!("{JOIN_INPUT_NOT_BOUND}: {what} is {have}, accepted is {want:?} (refused)")) }
    }
}

/// The sample against the drawn list, the engines and the records of campaign A: one row per class with graphs.
fn sample_rows(matched: &Matched, a: &CampaignA, b: &Bound, doc: &SampleComparison) -> Result<Vec<SampleCount>, String> {
    let not = |t: String| format!("{JOIN_SAMPLE_NOT_DRAWN}: {t} (refused)");
    if doc.format != SAMPLE_COMPARISON_FORMAT {
        return Err(not(format!("the comparison has the format {:?}", doc.format)));
    }
    if doc.model_final_sha256 != b.sha256["model"] {
        return Err(not("the comparison is of another final model".into()));
    }
    for (side, have, want) in [
        ("campaign A", &doc.engine_a, &a.bound.run.engine.engine_commit),
        ("the final model", &doc.engine_final, &b.run.engine.engine_commit),
    ] {
        if have != want {
            return Err(format!(
                "{JOIN_ENGINE_DIFFERS}: the sample's records of {side} are of the engine {have}, the run's is {want} (refused)"
            ));
        }
    }
    let engine = &b.run.engine.engine_sha256;
    if doc.engine_final_sha256 != *engine {
        return Err(format!("{JOIN_ENGINE_DIFFERS}: the sample was computed by the program {}, the run by {engine} (refused)", doc.engine_final_sha256));
    }
    // the settings of the two runs are equal
    let settings = &b.run.settings["settings_sha256"];
    if *settings != doc.settings_sha256 {
        return Err(not(format!("the sample was computed with the settings {}, the run with {settings}", doc.settings_sha256)));
    }
    doc.check()?;
    let mut outcomes: BTreeMap<&str, BTreeMap<String, PairOutcome>> = BTreeMap::new();
    let mut compared: BTreeMap<&str, BTreeMap<&str, Option<&str>>> = BTreeMap::new();
    for p in &doc.pairs {
        let partner = matched.classes.get(&p.class).and_then(|g| g.partner.get(&p.a));
        if partner != Some(&p.final_model) {
            return Err(not(format!("the pair {}, {} of the class {}: the partner is {partner:?}", p.a, p.final_model, p.class)));
        }
        // the graph that is generated here is the one in the file that the engine read; a graph that is not drawn has no
        // text here, and is refused below
        if let Some(own) = matched.dot(&p.class, &p.final_model).map(dot_sha256).filter(|own| *own != p.dot_canonical_sha256) {
            return Err(not(format!("the file of {} has the canonical digest {}, the graph {own}", p.final_model, p.dot_canonical_sha256)));
        }
        outcomes.entry(&p.class).or_default().insert(p.a.clone(), p.outcome);
        compared.entry(&p.class).or_default().insert(&p.a, p.a_record_sha256.as_deref());
    }
    let plan = &a.bound.sha256["plan"];
    let none = BTreeMap::new();
    let rows: Vec<SampleCount> = matched
        .classes
        .iter()
        .filter(|(_, g)| g.graphs > 0)
        .map(|(class, g)| {
            let drawn = draw(plan, g.partner.keys());
            let s = check_sample(class, &drawn, outcomes.get(class.as_str()).unwrap_or(&none))?;
            if let Some(records) = a.records {
                let of = records(class, &drawn)?;
                // a digest on both sides, and one: none on either side is not a record that both name
                let same = |graph: &str, sha256: Option<&str>| sha256.is_some() && of.get(graph).map(String::as_str) == sha256;
                let other = compared[class.as_str()].iter().find(|(graph, sha256)| !same(graph, **sha256));
                if let Some((graph, sha256)) = other {
                    return Err(not(format!("the graph {graph}: the record {sha256:?} was compared, campaign A holds {:?}", of.get(*graph))));
                }
            }
            Ok(SampleCount {
                class: class.clone(),
                drawn: s.drawn,
                equal: s.equal,
                equal_zero: s.equal_zero,
                equal_other_count: s.equal_other_count,
            })
        })
        .collect::<Result<_, String>>()?;
    let drawn = sha256_hex(pairs_text(&matched.drawn(plan)).as_bytes());
    if doc.pairs_sha256 != drawn {
        return Err(not(format!("the comparison read the list {}, the draw is {drawn}", doc.pairs_sha256)));
    }
    Ok(rows)
}

/// All checks (module documentation of [`super`]): the document, read back by its own reader before it is returned.
///
/// # Errors
///
/// The first refusal, by its name.
pub fn assemble(
    of_a: CampaignA,
    (b, contents_b): (&Bound, Contents),
    given: Statements,
    tool_commit: &str,
    jobs: usize,
) -> Result<Join, String> {
    let CampaignA { bound: a, contents: contents_a, .. } = of_a;
    // the cheap checks first
    Accepted::is("campaign B's class verdict", &sha256_hex(given.class_verdict_b), given.accepted.class_verdict_b)?;
    Accepted::is("the sample comparison", &sha256_hex(given.sample), given.accepted.sample)?;
    let sample: SampleComparison = serde_json::from_slice(given.sample)
        .map_err(|e| format!("{JOIN_SAMPLE_NOT_DRAWN}: the comparison cannot be read: {e} (refused)"))?;
    Accepted::is("the commit of the comparing program", &sample.tool_commit, given.accepted.sample_tool_commit)?;
    Accepted::is("the comparing program", &sample.program_sha256, given.accepted.sample_program)?;
    let decision: Option<(String, EngineDecision)> = given
        .engine_decision
        .map(|bytes| {
            serde_json::from_slice(bytes)
                .map(|d| (sha256_hex(bytes), d))
                .map_err(|e| format!("{JOIN_ENGINE_DIFFERS}: the decision cannot be read: {e} (refused)"))
        })
        .transpose()?;
    let (settings, engine) = compare_runs(&a.run, &b.run, decision.as_ref().map(|(s, d)| (s.as_str(), d)))?;
    let classes = pair_plans(&a.plan, &b.plan)?;
    let of_b = run_class_verdict::Document::admit(given.class_verdict_b, true)?;
    let of_run = [("verdict", &of_b.run.gate_verdict_sha256), ("plan", &of_b.run.plan_sha256), ("model", &of_b.run.model_sha256)];
    if let Some((name, have)) = of_run.into_iter().find(|(name, have)| b.sha256[name] != **have) {
        return Err(format!("{JOIN_CLASS_VERDICT_OTHER}: it is of the {name} {have}, campaign B has {} (refused)", b.sha256[name]));
    }
    // a run of a selection, or on old lines, is never campaign B, not even as a trial of the closing
    if let Some(id) = of_b.not_run.iter().chain(&of_b.digests_computed).next() {
        return Err(format!("{JOIN_CLASS_VERDICT_OTHER}: it is of a trial run: {id} was not run, or its digests were computed (refused)"));
    }
    check_judged(&of_b, b)?;
    let (lines_a, lines_b) =
        (basis_lines(contents_a.class_bases, "campaign A")?, basis_lines(contents_b.class_bases, "campaign B")?);
    let mut class_bases = BTreeMap::new();
    for c in classes.iter().filter(|c| c.a + c.b > 0) {
        let id = &c.class.id;
        let line = |lines: &BTreeMap<String, Value>, side: &str| {
            lines.get(id).cloned().ok_or_else(|| format!("{JOIN_CLASS_BASIS_DIFFERS}: the class {id} has no line in {side} (refused)"))
        };
        let digest = match (c.a > 0, c.b > 0) {
            (true, true) => compare_class_basis(id, &line(&lines_a, "campaign A")?, &line(&lines_b, "campaign B")?)?,
            // a class with graphs on one side only has one sum and one basis; the other line may have none
            (one, _) => {
                let l = if one { line(&lines_a, "campaign A")? } else { line(&lines_b, "campaign B")? };
                compare_class_basis(id, &l, &l)?
            }
        };
        class_bases.insert(id.clone(), digest);
    }

    let drawn_of = Some(a.sha256["plan"].as_str());
    let matched = match_classes(&classes, a.plan.header.order, [contents_a.model, contents_b.model], jobs, of_a.graphs, drawn_of)?;
    let json = |bytes: &[u8], what: &str| {
        serde_json::from_slice::<Value>(bytes).map_err(|e| format!("{}: {what}: {e} (refused)", super::rules::JOIN_RULE_DIFFERS))
    };
    let ranks_a = contents_a.rank_table.map(|r| json(r, "the rank table of campaign A")).transpose()?;
    let final_ranks = contents_b.rank_table.ok_or_else(|| format!("{}: the final model has no rank table (refused)", super::rules::JOIN_RULE_DIFFERS))?;
    let rules = compare_used_rules(
        (&json(contents_a.model, "the model of campaign A")?, ranks_a.as_ref()),
        (&json(contents_b.model, "the final model")?, &json(final_ranks, "the final rank table")?),
        &matched.rules,
    )?;
    let rows = sample_rows(&matched, &of_a, b, &sample)?;
    let graphs = classes
        .iter()
        .map(|c| {
            let g = &matched.classes[&c.class.id];
            ClassCount { class: c.class.id.clone(), a: c.a, final_model: g.graphs, matched: g.partner.len(), b: c.b }
        })
        .collect();

    let of = |x: &Bound, name: &str| x.sha256[name].clone();
    let inputs = [
        ("model_a", of(a, "model")),
        ("model_final", of(b, "model")),
        ("plan_a", of(a, "plan")),
        ("plan_b", of(b, "plan")),
        ("rank_table_a", of(a, "rank_table")),
        ("rank_table_final", of(b, "rank_table")),
        ("settings_a", of(a, "settings")),
        ("settings_b", of(b, "settings")),
        ("class_bases_a", of(a, "class_bases")),
        ("class_bases_b", of(b, "class_bases")),
        ("verdict_a", of(a, "verdict")),
        ("verdict_b", of(b, "verdict")),
        ("class_verdict_b", sha256_hex(given.class_verdict_b)),
        ("graphs_a", of(a, "graphs")),
        ("sample_comparison", sha256_hex(given.sample)),
        ("sample_computation", sample.computation_sha256.clone()),
        ("sample_records_a", sample.records_a_sha256.clone()),
        ("sample_records_final", sample.records_final_sha256.clone()),
    ];
    let join = Join {
        format: JOIN_FORMAT.to_owned(),
        tool_commit: tool_commit.to_owned(),
        inputs: inputs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect(),
        not_checked: of_b.not_checked,
        rules: rules.to_json([&of(a, "model"), &of(b, "model")]),
        graphs,
        class_bases,
        settings,
        engine,
        sample: rows,
        sample_other_counts: OtherCounts {
            number: sample.other_counts.len(),
            list_sha256: other_counts_sha256(&sample.other_counts),
        },
    };
    join.check().map_err(|e| format!("{}: {e} (refused)", super::JOIN_MALFORMED))?;
    Ok(join)
}
