//! The rigid-SU(2) CHECK of the order-2 group records (`gammaloop-compare-records rigid-su2`).
//!
//! The relations that rigid SU(2) invariance imposes between the component tuples of a class are a CHECK of computed
//! records, never a reduction: no record is replaced by, filled from, or skipped because of them. The parts that
//! need no engine (representation table from the model file, generators, relations, the premise on the vertex rules)
//! are [`feynkit_renorm::rigid_su2`].
//!
//! - PREMISE first ([`feynkit_renorm::rigid_su2::premise`]); a failure refuses the classes that can contain the
//!   failing rules (fail closed).
//! - The plan (`gamma5-twoloop-plan/1`) gives every class and every component tuple (class leg order); a tuple
//!   whose group has no generated graph (`no_graphs_reason`) is the ZERO record (counted and listed).
//! - The group records (`gammaloop.renormalize.group/1`) are found below the record directories and identified by
//!   their legs: the engine numbers the legs by external index (the tuple's incoming particles in class order, then
//!   the outgoing ones, an outgoing leg written as the antiparticle with `flow: source`, the rule of
//!   [`Scheme::process`]). Every tuple of a class must carry the same leg labels (`edge`, `flow`, `hedge`,
//!   `momentum`) and the same key form, or the class is refused. A record with fewer graphs than the plan counts is
//!   `partial`.
//! - Per class, generator and tuple, the relation `sum_t c_t G[t] = 0` per key `(r, k)` is decided by the comparison
//!   tool's value rule ([`values_equal`]`(E, 0)`: expanded zero, zero after the canonical renaming of summed labels,
//!   or zero in the scheme's canonical form). A relation that needs a missing, failed, not run or partial tuple is
//!   NOT tested (counted); such a class is `incomplete` unless a tested relation fails.
//! - Status per class: `refused` > `fail` > `incomplete` > `pass`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use eyre::{eyre, Result, WrapErr};
use feynkit_renorm::group_graphs::Scheme;
use feynkit_renorm::rigid_su2::{self, Cq, Premise, Relation, Su2Table};
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use serde_json::{json, Value};
use symbolica::atom::{Atom, AtomCore};

use crate::commands::compare_records::{
    bmhv_settings, load_model, record_keys, values_equal, Keys,
};

/// The plan formats the check reads.
pub const PLAN_FORMATS: [&str; 1] = ["gamma5-twoloop-plan/1"];
/// The schema of a group record.
pub const GROUP_SCHEMA: &str = "gammaloop.renormalize.group/1";
/// The run-status format (optional input).
pub const STATUS_FORMAT: &str = "gamma5-twoloop-run/1";
/// The longest value text written for a side of a failure.
pub const MAX_SIDE_CHARS: usize = 4000;
/// The number of failures listed per class.
pub const MAX_FAILURES_LISTED: usize = 20;

/// The header every output carries.
pub const HEADER: &str = "CHECK only: no record is replaced by, filled from, or skipped because of \
     these relations. The check is blind to an error common to all tuples of a class in an invariant pattern (an \
     overall factor of the class, a wrong but covariant counterterm), to classes without an SU(2) leg, and to colour \
     and U(1). A pass is not a check of the class's value.";

/// One group record as the check reads it.
#[derive(Clone, Debug)]
pub struct GroupRecord {
    /// Per external index: `(edge, flow, hedge, momentum)`.
    pub labels: Vec<(i64, String, i64, i64)>,
    pub key_form: String,
    pub graphs: usize,
    pub keys: Keys,
    /// Where it was read (relative to its record directory).
    pub source: String,
}

/// The state of one tuple of a class.
#[derive(Clone, Debug)]
pub enum TupleState {
    Computed(Box<GroupRecord>),
    /// No generated graph (the plan's reason): the zero record.
    ZeroNoGraphs,
    Missing,
    Failed(String),
    NotRun(String),
    Partial {
        have: usize,
        want: usize,
    },
}

impl TupleState {
    fn available(&self) -> bool {
        matches!(self, TupleState::Computed(_) | TupleState::ZeroNoGraphs)
    }
}

/// One class as the check reads it.
#[derive(Clone, Debug)]
pub struct ClassInput {
    pub class_id: String,
    pub ghost_number: i64,
    /// Every component tuple (class leg order), in plan order.
    pub tuples: Vec<Vec<String>>,
    pub states: BTreeMap<Vec<String>, TupleState>,
    /// A refusal found while reading (two records for one tuple, ...).
    pub refusal: Option<String>,
}

/// The outcome of one class.
#[derive(Clone, Debug)]
pub struct ClassOutcome {
    pub class_id: String,
    pub ghost_number: i64,
    pub su2_legs: usize,
    pub status: &'static str,
    pub reason: Option<String>,
    pub tuples: Value,
    pub keys: usize,
    pub relations_total: usize,
    pub relations_trivial: usize,
    pub relations_tested: usize,
    pub relations_untested: usize,
    pub relations_with_nonzero_terms: usize,
    pub key_relations_decided: usize,
    pub rules_used: BTreeMap<&'static str, usize>,
    pub failures_total: usize,
    pub failures: Vec<Value>,
}

impl ClassOutcome {
    pub fn to_json(&self) -> Value {
        json!({
            "class": self.class_id, "ghost_number": self.ghost_number, "su2_legs": self.su2_legs,
            "status": self.status, "reason": self.reason, "tuples": self.tuples, "keys": self.keys,
            "relations": {"total": self.relations_total + self.relations_trivial, "trivial": self.relations_trivial,
                          "nontrivial": self.relations_total, "tested": self.relations_tested,
                          "untested": self.relations_untested,
                          "with_nonzero_terms": self.relations_with_nonzero_terms,
                          "key_relations_decided": self.key_relations_decided,
                          "decided_by": self.rules_used},
            "failures_total": self.failures_total,
            "failures": self.failures,
        })
    }

    /// One line of the text table.
    pub fn line(&self) -> String {
        let t = &self.tuples;
        let first = self
            .failures
            .first()
            .map(|f| {
                format!(
                    "T^{} at {} key ({},{})",
                    f["generator"],
                    f["tuple"].as_array().map_or(String::new(), |a| a
                        .iter()
                        .filter_map(Value::as_str)
                        .collect::<Vec<_>>()
                        .join(" ")),
                    f["key"][0],
                    f["key"][1]
                )
            })
            .or_else(|| self.reason.clone())
            .unwrap_or_else(|| "-".into());
        format!(
            "{:<28} {:<10} {:>3}/{:>3}/{:>3}/{:>3} {:>4} {:>6}/{:>6} {}",
            self.class_id,
            self.status,
            t["computed"],
            t["zero_no_graphs"],
            t["unavailable"],
            t["total"],
            self.keys,
            self.relations_tested,
            self.relations_total,
            first
        )
    }
}

fn truncated(text: String) -> Value {
    if text.len() <= MAX_SIDE_CHARS {
        return json!(text);
    }
    let mut cut = MAX_SIDE_CHARS;
    while !text.is_char_boundary(cut) {
        cut -= 1;
    }
    json!(format!(
        "{}... (truncated, {} chars)",
        &text[..cut],
        text.len()
    ))
}

fn tuple_text(t: &[String]) -> String {
    t.join(" ")
}

/// Checks one class (module documentation). `refusal` from the premise is applied by the caller.
///
/// # Errors
///
/// A relation that cannot be formed (the tuple list is not the class's), a value the value rule cannot read.
pub fn check_class(
    settings: &UVgenerationSettings,
    model: &Model,
    table: &Su2Table,
    class: &ClassInput,
    premise_refusal: Option<String>,
) -> Result<ClassOutcome> {
    let legs = rigid_su2::class_legs(table, &class.tuples)
        .map_err(|e| eyre!("class {}: {e}", class.class_id))?;
    let su2_legs = legs.iter().filter(|(_, r)| r.is_some()).count();
    let mut computed = 0;
    let mut zero = 0;
    let mut unavailable: Vec<Value> = Vec::new();
    for t in &class.tuples {
        match &class.states[t] {
            TupleState::Computed(_) => computed += 1,
            TupleState::ZeroNoGraphs => zero += 1,
            TupleState::Missing => unavailable.push(json!({"tuple": t, "state": "missing"})),
            TupleState::Failed(why) => {
                unavailable.push(json!({"tuple": t, "state": "failed", "why": why}))
            }
            TupleState::NotRun(state) => {
                unavailable.push(json!({"tuple": t, "state": "not_run", "why": state}))
            }
            TupleState::Partial { have, want } => unavailable
                .push(json!({"tuple": t, "state": "partial", "graphs": have, "plan_graphs": want})),
        }
    }
    // a tuple without generated graph: the zero record; with the class's invariant tensors, whether rigid SU(2)
    // alone makes it zero (no invariant has a component on it: certified empty, given the premise) or the
    // relations must show it (an invariant has a component there)
    let space = rigid_su2::invariant_space(&legs.iter().map(|(_, r)| *r).collect::<Vec<_>>()).ok();
    let mut zero_tuples: Vec<Value> = Vec::new();
    for t in class
        .tuples
        .iter()
        .filter(|t| matches!(class.states[*t], TupleState::ZeroNoGraphs))
    {
        let comps: Vec<usize> = t
            .iter()
            .map(|p| {
                table
                    .particles
                    .get(p)
                    .and_then(|x| x.component)
                    .unwrap_or(0)
            })
            .collect();
        let component = space.as_ref().and_then(|s| s.has_component(&comps).ok());
        zero_tuples.push(json!({
            "tuple": t,
            "invariant_component": component,
            "reading": match component {
                Some(false) => "certified empty by rigid SU(2): no invariant tensor of the class has a component here",
                Some(true) => "zero record where an invariant has a component: the relations decide",
                None => "invariant space not computed",
            },
        }));
    }
    let tuples_json = json!({
        "total": class.tuples.len(), "computed": computed, "zero_no_graphs": zero,
        "unavailable": unavailable.len(), "unavailable_list": unavailable, "zero_no_graphs_list": zero_tuples,
        "invariant_space_dimension": space.as_ref().map(|s| s.dimension()),
    });
    let mut out = ClassOutcome {
        class_id: class.class_id.clone(),
        ghost_number: class.ghost_number,
        su2_legs,
        status: "pass",
        reason: None,
        tuples: tuples_json,
        keys: 0,
        relations_total: 0,
        relations_trivial: 0,
        relations_tested: 0,
        relations_untested: 0,
        relations_with_nonzero_terms: 0,
        key_relations_decided: 0,
        rules_used: BTreeMap::new(),
        failures_total: 0,
        failures: Vec::new(),
    };
    let refusal = premise_refusal.or_else(|| class.refusal.clone()).or_else(|| {
        // one numbering of the legs and one key form for every computed tuple
        let records: Vec<(&Vec<String>, &GroupRecord)> = class
            .tuples
            .iter()
            .filter_map(|t| match &class.states[t] {
                TupleState::Computed(r) => Some((t, r.as_ref())),
                _ => None,
            })
            .collect();
        let (t0, r0) = records.first()?;
        records.iter().find_map(|(t, r)| {
            (r.labels != r0.labels || r.key_form != r0.key_form).then(|| {
                format!(
                    "the records of {} and {} number their legs or write their keys differently ({:?} {} against {:?} {})",
                    tuple_text(t0),
                    tuple_text(t),
                    r0.labels,
                    r0.key_form,
                    r.labels,
                    r.key_form
                )
            })
        })
    });
    if let Some(why) = refusal {
        out.status = "refused";
        out.reason = Some(why);
        return Ok(out);
    }
    let (relations, trivial) = rigid_su2::relations(table, &class.tuples)
        .map_err(|e| eyre!("class {}: {e}", class.class_id))?;
    out.relations_total = relations.len();
    out.relations_trivial = trivial;
    let mut all_keys: BTreeSet<(u32, u32)> = BTreeSet::new();
    for s in class.states.values() {
        if let TupleState::Computed(r) = s {
            all_keys.extend(r.keys.keys().copied());
        }
    }
    out.keys = all_keys.len();
    let value = |t: &Vec<String>, key: &(u32, u32)| -> Atom {
        match &class.states[t] {
            TupleState::Computed(r) => r.keys.get(key).cloned().unwrap_or(Atom::Zero),
            _ => Atom::Zero,
        }
    };
    for rel in &relations {
        if rel.terms.iter().any(|(t, _)| !class.states[t].available()) {
            out.relations_untested += 1;
            continue;
        }
        out.relations_tested += 1;
        let keys: BTreeSet<(u32, u32)> = rel
            .terms
            .iter()
            .filter_map(|(t, _)| match &class.states[t] {
                TupleState::Computed(r) => Some(r.keys.keys().copied().collect::<Vec<_>>()),
                _ => None,
            })
            .flatten()
            .collect();
        if !keys.is_empty() {
            out.relations_with_nonzero_terms += 1;
        }
        for key in keys {
            let terms: Vec<Atom> = rel
                .terms
                .iter()
                .map(|(t, c)| c.atom() * value(t, &key))
                .collect();
            let sum = terms.iter().fold(Atom::Zero, |acc, x| acc + x);
            let verdict = values_equal(settings, model, &sum, &Atom::Zero).wrap_err_with(|| {
                format!(
                    "class {} relation T^{} at {:?} key {key:?}",
                    class.class_id, rel.generator, rel.free
                )
            })?;
            out.key_relations_decided += 1;
            *out.rules_used.entry(verdict.as_str()).or_default() += 1;
            if !verdict.is_equal() {
                out.failures_total += 1;
                if out.failures.len() < MAX_FAILURES_LISTED {
                    out.failures.push(failure_json(rel, key, &terms, &sum));
                }
            }
        }
    }
    if out.failures_total > 0 {
        out.status = "fail";
    } else if !unavailable.is_empty() {
        out.status = "incomplete";
        out.reason = Some(format!(
            "{} tuple(s) not available: no pass",
            unavailable.len()
        ));
    }
    Ok(out)
}

fn failure_json(rel: &Relation, key: (u32, u32), terms: &[Atom], sum: &Atom) -> Value {
    let lhs = terms[0].expand();
    let rhs = terms[1..]
        .iter()
        .fold(Atom::Zero, |acc, x| acc - x)
        .expand();
    json!({
        "generator": rel.generator,
        "tuple": rel.free,
        "key": [key.0, key.1],
        "relation": rel.terms.iter().map(|(t, c): &(Vec<String>, Cq)| json!({"tuple": t, "coefficient": c.display()}))
            .collect::<Vec<_>>(),
        "lhs": truncated(lhs.to_canonical_string()),
        "rhs": truncated(rhs.to_canonical_string()),
        "residue": truncated(sum.expand().to_canonical_string()),
        "verdict": "different",
    })
}

// ---------------------------------------------------------------- reading the inputs

/// One plan entry as the check reads it.
#[derive(Clone, Debug)]
pub struct PlanEntry {
    pub id: String,
    pub class_id: String,
    pub ghost_number: i64,
    pub tuple: Vec<String>,
    pub graphs: Option<usize>,
    pub no_graphs_reason: Option<String>,
}

/// The plan's header and entries.
///
/// # Errors
///
/// Another format, an entry without its fields.
pub fn read_plan(path: &Path) -> Result<(Value, Vec<PlanEntry>)> {
    let text = fs::read_to_string(path)
        .wrap_err_with(|| format!("could not read the plan '{}'", path.display()))?;
    let mut doc: Value = serde_json::from_str(&text).wrap_err("the plan is not JSON")?;
    let format = doc["format"].as_str().unwrap_or_default().to_owned();
    if !PLAN_FORMATS.contains(&format.as_str()) {
        return Err(eyre!(
            "plan format {format:?}: the check reads {PLAN_FORMATS:?} (refused)"
        ));
    }
    let groups = doc["groups"].take();
    let mut out = Vec::new();
    for g in groups
        .as_array()
        .ok_or_else(|| eyre!("the plan has no groups"))?
    {
        let id = g["id"]
            .as_str()
            .ok_or_else(|| eyre!("a plan group without id"))?
            .to_owned();
        let tuple: Vec<String> = g["legs"]
            .as_array()
            .ok_or_else(|| eyre!("plan group {id}: no legs"))?
            .iter()
            .map(|l| l["particle"].as_str().map(str::to_owned))
            .collect::<Option<_>>()
            .ok_or_else(|| eyre!("plan group {id}: a leg without particle"))?;
        out.push(PlanEntry {
            class_id: g["class_id"]
                .as_str()
                .ok_or_else(|| eyre!("plan group {id}: no class_id"))?
                .to_owned(),
            ghost_number: g["ghost_number"]
                .as_i64()
                .ok_or_else(|| eyre!("plan group {id}: no ghost_number"))?,
            tuple,
            graphs: g["graphs"]["total"].as_u64().map(|n| n as usize),
            no_graphs_reason: g["no_graphs_reason"].as_str().map(str::to_owned),
            id,
        });
    }
    Ok((doc, out))
}

fn find_json(root: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    for entry in
        fs::read_dir(root).wrap_err_with(|| format!("could not list '{}'", root.display()))?
    {
        let entry = entry?;
        let path = entry.path();
        if entry.file_type()?.is_dir() {
            find_json(&path, out)?;
        } else if path.extension().is_some_and(|x| x == "json") {
            out.push(path);
        }
    }
    Ok(())
}

/// The expected leg signature `(particle, flow)` per external index of a tuple (the engine's numbering).
///
/// # Errors
///
/// An unknown particle.
pub fn signature(scheme: &Scheme, tuple: &[String]) -> Result<Vec<(String, String)>> {
    let (_, _, position) = scheme.process(tuple).map_err(|e| eyre!("{e}"))?;
    position
        .iter()
        .map(|&p| {
            let name = &tuple[p];
            let info = scheme
                .particles
                .get(name)
                .ok_or_else(|| eyre!("unknown particle {name}"))?;
            Ok(if info.pdg < 0 {
                (info.antiname.clone(), "source".to_owned())
            } else {
                (name.clone(), "sink".to_owned())
            })
        })
        .collect()
}

/// A group record read from its JSON.
///
/// # Errors
///
/// A record without legs, keys or graphs.
pub fn group_record(doc: &Value, source: String) -> Result<(Vec<(String, String)>, GroupRecord)> {
    let mut sig = Vec::new();
    let mut labels = Vec::new();
    for l in doc["legs"]
        .as_array()
        .ok_or_else(|| eyre!("{source}: no legs"))?
    {
        let (Some(p), Some(f)) = (l["particle"].as_str(), l["flow"].as_str()) else {
            return Err(eyre!("{source}: a leg without particle or flow"));
        };
        sig.push((p.to_owned(), f.to_owned()));
        labels.push((
            l["edge"].as_i64().unwrap_or(-1),
            f.to_owned(),
            l["hedge"].as_i64().unwrap_or(-1),
            l["momentum"].as_i64().unwrap_or(-1),
        ));
    }
    let graphs = doc["graphs"]
        .as_array()
        .ok_or_else(|| eyre!("{source}: no graphs"))?
        .len();
    let keys = record_keys(doc).wrap_err_with(|| format!("{source}: keys"))?;
    Ok((
        sig,
        GroupRecord {
            labels,
            key_form: doc["key_form"].as_str().unwrap_or_default().to_owned(),
            graphs,
            keys,
            source,
        },
    ))
}

/// The inputs of a run of the check.
#[derive(Clone, Debug)]
pub struct Inputs {
    pub model: PathBuf,
    pub port_model: String,
    pub plan: PathBuf,
    pub records: Vec<PathBuf>,
    pub status: Option<PathBuf>,
    /// Only these classes (all classes with an SU(2) leg when empty).
    pub classes: BTreeSet<String>,
    pub premise_only: bool,
    pub tool_commit: String,
}

/// The outcome of a run: the document and the text table, and whether everything checked passed.
pub struct Outcome {
    pub document: Value,
    pub table: String,
    pub clean: bool,
}

/// The classes of a plan with an SU(2) leg, their tuples and the states from the records.
///
/// # Errors
///
/// An unreadable record directory or status file.
pub fn read_classes(
    table: &Su2Table,
    scheme: &Scheme,
    entries: &[PlanEntry],
    records: &[PathBuf],
    status: Option<&Value>,
    only: &BTreeSet<String>,
) -> Result<(Vec<ClassInput>, Value)> {
    let mut by_sig: BTreeMap<Vec<(String, String)>, usize> = BTreeMap::new();
    // a class the plan refused before any tuple was formed has no tuple: listed, never checked
    let mut without_tuples: Vec<&str> = Vec::new();
    for (i, e) in entries.iter().enumerate() {
        if e.tuple.is_empty() {
            without_tuples.push(&e.class_id);
            continue;
        }
        if by_sig.insert(signature(scheme, &e.tuple)?, i).is_some() {
            return Err(eyre!("two plan groups have the legs of {} (refused)", e.id));
        }
    }
    let states_run: BTreeMap<&str, (&str, Option<String>)> = status
        .and_then(|s| s["groups"].as_array())
        .into_iter()
        .flatten()
        .filter_map(|g| {
            Some((
                g["id"].as_str()?,
                (
                    g["state"].as_str()?,
                    g["failure"].as_str().map(str::to_owned),
                ),
            ))
        })
        .collect();
    let mut found: BTreeMap<usize, Vec<GroupRecord>> = BTreeMap::new();
    let mut read = 0usize;
    let mut not_in_plan = 0usize;
    for root in records {
        let mut files = Vec::new();
        find_json(root, &mut files)?;
        files.sort();
        for f in files {
            let text = fs::read_to_string(&f)
                .wrap_err_with(|| format!("could not read '{}'", f.display()))?;
            let Ok(doc) = serde_json::from_str::<Value>(&text) else {
                continue;
            };
            if doc["schema"].as_str() != Some(GROUP_SCHEMA) {
                continue;
            }
            let rel = f.strip_prefix(root).unwrap_or(&f).display().to_string();
            let (sig, rec) = group_record(&doc, rel)?;
            read += 1;
            match by_sig.get(&sig) {
                Some(i) => found.entry(*i).or_default().push(rec),
                None => not_in_plan += 1,
            }
        }
    }
    let mut classes: BTreeMap<&str, ClassInput> = BTreeMap::new();
    let mut order: Vec<&str> = Vec::new();
    for (i, e) in entries.iter().enumerate() {
        if !only.is_empty() && !only.contains(&e.class_id) {
            continue;
        }
        let has_su2 = e
            .tuple
            .iter()
            .any(|p| table.particles.get(p).is_some_and(|x| x.rep.is_some()));
        if !has_su2 {
            continue;
        }
        let class = classes.entry(e.class_id.as_str()).or_insert_with(|| {
            order.push(e.class_id.as_str());
            ClassInput {
                class_id: e.class_id.clone(),
                ghost_number: e.ghost_number,
                tuples: Vec::new(),
                states: BTreeMap::new(),
                refusal: None,
            }
        });
        let recs = found.remove(&i).unwrap_or_default();
        let state = if recs.len() > 1 {
            class.refusal = Some(format!(
                "{} records for the tuple {} ({}): refused",
                recs.len(),
                tuple_text(&e.tuple),
                recs.iter()
                    .map(|r| r.source.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
            TupleState::Missing
        } else if let Some(rec) = recs.into_iter().next() {
            match e.graphs {
                Some(want) if want != rec.graphs => TupleState::Partial {
                    have: rec.graphs,
                    want,
                },
                _ => match states_run.get(e.id.as_str()) {
                    Some((s, why)) if *s == "failed" => {
                        TupleState::Failed(why.clone().unwrap_or_default())
                    }
                    _ => TupleState::Computed(Box::new(rec)),
                },
            }
        } else if e.graphs == Some(0) && e.no_graphs_reason.is_some() {
            TupleState::ZeroNoGraphs
        } else {
            match states_run.get(e.id.as_str()) {
                Some((s, why)) if *s == "failed" => {
                    TupleState::Failed(why.clone().unwrap_or_default())
                }
                Some((s, _)) if *s != "done" => TupleState::NotRun((*s).to_owned()),
                _ => TupleState::Missing,
            }
        };
        if class.ghost_number != e.ghost_number {
            class.refusal = Some(format!(
                "the plan lists the class at ghost numbers {} and {}",
                class.ghost_number, e.ghost_number
            ));
        }
        class.tuples.push(e.tuple.clone());
        class.states.insert(e.tuple.clone(), state);
    }
    let summary = json!({"group_records_read": read, "group_records_not_in_plan": not_in_plan,
                         "plan_classes_without_tuples": without_tuples});
    Ok((
        order
            .into_iter()
            .map(|c| classes.remove(c).expect("listed"))
            .collect(),
        summary,
    ))
}

fn sha256_file(path: &Path) -> Result<String> {
    gammaloop_renorm::fsutil::sha256_file(path)
        .wrap_err_with(|| format!("could not read '{}'", path.display()))
}

/// The premise of a model file: the table (checked against the port) and the premise check.
///
/// # Errors
///
/// An unreadable model, a table that the port contradicts.
pub fn premise_of(model_text: &str, port_model: &str) -> Result<(Su2Table, Premise, usize)> {
    let (table, premise) =
        rigid_su2::premise_check(model_text, port_model).map_err(|e| eyre!("{e}"))?;
    let port = feynkit_renorm::spec::Model::builtin(port_model)
        .map_err(|e| eyre!("port model {port_model}: {e}"))?;
    let port_fields = table.check_port(&port).map_err(|e| eyre!("{e}"))?;
    Ok((table, premise, port_fields))
}

/// Runs the check (module documentation).
///
/// # Errors
///
/// Unreadable inputs; never a failure of the check, which is in the outcome.
pub fn run(inputs: &Inputs) -> Result<Outcome> {
    // the outputs state the BUILD's commit; the caller's is checked against it (mu_join 1 (c))
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let model_text = fs::read_to_string(&inputs.model)
        .wrap_err_with(|| format!("could not read the model '{}'", inputs.model.display()))?;
    let model_sha = feynkit_renorm::group_graphs::sha256_hex(model_text.as_bytes());
    let (table, premise, port_fields) = premise_of(&model_text, &inputs.port_model)?;
    let mut doc = json!({
        "format": rigid_su2::FORMAT,
        "generated_utc": utc_now(),
        "tool_commit": tool_commit,
        "header": HEADER,
        "model": {"sha256": model_sha},
        "port_model": inputs.port_model,
        "group": {
            "factor": table.factor,
            "generators": {"A": "(T^a)_bc = -i eps_abc", "F": "(T^a)_ij = (sigma^a/2)_ij",
                           "Fbar": "(T^a)_ij = -((sigma^a/2)_ij)^*"},
            "relation": "for every generator a and tuple c': sum_j sum_c (T^a_{R_j})_{c c'_j} G[c' with c at leg j] = 0 \
                         per key (r, k); R_j the representation of the field of class leg j",
            "value_rule": "gammaloop_api::commands::compare_records::values_equal(E, 0): expanded zero, or zero after \
                           the canonical renaming of summed labels, or zero in the scheme's canonical form",
            "port_fields_checked": port_fields,
        },
        "representation_table": table.to_json(),
        "premise": premise.to_json(),
    });
    let mut lines = vec![
        format!("# {} (tool {tool_commit})", rigid_su2::FORMAT),
        format!("# {HEADER}"),
        format!(
            "# premise: {} ({} rules, {} groups with SU(2) legs, {} relations, {} structures decided, {} symmetry pairs, \
             {} propagator fields; {} failures)",
            if premise.passed() { "pass" } else { "FAIL" },
            premise.rules,
            premise.groups_with_su2,
            premise.relations,
            premise.structures_decided,
            premise.symmetry_pairs,
            premise.propagator_fields,
            premise.failures_total
        ),
    ];
    for f in premise.failures.iter().take(10) {
        lines.push(format!(
            "#   premise failure: {} {} [{}] T^{:?} at {} on {}: {:.200}",
            f.what,
            f.operator,
            f.fields.join(" "),
            f.generator,
            tuple_text(&f.tuple),
            f.structure,
            f.value
        ));
    }
    let mut clean = premise.passed();
    if inputs.premise_only {
        doc["classes"] = json!([]);
        return Ok(Outcome {
            document: doc,
            table: lines.join("\n") + "\n",
            clean,
        });
    }
    gammalooprs::initialisation::initialise().map_err(|e| eyre!("initialising GammaLoop: {e}"))?;
    let model = load_model(&inputs.model)?;
    let settings = bmhv_settings();
    let scheme = Scheme::from_text(&model_text).map_err(|e| eyre!("{e}"))?;
    let (plan_header, entries) = read_plan(&inputs.plan)?;
    if plan_header["model"]["sha256"].as_str() != Some(model_sha.as_str()) {
        return Err(eyre!(
            "the plan was made with the model {} and the check reads {model_sha} (refused)",
            plan_header["model"]["sha256"]
        ));
    }
    if let Some(port) = plan_header["port_model"]
        .as_str()
        .filter(|p| *p != inputs.port_model)
    {
        return Err(eyre!(
            "the plan's port model is {port}, the check's {} (refused)",
            inputs.port_model
        ));
    }
    let status = match &inputs.status {
        Some(p) => {
            let s: Value =
                serde_json::from_str(&fs::read_to_string(p).wrap_err("the status file")?)
                    .wrap_err("the status is not JSON")?;
            if s["format"].as_str() != Some(STATUS_FORMAT) {
                return Err(eyre!(
                    "status format {}: the check reads {STATUS_FORMAT}",
                    s["format"]
                ));
            }
            Some(s)
        }
        None => None,
    };
    doc["model"]["name"] = plan_header["model"]["name"].clone();
    doc["plan"] = json!({"format": plan_header["format"], "sha256": sha256_file(&inputs.plan)?,
                         "generated_utc": plan_header["generated_utc"], "tool_commit": plan_header["tool_commit"]});
    let (classes, summary) = read_classes(
        &table,
        &scheme,
        &entries,
        &inputs.records,
        status.as_ref(),
        &inputs.classes,
    )?;
    doc["records"] = json!({
        "engine_commit": status.as_ref().map(|s| s["engine"]["commit"].clone()),
        "engine_binary_sha256": status.as_ref().map(|s| s["engine"]["binary_sha256"].clone()),
        "directories": inputs.records.len(),
        "summary": summary,
    });
    let mut out_classes = Vec::new();
    let mut totals: BTreeMap<&str, usize> = BTreeMap::new();
    let mut relations_tested = 0;
    lines.push(format!(
        "{:<28} {:<10} {:>15} {:>4} {:>13} {}",
        "class", "status", "comp/zero/na/n", "keys", "tested/rels", "first failure or reason"
    ));
    for class in &classes {
        let o = check_class(
            &settings,
            &model,
            &table,
            class,
            premise.refusal(class.ghost_number),
        )?;
        *totals.entry(o.status).or_default() += 1;
        relations_tested += o.relations_tested;
        if o.status == "fail" || o.status == "refused" {
            clean = false;
        }
        lines.push(o.line());
        out_classes.push(o.to_json());
    }
    doc["classes"] = Value::Array(out_classes);
    doc["totals"] = json!({"classes": classes.len(), "by_status": totals, "relations_tested": relations_tested});
    lines.push(format!(
        "# totals: {} classes {:?}, {relations_tested} relations tested",
        classes.len(),
        totals
    ));
    Ok(Outcome {
        document: doc,
        table: lines.join("\n") + "\n",
        clean,
    })
}

fn utc_now() -> String {
    feynkit_renorm::group_plan::utc_now()
}
