//! The GRAPH-SET FACT of the qualification: the direct graph set is B\*'s minus the graphs carrying B\*-only rules,
//! with the fermion source graphs paired one to one, on EVERY class of B\*'s pinned plan. Established here without any
//! slot-free content key:
//!
//! 1. **the action-anchored rule map** ([`action_rule_map`]): the allowed renames `hatDelta1_<legs> -> a1_<legs>` and
//!    the allowed B\*-only deletions are DERIVED from `a^(1)` computed from the action on the PINNED lower store
//!    (`direct_sources::sources_a1`): a `hatDelta1` rule on a class where `a^(1)` has a term is renamed, on any other
//!    class deleted; the rules of B\*'s other bookkeeping entries (`E1`, `Lambda1`, `deltaS1_eta`) are deleted; every
//!    other B\* rule must be in the direct model under its name; the direct model is then CHECKED against the map
//!    (no surviving B\*-only rule, every required `a1` rule present with operator `a1` and role `breaking`, no other
//!    rule): it never defines the map;
//! 2. **DOT binding by regeneration** ([`graph_set_class`]): each class is generated in this process from the model
//!    (`group_graphs::for_each_graph`: the id is `<class>-sha256(canonical_dot + model_sha256)[..16]`), and every DOT
//!    file of a given run directory must equal the generated DOT of its id in `canonical_dot` form (byte for byte but
//!    the order of the `num_interface` lists, which changes with the order in which a process first meets the
//!    indices), with no file left over and none missing; the generated ids must be the graph list of the class record
//!    the run's gate verdict binds, when given;
//! 3. **the slot-aware one-to-one pairing** by `(content.slot_key, symmetry_factor, sign)` (B\*'s rules renamed by the
//!    map, read in the direct model): a key twice on one side is refused; the slot-free `content.key` is never used;
//! 4. **two-sided counts over all classes** ([`GraphSetSummary`]): direct graphs without B\* partner (listed, required
//!    zero), B\* graphs without direct partner (required: exactly those carrying a deleted rule), source pairs,
//!    flagged pairs (the census rule on B\*'s raw records);
//! 5. **the pre-run check** ([`prerun_check`]): the direct plan's per-class status and graph counts against B\*'s
//!    pinned plan on all its classes, the differences required to be exactly the deleted graphs.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;

use serde_json::{Value, json};

use super::run::ClassPairing;
use super::{QualError, Res, layer};
use crate::group_graphs::{GroupError, GroupRequest, Legs, Scheme, content_key, dot, for_each_graph};
use crate::spec::Model;
use crate::store::OrderStore;

/// The B\* bookkeeping entries whose rules a direct model never carries (besides `hatDelta1` on the classes where
/// `a^(1)` has no term).
pub const BSTAR_ONLY_OPERATORS: [&str; 4] = ["hatDelta1", "E1", "Lambda1", "deltaS1_eta"];

/// The operator of the direct source rules.
pub const SOURCE_OPERATOR: &str = "a1";

/// The prefix of a B\* source rule and of its direct rename.
pub const RENAME_FROM: &str = "hatDelta1_";

/// The prefix of the direct source rule.
pub const RENAME_TO: &str = "a1_";

/// One vertex rule of a model file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rule {
    /// The name.
    pub name: String,
    /// The operator (store entry).
    pub operator: String,
    /// The role.
    pub role: String,
}

/// The vertex rules of a model file (`vertex_rules`: `name`, `operator`, `role`), each name once.
///
/// # Errors
///
/// `InputUnreadable` (not JSON, no list, a field missing, a name twice).
pub fn rules_of(model_text: &str, what: &str) -> Res<Vec<Rule>> {
    let bad = |d: String| QualError::InputUnreadable { what: what.to_owned(), detail: d };
    let v: Value = serde_json::from_str(model_text).map_err(|e| bad(e.to_string()))?;
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for r in v["vertex_rules"].as_array().ok_or_else(|| bad("no vertex_rules".into()))? {
        let s = |k: &str| r[k].as_str().map(str::to_owned).ok_or_else(|| bad(format!("a rule without {k}")));
        let rule = Rule { name: s("name")?, operator: s("operator")?, role: s("role")? };
        if !seen.insert(rule.name.clone()) {
            return Err(bad(format!("the rule {} twice", rule.name)));
        }
        out.push(rule);
    }
    Ok(out)
}

/// The action-anchored rule map ([`action_rule_map`]).
#[derive(Clone, Debug, Default)]
pub struct ActionRuleMap {
    /// B\* rules kept under their name.
    pub identity: BTreeSet<String>,
    /// `hatDelta1_<legs> -> a1_<legs>` on the classes where `a^(1)` has a term.
    pub renames: BTreeMap<String, String>,
    /// The B\*-only rules (deleted).
    pub deletions: BTreeSet<String>,
    /// The report (the support of `a^(1)`, the map, the direct model's check).
    pub report: Value,
}

impl ActionRuleMap {
    /// The direct name of a B\* rule that is not deleted.
    #[must_use]
    pub fn renamed(&self, rule: &str) -> Option<String> {
        if self.identity.contains(rule) {
            Some(rule.to_owned())
        } else {
            self.renames.get(rule).cloned()
        }
    }

    /// The JSON of the map (to be read back by [`ActionRuleMap::read`]).
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"schema": super::REPORT_SCHEMA, "kind": "rule_map", "identity": self.identity, "renames": self.renames,
               "deletions": self.deletions, "report": self.report})
    }

    /// Reads [`ActionRuleMap::to_json`].
    ///
    /// # Errors
    ///
    /// `RecordMalformed`.
    pub fn read(v: &Value) -> Res<Self> {
        if v["kind"] != "rule_map" || v["report"]["direct_model_check"]["pass"] != json!(true) {
            return Err(QualError::RecordMalformed { what: "a rule map".into(), detail: "not a rule map whose direct-model check passed".into() });
        }
        let set = |k: &str| -> BTreeSet<String> {
            v[k].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(str::to_owned)).collect()
        };
        Ok(Self {
            identity: set("identity"),
            renames: v["renames"]
                .as_object()
                .into_iter()
                .flatten()
                .filter_map(|(k, x)| x.as_str().map(|x| (k.clone(), x.to_owned())))
                .collect(),
            deletions: set("deletions"),
            report: v["report"].clone(),
        })
    }
}

fn sorted(mut v: Vec<String>) -> Vec<String> {
    v.sort();
    v
}

/// The rule map derived from the ACTION (module docs, item 1): `a^(1)` from the pinned lower store `lower` through
/// `eps^(T-1)` (its support: the classes with a term at any computed order), B\*'s rules (`bstar_model`) mapped by it,
/// then the direct model's rules (`direct_model`) checked against the map. `fields` are the class field names the rule
/// names are written in (the direct model's scheme fields).
///
/// # Errors
///
/// The source's refusals; `RuleMapRefused` (the direct model is not the map's image: a surviving B\*-only rule, a
/// missing or wrong source rule, a rule outside the map, a B\* rule missing); a rule name whose legs do not split.
pub fn action_rule_map(
    model: &Model,
    lower: &OrderStore,
    bstar_model: &str,
    direct_model: &str,
    fields: &BTreeSet<String>,
) -> Res<ActionRuleMap> {
    let upto = lower.target().saturating_sub(1).max(1);
    let src = crate::direct_sources::sources_a1(model, lower, upto).map_err(QualError::Layer)?;
    let mut support: BTreeSet<Vec<String>> = BTreeSet::new();
    for n in 0..=upto {
        if let Some(f) = src.get(n) {
            for c in f.by_class().map_err(layer)?.keys() {
                support.insert(sorted(c.clone()));
            }
        }
    }
    let mut map = ActionRuleMap::default();
    let mut legs_of = BTreeMap::new();
    let bstar_rules = rules_of(bstar_model, "the B* model")?;
    let bstar_by_name: BTreeMap<String, (String, String)> = bstar_rules.iter().map(|r| (r.name.clone(), (r.operator.clone(), r.role.clone()))).collect();
    let mut matched_support: BTreeSet<Vec<String>> = BTreeSet::new();
    for r in bstar_rules {
        if r.operator == "hatDelta1" {
            let suffix = r.name.strip_prefix(RENAME_FROM).ok_or_else(|| {
                QualError::Layer(format!("RuleMapRefused: the hatDelta1 rule {} is not named {RENAME_FROM}<legs> (refused)", r.name))
            })?;
            let legs = sorted(crate::group_graphs::split_class(suffix, fields).map_err(|e| QualError::Layer(format!("rule {}: {e}", r.name)))?);
            legs_of.insert(r.name.clone(), legs.join(" "));
            if support.contains(&legs) {
                matched_support.insert(legs.clone());
                map.renames.insert(r.name.clone(), format!("{RENAME_TO}{suffix}"));
            } else {
                map.deletions.insert(r.name.clone());
            }
        } else if BSTAR_ONLY_OPERATORS.contains(&r.operator.as_str()) {
            map.deletions.insert(r.name.clone());
        } else {
            map.identity.insert(r.name.clone());
        }
    }
    // the direct model against the map (it never defines it)
    let direct = rules_of(direct_model, "the direct model")?;
    let by_name: BTreeMap<&str, &Rule> = direct.iter().map(|r| (r.name.as_str(), r)).collect();
    let mut problems = Vec::new();
    for r in &direct {
        if BSTAR_ONLY_OPERATORS.contains(&r.operator.as_str()) {
            problems.push(format!("SurvivingBstarOnlyRule: {} (operator {})", r.name, r.operator));
        }
        let target = map.renames.values().any(|t| t == &r.name);
        if !map.identity.contains(&r.name) && !target {
            problems.push(format!("RuleOutsideTheMap: the direct rule {} is neither a B* rule nor a source the action requires", r.name));
        }
    }
    for t in map.renames.values() {
        match by_name.get(t.as_str()) {
            None => problems.push(format!("MissingSourceRule: {t} (a^(1) has a term on its class)")),
            Some(r) if r.operator != SOURCE_OPERATOR || r.role != "breaking" => {
                problems.push(format!("WrongSourceRule: {t} has operator {} and role {} (wanted {SOURCE_OPERATOR}, breaking)", r.operator, r.role));
            }
            Some(_) => {}
        }
    }
    for n in &map.identity {
        match (by_name.get(n.as_str()), bstar_by_name.get(n)) {
            (None, _) => problems.push(format!("MissingRule: the B* rule {n} is not in the direct model")),
            // an identity rule keeps its operator and its role
            (Some(d), Some((op, role))) if &d.operator != op || &d.role != role => problems.push(format!(
                "ChangedRule: the rule {n} has operator {} and role {} in the direct model, {op} and {role} in B*'s", d.operator, d.role
            )),
            _ => {}
        }
    }
    // every class of a^(1)'s support has its hatDelta1 rule: a support class without one is unexplained
    for c in support.iter().filter(|c| !matched_support.contains(*c)) {
        problems.push(format!("UnmatchedSupport: a^(1) has a term on the class {} and B* has no hatDelta1 rule of it", c.join(" ")));
    }
    let pass = problems.is_empty();
    map.report = json!({
        "a1_from": {"lower_store_target": lower.target(), "computed_through_eps": upto,
                    "support": support.iter().map(|c| c.join(" ")).collect::<Vec<_>>()},
        "hatDelta1_rule_classes": legs_of,
        "counts": {"identity": map.identity.len(), "renames": map.renames.len(), "deletions": map.deletions.len()},
        "direct_model_check": {"rules": direct.len(), "problems": problems, "pass": pass},
    });
    if !pass {
        return Err(QualError::Layer(format!("RuleMapRefused: the direct model is not the action's map: {problems:?} (refused)")));
    }
    Ok(map)
}

// ============================================================================================ plan

/// One class (group) of a plan /3.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlanClass {
    /// The id (`G_G`).
    pub id: String,
    /// The class fields in leg order.
    pub fields: Vec<String>,
    /// The status (`generated`, `proved empty`, ...).
    pub status: String,
    /// Graphs per loop count (`"1"`, `"2"`; `total` left out).
    pub graphs: BTreeMap<String, u64>,
    /// The ghost number.
    pub ghost_number: i64,
    /// The plan counted the class's graphs (`graphs` not null; a class proved empty by a derivation is not counted).
    pub counted: bool,
}

/// The classes of a plan /3 (`groups`).
///
/// # Errors
///
/// `InputUnreadable`; a plan with a vertex cut is refused by name (`VertexCutAlone`).
pub fn plan_classes(plan_text: &str, what: &str) -> Res<Vec<PlanClass>> {
    let bad = |d: String| QualError::InputUnreadable { what: what.to_owned(), detail: d };
    let v = crate::group_plan::vertex_cut::whole_order_plan(plan_text, "the plan").map_err(bad)?;
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for g in v["groups"].as_array().ok_or_else(|| bad("no groups".into()))? {
        let id = g["id"].as_str().ok_or_else(|| bad("a group without id".into()))?.to_owned();
        // one entry per class: a second is refused, never collapsed
        if !seen.insert(id.clone()) {
            return Err(bad(format!("{id}: twice in the plan (refused)")));
        }
        let fields = g["class_fields"]
            .as_array()
            .ok_or_else(|| bad(format!("{id}: no class_fields")))?
            .iter()
            .map(|x| x.as_str().map(str::to_owned).ok_or_else(|| bad(format!("{id}: a field"))))
            .collect::<Res<Vec<_>>>()?;
        let graphs = g["graphs"]
            .as_object()
            .map(|o| o.iter().filter(|(k, _)| *k != "total").filter_map(|(k, x)| x.as_u64().map(|n| (k.clone(), n))).collect())
            .unwrap_or_default();
        out.push(PlanClass {
            id,
            fields,
            status: g["status"].as_str().unwrap_or("?").to_owned(),
            graphs,
            ghost_number: g["ghost_number"].as_i64().unwrap_or(-1),
            counted: g["graphs"].is_object(),
        });
    }
    Ok(out)
}

/// Whether a plan class enters the rows as ZERO DATA: `proved empty` yes, `generated` no (it enters with its record);
/// any other status is refused by name (a `refused` or `failed` class is never zero).
///
/// # Errors
///
/// `RecordMalformed` (`RowsClassNotGenerated`).
pub fn rows_zero_data(pc: &PlanClass) -> Res<bool> {
    match pc.status.as_str() {
        "generated" => Ok(false),
        "proved empty" => Ok(true),
        s => Err(QualError::RecordMalformed {
            what: format!("the plan class {}", pc.id),
            detail: format!("RowsClassNotGenerated: the plan status {s:?} is neither generated nor proved empty (refused)"),
        }),
    }
}

/// The PRE-RUN check (module docs, item 5): every class of B\*'s plan in the direct plan and none other; per class the
/// status equal and the graph counts per loop equal but for the deleted graphs of the class (`deleted`: per class and
/// loop count, from the graph-set summary).
#[must_use]
pub fn prerun_check(bstar: &[PlanClass], direct: &[PlanClass], deleted: &BTreeMap<String, BTreeMap<String, u64>>) -> Value {
    let b: BTreeMap<&str, &PlanClass> = bstar.iter().map(|c| (c.id.as_str(), c)).collect();
    let d: BTreeMap<&str, &PlanClass> = direct.iter().map(|c| (c.id.as_str(), c)).collect();
    let mut problems = Vec::new();
    let (mut equal, mut with_deletions) = (0usize, 0usize);
    let none = BTreeMap::new();
    for (id, cb) in &b {
        let Some(cd) = d.get(id) else {
            problems.push(json!({"class": id, "problem": "absent from the direct plan"}));
            continue;
        };
        if cb.status != cd.status || cb.fields != cd.fields || cb.ghost_number != cd.ghost_number || cb.counted != cd.counted {
            problems.push(json!({"class": id, "problem": "status, fields or ghost number differ",
                "bstar": [cb.status, cb.fields, cb.ghost_number], "direct": [cd.status, cd.fields, cd.ghost_number]}));
            continue;
        }
        let del = deleted.get(*id).unwrap_or(&none);
        let loops: BTreeSet<&String> = cb.graphs.keys().chain(cd.graphs.keys()).chain(del.keys()).collect();
        let mut ok = true;
        for l in loops {
            let (nb, nd, nx) = (cb.graphs.get(l).copied().unwrap_or(0), cd.graphs.get(l).copied().unwrap_or(0), del.get(l).copied().unwrap_or(0));
            if nb != nd + nx {
                ok = false;
                problems.push(json!({"class": id, "loops": l, "bstar": nb, "direct": nd, "deleted": nx, "problem": "B* != direct + deleted"}));
            }
        }
        if ok {
            if del.values().any(|n| *n > 0) {
                with_deletions += 1;
            } else {
                equal += 1;
            }
        }
    }
    for id in d.keys() {
        if !b.contains_key(id) {
            problems.push(json!({"class": id, "problem": "in the direct plan only"}));
        }
    }
    json!({"schema": super::REPORT_SCHEMA, "kind": "prerun",
           "classes": {"bstar": b.len(), "direct": d.len(), "equal": equal, "equal_but_the_deleted_graphs": with_deletions},
           "problems": problems, "pass": problems.is_empty()})
}

// ============================================================================================ one class

/// The pairing key: the slot-aware canonical content, the symmetry factor and the Wick sign (never the slot-free key).
fn pairing_key(c: &crate::group_graphs::Content) -> String {
    format!("{}|{}|{:?}", c.slot_key, c.symmetry_factor, c.sign)
}

/// One generated graph of a class: id, the rules it carries, its pairing key (in the direct model's names), loops.
struct Generated {
    id: String,
    key: Option<String>,
    source: bool,
    loops: usize,
}

fn generate(
    model: &Arc<feynkit_model::Model>,
    scheme: &Scheme,
    class: &super::graphs::PlanClass,
    order: usize,
    direct: &Scheme,
    rename: &dyn Fn(&str) -> Option<String>,
    deleted: &BTreeSet<String>,
    sources: &BTreeSet<String>,
    dots: Option<&Path>,
) -> Res<(Vec<Generated>, usize)> {
    let request = GroupRequest {
        order,
        legs: Legs::Fields(class.fields.clone()),
        empty_reason: Some("a plan class without a graph (the plan's own status says whether that is a proof)".into()),
        one_particle_irreducible: true,
    };
    let mut out = Vec::new();
    let mut checked = 0usize;
    let mut problem: Option<QualError> = None;
    for_each_graph(model, scheme, &request, &mut |g| {
        if problem.is_some() {
            return Ok(());
        }
        let step = || -> Res<Generated> {
            let parsed = dot::parse(&g.dot).map_err(|e| QualError::Layer(format!("{}: {e}", g.id)))?;
            let rules: BTreeSet<String> = parsed.nodes.iter().filter_map(|(_, a)| a.get("interaction").cloned()).collect();
            let is_deleted = rules.iter().any(|r| deleted.contains(r));
            let key = if is_deleted {
                None
            } else {
                let f = |r: &str| -> Result<String, GroupError> {
                    rename(r).ok_or_else(|| GroupError::Dot(format!("rule {r} not in the action's rule map")))
                };
                Some(pairing_key(&content_key(&parsed, direct, &f).map_err(|e| QualError::Layer(format!("{}: {e}", g.id)))?))
            };
            Ok(Generated { id: g.id.clone(), key, source: rules.iter().any(|r| sources.contains(r)), loops: g.loops })
        };
        match step() {
            Ok(x) => {
                if let Some(dir) = dots {
                    let p = dir.join(format!("{}.dot", g.id));
                    // the id's own normal form (`canonical_dot`: the generator writes the num_interface lists in the
                    // order in which the process first met the indices; everything else byte for byte)
                    match std::fs::read_to_string(&p) {
                        Ok(text) if crate::group_graphs::canonical_dot(&text) == crate::group_graphs::canonical_dot(&g.dot) => checked += 1,
                        Ok(_) => {
                            problem = Some(QualError::Layer(format!("DotNotTheGeneration: {} differs from the DOT the model generates for id {} beyond the order of its num_interface lists (refused)", p.display(), g.id)));
                        }
                        Err(e) => {
                            problem = Some(QualError::Layer(format!("DotMissing: {} ({e}): the model generates graph {} (refused)", p.display(), g.id)));
                        }
                    }
                }
                out.push(x);
            }
            Err(e) => problem = Some(e),
        }
        Ok(())
    })
    .map_err(|e| QualError::Layer(format!("class {}: generation: {e}", class.id)))?;
    if let Some(e) = problem {
        return Err(e);
    }
    if let Some(dir) = dots {
        let generated: BTreeSet<String> = out.iter().map(|g| format!("{}.dot", g.id)).collect();
        let mut extra = Vec::new();
        if dir.exists() {
            for e in std::fs::read_dir(dir).map_err(layer)? {
                let name = e.map_err(layer)?.file_name().to_string_lossy().into_owned();
                if name.ends_with(".dot") && !generated.contains(&name) {
                    extra.push(name);
                }
            }
        }
        if !extra.is_empty() {
            return Err(QualError::Layer(format!(
                "DotNotGenerated: class {}: {} DOT file(s) the model does not generate: {:?} (refused)",
                class.id,
                extra.len(),
                extra.iter().take(5).collect::<Vec<_>>()
            )));
        }
    }
    Ok((out, checked))
}

/// The inputs of one class's graph set.
pub struct GraphSetInputs<'a> {
    /// B\*'s model (FeynKit) and its generator scheme.
    pub bstar: (&'a Arc<feynkit_model::Model>, &'a Scheme),
    /// The direct method's model and its generator scheme.
    pub direct: (&'a Arc<feynkit_model::Model>, &'a Scheme),
    /// The action's rule map.
    pub map: &'a ActionRuleMap,
    /// The order.
    pub order: usize,
    /// B\*'s run directory of DOTs (`<dir>/<class>/<id>.dot`), when given: every file bound by regeneration.
    pub bstar_dots: Option<&'a Path>,
    /// The direct run's DOT directory, when given.
    pub direct_dots: Option<&'a Path>,
    /// B\*'s graph ids per class from the class records its pinned verdict binds, when given.
    pub bstar_record_ids: Option<&'a BTreeMap<String, BTreeSet<String>>>,
    /// The direct run's graph ids per class from its bound class records, when given.
    pub direct_record_ids: Option<&'a BTreeMap<String, BTreeSet<String>>>,
    /// B\*'s raw records per class (the census rule), when given.
    pub bstar_raw: Option<(&'a Path, &'a super::run::RunBinding)>,
}

/// The graph set of one plan class (module docs, items 2 to 4): both models' graphs generated and bound to the given
/// DOT directories and class records, paired one to one by the slot-aware key; the report and the pairing.
///
/// # Errors
///
/// Generation, binding and pairing refusals by name (`DotNotTheGeneration`, `DotMissing`, `DotNotGenerated`,
/// `IdsNotTheRecord`, `AmbiguousContent`).
pub fn graph_set_class(inp: &GraphSetInputs<'_>, class: &PlanClass) -> Res<(ClassPairing, Value)> {
    let map = inp.map;
    if !class.counted {
        // a class the plan proves empty by a derivation (its fields need not be generable): nothing to generate
        if class.status != "proved empty" {
            return Err(QualError::Layer(format!("PlanClassNotCounted: class {} has no graph count and status {} (refused)", class.id, class.status)));
        }
        // nothing of it on either side: no DOT file, no record id
        for (side, dots, ids) in [("B*", inp.bstar_dots, inp.bstar_record_ids), ("direct", inp.direct_dots, inp.direct_record_ids)] {
            if let Some(d) = dots.map(|d| d.join(&class.id))
                && std::fs::read_dir(&d).is_ok_and(|mut it| it.next().is_some())
            {
                return Err(QualError::Layer(format!("ProvedEmptyWithGraphs: class {} is proved empty and the {side} DOT directory {} holds files (refused)", class.id, d.display())));
            }
            if ids.and_then(|m| m.get(&class.id)).is_some_and(|s| !s.is_empty()) {
                return Err(QualError::Layer(format!("ProvedEmptyWithGraphs: class {} is proved empty and the {side} class records list graphs of it (refused)", class.id)));
            }
        }
        let pairing = ClassPairing { class: class.id.clone(), ..Default::default() };
        return Ok((pairing, json!({"class": class.id, "status": class.status, "ghost_number": class.ghost_number,
            "not_generated": "the plan proves the class empty by a derivation and counts no graph",
            "bstar_generated": 0, "direct_generated": 0, "pairs": 0, "ids_equal": 0, "source_pairs": 0, "flagged_pairs": null,
            "bstar_without_partner_deleted": 0, "deleted_by_loops": {}, "bstar_without_partner_not_deleted": [],
            "direct_without_partner": []})));
    }
    let sources: BTreeSet<String> = map.renames.keys().cloned().collect();
    let none = BTreeSet::new();
    let b_rename = |r: &str| map.renamed(r);
    let d_rename = |r: &str| -> Option<String> { Some(r.to_owned()) };
    let (bg, b_checked) = generate(
        inp.bstar.0, inp.bstar.1, class, inp.order, inp.direct.1, &b_rename, &map.deletions, &sources,
        inp.bstar_dots.map(|d| d.join(&class.id)).as_deref(),
    )?;
    let (dg, d_checked) = generate(
        inp.direct.0, inp.direct.1, class, inp.order, inp.direct.1, &d_rename, &none, &none,
        inp.direct_dots.map(|d| d.join(&class.id)).as_deref(),
    )?;
    for (side, generated_side, ids) in [("B*", &bg, inp.bstar_record_ids), ("direct", &dg, inp.direct_record_ids)] {
        if let Some(ids) = ids {
            let want = ids.get(&class.id).cloned().unwrap_or_default();
            let got: BTreeSet<String> = generated_side.iter().map(|g| g.id.clone()).collect();
            if want != got {
                return Err(QualError::Layer(format!(
                    "IdsNotTheRecord: class {}: the {side} model generates {} graphs, its bound class record lists {} ({} not in the record, {} not generated) (refused)",
                    class.id,
                    got.len(),
                    want.len(),
                    got.difference(&want).count(),
                    want.difference(&got).count()
                )));
            }
        }
    }
    let mut bkeys: BTreeMap<String, (String, bool, usize)> = BTreeMap::new();
    let mut pairing = ClassPairing { class: class.id.clone(), ..Default::default() };
    let mut deleted_by_loops: BTreeMap<String, u64> = BTreeMap::new();
    for g in &bg {
        match &g.key {
            None => {
                pairing.bstar_only.push(g.id.clone());
                *deleted_by_loops.entry(g.loops.to_string()).or_default() += 1;
            }
            Some(k) => {
                if let Some((other, _, _)) = bkeys.insert(k.clone(), (g.id.clone(), g.source, g.loops)) {
                    return Err(QualError::Layer(format!("AmbiguousContent: class {}: B* graphs {other} and {} have one slot-aware content (refused)", class.id, g.id)));
                }
            }
        }
    }
    let mut seen_d: BTreeSet<&String> = BTreeSet::new();
    for g in &dg {
        let k = g.key.as_ref().expect("a direct graph is never deleted");
        if !seen_d.insert(k) {
            return Err(QualError::Layer(format!("AmbiguousContent: class {}: two direct graphs have one slot-aware content (refused)", class.id)));
        }
        match bkeys.remove(k) {
            Some((b, source, _)) => {
                pairing.ids_equal += usize::from(b == g.id);
                pairing.pairs.push((b, g.id.clone(), source));
            }
            None => pairing.direct_only.push(g.id.clone()),
        }
    }
    let bstar_unpaired: Vec<String> = bkeys.values().map(|(b, _, _)| b.clone()).collect();
    pairing.pairs.sort();
    pairing.bstar_only.sort();
    pairing.direct_only.sort();
    // the flagged pairs (the census rule on B*'s raw records of the class)
    let mut flagged: Option<u64> = None;
    if let Some((run, binding)) = inp.bstar_raw
        && !pairing.pairs.is_empty()
    {
        let files = super::run::read_class_files(run, &class.id, binding)?;
        let mut n = 0;
        for (b, _, source) in &pairing.pairs {
            if *source {
                continue;
            }
            let raw = files.raw.get(b).ok_or_else(|| QualError::GraphWithoutData { class: class.id.clone(), side: "B* raw record".into(), id: b.clone() })?;
            n += u64::from(super::census_flagged(raw)?);
        }
        flagged = Some(n);
    }
    let report = json!({
        "class": class.id, "status": class.status, "ghost_number": class.ghost_number,
        "bstar_generated": bg.len(), "direct_generated": dg.len(),
        "dots_bound": {"bstar": inp.bstar_dots.map(|_| b_checked), "direct": inp.direct_dots.map(|_| d_checked)},
        "pairs": pairing.pairs.len(), "ids_equal": pairing.ids_equal,
        "source_pairs": pairing.pairs.iter().filter(|p| p.2).count(),
        "flagged_pairs": flagged,
        "bstar_without_partner_deleted": pairing.bstar_only.len(), "deleted_by_loops": deleted_by_loops,
        "bstar_without_partner_not_deleted": bstar_unpaired,
        "direct_without_partner": pairing.direct_only,
    });
    Ok((pairing, report))
}

/// The two-sided counts over the classes' reports (module docs, item 4).
#[derive(Clone, Debug, Default)]
pub struct GraphSetSummary {
    /// The class reports.
    pub classes: Vec<Value>,
}

impl GraphSetSummary {
    /// The summary: totals, the required zeros, `pass`.
    #[must_use]
    pub fn to_json(&self) -> Value {
        let n = |k: &str| -> u64 { self.classes.iter().map(|c| c[k].as_u64().unwrap_or(0)).sum() };
        let lists = |k: &str| -> Vec<Value> {
            self.classes
                .iter()
                .filter(|c| c[k].as_array().is_some_and(|a| !a.is_empty()))
                .map(|c| json!({"class": c["class"], "graphs": c[k]}))
                .collect()
        };
        let direct_only = lists("direct_without_partner");
        let bstar_unpaired = lists("bstar_without_partner_not_deleted");
        let flagged_known = self.classes.iter().all(|c| !c["flagged_pairs"].is_null() || c["pairs"].as_u64() == Some(0));
        let deleted: BTreeMap<String, Value> = self
            .classes
            .iter()
            .filter(|c| c["bstar_without_partner_deleted"].as_u64().unwrap_or(0) > 0)
            .map(|c| (c["class"].as_str().unwrap_or("?").to_owned(), c["deleted_by_loops"].clone()))
            .collect();
        json!({"schema": super::REPORT_SCHEMA, "kind": "graph_set", "classes": self.classes.len(),
               "totals": {"bstar_generated": n("bstar_generated"), "direct_generated": n("direct_generated"),
                          "pairs": n("pairs"), "ids_equal": n("ids_equal"), "source_pairs": n("source_pairs"),
                          "flagged_pairs": if flagged_known { json!(n("flagged_pairs")) } else { Value::Null },
                          "bstar_without_partner_deleted": n("bstar_without_partner_deleted"),
                          "bstar_without_partner_not_deleted": bstar_unpaired.iter().map(|c| c["graphs"].as_array().map_or(0, Vec::len)).sum::<usize>(),
                          "direct_without_partner": direct_only.iter().map(|c| c["graphs"].as_array().map_or(0, Vec::len)).sum::<usize>()},
               "deleted_by_class": deleted,
               "generated_classes": self.classes.iter().filter(|c| c["bstar_generated"].as_u64().unwrap_or(0) + c["direct_generated"].as_u64().unwrap_or(0) > 0)
                   .map(|c| c["class"].clone()).collect::<Vec<_>>(),
               // every ghost-one class with a graph on EITHER side (B*-only graphs need a report too)
               "ghost_one_classes": self.classes.iter().filter(|c| c["ghost_number"] == json!(1)
                       && c["bstar_generated"].as_u64().unwrap_or(0) + c["direct_generated"].as_u64().unwrap_or(0) > 0)
                   .map(|c| c["class"].clone()).collect::<Vec<_>>(),
               "direct_without_partner": direct_only, "bstar_without_partner_not_deleted": bstar_unpaired,
               "pass": direct_only.is_empty() && bstar_unpaired.is_empty() && flagged_known})
    }
}
