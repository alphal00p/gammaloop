//! What the bookkeeping asks to be PROVEN about the classes of a run instead of assumed.
//!
//! # 1. The dropped classes, in four kinds
//!
//! The port's enumeration ([`crate::orders::model_fit_classes`]) keeps a candidate leg class (a multiset of
//! external fields of ghost number `g` and `sum dim <= D_g`, [`crate::classes::candidate_classes`]) when
//! some local monomial with exactly its fields is non-zero, Lorentz invariant and rigidly invariant (a JOINT
//! count over Lorentz structure, group structure and the graded symmetry of identical legs; with the
//! global-U(1) and flavour rules). A candidate it does not keep is DROPPED, and here every dropped class is
//! LISTED with what drops it, so that the drop is a record and not an absence:
//!
//! - **(i-a) `no_invariant_non_abelian`**: some NON-ABELIAN factor admits no invariant tensor on the legs
//!   ([`crate::classes::invariant_counts`]: `invariant_trace` with every leg at cycle length 1). Every network
//!   of every graph contracts to zero: rung Z's computed zero (`rigid_zero_classes.jsonl`) runs on these and
//!   only these. When a declared grading also forbids the class, no graph can exist (recorded with the proof;
//!   nothing to contract).
//! - **(i-b) `charge_only`**: every non-abelian factor admits an invariant, only a U(1) charge does not sum
//!   to zero: nothing contracts, so the statement is that NO GRAPH CAN EXIST, proved by the charge route on
//!   the model's declared gradings ([`grading_route`]); a class of this kind with a graph is refused by name
//!   (a finding).
//! - **(ii) `joint_count`**: every factor admits an invariant and the joint count is zero: listed with the
//!   count per degree in the momenta (`structure_counts`, full Dirac legs) and per split
//!   (`split_structure_counts`, four-dimensional and hatted, per sterile variant), all zero. NO network zero
//!   is claimed.
//! - **`grading`**: every gauge factor admits an invariant, and the global symmetry that is not a gauge factor
//!   (lepton or baryon number; the port's `flavour_symmetric` on its two-generation copy) drops it: handled as
//!   (i-b), no graph can exist, proved by the charge route on the declared gradings, listed with the grading
//!   that drops it.
//!
//! The classification CROSS-CHECKS the enumeration: every dropped class must have zero joint counts (the
//! character count and the invariant dimension are two routes); anything else is refused by name
//! (`inconsistent_with_enumeration`), never listed.
//!
//! # 2. The class-list equality
//!
//! The multiplet class list equals the component enumeration collapsed onto multiplets: the classes of the
//! multiplet plan against the run's COMPONENT plan (`gamma5-twoloop-plan/2`, its file), each component group's
//! tuple collapsed particle by particle onto its multiplet (`multiplet.name` of the component model,
//! cross-checked with the field of its reverse map) and equal to the group's own class; classes refused before
//! generation included. A difference is refused, naming every class on one side only
//! ([`class_list_equality`]).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use crate::classes::{
    HATTED_RANK, Q, candidate_classes, dimension_bound, flavour_admissible, flavour_symmetric,
    invariant_counts, split_structure_counts, sterile_variants, structure_counts,
};
use crate::group_plan::plan3::PLAN3_FORMAT;
use crate::group_plan::vertex_cut::VertexCut;
use crate::spec::Model;

/// The schema of a line of `dropped_classes.jsonl`.
pub const DROPPED_SCHEMA: &str = "gamma5.multiplet.dropped_class/1";

/// Why the enumeration drops a candidate class (module docs, 1).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum DropCase {
    /// (i-a): some non-abelian factor admits no invariant tensor on the legs (rung Z's contraction).
    NonAbelianNoInvariant,
    /// (i-b): every non-abelian factor admits one; only a U(1) charge does not sum to zero (no graph can exist).
    ChargeOnly,
    /// (ii): every factor admits one; the joint count is zero.
    JointCount,
    /// A global grading that is not a gauge factor (lepton, baryon number) drops it (no graph can exist).
    Grading,
}

impl DropCase {
    /// The name in the files.
    pub fn as_str(self) -> &'static str {
        match self {
            DropCase::NonAbelianNoInvariant => "i_a_no_invariant_non_abelian",
            DropCase::ChargeOnly => "i_b_charge_only",
            DropCase::JointCount => "ii_joint_count",
            DropCase::Grading => "grading",
        }
    }

    /// Whether no graph may exist (a graph is a finding).
    pub fn no_graph_required(self) -> bool {
        matches!(self, DropCase::ChargeOnly | DropCase::Grading)
    }
}

/// A dropped candidate class with what drops it.
#[derive(Clone, Debug, PartialEq)]
pub struct DroppedClass {
    /// The ghost number.
    pub ghost_number: i32,
    /// The legs (canonical order).
    pub fields: Vec<String>,
    /// `sum dim`.
    pub dimension: Q,
    /// `D_g`.
    pub bound: Q,
    /// `floor(D_g - sum dim)`.
    pub max_degree: i128,
    /// Per factor, the dimension of the invariant tensors on the legs.
    pub invariants: Vec<(String, i128)>,
    /// The abelian factors of the model.
    pub abelian: BTreeSet<String>,
    /// The kind.
    pub case: DropCase,
    /// `flavour_admissible`.
    pub flavour_admissible: bool,
    /// `flavour_symmetric`.
    pub flavour_symmetric: bool,
    /// `structure_counts` (full Dirac legs) per degree `0..=max_degree` (`None` when not flavour admissible).
    pub full_dirac: Option<Vec<u64>>,
    /// Per sterile variant (the first one empty), `split_structure_counts` per degree (`None` when the
    /// all-order enumeration does not count the class: not U(1) neutral or not flavour symmetric).
    pub split: Option<Vec<(Vec<String>, Vec<(u64, u64)>)>>,
    /// On a model file ([`with_model_proofs`]): the tuple of particles (`None` before, or when a field has
    /// no single particle).
    pub tuple: Option<Vec<String>>,
    /// On a model file: the proof that no graph exists (declared grading, else the charge route of
    /// `empty_groups`), or `None`.
    pub no_graph: Option<Value>,
    /// On a model file: why no proof could be made, for a kind that requires one (a finding).
    pub no_graph_refusal: Option<String>,
}

impl DroppedClass {
    /// The factors without an invariant.
    pub fn zero_factors(&self) -> Vec<String> {
        self.invariants
            .iter()
            .filter(|(_, n)| *n == 0)
            .map(|(f, _)| f.clone())
            .collect()
    }

    /// Whether the abelian charges sum to zero.
    pub fn u1_neutral(&self) -> bool {
        self.invariants
            .iter()
            .filter(|(f, _)| self.abelian.contains(f))
            .all(|(_, n)| *n > 0)
    }

    /// The line of `dropped_classes.jsonl`.
    pub fn to_json(&self) -> Value {
        let statement = match self.case {
            DropCase::NonAbelianNoInvariant => format!(
                "(i-a): no invariant tensor of the non-abelian factor(s) {} on the legs: every network of every graph contracts to zero (rung Z){}",
                self.zero_factors()
                    .iter()
                    .filter(|f| !self.abelian.contains(*f))
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", "),
                if self.no_graph.is_some() { "; a declared grading also forbids every graph" } else { "" }
            ),
            DropCase::ChargeOnly => format!(
                "(i-b): only the U(1) charge(s) {} do not sum to zero: no graph can exist (charge route); a graph is a finding",
                self.zero_factors().join(", ")
            ),
            DropCase::JointCount => "(ii): every factor admits an invariant; the joint count (Lorentz x group x graded symmetry) is zero at every degree and split; no network zero is claimed".to_owned(),
            DropCase::Grading => "a global grading that is not a gauge factor drops it (flavour_symmetric false on the two-generation copy): no graph can exist (charge route on the declared gradings); a graph is a finding".to_owned(),
        };
        json!({
            "schema": DROPPED_SCHEMA,
            "ghost_number": self.ghost_number,
            "class": self.fields.join(" "),
            "fields": self.fields,
            "n_legs": self.fields.len(),
            "dimension": self.dimension.to_string(),
            "bound": self.bound.to_string(),
            "max_degree": self.max_degree,
            "kind": self.case.as_str(),
            "invariants": self.invariants.iter().map(|(f, n)| (f.clone(), json!(n))).collect::<serde_json::Map<_, _>>(),
            "zero_factors": self.zero_factors(),
            "u1_neutral": self.u1_neutral(),
            "flavour_admissible": self.flavour_admissible,
            "flavour_symmetric": self.flavour_symmetric,
            "full_dirac_counts_per_degree": self.full_dirac,
            "split_counts_per_degree": self.split.as_ref().map(|s| s.iter().map(|(v, c)| json!({
                "sterile": v, "four_dimensional_and_hatted": c.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>(),
            })).collect::<Vec<_>>()),
            "tuple": self.tuple,
            "no_graph_proof": self.no_graph,
            "no_graph_refusal": self.no_graph_refusal,
            "rung_z_contraction": self.case == DropCase::NonAbelianNoInvariant && self.no_graph.is_none(),
            "statement": statement,
        })
    }
}

/// Classifies ONE candidate class that the enumeration does not keep (module docs, 1), cross-checking it.
///
/// # Errors
///
/// `inconsistent_with_enumeration`: a count is non-zero although the class would then be kept (or the
/// invariant dimension and the character count disagree); the counters' errors.
pub fn classify(
    model: &Model,
    ghost: i32,
    fields: &[String],
    dimension: Q,
) -> Result<DroppedClass, String> {
    let e = |x: crate::classes::ClassError| format!("{}: {x}", fields.join(" "));
    let bound = dimension_bound(model, ghost).map_err(e)?;
    let max_degree = (bound - dimension).floor();
    let invariants = invariant_counts(model, fields).map_err(e)?;
    let abelian: BTreeSet<String> = model
        .group()
        .factors()
        .iter()
        .filter(|f| f.is_abelian())
        .map(|f| f.name().to_owned())
        .collect();
    let u1_neutral = invariants
        .iter()
        .filter(|(f, _)| abelian.contains(f))
        .all(|(_, n)| *n > 0);
    let fa = flavour_admissible(model, fields);
    let fs = flavour_symmetric(model, fields).map_err(e)?;
    let full_dirac = if fa {
        Some(structure_counts(model, fields, max_degree, false).map_err(e)?)
    } else {
        None
    };
    let split = if u1_neutral && fs {
        let mut variants = vec![Vec::new()];
        if ghost == 1 {
            variants.extend(sterile_variants(model, fields));
        }
        let mut out = Vec::new();
        for v in variants {
            out.push((
                v.clone(),
                split_structure_counts(model, fields, max_degree, &v, HATTED_RANK).map_err(e)?,
            ));
        }
        Some(out)
    } else {
        None
    };
    let any_full = full_dirac
        .as_ref()
        .is_some_and(|c| c.iter().any(|x| *x > 0));
    let any_split = split
        .as_ref()
        .is_some_and(|s| s.iter().any(|(_, c)| c.iter().any(|(a, b)| a + b > 0)));
    if any_full || any_split {
        return Err(format!(
            "inconsistent_with_enumeration: {} (ghost number {ghost}): a count is non-zero, so the enumeration should keep the class; invariants {invariants:?}, full Dirac counts {full_dirac:?}, split counts {split:?}",
            fields.join(" ")
        ));
    }
    let case = if invariants
        .iter()
        .any(|(f, n)| *n == 0 && !abelian.contains(f))
    {
        DropCase::NonAbelianNoInvariant
    } else if !u1_neutral {
        DropCase::ChargeOnly
    } else if fa && fs {
        DropCase::JointCount
    } else {
        DropCase::Grading
    };
    Ok(DroppedClass {
        ghost_number: ghost,
        fields: fields.to_vec(),
        dimension,
        bound,
        max_degree,
        invariants,
        abelian,
        case,
        flavour_admissible: fa,
        flavour_symmetric: fs,
        full_dirac,
        split,
        tuple: None,
        no_graph: None,
        no_graph_refusal: None,
    })
}

/// Every dropped candidate class of ghost number `ghost` (module docs, 1), in candidate order, and the
/// number of candidates.
///
/// # Errors
///
/// The enumeration's or the counters' errors, and [`classify`]'s refusals (all of them, by class).
pub fn dropped_classes(model: &Model, ghost: i32) -> Result<(Vec<DroppedClass>, usize), String> {
    let kept: BTreeSet<Vec<String>> = crate::orders::model_fit_classes(model, ghost)
        .map_err(|e| format!("the port's enumeration (ghost number {ghost}): {e}"))?
        .into_iter()
        .collect();
    let candidates = candidate_classes(model, ghost).map_err(|e| e.to_string())?;
    let all: BTreeSet<Vec<String>> = candidates.iter().map(|(c, _)| c.clone()).collect();
    let outside: Vec<String> = kept
        .iter()
        .filter(|c| !all.contains(*c))
        .map(|c| c.join(" "))
        .collect();
    if !outside.is_empty() {
        return Err(format!(
            "the enumeration keeps classes that are not candidates (ghost number {ghost}): {outside:?}"
        ));
    }
    let mut out = Vec::new();
    let mut refused = Vec::new();
    for (fields, dim) in &candidates {
        if kept.contains(fields) {
            continue;
        }
        match classify(model, ghost, fields, *dim) {
            Ok(d) => out.push(d),
            Err(e) => refused.push(e),
        }
    }
    if !refused.is_empty() {
        return Err(format!(
            "{} dropped classes refused: {}",
            refused.len(),
            refused.join("; ")
        ));
    }
    Ok((out, candidates.len()))
}

/// The charge route on the model's DECLARED gradings: the first grading of the block whose charges on
/// `tuple` do not sum to zero (modulo its modulus), each grading first RE-CHECKED to be conserved by
/// every vertex rule of the model file (the validator's reading of a charge: written, else minus the
/// partner's, else zero). Then no graph has these external particles. `None` when every grading sums to
/// zero on the tuple.
///
/// # Errors
///
/// A grading that some rule does not conserve (the route cannot be used; named).
pub fn grading_route(
    block: &crate::index_model::IndexModel,
    rules: &crate::empty_groups::RuleSet,
    tuple: &[String],
) -> Result<Option<Value>, String> {
    use symbolica::domains::rational::Rational;
    for g in &block.gradings {
        let charge = |p: &str| -> Rational {
            if let Some(q) = g.charges.get(p) {
                return q.clone();
            }
            rules
                .anti
                .get(p)
                .and_then(|a| g.charges.get(a))
                .map_or_else(Rational::zero, |q| -q.clone())
        };
        for (name, ps) in &rules.rules {
            let mut s = Rational::zero();
            for p in ps {
                s = &s + &charge(p);
            }
            if !crate::index_model::validate::mod_eq(&s, &Rational::zero(), g.modulus) {
                return Err(format!(
                    "grading {}: rule {name} does not conserve it (sum {s}): the route is not available",
                    g.name
                ));
            }
        }
        let mut s = Rational::zero();
        let mut per_leg = Vec::new();
        for p in tuple {
            let q = charge(p);
            per_leg.push(json!([p, q.to_string()]));
            s = &s + &q;
        }
        if !crate::index_model::validate::mod_eq(&s, &Rational::zero(), g.modulus) {
            return Ok(Some(json!({
                "route": "declared-grading",
                "grading": g.name,
                "modulus": g.modulus,
                "charges_of_the_legs": per_leg,
                "sum": s.to_string(),
                "rules_checked": rules.rules.len(),
                "statement": format!(
                    "every vertex rule of the model conserves the declared grading {} (re-checked on all {} rules); the external particles carry {} != 0: no graph exists",
                    g.name, rules.rules.len(), s
                ),
            })));
        }
    }
    Ok(None)
}

/// The proofs on a model file (format 2 with the block): per dropped class its tuple (the ONE particle of
/// each field, the reverse map) and, for every kind, the declared-grading route ([`grading_route`]); for
/// the kinds that require no graph (i-b, grading) without it, the charge route of
/// [`crate::empty_groups::conserved_charge`] at `order`; still none: `no_graph_refusal` (a finding).
///
/// # Errors
///
/// A grading not conserved by the model's rules; the charge route's errors.
pub fn with_model_proofs(
    dropped: &mut [DroppedClass],
    port: &Model,
    scheme: &crate::group_graphs::Scheme,
    rules: &crate::empty_groups::RuleSet,
    block: &crate::index_model::IndexModel,
    order: usize,
) -> Result<(), String> {
    for d in dropped.iter_mut() {
        let mut tuple = Vec::new();
        let mut missing = None;
        for f in &d.fields {
            let ps: Vec<&String> = scheme
                .particles
                .iter()
                .filter(|(_, p)| p.field.as_deref() == Some(f.as_str()))
                .map(|(n, _)| n)
                .collect();
            match ps.as_slice() {
                [p] => tuple.push((*p).clone()),
                other => {
                    missing = Some(format!(
                        "the field {f} is written by {} particles",
                        other.len()
                    ));
                    break;
                }
            }
        }
        if let Some(m) = missing {
            // a field no particle writes: no graph can carry the leg; the zero-by-structure route decides
            // whether that is so by the theory (a source of a field with a zero BRST image), else a finding
            let ctx = crate::group_plan::plan3::ProofContext {
                port,
                scheme,
                rules,
                cycle: None,
            };
            match crate::group_plan::plan3::structure_route(&ctx, &d.fields) {
                Ok(p) => d.no_graph = Some(p),
                Err(e) => {
                    if d.case.no_graph_required() || d.case == DropCase::NonAbelianNoInvariant {
                        d.no_graph_refusal = Some(format!("{m}; {e}"));
                    }
                }
            }
            continue;
        }
        d.no_graph = grading_route(block, rules, &tuple)?;
        if d.no_graph.is_none() && d.case.no_graph_required() {
            match crate::empty_groups::conserved_charge(
                rules,
                scheme,
                order,
                i64::from(d.ghost_number),
                &tuple,
            )? {
                Some(p) => d.no_graph = Some(json!({"route": p.route(), "proof": p.to_json()})),
                None => {
                    d.no_graph_refusal = Some(
                        "no declared grading and no conserved charge of the admissible rules forbids the class: a graph may exist (a finding)"
                            .into(),
                    )
                }
            }
        }
        d.tuple = Some(tuple);
    }
    Ok(())
}

/// The summary of the dropped classes of a model (per ghost number and kind), with the candidates and the
/// kept classes counted.
pub fn dropped_summary(per_ghost: &[(i32, usize, usize, Vec<DroppedClass>)]) -> Value {
    let mut by = serde_json::Map::new();
    for (g, candidates, kept, d) in per_ghost {
        let n = |c: DropCase| d.iter().filter(|x| x.case == c).count();
        let tally = |pred: &dyn Fn(&DroppedClass) -> bool| -> BTreeMap<String, usize> {
            d.iter()
                .filter(|x| pred(x))
                .fold(BTreeMap::new(), |mut m, x| {
                    *m.entry(x.fields.len().to_string()).or_default() += 1;
                    m
                })
        };
        let ia = DropCase::NonAbelianNoInvariant;
        by.insert(
            g.to_string(),
            json!({
                "candidates": candidates, "kept": kept, "dropped": d.len(),
                "i_a_no_invariant_non_abelian": n(ia),
                "i_a_by_zero_factors": d.iter().filter(|x| x.case == ia).fold(BTreeMap::<String, usize>::new(), |mut m, x| {
                    *m.entry(x.zero_factors().join("+")).or_default() += 1;
                    m
                }),
                "i_a_by_legs": tally(&|x| x.case == ia),
                "i_a_no_graph_by_a_grading_by_legs": tally(&|x| x.case == ia && x.no_graph.is_some()),
                "i_a_contraction_needed_by_legs": tally(&|x| x.case == ia && x.no_graph.is_none()),
                "i_b_charge_only": n(DropCase::ChargeOnly),
                "ii_joint_count": n(DropCase::JointCount),
                "ii_classes": d.iter().filter(|x| x.case == DropCase::JointCount).map(|x| x.fields.join(" ")).collect::<Vec<_>>(),
                "grading": n(DropCase::Grading),
                "grading_by_name": d.iter().filter(|x| x.case == DropCase::Grading).fold(BTreeMap::<String, usize>::new(), |mut m, x| {
                    *m.entry(x.no_graph.as_ref().and_then(|p| p["grading"].as_str()).unwrap_or("none").to_owned()).or_default() += 1;
                    m
                }),
                "refused_no_graph_proof": d.iter().filter(|x| x.no_graph_refusal.is_some()).map(|x| x.fields.join(" ")).collect::<Vec<_>>(),
                "no_graph_required_and_proved": d.iter().filter(|x| x.case.no_graph_required() && x.no_graph.is_some()).count(),
                "no_graph_required_and_NOT_proved": d.iter().filter(|x| x.case.no_graph_required() && x.no_graph.is_none()).map(|x| x.fields.join(" ")).collect::<Vec<_>>(),
            }),
        );
    }
    json!({"schema": "gamma5.multiplet.dropped_summary/2", "by_ghost_number": by,
           "rule": "candidates = feynkit_renorm::classes::candidate_classes; kept = feynkit_renorm::orders::model_fit_classes; dropped = candidates - kept, each classified by feynkit_renorm::class_proofs::classify (kinds i-a, i-b, ii, grading); on a model file the no-graph proofs of with_model_proofs"})
}

// ------------------------------------------------------------------------------------------ class-list equality

/// The classes of a component plan (`gamma5-twoloop-plan/1` or `/2`) collapsed onto multiplets: per group,
/// each leg's particle mapped to its `multiplet.name` in the component model (cross-checked with its
/// reverse map's field) must give the group's own class; a group refused before generation (no legs)
/// contributes its class as written. Returns (ghost number, class fields sorted) -> number of groups.
///
/// # Errors
///
/// Not a component plan of this model, a particle without multiplet or reverse-map field or with two that
/// differ, a group whose collapsed tuple is not its class, a class at two ghost numbers.
pub fn collapse_component_plan(
    plan: &Value,
    component_model_text: &str,
) -> Result<BTreeMap<(i32, Vec<String>), usize>, String> {
    let format = plan["format"].as_str().unwrap_or_default();
    if !["gamma5-twoloop-plan/1", "gamma5-twoloop-plan/2"].contains(&format) {
        return Err(format!("the component plan has format {format:?}"));
    }
    let sha = crate::group_graphs::sha256_hex(component_model_text.as_bytes());
    if plan["model"]["sha256"].as_str() != Some(sha.as_str()) {
        return Err(format!(
            "the component plan was made with the model {}, the component model given is {sha}",
            plan["model"]["sha256"]
        ));
    }
    let model: Value =
        serde_json::from_str(component_model_text).map_err(|e| format!("component model: {e}"))?;
    let mut multiplet: BTreeMap<String, String> = BTreeMap::new();
    for p in model["particles"]
        .as_array()
        .ok_or("component model: no particles")?
    {
        let n = p["name"]
            .as_str()
            .ok_or("component model: a particle without name")?;
        let m = p["multiplet"]["name"]
            .as_str()
            .ok_or_else(|| format!("particle {n}: no multiplet.name"))?;
        let f = model["extensions"]["hepkit_renorm"]["reverse_map"]["particles"][n]["field"]
            .as_str()
            .ok_or_else(|| format!("particle {n}: no reverse-map field"))?;
        if m != f {
            return Err(format!(
                "particle {n}: multiplet.name {m:?} and reverse-map field {f:?} differ"
            ));
        }
        multiplet.insert(n.to_owned(), m.to_owned());
    }
    let mut out: BTreeMap<(i32, Vec<String>), usize> = BTreeMap::new();
    let mut ghost_of: BTreeMap<Vec<String>, i32> = BTreeMap::new();
    for g in plan["groups"]
        .as_array()
        .ok_or("the component plan has no groups")?
    {
        let id = g["id"].as_str().unwrap_or_default();
        let mut class: Vec<String> = g["class_id"]
            .as_str()
            .ok_or_else(|| format!("group {id}: no class_id"))?
            .split_whitespace()
            .map(str::to_owned)
            .collect();
        class.sort();
        let ghost = g["ghost_number"]
            .as_i64()
            .and_then(|x| i32::try_from(x).ok())
            .ok_or_else(|| format!("group {id}: no ghost_number"))?;
        let legs = g["legs"]
            .as_array()
            .ok_or_else(|| format!("group {id}: no legs"))?;
        if !legs.is_empty() {
            let mut collapsed: Vec<String> = legs
                .iter()
                .map(|l| {
                    let p = l["particle"]
                        .as_str()
                        .ok_or_else(|| format!("group {id}: a leg without particle"))?;
                    multiplet.get(p).cloned().ok_or_else(|| {
                        format!("group {id}: particle {p} is not in the component model")
                    })
                })
                .collect::<Result<_, _>>()?;
            collapsed.sort();
            if collapsed != class {
                return Err(format!(
                    "group {id}: its tuple collapses onto {collapsed:?}, its class is {class:?}"
                ));
            }
        }
        if let Some(g0) = ghost_of.insert(class.clone(), ghost)
            && g0 != ghost
        {
            return Err(format!("class {class:?} at ghost numbers {g0} and {ghost}"));
        }
        *out.entry((ghost, class)).or_default() += 1;
    }
    Ok(out)
}

/// The class-list equality (module docs, 2): `multiplet` (ghost number, class fields) against the collapsed
/// component plan. Returns the record.
///
/// # Errors
///
/// The record of the difference (every class on one side only, by ghost number), or the collapse's refusal.
pub fn class_list_equality(
    multiplet: &[(i32, Vec<String>)],
    multiplet_source: &str,
    component_plan: &Value,
    component_model_text: &str,
) -> Result<Value, String> {
    let collapsed = collapse_component_plan(component_plan, component_model_text)?;
    let c: BTreeSet<(i32, Vec<String>)> = collapsed.keys().cloned().collect();
    let mut m: BTreeSet<(i32, Vec<String>)> = BTreeSet::new();
    for (g, f) in multiplet {
        let mut s = f.clone();
        s.sort();
        if !m.insert((*g, s.clone())) {
            return Err(format!("the multiplet list holds {s:?} twice"));
        }
    }
    let name = |x: &(i32, Vec<String>)| format!("g{} {}", x.0, x.1.join(" "));
    let only_m: Vec<String> = m.difference(&c).map(name).collect();
    let only_c: Vec<String> = c.difference(&m).map(name).collect();
    let record = json!({
        "schema": "gamma5.multiplet.class_list_equality/1",
        "multiplet_source": multiplet_source,
        "component_plan": {"format": component_plan["format"], "model_sha256": component_plan["model"]["sha256"],
                           "groups": component_plan["groups"].as_array().map_or(0, Vec::len)},
        "multiplet_classes": m.len(),
        "component_classes_collapsed": c.len(),
        "only_multiplet": only_m,
        "only_component": only_c,
        "equal": only_m.is_empty() && only_c.is_empty(),
        "rule": "the multiplet class list equals the component enumeration collapsed onto multiplets: every component group's tuple collapsed by multiplet.name (= its reverse-map field) is its own class; classes compared as (ghost number, sorted fields), refused-before-generation classes included",
    });
    if record["equal"] == true {
        Ok(record)
    } else {
        Err(format!("class-list equality FAILS: {record}"))
    }
}

/// The multiplet class list of a `/2` plan of a model in the multiplet formulation (one tuple per class,
/// orbit of size one; for the counting model, before a `/3` plan exists).
///
/// # Errors
///
/// A plan with a vertex cut; a plan `/3`, which has a reader of its own; a class with more than one group (not the
/// multiplet formulation).
pub fn classes_of_multiplet_plan2(plan: &Value) -> Result<Vec<(i32, Vec<String>)>, String> {
    VertexCut::read_stamp(plan)?.require_uncut("the plan")?;
    if plan["format"] == PLAN3_FORMAT {
        return Err(format!("a {PLAN3_FORMAT} plan where a plan /2 is read (refused)"));
    }
    let mut seen: BTreeMap<(i32, Vec<String>), usize> = BTreeMap::new();
    for g in plan["groups"].as_array().ok_or("the plan has no groups")? {
        let class: Vec<String> = g["class_id"]
            .as_str()
            .ok_or("a group without class_id")?
            .split_whitespace()
            .map(str::to_owned)
            .collect();
        let ghost = g["ghost_number"]
            .as_i64()
            .and_then(|x| i32::try_from(x).ok())
            .ok_or("a group without ghost_number")?;
        *seen.entry((ghost, class)).or_default() += 1;
    }
    let many: Vec<String> = seen
        .iter()
        .filter(|(_, n)| **n > 1)
        .map(|((_, c), n)| format!("{} ({n} groups)", c.join(" ")))
        .collect();
    if !many.is_empty() {
        return Err(format!("not a plan of the multiplet formulation: {many:?}"));
    }
    Ok(seen.into_keys().collect())
}

// ------------------------------------------------------------------------------------------ classes without a graph

/// The planted control of a proof that a class has no graph: a copy of the rules with ONE planted rule that
/// gives the class a one-loop graph (the class's particles and a propagating particle with its antiparticle
/// on one vertex: a tadpole; an admissible rule's role, loop order and bookkeeping copied), or, for a class
/// without particles, a planted particle of each source field and a rule carrying it. Returns the planted
/// scheme, rules and the planted rule's name.
///
/// # Errors
///
/// No propagating particle or no admissible rule to copy.
pub fn planted_rule(
    scheme: &crate::group_graphs::Scheme,
    rules: &crate::empty_groups::RuleSet,
    order: usize,
    class: &crate::group_plan::plan3::Plan3Class,
) -> Result<
    (
        crate::group_graphs::Scheme,
        crate::empty_groups::RuleSet,
        String,
    ),
    String,
> {
    let ghost = i64::from(class.ghost_number);
    let info = scheme
        .rules
        .keys()
        .find(|r| crate::empty_groups::admissible(scheme, r, order, ghost))
        .and_then(|r| scheme.rules.get(r))
        .cloned()
        .ok_or("no admissible rule to copy")?;
    let x = rules
        .propagates
        .iter()
        .find(|(p, on)| **on && rules.pdg.get(*p).is_some_and(|c| *c > 0))
        .map(|(p, _)| p.clone())
        .ok_or("no propagating particle")?;
    let (mut s, mut r) = (scheme.clone(), rules.clone());
    let mut legs = class.tuple();
    if legs.is_empty() {
        for f in &class.class_fields {
            let p = format!("PLANTED_{f}");
            s.particles.insert(
                p.clone(),
                crate::group_graphs::ParticleInfo {
                    pdg: 9_999_999,
                    antiname: p.clone(),
                    ghost: 0,
                    field: Some(f.clone()),
                },
            );
            r.anti.insert(p.clone(), p.clone());
            r.pdg.insert(p.clone(), 9_999_999);
            r.propagates.insert(p.clone(), false);
            legs.push(p);
        }
    }
    legs.push(x.clone());
    legs.push(rules.anti[&x].clone());
    let name = "PLANTED_tadpole".to_owned();
    s.rules.insert(name.clone(), info);
    r.rules.insert(name.clone(), legs);
    Ok((s, r, name))
}

/// The classes of a plan (a `/2` plan of a model in the multiplet formulation: one group per class) that
/// have NO graph or are refused before generation, each decided by the routes of a `/3` plan
/// ([`crate::group_plan::plan3::empty_proof`]: routes 1 and 2 on this model, then zero by structure; never
/// rigid SU(2)) and each WITH its planted control run ([`planted_rule`]: the proof must be lost). One record
/// per class.
///
/// # Errors
///
/// Not such a plan; a planted control that does not fire (named).
pub fn empty_class_proofs(
    ctx: &crate::group_plan::plan3::ProofContext,
    plan: &Value,
) -> Result<Vec<Value>, String> {
    use crate::group_plan::plan3::{Plan3Class, PlanLeg, ProofContext, empty_proof};
    let order = plan["order"]
        .as_u64()
        .and_then(|o| usize::try_from(o).ok())
        .ok_or("the plan has no order")?;
    if plan["model"]["sha256"].as_str() != Some(ctx.scheme.model_sha256.as_str()) {
        return Err(format!(
            "the plan was made with the model {}, the proofs run on {}",
            plan["model"]["sha256"], ctx.scheme.model_sha256
        ));
    }
    let mut out = Vec::new();
    let mut not_fired = Vec::new();
    for g in plan["groups"].as_array().ok_or("the plan has no groups")? {
        let total = g["graphs"]["total"].as_u64();
        let legs = g["legs"].as_array().cloned().unwrap_or_default();
        let empty = total == Some(0) || legs.is_empty();
        if !empty {
            continue;
        }
        let class_fields: Vec<String> = g["class_id"]
            .as_str()
            .unwrap_or_default()
            .split_whitespace()
            .map(str::to_owned)
            .collect();
        let c = Plan3Class {
            id: class_fields.join("_"),
            ghost_number: g["ghost_number"]
                .as_i64()
                .and_then(|x| i32::try_from(x).ok())
                .ok_or("ghost_number")?,
            field_kinds: BTreeMap::new(),
            stage: None,
            legs: legs
                .iter()
                .enumerate()
                .map(|(k, l)| PlanLeg {
                    leg: u32::try_from(k + 1).unwrap_or(u32::MAX),
                    field: l["field"].as_str().unwrap_or_default().to_owned(),
                    particle: l["particle"].as_str().unwrap_or_default().to_owned(),
                    antiparticle: l["antiparticle"].as_bool().unwrap_or(false),
                    slots: Vec::new(),
                })
                .collect(),
            class_fields,
            graphs: None,
            basis: None,
            status: None,
            proof: None,
            refusal: None,
            before: None,
        };
        let decided = empty_proof(ctx, order, VertexCut::Uncut, &c);
        let control = match &decided {
            Err(_) => json!(null),
            Ok(_) => {
                let (s, r, name) = planted_rule(ctx.scheme, ctx.rules, order, &c)?;
                let planted = ProofContext {
                    port: ctx.port,
                    scheme: &s,
                    rules: &r,
                    cycle: None,
                };
                match empty_proof(&planted, order, VertexCut::Uncut, &c) {
                    Err(e) => {
                        json!({"planted_rule": name, "particles": r.rules[&name], "fired": true, "proof_lost": e})
                    }
                    Ok(p) => {
                        not_fired.push(c.id.clone());
                        json!({"planted_rule": name, "particles": r.rules[&name], "fired": false, "still_proved": p})
                    }
                }
            }
        };
        out.push(json!({
            "schema": "gamma5.multiplet.empty_class/1",
            "class": c.class_id(), "ghost_number": c.ghost_number, "tuple": c.tuple(),
            "graphs_total": total, "refused_before_generation": legs.is_empty(),
            "no_graphs_reason": g["no_graphs_reason"],
            "status": if decided.is_ok() { "proved empty" } else { "refused" },
            "proof": decided.as_ref().ok(), "refusal": decided.as_ref().err(),
            "planted_control": control,
        }));
    }
    if !not_fired.is_empty() {
        return Err(format!(
            "the planted control did not fire for {not_fired:?}"
        ));
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ rung Z

/// The schema of a line of `rigid_zero_classes.jsonl`.
pub const RIGID_ZERO_SCHEMA: &str = "gamma5.multiplet.rigid_zero_class/1";

/// The results of rung Z for one class of kind (i-a).
pub const RIGID_ZERO_RESULTS: &[&str] = &[
    "zero",
    "no_graph",
    "no_graph_generated",
    "not_zero",
    "refused",
];

/// One line of `rigid_zero_classes.jsonl`: a class of kind (i-a) at one order, with the numbers of graphs and of
/// decorations contracted and the result (`zero`: every decoration's network contracts exactly to zero, read from
/// the DOT-only mode's `class_bases.jsonl` line of the class; `no_graph`: no graph exists, with its proof;
/// `not_zero`: a decoration whose contraction is not zero, a FINDING; `refused`: by name).
#[derive(Clone, Debug, PartialEq)]
pub struct RigidZeroLine {
    /// The class (fields joined by a space).
    pub class: String,
    /// The ghost number.
    pub ghost_number: i64,
    /// The order of the graphs.
    pub order: u64,
    /// The non-abelian factors without an invariant tensor.
    pub zero_factors: Vec<String>,
    /// The result (one of [`RIGID_ZERO_RESULTS`]).
    pub result: String,
    /// Graphs contracted.
    pub graphs: u64,
    /// Decorations contracted.
    pub decorations: u64,
    /// Decorations whose coordinates are all zero (on the empty basis: whose network evaluates to zero).
    pub computed_zero_decorations: u64,
    /// The proof of `no_graph`.
    pub proof: Option<Value>,
    /// The refusal or the finding.
    pub refusal: Option<String>,
    /// sha256 of the `class_bases.jsonl` line read (`None` without one).
    pub class_basis_sha256: Option<String>,
    /// For `no_graph_generated`: why routes 1 and 2 do not decide the emptiness (the generator makes no graph; the
    /// claim of rung Z holds without a graph, but the emptiness is not proved).
    pub note: Option<String>,
}

const RIGID_ZERO_KEYS: &[&str] = &[
    "schema",
    "class",
    "ghost_number",
    "order",
    "zero_factors",
    "result",
    "graphs",
    "decorations",
    "computed_zero_decorations",
    "proof",
    "refusal",
    "class_basis_sha256",
    "note",
];

impl RigidZeroLine {
    /// The JSON line.
    pub fn to_json(&self) -> Value {
        json!({
            "schema": RIGID_ZERO_SCHEMA, "class": self.class, "ghost_number": self.ghost_number, "order": self.order,
            "zero_factors": self.zero_factors, "result": self.result, "graphs": self.graphs,
            "decorations": self.decorations, "computed_zero_decorations": self.computed_zero_decorations,
            "proof": self.proof, "refusal": self.refusal, "class_basis_sha256": self.class_basis_sha256,
            "note": self.note,
        })
    }

    /// Reads a line STRICTLY (every key, no other; the result in the closed list and consistent with its
    /// counts: `zero` needs every decoration a computed zero, `no_graph` no graph and a proof).
    ///
    /// # Errors
    ///
    /// The first defect, by name (a line without its decoration count among them).
    pub fn read(v: &Value) -> Result<Self, String> {
        let o =
            crate::networks::formats::exact_keys(v, RIGID_ZERO_KEYS, "rigid_zero_classes.jsonl")
                .map_err(|e| e.to_string())?;
        if o["schema"] != RIGID_ZERO_SCHEMA {
            return Err(format!("rigid_zero_classes.jsonl: schema {}", o["schema"]));
        }
        let s = |k: &str| {
            o[k].as_str()
                .map(str::to_owned)
                .ok_or_else(|| format!("{k}: not a string"))
        };
        let u = |k: &str| o[k].as_u64().ok_or_else(|| format!("{k}: not a count"));
        let line = Self {
            class: s("class")?,
            ghost_number: o["ghost_number"].as_i64().ok_or("ghost_number")?,
            order: u("order")?,
            zero_factors: o["zero_factors"]
                .as_array()
                .ok_or("zero_factors")?
                .iter()
                .map(|x| x.as_str().map(str::to_owned).ok_or("zero_factors"))
                .collect::<Result<_, _>>()?,
            result: s("result")?,
            graphs: u("graphs")?,
            decorations: u("decorations")?,
            computed_zero_decorations: u("computed_zero_decorations")?,
            proof: (!o["proof"].is_null()).then(|| o["proof"].clone()),
            refusal: match &o["refusal"] {
                Value::Null => None,
                x => Some(x.as_str().ok_or("refusal")?.to_owned()),
            },
            class_basis_sha256: match &o["class_basis_sha256"] {
                Value::Null => None,
                x => Some(x.as_str().ok_or("class_basis_sha256")?.to_owned()),
            },
            note: match &o["note"] {
                Value::Null => None,
                x => Some(x.as_str().ok_or("note")?.to_owned()),
            },
        };
        let ok = match line.result.as_str() {
            "zero" => {
                line.graphs > 0
                    && line.decorations >= line.graphs
                    && line.computed_zero_decorations == line.decorations
                    && line.refusal.is_none()
            }
            "no_graph" => line.graphs == 0 && line.decorations == 0 && line.proof.is_some(),
            "not_zero" => {
                line.computed_zero_decorations < line.decorations && line.refusal.is_some()
            }
            "no_graph_generated" => {
                line.graphs == 0
                    && line.decorations == 0
                    && line.proof.is_none()
                    && line.refusal.is_none()
                    && line.note.is_some()
            }
            "refused" => line.refusal.is_some(),
            r => return Err(format!("result {r:?} is not in {RIGID_ZERO_RESULTS:?}")),
        };
        if !ok {
            return Err(format!(
                "{}: result {} inconsistent with its counts or fields",
                line.class, line.result
            ));
        }
        Ok(line)
    }
}

/// Rung Z for the classes of kind (i-a) of `dropped` (lines of `dropped_classes.jsonl` written with a model): a
/// class with a no-graph proof is `no_graph` with it; every other class is read from its line of
/// `class_bases.jsonl` (`bases`: class name with `_` -> (line, sha256 of its text)): `generated` on an EMPTY basis
/// with every decoration a computed zero is `zero`; a decoration not zero is `not_zero` (a finding); `no_graphs` is
/// decided by routes 1 and 2 on the model (`ctx`) or refused; a `refused` line, a missing line, a basis with an
/// element or without values: refused by name; a class without a generated graph that routes 1 and 2 do not decide
/// is `no_graph_generated` (graphs 0, its reason as `note`: the claim holds without a graph, the emptiness is not
/// proved).
///
/// # Errors
///
/// A dropped line that is not a dropped-class line written with a model.
pub fn rung_z(
    dropped: &[Value],
    bases: &BTreeMap<String, (crate::networks::formats::ClassBasisLine, String)>,
    order: u64,
    ctx: &crate::group_plan::plan3::ProofContext,
) -> Result<Vec<RigidZeroLine>, String> {
    let mut out = Vec::new();
    for d in dropped
        .iter()
        .filter(|d| d["kind"] == DropCase::NonAbelianNoInvariant.as_str())
    {
        if d["schema"] != DROPPED_SCHEMA || d.get("tuple").is_none() {
            return Err(format!(
                "not a dropped-class line written with a model: {d}"
            ));
        }
        let class = d["class"].as_str().ok_or("class")?.to_owned();
        let fields: Vec<String> = class.split_whitespace().map(str::to_owned).collect();
        let mut line = RigidZeroLine {
            class: class.clone(),
            ghost_number: d["ghost_number"].as_i64().ok_or("ghost_number")?,
            order,
            zero_factors: d["zero_factors"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect(),
            result: "refused".into(),
            graphs: 0,
            decorations: 0,
            computed_zero_decorations: 0,
            proof: None,
            refusal: None,
            class_basis_sha256: None,
            note: None,
        };
        if !d["no_graph_proof"].is_null() {
            line.result = "no_graph".into();
            line.proof = Some(d["no_graph_proof"].clone());
            out.push(line);
            continue;
        }
        let Some((b, sha)) = bases.get(&fields.join("_")) else {
            line.refusal =
                Some("class_basis_missing: the DOT-only mode wrote no line for the class".into());
            out.push(line);
            continue;
        };
        line.class_basis_sha256 = Some(sha.clone());
        line.graphs = b.counts.graphs;
        line.decorations = b.counts.decorations;
        line.computed_zero_decorations = b.counts.computed_zero_decorations.unwrap_or(0);
        match b.status.as_str() {
            "refused" => {
                let r = b.refusal.as_ref();
                line.refusal = Some(format!(
                    "class_basis_refused: {} ({})",
                    r.map_or("?", |r| r.name.as_str()),
                    r.map_or("", |r| r.detail.as_str())
                ));
            }
            "no_graphs" => {
                let tuple: Vec<String> = d["tuple"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(|x| x.as_str().map(str::to_owned))
                    .collect();
                match crate::empty_groups::prove_empty(
                    ctx.rules,
                    ctx.scheme,
                    usize::try_from(order).unwrap_or(usize::MAX),
                    line.ghost_number,
                    &fields,
                    &tuple,
                    Err(crate::group_plan::plan3::NO_RIGID_SU2),
                ) {
                    Ok(p) => {
                        line.result = "no_graph".into();
                        line.proof = Some(json!({"route": p.route(), "proof": p.to_json()}));
                    }
                    Err(e) => {
                        line.result = "no_graph_generated".into();
                        line.note = Some(format!("routes 1 and 2 undecided: {e}"));
                    }
                }
            }
            "generated" => match &b.basis {
                None => {
                    line.refusal =
                        Some("no_values: a class basis is needed for a computed zero".into())
                }
                Some(basis) if !basis.elements.is_empty() => {
                    line.refusal = Some(format!(
                        "basis_not_empty: {} elements on a class of kind (i-a)",
                        basis.elements.len()
                    ))
                }
                Some(_) => {
                    let all = b.counts.computed_zero_decorations == Some(b.counts.decorations)
                        && b.counts.computed_zero_graphs == Some(b.counts.graphs);
                    if all && b.counts.graphs > 0 {
                        line.result = "zero".into();
                    } else {
                        line.result = "not_zero".into();
                        line.refusal = Some(format!(
                            "FINDING: {} of {} decorations computed zero on an empty basis",
                            line.computed_zero_decorations, line.decorations
                        ));
                    }
                }
            },
            s => line.refusal = Some(format!("class_bases status {s:?}")),
        }
        out.push(line);
    }
    Ok(out)
}
