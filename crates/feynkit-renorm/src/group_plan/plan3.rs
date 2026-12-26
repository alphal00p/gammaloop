//! The plan of a MULTIPLET run, format `gamma5-twoloop-plan/3`.
//!
//! **One group per class.** In the multiplet formulation a class of Green's functions is ONE group: its legs
//! carry the open indices of their declared spaces and its data are coordinates on the class's basis of
//! invariant tensors. The plan lists every class of the port's enumeration (the same authority as `/2`:
//! [`super::plan_classes`]); per class one tuple of particles (each class field written by exactly ONE
//! particle of the model: a model whose field has several particles is a model of components and is planned
//! in `/2`), per leg its declared slots (the particle's effective entry, read through
//! [`crate::index_model::ValidatedModel`]); no orbit, no member, no relabelling.
//!
//! **The class status, three-valued**: `generated` (graphs exist, and the class's line of
//! `class_bases.jsonl`, written by the DOT-only mode and read with its strict reader
//! [`ClassBasisLine::read`], says `generated` with the same graph count and the same legs), `proved empty`
//! (no graph, and a proof re-run here and embedded: route 1 "no loop vertex for a leg" or route 2 "a
//! conserved charge" of [`crate::empty_groups`], run on THIS model; or the route "zero by structure" of
//! [`crate::native_enumeration::zero_by_structure`], derived on the port's model and checked against this
//! model's rules), or `refused` (by name, [`REFUSAL_NAMES`]). The route "rigid SU(2)" is never used here (it
//! certifies a component tuple). No class is assumed empty: a class without a graph and without a proof is
//! refused. While the counts or the class bases are missing, a class's status is `null` (pending) and the
//! plan is not `complete`; a run takes a complete plan only ([`Plan3::read`] states it,
//! [`Plan3::require_complete`] refuses otherwise).
//!
//! The document is PUBLIC (a dashboard reads it): no host path, user or account name.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use serde_json::{Map, Value, json};

use super::vertex_cut::VertexCut;
use super::{GroupCount, chunk_bounds, kind_name};
use crate::empty_groups::{RuleSet, prove_empty};
use crate::group_graphs::{GroupRequest, Legs, Scheme, for_each_graph_cut};
use crate::networks::formats::{ClassBasisLine, FormatError, SlotInfo, exact_keys};

/// The format name.
pub const PLAN3_FORMAT: &str = "gamma5-twoloop-plan/3";

/// The formulation of a `/3` plan.
pub const FORMULATION: &str = "multiplet";

/// The top-level key of a `/3` plan that carries [`Plan3Header::model_admission_sha256`]: the sha256 of the
/// PRE-USE model admission record the plan writer checked against the very model bytes it loaded, before it parsed
/// them for work (`crate::model_admission::check_pre_use`). Optional: a plan without a stated record is written
/// without it (byte-identical to a plan written before the key existed); when present, a lower-case sha256, never
/// `null`.
pub const MODEL_ADMISSION_FIELD: &str = "model_admission_sha256";

/// Whether `s` is a lower-case sha256 (64 hexadecimal digits), the only form [`MODEL_ADMISSION_FIELD`] takes.
#[must_use]
pub fn is_sha256_hex(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// The group rule (written into the plan). Accepted files hold it word for word: another text needs a new format.
pub const GROUPS_RULE: &str = "one group per class: the class is the group (DESIGN 6.2); every class field is written by \
     exactly one particle of the model, so a class has one tuple; its legs carry the open indices of their declared \
     spaces (per leg its slots); no orbit, no member, no relabelling";

/// The status rule (written into the plan): with route 4, `one-loop-cycle`.
pub const STATUS_RULE: &str = "generated: graphs counted > 0 and the class's line of class_bases.jsonl (mu_networks, \
     ClassBasisLine::read) says generated with the same graph count and legs; proved empty: no graph and a proof \
     re-run on this model and embedded (route no-vertex / no-loop-vertex / charge of feynkit_renorm::empty_groups, \
     or zero-by-structure of feynkit_renorm::native_enumeration::zero_by_structure checked against this model's \
     rules, or at order 1 one-loop-cycle of feynkit_renorm::one_loop_route: no one-loop 1PI graph by the route's \
     own enumeration; rigid SU(2) never; an empty enumeration of the generator alone never); refused: by name \
     (refusal_names); null: pending (counts or class bases missing), the plan is then not complete";

/// The status rule of a plan made before route 4 (read, never written).
pub const STATUS_RULE_BEFORE_D0A: &str = "generated: graphs counted > 0 and the class's line of class_bases.jsonl (mu_networks, \
     ClassBasisLine::read) says generated with the same graph count and legs; proved empty: no graph and a proof \
     re-run on this model and embedded (route no-vertex / no-loop-vertex / charge of feynkit_renorm::empty_groups, \
     or zero-by-structure of feynkit_renorm::native_enumeration::zero_by_structure checked against this model's \
     rules; rigid SU(2) never); refused: by name (refusal_names); null: pending (counts or class bases missing), \
     the plan is then not complete";

/// The closed list of refusal names of a class.
pub const REFUSAL_NAMES: &[&str] = &[
    "no_particle",
    "auxiliary_leg",
    "several_particles",
    "no_entry",
    "ghost_number",
    "generator",
    "undecided_empty",
    "class_basis_missing",
    "class_basis_foreign",
    "class_basis_disagrees",
    "class_basis_refused",
];

/// The closed list of proof routes (route 4, `one-loop-cycle`: [`crate::one_loop_route`]).
pub const PROOF_ROUTES: &[&str] = &["no-vertex", "no-loop-vertex", "charge", "zero-by-structure", "one-loop-cycle"];

/// The route list of a plan made before route 4 (read, never written): such a plan's classes use only these.
pub const PROOF_ROUTES_BEFORE_D0A: &[&str] = &["no-vertex", "no-loop-vertex", "charge", "zero-by-structure"];

/// The class status.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ClassStatus {
    /// Graphs exist; the class is computed.
    Generated,
    /// No graph, with an embedded proof.
    ProvedEmpty,
    /// Refused by name.
    Refused,
}

impl ClassStatus {
    /// The text in the plan.
    pub fn as_str(self) -> &'static str {
        match self {
            ClassStatus::Generated => "generated",
            ClassStatus::ProvedEmpty => "proved empty",
            ClassStatus::Refused => "refused",
        }
    }

    /// From the text.
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "generated" => Some(ClassStatus::Generated),
            "proved empty" => Some(ClassStatus::ProvedEmpty),
            "refused" => Some(ClassStatus::Refused),
            _ => None,
        }
    }
}

/// A refusal of a class (`name` in [`REFUSAL_NAMES`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassRefusalRef {
    /// The name.
    pub name: String,
    /// What and why.
    pub detail: String,
}

impl ClassRefusalRef {
    fn new(name: &str, detail: impl Into<String>) -> Self {
        Self {
            name: name.to_owned(),
            detail: detail.into(),
        }
    }
}

/// One leg of a class.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlanLeg {
    /// Class position, 1-based.
    pub leg: u32,
    /// The class field.
    pub field: String,
    /// The particle that writes it (all legs incoming).
    pub particle: String,
    /// The particle has a negative PDG code.
    pub antiparticle: bool,
    /// The slots of its effective entry.
    pub slots: Vec<SlotInfo>,
}

/// The class basis a plan names.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BasisRef {
    /// `basis.id` of `class_bases.jsonl`.
    pub id: String,
    /// `basis.sha256`.
    pub sha256: String,
    /// The number of elements.
    pub dimension: usize,
}

/// One class (= one group) of a `/3` plan.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan3Class {
    /// `<class fields joined by _>` (the prefix of its graph ids, the class name of `class_bases.jsonl`).
    pub id: String,
    /// The class fields in canonical order.
    pub class_fields: Vec<String>,
    /// The ghost number (the enumeration's).
    pub ghost_number: i32,
    /// Leg counts by kind (vector, fermion, scalar, ghost, source).
    pub field_kinds: BTreeMap<String, usize>,
    /// The stage (`None`: unlisted).
    pub stage: Option<String>,
    /// The legs (empty for a class refused before its tuple).
    pub legs: Vec<PlanLeg>,
    /// Graphs per loop count `1..=order`, or of the cut's loop counts only (`None`: not counted, or no tuple).
    pub graphs: Option<BTreeMap<usize, usize>>,
    /// The class basis (`None`: not read, none written, or no graph).
    pub basis: Option<BasisRef>,
    /// The status (`None`: pending).
    pub status: Option<ClassStatus>,
    /// The proof of a `proved empty` class: `{route, proof}`.
    pub proof: Option<Value>,
    /// The refusal of a `refused` class.
    pub refusal: Option<ClassRefusalRef>,
    /// The refusal found before any count (kept apart: a structure proof may still decide the class).
    pub before: Option<ClassRefusalRef>,
}

impl Plan3Class {
    /// The class fields joined by a space.
    pub fn class_id(&self) -> String {
        self.class_fields.join(" ")
    }

    /// The tuple of particles in leg order.
    pub fn tuple(&self) -> Vec<String> {
        self.legs.iter().map(|l| l.particle.clone()).collect()
    }

    /// Whether a source leg is present.
    pub fn has_source(&self) -> bool {
        self.field_kinds.get("source").copied().unwrap_or(0) > 0
    }

    /// The total of the counted graphs.
    pub fn total(&self) -> Option<usize> {
        self.graphs.as_ref().map(|g| g.values().sum())
    }
}

/// The header of a `/3` plan.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan3Header {
    /// When written.
    pub generated_utc: String,
    /// The order of the step.
    pub order: usize,
    /// The model's name.
    pub model_name: String,
    /// sha256 of the model file's bytes.
    pub model_sha256: String,
    /// FeynKit's `Model::fingerprint()` of the model (the DOTs' `model_fingerprint`: what the files of the DOT-only
    /// mode call `model_sha256`).
    pub model_fingerprint: String,
    /// `index_model::fingerprint` of its block.
    pub index_model_sha256: String,
    /// The port model (the class authority's).
    pub port_model: String,
    /// The tool's commit.
    pub tool_commit: String,
    /// sha256 of the tool binary.
    pub tool_binary_sha256: String,
    /// The chunk size.
    pub max_graphs_per_chunk: usize,
    /// The stage table's record.
    pub stages: Value,
    /// sha256 of the `class_bases.jsonl` read (`None`: not read).
    pub class_bases_sha256: Option<String>,
    /// The run's stage scope ([`super::StageScope`]): written as `stage_scope` only when restricted (a `full` plan
    /// is byte-identical to a plan written before the scope existed). The plan still lists EVERY class.
    pub stage_scope: super::StageScope,
    /// sha256 of the pre-use model admission record checked against the model bytes before the plan was written
    /// ([`MODEL_ADMISSION_FIELD`]; `None`: none stated, and the key is not written). A STATED pin only: the plan does not
    /// prove the check; every reader that relies on it checks the record itself against its own model bytes, port model
    /// and order.
    pub model_admission_sha256: Option<String>,
    /// The vertex cut ([`super::vertex_cut`]): its key is written only under a cut. The plan
    /// still lists every class; the counts, statuses and chunks are those of the cut's graphs.
    pub vertex_cut: VertexCut,
}

impl Plan3Header {
    /// Whether the plan needs the status of the class `c`: of every class; under a vertex cut, whose run is one of
    /// several of the order, only of the classes in the run's stage scope (a class outside it may stay pending: not
    /// counted, never run, never read, and listed as pending in the totals). A class the scope cannot place is needed.
    #[must_use]
    pub fn needs(&self, c: &Plan3Class) -> bool {
        !self.vertex_cut.is_cut() || self.stage_scope.admits(c.stage.as_deref()).unwrap_or(true)
    }

    /// The plan's `selection` and `status_rule`: a cut plan has its own.
    fn words(&self) -> (&'static str, &'static str) {
        let cut = self.vertex_cut;
        (cut.selection().unwrap_or(crate::native_enumeration::SELECTION), cut.status_rule().unwrap_or(STATUS_RULE))
    }
}

/// A `/3` plan.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan3 {
    /// The header.
    pub header: Plan3Header,
    /// The classes, in the enumeration's order.
    pub classes: Vec<Plan3Class>,
}

// ------------------------------------------------------------------------------------------ the cheap fields

/// Whether a model file is planned in `/3`: it has the block `extensions.hepkit_renorm.index_model` and no
/// particle carries components (`multiplet.components` empty or absent everywhere).
pub fn is_multiplet_formulation(model: &Value) -> bool {
    crate::index_model::model_fingerprint(model).is_some()
        && model["particles"].as_array().is_some_and(|ps| {
            ps.iter().all(|p| {
                p["multiplet"]["components"]
                    .as_object()
                    .is_none_or(Map::is_empty)
            })
        })
}

/// The classes of a `/3` plan with their cheap fields (legs, kinds, stage), status pending, from the
/// enumeration `classes` ([`super::plan_classes`]), the scheme of the model file, its validated block and
/// the stage table. A class whose tuple cannot be formed carries its refusal in `before`.
pub fn plan3_classes(
    port: &crate::spec::Model,
    scheme: &Scheme,
    validated: &crate::index_model::ValidatedModel,
    classes: &[(i32, Vec<String>)],
    stages: &BTreeMap<Vec<String>, String>,
) -> Vec<Plan3Class> {
    let mut out = Vec::new();
    for (ghost, class) in classes {
        let mut kinds: BTreeMap<String, usize> = ["vector", "fermion", "scalar", "ghost", "source"]
            .iter()
            .map(|k| ((*k).to_owned(), 0))
            .collect();
        let mut before = None;
        for f in class {
            match port.fields().get(f) {
                Some(info) if info.kind == crate::fields::FieldKind::Auxiliary => {
                    before = Some(ClassRefusalRef::new(
                        "auxiliary_leg",
                        format!(
                            "the leg {f:?} is an auxiliary (Nakanishi-Lautrup) field: the generator has no such particle"
                        ),
                    ));
                }
                Some(info) => *kinds.entry(kind_name(&info.kind).to_owned()).or_default() += 1,
                None => {
                    before = Some(ClassRefusalRef::new(
                        "no_particle",
                        format!("the port model has no field {f:?}"),
                    ))
                }
            }
        }
        let mut sorted = class.clone();
        sorted.sort();
        let mut c = Plan3Class {
            id: class.join("_"),
            class_fields: class.clone(),
            ghost_number: *ghost,
            field_kinds: kinds,
            stage: stages.get(&sorted).cloned(),
            legs: Vec::new(),
            graphs: None,
            basis: None,
            status: None,
            proof: None,
            refusal: None,
            before,
        };
        if c.before.is_none() {
            match class_legs(scheme, validated, class) {
                Ok(legs) => {
                    let tuple: Vec<String> = legs.iter().map(|l| l.particle.clone()).collect();
                    match scheme.ghost_number(&tuple) {
                        Ok(n) if n == i64::from(*ghost) => c.legs = legs,
                        Ok(n) => {
                            c.before = Some(ClassRefusalRef::new(
                                "ghost_number",
                                format!(
                                    "the tuple {tuple:?} has ghost number {n} in the model file, the enumeration lists the class at {ghost}"
                                ),
                            ))
                        }
                        Err(e) => {
                            c.before = Some(ClassRefusalRef::new("ghost_number", e.to_string()))
                        }
                    }
                }
                Err(r) => c.before = Some(r),
            }
        }
        out.push(c);
    }
    out
}

/// The legs of a class: per field its ONE particle (the reverse map), its sign and its slots.
fn class_legs(
    scheme: &Scheme,
    validated: &crate::index_model::ValidatedModel,
    class: &[String],
) -> Result<Vec<PlanLeg>, ClassRefusalRef> {
    let mut legs = Vec::new();
    for (k, f) in class.iter().enumerate() {
        let names: Vec<&String> = scheme
            .particles
            .iter()
            .filter(|(_, p)| p.field.as_deref() == Some(f.as_str()))
            .map(|(n, _)| n)
            .collect();
        let p = match names.as_slice() {
            [] => {
                return Err(ClassRefusalRef::new(
                    "no_particle",
                    format!("no particle of the model file writes the field {f:?} (reverse map)"),
                ));
            }
            [p] => (*p).clone(),
            many => {
                return Err(ClassRefusalRef::new(
                    "several_particles",
                    format!(
                        "the field {f:?} is written by {} particles {many:?}: a model of components, planned in /2",
                        many.len()
                    ),
                ));
            }
        };
        let entry = validated.particles.get(&p).ok_or_else(|| {
            ClassRefusalRef::new(
                "no_entry",
                format!("the particle {p:?} has no effective entry in the index-model block"),
            )
        })?;
        let slots = entry
            .slots
            .iter()
            .map(|s| {
                let g = validated.space_group(s);
                SlotInfo {
                    space: s.clone(),
                    group: g.as_ref().map(|g| g.group.clone()),
                    rep: g.map(|g| g.label),
                }
            })
            .collect();
        legs.push(PlanLeg {
            leg: u32::try_from(k + 1).unwrap_or(u32::MAX),
            field: f.clone(),
            antiparticle: scheme.particles.get(&p).is_some_and(|i| i.pdg < 0),
            particle: p,
            slots,
        });
    }
    Ok(legs)
}

/// Counts a class's graphs by generating them (streaming; nothing kept), with the selection of the plan and its
/// vertex cut (every graph is checked against it).
pub fn count_class(
    model: &Arc<Model>,
    scheme: &Scheme,
    order: usize,
    c: &Plan3Class,
    cut: VertexCut,
) -> GroupCount {
    let t = std::time::Instant::now();
    let request = GroupRequest {
        order,
        legs: Legs::ClassTuple {
            fields: c.class_fields.clone(),
            particles: c.tuple(),
        },
        empty_reason: Some("counted for the plan /3 (an empty class is decided by a proof)".into()),
        one_particle_irreducible: true,
    };
    match for_each_graph_cut(model, scheme, &request, cut, &mut |_| Ok(())) {
        Ok(group) => GroupCount::Counted {
            per_loops: group.per_loops,
            seconds: t.elapsed().as_secs_f64(),
        },
        Err(e) => GroupCount::Error {
            message: e.to_string(),
            seconds: t.elapsed().as_secs_f64(),
        },
    }
}

// ------------------------------------------------------------------------------------------ the proofs

/// What the proofs read: the port model, the scheme and the rules of the model file.
pub struct ProofContext<'a> {
    /// The port model (the class authority's; the structure route's derivation).
    pub port: &'a crate::spec::Model,
    /// The scheme of the model file.
    pub scheme: &'a Scheme,
    /// Its vertex rules and particles.
    pub rules: &'a RuleSet,
    /// The model file as route 4 reads it (`None`: route 4 is not tried).
    pub cycle: Option<&'a crate::one_loop_route::CycleRules>,
}

/// The text passed for route 3 (rigid SU(2)), which is never used on a multiplet model. The proofs of accepted plans
/// hold it word for word: another text needs a new format.
pub const NO_RIGID_SU2: &str = "route 3 (rigid SU(2)) is not used on a multiplet model: it certifies a component \
     tuple (DESIGN 5)";

/// The route "zero by structure" for a class: the port's derivation
/// ([`crate::native_enumeration::zero_by_structure`]) AND, on this model file, no vertex rule carries a
/// particle of a source field the derivation shows structural (a model whose rule carries it contradicts
/// the derivation: the proof is lost). Returns `{route, proof}`.
///
/// # Errors
///
/// The derivation does not show the zero, or the model carries every structural source in some rule.
pub fn structure_route(ctx: &ProofContext, class: &[String]) -> Result<Value, String> {
    let d = crate::native_enumeration::zero_by_structure(ctx.port, class)
        .map_err(|e| format!("zero by structure not shown on the port model: {e}"))?;
    let structural: Vec<String> = d["legs"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|l| l["no_vertex_carries_the_source"] == true)
        .filter_map(|l| l["source"].as_str().map(str::to_owned))
        .collect();
    let mut checks = Vec::new();
    let mut held = false;
    for s in &structural {
        let particles: Vec<String> = ctx
            .scheme
            .particles
            .iter()
            .filter(|(_, p)| p.field.as_deref() == Some(s.as_str()))
            .map(|(n, _)| n.clone())
            .collect();
        let carrying: Vec<String> = ctx
            .rules
            .rules
            .iter()
            .filter(|(_, ps)| ps.iter().any(|p| particles.contains(p)))
            .map(|(n, _)| n.clone())
            .collect();
        held |= carrying.is_empty();
        checks.push(json!({"source": s, "particles_of_the_source": particles, "rules_carrying_it": carrying}));
    }
    if !held {
        return Err(format!(
            "zero by structure derived on the port model, but this model file carries the source in a rule: {}",
            Value::Array(checks)
        ));
    }
    Ok(json!({"route": "zero-by-structure", "proof": {
        "derivation": d,
        "model_check": checks,
        "statement": "the port's derivation (the source multiplies a field whose BRST image is zero; no monomial of S_0 with its sources nor of the breaking carries it) holds, and no vertex rule of this model file carries a particle of that source",
    }}))
}

/// The proof that a class has no graph of the order `order` in the half `cut`: that it has none of the whole order
/// (routes 1 and 2, [`crate::empty_groups::prove_empty`], route 3 off, then the structure route), else that it has none
/// in this half: with vertices of loop order 0 only, routes 1 and 2 on those rules; at order 1, and at order 2 for the
/// graphs with a counterterm vertex, route 4 ([`cycle_route`]). Returns `{route, proof}`.
///
/// # Errors
///
/// Undecided: every route's reason.
pub fn empty_proof(ctx: &ProofContext, order: usize, cut: VertexCut, c: &Plan3Class) -> Result<Value, String> {
    // on the rules of a loop order below `order`
    let routes12 = |order: usize| -> Result<Value, String> {
        if c.legs.is_empty() {
            return Err("routes 1 and 2 need the class's particles (none)".to_owned());
        }
        let ghost = i64::from(c.ghost_number);
        let p = prove_empty(ctx.rules, ctx.scheme, order, ghost, &c.class_fields, &c.tuple(), Err(NO_RIGID_SU2))?;
        if !PROOF_ROUTES.contains(&p.route()) {
            return Err(format!("route {:?} is not admitted in a /3 plan", p.route()));
        }
        Ok(json!({"route": p.route(), "proof": p.to_json()}))
    };
    let of_the_order = routes12(order).or_else(|e12| {
        structure_route(ctx, &c.class_fields).map_err(|es| format!("routes 1 and 2: {e12}; zero by structure: {es}"))
    });
    let why = match of_the_order {
        Ok(p) => return Ok(p),
        Err(why) => why,
    };
    if cut == VertexCut::LoopOrderZero {
        let mut p = routes12(1).map_err(|e| format!("{why}; with the rules of loop order 0 only: {e}"))?;
        p["proof"]["rules"] = json!("of loop order 0 only: the plan's graphs have no other vertex");
        return Ok(p);
    }
    cycle_route(ctx, (order, cut), c, &why).map_err(|e4| format!("{why}; one-loop-cycle: {e4}"))
}

/// Route 4 ([`crate::one_loop_route`]): at order 1, and at order 2 for the graphs with a counterterm
/// vertex (`of`: the order and its cut), all of which have one loop, the route's own enumeration of the one-loop 1PI
/// graphs of the class's tuple with `g` breaking vertices finds none. Returns `{route, proof}`.
///
/// # Errors
///
/// Not given (`ctx.cycle` absent), another selection, no tuple, the search's refusals, or graphs found (the generator
/// counted none: a disagreement, refused by name).
pub fn cycle_route(ctx: &ProofContext, of: (usize, VertexCut), c: &Plan3Class, why: &str) -> Result<Value, String> {
    let rules = ctx.cycle.ok_or("not given to this check (never tried here)")?;
    if c.legs.is_empty() {
        return Err("the class has no tuple".into());
    }
    if rules.model_sha256 != ctx.scheme.model_sha256 {
        return Err(format!(
            "the route reads the model {}, the scheme's is {}",
            rules.model_sha256, ctx.scheme.model_sha256
        ));
    }
    let breaking = usize::try_from(c.ghost_number).map_err(|_| format!("ghost number {}", c.ghost_number))?;
    let tuple = c.tuple();
    let s = crate::one_loop_route::search_under(rules, &tuple, of, breaking)?;
    if !s.graphs.is_empty() {
        return Err(format!(
            "OneLoopGraphsFound: the route finds {} one-loop 1PI graph(s) where the generator counted none, e.g. {} (refused: a disagreement)",
            s.graphs.len(),
            s.graphs[0]
        ));
    }
    Ok(crate::one_loop_route::record(rules, &tuple, breaking, &s, why))
}

// ------------------------------------------------------------------------------------------ the decision

/// Decides the status of `c` from its count, its line of `class_bases.jsonl` (`basis_file`: `None` when no
/// file was read; `Some(None)`: the file has no line for the class) and the proofs (module docs).
pub fn decide(
    c: &mut Plan3Class,
    header: &Plan3Header,
    count: Option<&GroupCount>,
    basis_file: Option<Option<&ClassBasisLine>>,
    ctx: &ProofContext,
) {
    c.status = None;
    c.proof = None;
    c.refusal = None;
    c.graphs = None;
    c.basis = None;
    let refuse = |c: &mut Plan3Class, name: &str, detail: String| {
        c.status = Some(ClassStatus::Refused);
        c.proof = None;
        c.refusal = Some(ClassRefusalRef::new(name, detail));
    };
    if let Some(b) = c.before.clone() {
        if b.name == "no_particle" {
            match structure_route(ctx, &c.class_fields) {
                Ok(p) => {
                    c.status = Some(ClassStatus::ProvedEmpty);
                    c.proof = Some(p);
                }
                Err(e) => refuse(c, "no_particle", format!("{}; {e}", b.detail)),
            }
        } else {
            refuse(c, &b.name, b.detail);
        }
        if let (Some(Some(line)), Some(ClassStatus::ProvedEmpty)) = (basis_file, c.status)
            && line.status != "no_graphs"
        {
            let s = line.status.clone();
            refuse(
                c,
                "class_basis_disagrees",
                format!("no particle writes a leg, class_bases.jsonl says {s:?}"),
            );
        }
        return;
    }
    let Some(count) = count else {
        return;
    };
    let per_loops = match count {
        GroupCount::Error { message, .. } => {
            refuse(
                c,
                "generator",
                format!("the generator refused or failed: {message}"),
            );
            return;
        }
        GroupCount::Counted { per_loops, .. } => per_loops,
    };
    let loops = header.vertex_cut.loops(header.order);
    let graphs: BTreeMap<usize, usize> = loops
        .clone()
        .map(|l| (l, per_loops.get(&l).copied().unwrap_or(0)))
        .collect();
    let total: usize = graphs.values().sum();
    if per_loops.keys().any(|l| !loops.contains(l)) {
        refuse(
            c,
            "generator",
            format!("loop counts {per_loops:?} outside {loops:?}"),
        );
        return;
    }
    c.graphs = Some(graphs);
    let line = match basis_file {
        None => None,
        Some(None) => {
            refuse(
                c,
                "class_basis_missing",
                format!("class_bases.jsonl has no line for {}", c.id),
            );
            return;
        }
        Some(Some(line)) => {
            if line.model_fingerprint != header.model_fingerprint
                || line.model_file_sha256 != header.model_sha256
                || line.index_model_sha256 != header.index_model_sha256
            {
                refuse(
                    c,
                    "class_basis_foreign",
                    format!(
                        "class_bases.jsonl line of model {} (file {}) / index model {}, the plan's model {} (file {}) / {}",
                        line.model_fingerprint,
                        line.model_file_sha256,
                        line.index_model_sha256,
                        header.model_fingerprint,
                        header.model_sha256,
                        header.index_model_sha256
                    ),
                );
                return;
            }
            if line.status == "refused" {
                let r = line.refusal.as_ref();
                refuse(
                    c,
                    "class_basis_refused",
                    format!(
                        "class_bases.jsonl refuses the class: {} ({})",
                        r.map(|r| r.name.as_str()).unwrap_or("?"),
                        r.map(|r| r.detail.as_str()).unwrap_or("")
                    ),
                );
                return;
            }
            if let Err(e) = line_agrees(c, line, total) {
                refuse(c, "class_basis_disagrees", e);
                return;
            }
            Some(line)
        }
    };
    if total == 0 {
        match empty_proof(ctx, header.order, header.vertex_cut, c) {
            Ok(p) => {
                c.status = Some(ClassStatus::ProvedEmpty);
                c.proof = Some(p);
            }
            Err(e) => refuse(
                c,
                "undecided_empty",
                format!("no graph at order {} and no proof: {e}", header.order),
            ),
        }
        return;
    }
    let Some(line) = line else {
        return; // pending: the class bases are not read
    };
    match line.status.as_str() {
        "generated" => {
            c.status = Some(ClassStatus::Generated);
            c.basis = line.basis.as_ref().map(|b| BasisRef {
                id: b.id.clone(),
                sha256: b.sha256.clone(),
                dimension: b.elements.len(),
            });
        }
        other => refuse(
            c,
            "class_basis_disagrees",
            format!("{total} graphs counted, class_bases.jsonl says {other:?}"),
        ),
    }
}

/// The line's graph count, status and legs against the plan's.
fn line_agrees(c: &Plan3Class, line: &ClassBasisLine, total: usize) -> Result<(), String> {
    if usize::try_from(line.counts.graphs).ok() != Some(total) {
        return Err(format!(
            "{total} graphs counted, class_bases.jsonl counts {}",
            line.counts.graphs
        ));
    }
    if (total == 0) != (line.status == "no_graphs") {
        return Err(format!(
            "{total} graphs counted, class_bases.jsonl status {:?}",
            line.status
        ));
    }
    if line.legs.len() != c.legs.len() {
        return Err(format!(
            "{} legs in the plan, {} in class_bases.jsonl",
            c.legs.len(),
            line.legs.len()
        ));
    }
    for (p, l) in c.legs.iter().zip(&line.legs) {
        if l.leg != p.leg || l.particle != p.field || l.slots != p.slots {
            return Err(format!(
                "leg {}: the plan has ({}, {:?}), class_bases.jsonl ({} {}, {:?})",
                p.leg,
                p.field,
                p.slots.iter().map(SlotInfo::to_json).collect::<Vec<_>>(),
                l.leg,
                l.particle,
                l.slots.iter().map(SlotInfo::to_json).collect::<Vec<_>>()
            ));
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ the document

impl Plan3Class {
    /// The plan entry.
    pub fn to_json(&self, max_chunk: usize) -> Value {
        json!({
            "id": self.id,
            "class_id": self.class_id(),
            "class_fields": self.class_fields,
            "ghost_number": self.ghost_number,
            "n_point": self.class_fields.len(),
            "has_source": self.has_source(),
            "field_kinds": self.field_kinds,
            "stage": self.stage.clone().unwrap_or_else(|| "unlisted".to_owned()),
            "legs": self.legs.iter().map(|l| json!({
                "leg": l.leg, "field": l.field, "particle": l.particle, "antiparticle": l.antiparticle,
                "slots": l.slots.iter().map(SlotInfo::to_json).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "graphs": self.graphs.as_ref().map(|g| {
                let mut m: Map<String, Value> = g.iter().map(|(l, n)| (l.to_string(), json!(n))).collect();
                m.insert("total".into(), json!(g.values().sum::<usize>()));
                Value::Object(m)
            }),
            "chunks": self.total().map(|t| chunk_bounds(t, max_chunk).len()),
            "basis": self.basis.as_ref().map(|b| json!({"id": b.id, "sha256": b.sha256, "dimension": b.dimension})),
            "status": self.status.map(ClassStatus::as_str),
            "proof": self.proof,
            "refusal": self.refusal.as_ref().map(|r| json!({"name": r.name, "detail": r.detail})),
        })
    }
}

/// Where the documents of `plan` and of `again`, a plan made anew from the same inputs, differ: every key of the header
/// and every key of every class, with both values. The totals and `complete` follow from the rest and are left out.
pub fn differences(plan: &Plan3, again: &Plan3) -> Vec<Value> {
    let unequal = |of: &Value, a: &Value, b: &Value| -> Vec<Value> {
        let keys: BTreeSet<&String> = [a, b].into_iter().filter_map(Value::as_object).flat_map(Map::keys).collect();
        let derived = ["totals", "complete", "groups"];
        keys.into_iter()
            .filter(|k| !derived.contains(&k.as_str()) && a.get(k) != b.get(k))
            .map(|k| json!({"in": of, "key": k, "plan": a.get(k), "made_again": b.get(k)}))
            .collect()
    };
    let (a, b) = (plan.to_json(), again.to_json());
    let mut out = unequal(&json!("header"), &a, &b);
    let row = |c: &Plan3Class, h: &Plan3Header| c.to_json(h.max_graphs_per_chunk);
    let by_id: BTreeMap<&str, &Plan3Class> = again.classes.iter().map(|c| (c.id.as_str(), c)).collect();
    for c in &plan.classes {
        match by_id.get(c.id.as_str()) {
            Some(d) => out.extend(unequal(&json!(c.id), &row(c, &plan.header), &row(d, &again.header))),
            None => out.push(json!({"in": c.id, "key": "id", "plan": c.id, "made_again": null})),
        }
    }
    let ids: Vec<&str> = plan.classes.iter().map(|c| c.id.as_str()).collect();
    for c in again.classes.iter().filter(|c| !ids.contains(&c.id.as_str())) {
        out.push(json!({"in": c.id, "key": "id", "plan": null, "made_again": c.id}));
    }
    if out.is_empty() && !again.classes.iter().map(|c| c.id.as_str()).eq(ids) {
        out.push(json!({"in": "groups", "key": "order", "plan": "another order of the classes"}));
    }
    out
}

/// The totals of a list of classes (written and checked on reading).
pub fn totals(classes: &[Plan3Class]) -> Value {
    let count =
        |s: Option<ClassStatus>, cs: &[&Plan3Class]| cs.iter().filter(|c| c.status == s).count();
    let all: Vec<&Plan3Class> = classes.iter().collect();
    let graphs = |cs: &[&Plan3Class]| cs.iter().filter_map(|c| c.total()).sum::<usize>();
    let mut per_loops: BTreeMap<String, usize> = BTreeMap::new();
    for c in classes {
        for (l, n) in c.graphs.iter().flatten() {
            *per_loops.entry(l.to_string()).or_default() += n;
        }
    }
    let mut routes: BTreeMap<String, usize> = BTreeMap::new();
    let mut refusals: BTreeMap<String, usize> = BTreeMap::new();
    for c in classes {
        if let Some(r) = c.proof.as_ref().and_then(|p| p["route"].as_str()) {
            *routes.entry(r.to_owned()).or_default() += 1;
        }
        if let Some(r) = &c.refusal {
            *refusals.entry(r.name.clone()).or_default() += 1;
        }
    }
    let mut by_ghost = Map::new();
    for g in classes
        .iter()
        .map(|c| c.ghost_number)
        .collect::<BTreeSet<_>>()
    {
        let cs: Vec<&Plan3Class> = classes.iter().filter(|c| c.ghost_number == g).collect();
        by_ghost.insert(
            g.to_string(),
            json!({
                "classes": cs.len(), "generated": count(Some(ClassStatus::Generated), &cs),
                "proved_empty": count(Some(ClassStatus::ProvedEmpty), &cs),
                "refused": count(Some(ClassStatus::Refused), &cs), "pending": count(None, &cs),
                "graphs_counted": graphs(&cs),
            }),
        );
    }
    json!({
        "classes": classes.len(),
        "generated": count(Some(ClassStatus::Generated), &all),
        "proved_empty": count(Some(ClassStatus::ProvedEmpty), &all),
        "refused": count(Some(ClassStatus::Refused), &all),
        "pending": count(None, &all),
        "counted": classes.iter().filter(|c| c.graphs.is_some()).count(),
        "graphs_counted": graphs(&all),
        "graphs_counted_per_loops": per_loops,
        "proofs_by_route": routes,
        "refusals_by_name": refusals,
        "by_ghost_number": by_ghost,
    })
}

impl Plan3 {
    /// Whether every class the plan needs ([`Plan3Header::needs`]) has its status and the class bases were read.
    pub fn complete(&self) -> bool {
        self.header.class_bases_sha256.is_some()
            && self.classes.iter().all(|c| c.status.is_some() || !self.header.needs(c))
    }

    /// The plan document (its [`super::STAGE_SCOPE_FIELD`] only under a restricted scope, its
    /// [`MODEL_ADMISSION_FIELD`] only when a record is stated, its key of [`super::vertex_cut`] only under a cut).
    pub fn to_json(&self) -> Value {
        let h = &self.header;
        let mut doc = json!({
            "format": PLAN3_FORMAT,
            "formulation": FORMULATION,
            "generated_utc": h.generated_utc,
            "order": h.order,
            "model": {"name": h.model_name, "sha256": h.model_sha256, "fingerprint": h.model_fingerprint},
            "index_model_sha256": h.index_model_sha256,
            "port_model": h.port_model,
            "class_authority": super::CLASS_AUTHORITY,
            "tool_commit": h.tool_commit,
            "tool_binary_sha256": h.tool_binary_sha256,
            "class_bases_sha256": h.class_bases_sha256,
            "complete": self.complete(),
            "chunk_rule": {"max_graphs_per_chunk": h.max_graphs_per_chunk, "rule": super::CHUNK_RULE},
            "stages": h.stages,
            "selection": h.words().0,
            "groups_rule": GROUPS_RULE,
            "status_rule": h.words().1,
            "refusal_names": REFUSAL_NAMES,
            "proof_routes": PROOF_ROUTES,
            "totals": totals(&self.classes),
            "groups": self.classes.iter().map(|c| c.to_json(h.max_graphs_per_chunk)).collect::<Vec<_>>(),
        });
        h.stage_scope.stamp(&mut doc);
        if let (Some(pin), Some(o)) = (&h.model_admission_sha256, doc.as_object_mut()) {
            o.insert(MODEL_ADMISSION_FIELD.to_owned(), json!(pin));
        }
        h.vertex_cut.stamp(&mut doc);
        doc
    }

    /// Reads a `/3` plan STRICTLY: every key of the header and of each group present and no other (an
    /// `orbit` is refused), the frozen texts equal to this build's, each status consistent with its
    /// counts, basis, proof and refusal, the totals and `complete` equal to the recomputed ones.
    ///
    /// Every consumer of class sums reads its plan here, so a plan with a vertex cut is refused by name: its classes
    /// lack the graphs with a counterterm vertex. The run itself reads it with [`Plan3::read_with_cut`].
    ///
    /// # Errors
    ///
    /// [`FormatError`] naming the first defect; `VertexCutAlone` for a plan with a cut.
    pub fn read(text: &str) -> Result<Self, FormatError> {
        let plan = Self::read_with_cut(text)?;
        plan.header.vertex_cut.require_uncut("the plan /3").map_err(FormatError)?;
        Ok(plan)
    }

    /// [`Plan3::read`] for the run of the plan (its admission, its runner, its status) and the plan's own check: a
    /// vertex cut is read, not refused. The caller states what it does with [`Plan3Header::vertex_cut`].
    ///
    /// # Errors
    ///
    /// [`FormatError`] naming the first defect.
    pub fn read_with_cut(text: &str) -> Result<Self, FormatError> {
        let bad = |s: String| FormatError(format!("plan /3: {s}"));
        let doc: Value = serde_json::from_str(text).map_err(|e| bad(format!("not JSON: {e}")))?;
        // the stage scope: an optional key, read by the one filter's own reader
        let stage_scope = super::StageScope::read_stamp(&doc).map_err(bad)?;
        let scoped = doc.get(super::STAGE_SCOPE_FIELD).is_some();
        if scoped && !stage_scope.is_restricted() {
            return Err(bad(format!(
                "{} is stated as full: a full plan carries no stage scope (refused)",
                super::STAGE_SCOPE_FIELD
            )));
        }
        let mut keys = vec![
                "format",
                "formulation",
                "generated_utc",
                "order",
                "model",
                "index_model_sha256",
                "port_model",
                "class_authority",
                "tool_commit",
                "tool_binary_sha256",
                "class_bases_sha256",
                "complete",
                "chunk_rule",
                "stages",
                "selection",
                "groups_rule",
                "status_rule",
                "refusal_names",
                "proof_routes",
                "totals",
                "groups",
            ];
        if scoped {
            keys.push(super::STAGE_SCOPE_FIELD);
        }
        // the model admission pin: an optional key, a lower-case sha256 when present (never null)
        let model_admission_sha256 = match doc.get(MODEL_ADMISSION_FIELD) {
            None => None,
            Some(Value::String(h)) if is_sha256_hex(h) => Some(h.clone()),
            Some(other) => {
                return Err(bad(format!(
                    "{MODEL_ADMISSION_FIELD} is {other}, not a lower-case sha256 (refused)"
                )));
            }
        };
        if model_admission_sha256.is_some() {
            keys.push(MODEL_ADMISSION_FIELD);
        }
        // the vertex cut: one optional key
        let vertex_cut = VertexCut::read_stamp(&doc).map_err(bad)?;
        keys.extend(vertex_cut.key().map(|(key, _)| key));
        if vertex_cut == VertexCut::LoopOrderZero && model_admission_sha256.is_some() {
            return Err(bad(format!(
                "{}: {MODEL_ADMISSION_FIELD} beside {}: the cut's graphs use no counterterm (refused)",
                crate::pre_use_route::STATED_NOT_REQUIRED,
                vertex_cut.describe()
            )));
        }
        let o = exact_keys(&doc, &keys, "plan /3")?;
        let s = |k: &str| -> Result<String, FormatError> {
            o[k].as_str()
                .map(str::to_owned)
                .ok_or_else(|| bad(format!("{k} is not a string")))
        };
        if s("format")? != PLAN3_FORMAT || s("formulation")? != FORMULATION {
            return Err(bad(format!(
                "format {} / formulation {}",
                o["format"], o["formulation"]
            )));
        }
        for (k, want) in [
            ("class_authority", super::CLASS_AUTHORITY),
            ("selection", vertex_cut.selection().unwrap_or(crate::native_enumeration::SELECTION)),
            ("groups_rule", GROUPS_RULE),
        ] {
            if s(k)? != want {
                return Err(bad(format!("{k} is not this build's text")));
            }
        }
        // a plan declares its routes: this build's, or those of a plan made before route 4 (its status rule with
        // them); a class's route must be one its plan declares. A cut plan has its own rule, and no older one
        let rule = vertex_cut.status_rule().unwrap_or(STATUS_RULE);
        let routes: &[&str] = if s("status_rule")? == rule && o["proof_routes"] == json!(PROOF_ROUTES) {
            PROOF_ROUTES
        } else if !vertex_cut.is_cut()
            && s("status_rule")? == STATUS_RULE_BEFORE_D0A
            && o["proof_routes"] == json!(PROOF_ROUTES_BEFORE_D0A)
        {
            PROOF_ROUTES_BEFORE_D0A
        } else {
            return Err(bad("status_rule and proof_routes are not a pair this build reads".into()));
        };
        if o["refusal_names"] != json!(REFUSAL_NAMES) {
            return Err(bad("refusal_names are not this build's list".into()));
        }
        let mo = exact_keys(
            &o["model"],
            &["name", "sha256", "fingerprint"],
            "plan /3.model",
        )?;
        let cr = exact_keys(
            &o["chunk_rule"],
            &["max_graphs_per_chunk", "rule"],
            "plan /3.chunk_rule",
        )?;
        if cr["rule"] != super::CHUNK_RULE {
            return Err(bad("chunk_rule.rule is not this build's text".into()));
        }
        let order = o["order"]
            .as_u64()
            .and_then(|x| usize::try_from(x).ok())
            .ok_or_else(|| bad("order".into()))?;
        vertex_cut.check_order(order).map_err(bad)?;
        let header = Plan3Header {
            generated_utc: s("generated_utc")?,
            order,
            model_name: mo["name"]
                .as_str()
                .ok_or_else(|| bad("model.name".into()))?
                .to_owned(),
            model_sha256: mo["sha256"]
                .as_str()
                .ok_or_else(|| bad("model.sha256".into()))?
                .to_owned(),
            model_fingerprint: mo["fingerprint"]
                .as_str()
                .ok_or_else(|| bad("model.fingerprint".into()))?
                .to_owned(),
            index_model_sha256: s("index_model_sha256")?,
            port_model: s("port_model")?,
            tool_commit: s("tool_commit")?,
            tool_binary_sha256: s("tool_binary_sha256")?,
            max_graphs_per_chunk: cr["max_graphs_per_chunk"]
                .as_u64()
                .and_then(|x| usize::try_from(x).ok())
                .filter(|x| *x >= 1)
                .ok_or_else(|| bad("chunk_rule.max_graphs_per_chunk".into()))?,
            stages: o["stages"].clone(),
            stage_scope,
            model_admission_sha256,
            vertex_cut,
            class_bases_sha256: match &o["class_bases_sha256"] {
                Value::Null => None,
                v => Some(
                    v.as_str()
                        .ok_or_else(|| bad("class_bases_sha256".into()))?
                        .to_owned(),
                ),
            },
        };
        let mut classes = Vec::new();
        let mut ids = BTreeSet::new();
        for (i, g) in o["groups"]
            .as_array()
            .ok_or_else(|| bad("groups is not a list".into()))?
            .iter()
            .enumerate()
        {
            let c = read_class(g, order, vertex_cut, &format!("groups[{i}]"), routes)?;
            if !ids.insert(c.id.clone()) {
                return Err(bad(format!("class {} listed twice", c.id)));
            }
            let again = c.to_json(header.max_graphs_per_chunk);
            if &again != g {
                return Err(bad(format!(
                    "groups[{i}] ({}): a derived field differs from its recomputation",
                    c.id
                )));
            }
            classes.push(c);
        }
        let plan = Plan3 { header, classes };
        if o["totals"] != totals(&plan.classes) {
            return Err(bad("totals differ from their recomputation".into()));
        }
        if o["complete"] != json!(plan.complete()) {
            return Err(bad("complete differs from its recomputation".into()));
        }
        Ok(plan)
    }

    /// Refuses a plan that is not complete (a run takes a complete plan only).
    ///
    /// # Errors
    ///
    /// The pending classes, or the class bases not read.
    pub fn require_complete(&self) -> Result<(), String> {
        if self.header.class_bases_sha256.is_none() {
            return Err("plan /3 not complete: class_bases.jsonl was not read".into());
        }
        let pending: Vec<&str> = self
            .classes
            .iter()
            .filter(|c| c.status.is_none() && self.header.needs(c))
            .map(|c| c.id.as_str())
            .collect();
        if !pending.is_empty() {
            return Err(format!(
                "plan /3 not complete: {} classes pending: {pending:?}",
                pending.len()
            ));
        }
        Ok(())
    }

    /// Re-runs every embedded proof on the model of the run (a proof of vanishing is re-run at admission) and
    /// compares it with the plan's. Returns the number re-run. First every class is BOUND TO ITS IDENTITY
    /// ([`class_identity`]): a proof is re-run only for the class the model says it is, never for a tuple the
    /// document puts under another class's name.
    ///
    /// # Errors
    ///
    /// Every class whose identity does not match (`ClassIdentity`) or whose proof is not reproduced, by id.
    pub fn verify_proofs(&self, ctx: &ProofContext) -> Result<usize, String> {
        if ctx.scheme.model_sha256 != self.header.model_sha256 {
            return Err(format!(
                "the proofs are re-run on the model {}, the plan's model is {}",
                ctx.scheme.model_sha256, self.header.model_sha256
            ));
        }
        let mut bad = Vec::new();
        for c in &self.classes {
            if let Err(e) = class_identity(ctx, c) {
                bad.push(format!("ClassIdentity: {}: {e}", c.id));
            }
        }
        if !bad.is_empty() {
            return Err(bad.join("; "));
        }
        let mut n = 0;
        for c in self
            .classes
            .iter()
            .filter(|c| c.status == Some(ClassStatus::ProvedEmpty))
        {
            n += 1;
            let again = if c.legs.is_empty() {
                structure_route(ctx, &c.class_fields)
            } else {
                empty_proof(ctx, self.header.order, self.header.vertex_cut, c)
            };
            match again {
                Ok(p) if Some(&p) == c.proof.as_ref() => {}
                Ok(_) => bad.push(format!("{}: the re-run proof differs", c.id)),
                Err(e) => bad.push(format!("{}: not reproduced: {e}", c.id)),
            }
        }
        if bad.is_empty() {
            Ok(n)
        } else {
            Err(bad.join("; "))
        }
    }
}

/// The identity of a plan class against the model: its id is its fields joined by `_`; its ghost number is the sum
/// of the port's field ghost numbers; for a class with a tuple, every leg `k` carries the class field `k`, its
/// position `k + 1`, the ONE particle of the model file that writes that field (the scheme's reverse map, as the
/// plan was made: `class_legs`) and that particle's antiparticle flag, and the tuple's ghost number in the model
/// file is the class's. A proof re-run on a class that passes this is a proof for THAT class; a document that puts
/// one class's tuple under another's name is refused here.
///
/// # Errors
///
/// The first mismatch, named.
pub fn class_identity(ctx: &ProofContext, c: &Plan3Class) -> Result<(), String> {
    if c.id != c.class_fields.join("_") {
        return Err(format!("the id {:?} is not the class fields {:?} joined", c.id, c.class_fields));
    }
    let mut g = 0i64;
    for f in &c.class_fields {
        let info = ctx
            .port
            .fields()
            .get(f)
            .ok_or_else(|| format!("the port model has no field {f:?}"))?;
        g += i64::from(info.ghost_number);
    }
    if g != i64::from(c.ghost_number) {
        return Err(format!("ghost number {} in the plan, {g} by the port's fields {:?}", c.ghost_number, c.class_fields));
    }
    if c.legs.is_empty() {
        return Ok(());
    }
    if c.legs.len() != c.class_fields.len() {
        return Err(format!("{} legs for {} class fields", c.legs.len(), c.class_fields.len()));
    }
    for (k, (leg, f)) in c.legs.iter().zip(&c.class_fields).enumerate() {
        let names: Vec<&String> = ctx
            .scheme
            .particles
            .iter()
            .filter(|(_, p)| p.field.as_deref() == Some(f.as_str()))
            .map(|(n, _)| n)
            .collect();
        let [p] = names.as_slice() else {
            return Err(format!("the model file writes the field {f:?} by {} particles {names:?}", names.len()));
        };
        let anti = ctx.scheme.particles.get(*p).is_some_and(|i| i.pdg < 0);
        if leg.particle != **p || leg.field != *f || leg.leg as usize != k + 1 || leg.antiparticle != anti {
            return Err(format!(
                "leg {} is (field {:?}, particle {:?}, position {}, antiparticle {}), the model gives the class field {f:?} the particle {p:?} at position {} (antiparticle {anti})",
                k + 1,
                leg.field,
                leg.particle,
                leg.leg,
                leg.antiparticle,
                k + 1
            ));
        }
    }
    let tuple = c.tuple();
    let n = ctx.scheme.ghost_number(&tuple).map_err(|e| e.to_string())?;
    if n != i64::from(c.ghost_number) {
        return Err(format!("the tuple {tuple:?} has ghost number {n} in the model file, the plan says {}", c.ghost_number));
    }
    Ok(())
}

fn read_class(
    g: &Value,
    order: usize,
    cut: VertexCut,
    ctx: &str,
    routes: &[&str],
) -> Result<Plan3Class, FormatError> {
    let bad = |s: String| FormatError(format!("plan /3 {ctx}: {s}"));
    let o = exact_keys(
        g,
        &[
            "id",
            "class_id",
            "class_fields",
            "ghost_number",
            "n_point",
            "has_source",
            "field_kinds",
            "stage",
            "legs",
            "graphs",
            "chunks",
            "basis",
            "status",
            "proof",
            "refusal",
        ],
        ctx,
    )?;
    let strs = |v: &Value, k: &str| -> Result<Vec<String>, FormatError> {
        v.as_array()
            .ok_or_else(|| bad(format!("{k} is not a list")))?
            .iter()
            .map(|x| {
                x.as_str()
                    .map(str::to_owned)
                    .ok_or_else(|| bad(format!("{k}: not a string")))
            })
            .collect()
    };
    let class_fields = strs(&o["class_fields"], "class_fields")?;
    let id = o["id"].as_str().ok_or_else(|| bad("id".into()))?.to_owned();
    if id != class_fields.join("_") {
        return Err(bad(format!("id {id} is not the class fields joined by _")));
    }
    let mut field_kinds = BTreeMap::new();
    for (k, v) in o["field_kinds"]
        .as_object()
        .ok_or_else(|| bad("field_kinds".into()))?
    {
        field_kinds.insert(
            k.clone(),
            v.as_u64()
                .and_then(|x| usize::try_from(x).ok())
                .ok_or_else(|| bad("field_kinds".into()))?,
        );
    }
    let stage = match o["stage"].as_str().ok_or_else(|| bad("stage".into()))? {
        "unlisted" => None,
        s => Some(s.to_owned()),
    };
    let mut legs = Vec::new();
    for (k, l) in o["legs"]
        .as_array()
        .ok_or_else(|| bad("legs".into()))?
        .iter()
        .enumerate()
    {
        let lo = exact_keys(
            l,
            &["leg", "field", "particle", "antiparticle", "slots"],
            &format!("{ctx}.legs[{k}]"),
        )?;
        let leg = PlanLeg {
            leg: lo["leg"]
                .as_u64()
                .and_then(|x| u32::try_from(x).ok())
                .ok_or_else(|| bad("leg".into()))?,
            field: lo["field"]
                .as_str()
                .ok_or_else(|| bad("leg field".into()))?
                .to_owned(),
            particle: lo["particle"]
                .as_str()
                .ok_or_else(|| bad("leg particle".into()))?
                .to_owned(),
            antiparticle: lo["antiparticle"]
                .as_bool()
                .ok_or_else(|| bad("leg antiparticle".into()))?,
            slots: lo["slots"]
                .as_array()
                .ok_or_else(|| bad("leg slots".into()))?
                .iter()
                .enumerate()
                .map(|(s, x)| SlotInfo::read(x, &format!("{ctx}.legs[{k}].slots[{s}]")))
                .collect::<Result<_, _>>()?,
        };
        if leg.leg as usize != k + 1 || class_fields.get(k) != Some(&leg.field) {
            return Err(bad(format!(
                "legs[{k}] is not class leg {} of field {:?}",
                k + 1,
                class_fields.get(k)
            )));
        }
        legs.push(leg);
    }
    if !legs.is_empty() && legs.len() != class_fields.len() {
        return Err(bad(
            "a leg list that is neither empty nor one leg per class field".into(),
        ));
    }
    let graphs = match &o["graphs"] {
        Value::Null => None,
        v => {
            let m = v.as_object().ok_or_else(|| bad("graphs".into()))?;
            let loops = cut.loops(order);
            if cut.is_cut()
                && let Some(k) = m.keys().find(|k| *k != "total" && k.parse::<usize>().map_or(true, |l| !loops.contains(&l)))
            {
                return Err(bad(format!(
                    "{}: the class {id} counts graphs of {k} loops at order {order}: {} has graphs of {loops:?} loops \
                     only (refused)",
                    cut.outside(),
                    cut.describe()
                )));
            }
            let mut out = BTreeMap::new();
            for l in loops {
                out.insert(
                    l,
                    m.get(&l.to_string())
                        .and_then(Value::as_u64)
                        .and_then(|x| usize::try_from(x).ok())
                        .ok_or_else(|| bad(format!("graphs.{l}")))?,
                );
            }
            Some(out)
        }
    };
    let basis = match &o["basis"] {
        Value::Null => None,
        v => {
            let bo = exact_keys(v, &["id", "sha256", "dimension"], &format!("{ctx}.basis"))?;
            Some(BasisRef {
                id: bo["id"]
                    .as_str()
                    .ok_or_else(|| bad("basis.id".into()))?
                    .to_owned(),
                sha256: bo["sha256"]
                    .as_str()
                    .ok_or_else(|| bad("basis.sha256".into()))?
                    .to_owned(),
                dimension: bo["dimension"]
                    .as_u64()
                    .and_then(|x| usize::try_from(x).ok())
                    .ok_or_else(|| bad("basis.dimension".into()))?,
            })
        }
    };
    let status = match &o["status"] {
        Value::Null => None,
        v => Some(v.as_str().and_then(ClassStatus::parse).ok_or_else(|| {
            bad(format!(
                "status {v} is not generated / proved empty / refused / null"
            ))
        })?),
    };
    let refusal = match &o["refusal"] {
        Value::Null => None,
        v => {
            let ro = exact_keys(v, &["name", "detail"], &format!("{ctx}.refusal"))?;
            let name = ro["name"]
                .as_str()
                .ok_or_else(|| bad("refusal.name".into()))?;
            if !REFUSAL_NAMES.contains(&name) {
                return Err(bad(format!(
                    "refusal name {name:?} is not in the closed list"
                )));
            }
            Some(ClassRefusalRef::new(
                name,
                ro["detail"]
                    .as_str()
                    .ok_or_else(|| bad("refusal.detail".into()))?,
            ))
        }
    };
    let proof = match &o["proof"] {
        Value::Null => None,
        v => {
            let po = exact_keys(v, &["route", "proof"], &format!("{ctx}.proof"))?;
            let r = po["route"].as_str().unwrap_or_default();
            if !routes.contains(&r) {
                return Err(bad(format!(
                    "proof route {r:?} is not admitted by the plan's routes {routes:?} (never rigid-su2)"
                )));
            }
            Some(v.clone())
        }
    };
    let total: Option<usize> = graphs.as_ref().map(|g| g.values().sum());
    let ok = match status {
        None => refusal.is_none() && proof.is_none() && basis.is_none(),
        Some(ClassStatus::Generated) => {
            total.is_some_and(|t| t > 0) && refusal.is_none() && proof.is_none() && !legs.is_empty()
        }
        Some(ClassStatus::ProvedEmpty) => {
            proof.is_some() && refusal.is_none() && basis.is_none() && total.is_none_or(|t| t == 0)
        }
        Some(ClassStatus::Refused) => refusal.is_some() && proof.is_none() && basis.is_none(),
    };
    if !ok {
        return Err(bad(format!(
            "status {:?} inconsistent with graphs {total:?}, basis {}, proof {}, refusal {}",
            status.map(ClassStatus::as_str),
            basis.is_some(),
            proof.is_some(),
            refusal.is_some()
        )));
    }
    if status == Some(ClassStatus::ProvedEmpty)
        && legs.is_empty()
        && proof
            .as_ref()
            .is_some_and(|p| p["route"] != "zero-by-structure")
    {
        return Err(bad(
            "a class without particles is proved empty only by the structure route".into(),
        ));
    }
    let ghost_number = o["ghost_number"]
        .as_i64()
        .and_then(|x| i32::try_from(x).ok())
        .ok_or_else(|| bad("ghost_number".into()))?;
    Ok(Plan3Class {
        id,
        class_fields,
        ghost_number,
        field_kinds,
        stage,
        legs,
        graphs,
        basis,
        status,
        proof,
        refusal,
        before: None,
    })
}
