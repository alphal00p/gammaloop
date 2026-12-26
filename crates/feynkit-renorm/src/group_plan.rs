//! The plan of ALL groups of an order step (`gamma5-twoloop-plan/1`).
//!
//! A GROUP is one component tuple of external legs of one class: the engine
//! renormalises all graphs of a group in one process (or in chunks of graphs,
//! summed exactly afterwards). The plan lists every group the order step
//! needs:
//!
//! - the classes are the port's enumeration of the model
//!   ([`crate::orders::model_fit_classes`], ghost number 0, then 1; sources
//!   included): the authority, the same list as the driver's class-list guard
//!   (`gammaloop_renorm_forest::backend::run_class_list`). No handed-in list;
//! - the component tuples of a class ([`Scheme::component_tuples`] of the
//!   Feynman-rule model file) fall into ORBITS under the permutations of
//!   identical legs (legs of the same field); one representative per orbit is
//!   a group ([`orbits_of`], [`ORBIT_CONVENTION`]); the other members are
//!   obtained from its record by the exact relabelling
//!   `gammalooprs::uv::relabel` (format /2);
//! - a group's graphs are counted natively by the generator, without building
//!   them ([`crate::group_graphs::count_group_diagrams`], with
//!   [`Legs::ClassTuple`]: the counts of the generation); a group without a
//!   graph carries the generator's refusal as `no_graphs_reason` (never a
//!   silent zero), a class whose tuples cannot be formed carries the refusal
//!   by name;
//! - the chunks of a group follow ONE stated rule ([`chunk_bounds`]): the
//!   graphs sorted by id, cut into `ceil(total / max)` contiguous slices of
//!   balanced sizes. No cost model.
//!
//! The document is written by the command `feynkit-group-graphs plan`; it is
//! PUBLIC (a dashboard reads it): it holds no host path, user or account
//! name.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use serde_json::{Value, json};

use crate::fields::FieldKind;
use crate::group_graphs::{GroupError, GroupRequest, Legs, Scheme, count_group_diagrams};

pub mod generator_dot;
pub mod plan3;
#[cfg(feature = "native")]
pub mod sealed;
pub mod vertex_cut;

/// The format name of the plan document.
pub const PLAN_FORMAT: &str = "gamma5-twoloop-plan/2";

/// Which function decides the list of classes (written into the plan).
pub const CLASS_AUTHORITY: &str = "feynkit_renorm::orders::model_fit_classes(port model, ghost number) for ghost \
     numbers 0 and 1: the union of the leg classes with full Dirac legs and the classes of the all-order \
     enumeration, sources included (the driver's class-list guard run_class_list reads the same function)";

/// The chunk rule (written into the plan).
pub const CHUNK_RULE: &str = "the graphs of a group sorted by id, cut into ceil(total / max_graphs_per_chunk) \
     contiguous slices of balanced sizes (sizes differ by at most one); a group of at most max_graphs_per_chunk \
     graphs is one chunk";

/// The convention of `orbit.members` (written into the plan's header).
pub const ORBIT_CONVENTION: &str = "a group is the representative of an orbit: the ordered component tuples of its class that differ only by a permutation of identical legs (legs of the same field of the class); the representative is the lexicographically smallest tuple in the class's leg order; for a member of the orbit, components[i] is the particle of the representative's leg permutation[i] (positions counted from 0 in the group's leg order; the representative itself has the identity); sign is the sign the relabelling function (gammalooprs::uv::relabel) applies to the representative's record for that member: the sign of the permutation restricted to the Grassmann-odd legs";

/// What the plan reads of a particle of the model file besides the scheme:
/// its SU(2) (or other) component, its representations and its statistics.
#[derive(Debug, Clone, PartialEq)]
pub struct ParticleExtra {
    /// `multiplet.components` (e.g. `{"W": 1}`), `null` when empty.
    pub component: Value,
    /// `representations` restricted to the groups of `component` (e.g. `{"W": "A"}`), `null` with it.
    pub representation: Value,
    /// `statistics` is `fermionic`.
    pub odd: bool,
}

/// The [`ParticleExtra`] of every particle of a model file.
///
/// # Errors
///
/// A particle without `statistics`, by name.
pub fn particle_extras(model_text: &str) -> Result<BTreeMap<String, ParticleExtra>, String> {
    let v: Value = serde_json::from_str(model_text).map_err(|e| format!("the model file: {e}"))?;
    let mut out = BTreeMap::new();
    for p in v["particles"]
        .as_array()
        .ok_or("the model file has no particles")?
    {
        let name = p["name"]
            .as_str()
            .ok_or("a particle without name")?
            .to_owned();
        let odd = match p["statistics"].as_str() {
            Some("fermionic") => true,
            Some("bosonic") => false,
            other => return Err(format!("particle {name}: statistics {other:?}")),
        };
        let comps = p["multiplet"]["components"]
            .as_object()
            .cloned()
            .unwrap_or_default();
        let (component, representation) = if comps.is_empty() {
            (Value::Null, Value::Null)
        } else {
            let reps: serde_json::Map<String, Value> = comps
                .keys()
                .map(|g| (g.clone(), p["representations"][g].clone()))
                .collect();
            (Value::Object(comps), Value::Object(reps))
        };
        out.insert(
            name,
            ParticleExtra {
                component,
                representation,
                odd,
            },
        );
    }
    Ok(out)
}

/// The stage order of the run (scheduling priority; a group is skipped only by the run's [`StageScope`]).
pub const STAGE_ORDER: [&str; 6] = ["1", "2a", "2b", "2c", "4", "5"];

/// The field that carries a [`StageScope`] in a plan `/3`, a gate verdict, a direct step report and a direct store's
/// provenance. Absent means [`StageScope::Full`]: a `full` document is written without it (byte-identical to the
/// documents written before the scope existed).
pub const STAGE_SCOPE_FIELD: &str = "stage_scope";

/// THE stage filter of a direct run: which tagged stages of the plan `/3` ([`STAGE_ORDER`]) a run computes and a
/// direct step reads. The ONE type the runner's per-stage plan (`gammaloop-renorm-forest`: units, gate, status) and
/// the direct closing's enumeration (records, fits, solve rows, checks) read; nothing else decides whether a stage is
/// in.
///
/// - `full`: stages 1, 2a-2c, 4, 5 (the default, today's behaviour; no stamp is written);
/// - `no_stage5`: stages 1, 2a-2c, 4;
/// - `stages_1_2`: stages 1, 2a-2c (stage 1: ghost zero, `deltaS`; stages 2a-2c: ghost one, `DeltaS`). Stage 4 is then
///   checked AFTER the solve (`direct_closing::stage4_check`), never in the step.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StageScope {
    /// Every stage.
    #[default]
    Full,
    /// Every stage but 5.
    NoStage5,
    /// Stages 1 and 2a-2c.
    Stages12,
}

impl StageScope {
    /// Every scope, widest first.
    pub const ALL: [StageScope; 3] = [StageScope::Full, StageScope::NoStage5, StageScope::Stages12];

    /// The scope's label (`full`, `no_stage5`, `stages_1_2`).
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            StageScope::Full => "full",
            StageScope::NoStage5 => "no_stage5",
            StageScope::Stages12 => "stages_1_2",
        }
    }

    /// The scope of a label.
    ///
    /// # Errors
    ///
    /// `UnknownStageScope` naming the text and the labels.
    pub fn parse(text: &str) -> Result<Self, String> {
        Self::ALL.into_iter().find(|s| s.label() == text).ok_or_else(|| {
            format!(
                "UnknownStageScope: {text:?} is not a stage scope (one of {:?}; refused)",
                Self::ALL.map(StageScope::label)
            )
        })
    }

    /// The stages of the scope, in [`STAGE_ORDER`].
    #[must_use]
    pub fn stages(self) -> &'static [&'static str] {
        match self {
            StageScope::Full => &STAGE_ORDER,
            StageScope::NoStage5 => &["1", "2a", "2b", "2c", "4"],
            StageScope::Stages12 => &["1", "2a", "2b", "2c"],
        }
    }

    /// Whether the scope is restricted (not `full`).
    #[must_use]
    pub fn is_restricted(self) -> bool {
        self != StageScope::Full
    }

    /// Whether a class of the stage `stage` (`None` or `unlisted`: no stage) is in the scope. `full` admits every
    /// class, a stageless one included (today's behaviour).
    ///
    /// # Errors
    ///
    /// Under a restricted scope: `UnlistedStageInScope` for a class without a stage (never silently in or out), and
    /// `UnknownStageScope` for a stage outside [`STAGE_ORDER`].
    pub fn admits(self, stage: Option<&str>) -> Result<bool, String> {
        if self == StageScope::Full {
            return Ok(true);
        }
        match stage {
            None | Some("unlisted") => Err(format!(
                "UnlistedStageInScope: a class without a stage under the stage scope {} (it can be neither kept nor dropped; refused)",
                self.label()
            )),
            Some(s) if !STAGE_ORDER.contains(&s) => Err(format!(
                "UnknownStageScope: the stage {s:?} is not one of {STAGE_ORDER:?} (stage scope {}; refused)",
                self.label()
            )),
            Some(s) => Ok(self.stages().contains(&s)),
        }
    }

    /// Whether every stage of `other` is a stage of `self` (a run of scope `self` holds the data a reader of scope
    /// `other` needs).
    #[must_use]
    pub fn covers(self, other: StageScope) -> bool {
        other.stages().iter().all(|s| self.stages().contains(s))
    }

    /// Whether a result of this scope was checked by stage 4 in its own step.
    #[must_use]
    pub fn checks_stage4(self) -> bool {
        self.stages().contains(&"4")
    }

    /// The scope a document states: its [`STAGE_SCOPE_FIELD`] (absent or `null`: `full`).
    ///
    /// # Errors
    ///
    /// `UnknownStageScope` for a value that is not a known label.
    pub fn read_stamp(doc: &Value) -> Result<Self, String> {
        match &doc[STAGE_SCOPE_FIELD] {
            Value::Null => Ok(StageScope::Full),
            Value::String(s) => Self::parse(s),
            other => Err(format!(
                "UnknownStageScope: {STAGE_SCOPE_FIELD} is {other}, not a label (refused)"
            )),
        }
    }

    /// Writes the scope into `doc` (an object): [`STAGE_SCOPE_FIELD`] for a restricted scope; nothing for `full`
    /// (byte-identical documents).
    pub fn stamp(self, doc: &mut Value) {
        if self.is_restricted()
            && let Some(o) = doc.as_object_mut()
        {
            o.insert(STAGE_SCOPE_FIELD.to_owned(), json!(self.label()));
        }
    }

    /// The scope's reason, the text a fit on the scope's classes is marked with (`ClassSelection::Subset`).
    #[must_use]
    pub fn reason(self) -> String {
        format!(
            "the stage scope {} (stages {})",
            self.label(),
            self.stages().join(", ")
        )
    }

    /// The rows of a plan `/3` in the scope, as `(canonical class fields, stage)`, and those out of it.
    ///
    /// # Errors
    ///
    /// [`StageScope::admits`]'s refusals, every row named at once.
    pub fn split_plan(
        self,
        plan: &plan3::Plan3,
    ) -> Result<ScopedClasses, String> {
        let mut out = ScopedClasses::default();
        let mut bad = Vec::new();
        for c in &plan.classes {
            let mut key = c.class_fields.clone();
            key.sort();
            out.stage_of.insert(key.clone(), c.stage.clone().unwrap_or_default());
            match self.admits(c.stage.as_deref()) {
                Ok(true) => {
                    out.kept.insert(key);
                }
                Ok(false) => {
                    out.dropped.insert(key, c.stage.clone().unwrap_or_default());
                }
                Err(e) => bad.push(format!("{}: {e}", c.id)),
            }
        }
        if bad.is_empty() {
            Ok(out)
        } else {
            Err(bad.join("; "))
        }
    }
}

impl std::fmt::Display for StageScope {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.label())
    }
}

/// Two plans `/3` that are ONE plan but for the stage scope (the ONE comparison of the F1 comparison and of the seed
/// route's scope extension, `gammaloop-renorm-forest` `multiplet::seal_seed_partition`): equal in compact JSON once
/// ONLY the top-level [`STAGE_SCOPE_FIELD`] is removed from each (the complete enumeration, labels, proofs and
/// `generated_utc` kept). Returns the sha256 of that common form.
///
/// # Errors
///
/// The top-level keys whose values differ beyond the stamp, named.
pub fn plans_equal_but_scope(p1: &Value, p2: &Value) -> Result<String, String> {
    let strip = |p: &Value| {
        let mut q = p.clone();
        if let Some(o) = q.as_object_mut() {
            o.remove(STAGE_SCOPE_FIELD);
        }
        q
    };
    let (a, b) = (strip(p1), strip(p2));
    let bytes = |v: &Value| serde_json::to_vec(v).map_err(|e| e.to_string());
    let (ta, tb) = (bytes(&a)?, bytes(&b)?);
    if ta == tb {
        return Ok(crate::group_graphs::sha256_hex(&ta));
    }
    let mut keys: BTreeSet<&String> = BTreeSet::new();
    for o in [a.as_object(), b.as_object()].into_iter().flatten() {
        keys.extend(o.keys());
    }
    let differ: Vec<&String> = keys.into_iter().filter(|k| a.get(k.as_str()) != b.get(k.as_str())).collect();
    Err(format!("the two plans differ beyond the {STAGE_SCOPE_FIELD} stamp, in {differ:?}"))
}

/// The classes of a plan `/3` split by a [`StageScope`] (fields sorted, the identity of a physical class).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ScopedClasses {
    /// The classes in the scope.
    pub kept: BTreeSet<Vec<String>>,
    /// The classes out of it, with their stage.
    pub dropped: BTreeMap<Vec<String>, String>,
    /// The stage of every class of the plan, kept or dropped (`""` for a row without one, under `full` only).
    pub stage_of: BTreeMap<Vec<String>, String>,
}

impl ScopedClasses {
    /// Whether the class (any leg order) is in the scope.
    #[must_use]
    pub fn keeps(&self, class: &[String]) -> bool {
        let mut key = class.to_vec();
        key.sort();
        self.kept.contains(&key)
    }
}

/// The stage of every class of the caller's stage table (`class` and `stage` columns, tab separated,
/// header first), keyed by the class's fields sorted.
///
/// # Errors
///
/// A table without those columns, a class listed twice, a stage outside [`STAGE_ORDER`].
pub fn read_stages(text: &str) -> Result<BTreeMap<Vec<String>, String>, String> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines
        .next()
        .ok_or("an empty stage table")?
        .split('\t')
        .collect();
    let col = |n: &str| {
        head.iter()
            .position(|h| *h == n)
            .ok_or(format!("the stage table has no column {n:?}"))
    };
    let (ci, si) = (col("class")?, col("stage")?);
    let mut out = BTreeMap::new();
    for l in lines.filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        let mut class: Vec<String> = f
            .get(ci)
            .ok_or("a short row")?
            .split_whitespace()
            .map(str::to_owned)
            .collect();
        class.sort();
        let stage = f.get(si).ok_or("a short row")?.trim().to_owned();
        if !STAGE_ORDER.contains(&stage.as_str()) {
            return Err(format!(
                "class {class:?}: stage {stage:?} is not one of {STAGE_ORDER:?}"
            ));
        }
        if out.insert(class.clone(), stage).is_some() {
            return Err(format!("class {class:?} listed twice in the stage table"));
        }
    }
    Ok(out)
}

/// One member of an orbit: its components in leg order, the permutation
/// (`components[i] = representative[permutation[i]]`) and the sign.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OrbitMember {
    pub components: Vec<String>,
    pub permutation: Vec<usize>,
    pub sign: i64,
}

/// The sign of a permutation restricted to the legs `odd` (the same rule as
/// `gammalooprs::uv::relabel::restricted_sign`).
pub fn restricted_sign(pi: &[usize], odd: &[bool]) -> i64 {
    let image: Vec<usize> = (0..pi.len()).filter(|i| odd[*i]).map(|i| pi[i]).collect();
    let mut inversions = 0usize;
    for a in 0..image.len() {
        for b in a + 1..image.len() {
            if image[a] > image[b] {
                inversions += 1;
            }
        }
    }
    if inversions % 2 == 0 { 1 } else { -1 }
}

/// The permutation that maps `rep` onto `member` (`member[i] = rep[pi[i]]`),
/// legs mapped only within the same field of `class`; each `i` takes the
/// smallest unused position. `None` when `member` is not in `rep`'s orbit.
pub fn orbit_permutation(
    class: &[String],
    rep: &[String],
    member: &[String],
) -> Option<Vec<usize>> {
    let mut used = vec![false; rep.len()];
    let mut pi = Vec::with_capacity(rep.len());
    for i in 0..member.len() {
        let j =
            (0..rep.len()).find(|j| !used[*j] && class[*j] == class[i] && rep[*j] == member[i])?;
        used[j] = true;
        pi.push(j);
    }
    Some(pi)
}

/// The orbits of the tuples of a class: (representative, members with the
/// representative first, then the others sorted).
pub fn orbits_of(
    class: &[String],
    tuples: &[Vec<String>],
    extras: &BTreeMap<String, ParticleExtra>,
) -> Vec<(Vec<String>, Vec<OrbitMember>)> {
    let mut by: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    for t in tuples {
        by.entry(orbit_key(class, t)).or_default().push(t.clone());
    }
    let mut out = Vec::new();
    for (_, mut ts) in by {
        ts.sort();
        ts.dedup();
        let rep = ts[0].clone();
        let odd: Vec<bool> = rep
            .iter()
            .map(|p| extras.get(p).is_some_and(|e| e.odd))
            .collect();
        let members = ts
            .iter()
            .map(|m| {
                let pi = orbit_permutation(class, &rep, m).expect("a member of the orbit");
                let sign = restricted_sign(&pi, &odd);
                OrbitMember {
                    components: m.clone(),
                    permutation: pi,
                    sign,
                }
            })
            .collect();
        out.push((rep, members));
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

/// One group of the plan (the cheap fields, known before any count).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlanGroup {
    /// Stable readable id: `<class fields joined by _>__<particles joined by _>`.
    pub id: String,
    /// The class: its fields in canonical order, joined by a space.
    pub class_id: String,
    pub class_fields: Vec<String>,
    /// The written particles, one per leg in class leg order (empty for a
    /// class whose tuples could not be formed).
    pub tuple: Vec<String>,
    pub ghost_number: i32,
    /// Per leg: field, particle, antiparticle (negative PDG code).
    pub legs: Vec<(String, String, bool)>,
    /// Per leg: the model file's component and representation (or nulls).
    pub leg_extras: Vec<(Value, Value)>,
    /// The orbit (the representative first); empty for a refused class.
    pub orbit: Vec<OrbitMember>,
    /// The class's stage (`None`: not in the stage table: scheduled last).
    pub stage: Option<String>,
    /// Leg counts by kind: vector, fermion, scalar, ghost, source.
    pub field_kinds: BTreeMap<String, usize>,
    /// Why the class's tuples could not be formed (no group can be run).
    pub refusal: Option<String>,
}

impl PlanGroup {
    /// Whether a source leg is present.
    pub fn has_source(&self) -> bool {
        self.field_kinds.get("source").copied().unwrap_or(0) > 0
    }
    /// The sorted distinct field names.
    pub fn fields(&self) -> Vec<String> {
        self.class_fields
            .iter()
            .cloned()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    }
}

/// The result of counting one group's graphs by generating them.
#[derive(Debug, Clone, PartialEq)]
pub enum GroupCount {
    /// Graphs per loop count (every loop count `1..=order` present).
    Counted {
        per_loops: BTreeMap<usize, usize>,
        seconds: f64,
    },
    /// The generator refused or failed (by name).
    Error { message: String, seconds: f64 },
}

impl GroupCount {
    /// The total number of graphs, if counted.
    pub fn total(&self) -> Option<usize> {
        match self {
            GroupCount::Counted { per_loops, .. } => Some(per_loops.values().sum()),
            GroupCount::Error { .. } => None,
        }
    }

    /// The count as stored in a counts file.
    pub fn to_json(&self, id: &str) -> Value {
        match self {
            GroupCount::Counted { per_loops, seconds } => json!({
                "id": id,
                "per_loops": per_loops.iter().map(|(l, n)| (l.to_string(), json!(n))).collect::<serde_json::Map<_, _>>(),
                "seconds": seconds,
            }),
            GroupCount::Error { message, seconds } => {
                json!({"id": id, "error": message, "seconds": seconds})
            }
        }
    }

    /// The count read back from [`GroupCount::to_json`].
    pub fn from_json(v: &Value) -> Option<GroupCount> {
        let seconds = v["seconds"].as_f64().unwrap_or(0.0);
        if let Some(e) = v["error"].as_str() {
            return Some(GroupCount::Error {
                message: e.to_owned(),
                seconds,
            });
        }
        let mut per_loops = BTreeMap::new();
        for (l, n) in v["per_loops"].as_object()? {
            per_loops.insert(l.parse().ok()?, usize::try_from(n.as_u64()?).ok()?);
        }
        Some(GroupCount::Counted { per_loops, seconds })
    }
}

/// The kind name of a field kind in the plan's `field_kinds`.
pub fn kind_name(kind: &FieldKind) -> &'static str {
    match kind {
        FieldKind::Gauge => "vector",
        FieldKind::Fermion | FieldKind::FermionBar => "fermion",
        FieldKind::Scalar | FieldKind::ScalarConj => "scalar",
        FieldKind::Ghost | FieldKind::Antighost => "ghost",
        FieldKind::Source => "source",
        FieldKind::Auxiliary => "auxiliary",
    }
}

/// The classes of the order step: the port's enumeration of `port`
/// ([`crate::orders::model_fit_classes`]) at ghost number 0, then 1, with
/// their ghost numbers. A class listed at both ghost numbers is refused.
///
/// # Errors
///
/// The enumeration's refusals, by name.
pub fn plan_classes(port: &crate::spec::Model) -> Result<Vec<(i32, Vec<String>)>, String> {
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for ghost in [0, 1] {
        for class in crate::orders::model_fit_classes(port, ghost)
            .map_err(|e| format!("the port's enumeration (ghost number {ghost}): {e}"))?
        {
            if !seen.insert(class.clone()) {
                return Err(format!("the class {class:?} is enumerated twice (refused)"));
            }
            out.push((ghost, class));
        }
    }
    Ok(out)
}

/// The group id of a tuple of a class.
pub fn group_id(class: &[String], tuple: &[String]) -> String {
    format!("{}__{}", class.join("_"), tuple.join("_"))
}

/// The groups of the classes `classes`: every component tuple of each class
/// in the Feynman-rule model `scheme`, leg kinds from the port's fields.
/// A class whose tuples cannot be formed (a field the model file does not
/// write, a ghost number that differs from the enumeration's) is ONE entry
/// with its refusal.
pub fn plan_groups(
    port: &crate::spec::Model,
    scheme: &Scheme,
    extras: &BTreeMap<String, ParticleExtra>,
    classes: &[(i32, Vec<String>)],
) -> Vec<PlanGroup> {
    let mut out = Vec::new();
    for (ghost, class) in classes {
        let mut kinds: BTreeMap<String, usize> = ["vector", "fermion", "scalar", "ghost", "source"]
            .iter()
            .map(|k| ((*k).to_owned(), 0))
            .collect();
        let mut kind_refusal = None;
        for f in class {
            match port.fields().get(f) {
                Some(info) if info.kind == FieldKind::Auxiliary => {
                    kind_refusal = Some(format!(
                        "the leg {f:?} is an auxiliary (Nakanishi-Lautrup) field: the generator has no such particle"
                    ))
                }
                Some(info) => *kinds.entry(kind_name(&info.kind).to_owned()).or_default() += 1,
                None => kind_refusal = Some(format!("the port model has no field {f:?}")),
            }
        }
        let base = PlanGroup {
            id: String::new(),
            class_id: class.join(" "),
            class_fields: class.clone(),
            tuple: Vec::new(),
            ghost_number: *ghost,
            legs: Vec::new(),
            leg_extras: Vec::new(),
            orbit: Vec::new(),
            stage: None,
            field_kinds: kinds,
            refusal: kind_refusal,
        };
        if base.refusal.is_some() {
            out.push(PlanGroup {
                id: group_id(class, &[]),
                ..base
            });
            continue;
        }
        let tuples = match scheme.component_tuples(class) {
            Ok(t) => t,
            Err(e) => {
                out.push(PlanGroup {
                    id: group_id(class, &[]),
                    refusal: Some(format!("no component tuple: {e}")),
                    ..base
                });
                continue;
            }
        };
        for (tuple, orbit) in orbits_of(class, &tuples, extras) {
            let mut g = PlanGroup {
                id: group_id(class, &tuple),
                tuple: tuple.clone(),
                orbit,
                ..base.clone()
            };
            g.leg_extras = tuple
                .iter()
                .map(|p| {
                    extras
                        .get(p)
                        .map(|e| (e.component.clone(), e.representation.clone()))
                        .unwrap_or((Value::Null, Value::Null))
                })
                .collect();
            match scheme.ghost_number(&tuple) {
                Ok(n) if n == i64::from(*ghost) => {}
                Ok(n) => {
                    g.refusal = Some(format!(
                        "the tuple has ghost number {n} in the model file, the enumeration lists the class at {ghost}"
                    ))
                }
                Err(e) => g.refusal = Some(e.to_string()),
            }
            g.legs = class
                .iter()
                .zip(&tuple)
                .map(|(f, p)| {
                    let anti = scheme.particles.get(p).is_some_and(|i| i.pdg < 0);
                    (f.clone(), p.clone(), anti)
                })
                .collect();
            out.push(g);
        }
    }
    out
}

/// Counts the graphs of a group per loop count without building them
/// ([`count_group_diagrams`]: the generator's count of the diagrams the
/// generation would hand on). The generator's refusal of an empty group is
/// NOT used here: an empty count is returned as such and the plan writes the
/// refusal as `no_graphs_reason` ([`no_graphs_reason`]).
pub fn count_group(model: &Arc<Model>, scheme: &Scheme, order: usize, g: &PlanGroup) -> GroupCount {
    let t = std::time::Instant::now();
    let request = GroupRequest {
        order,
        legs: Legs::ClassTuple {
            fields: g.class_fields.clone(),
            particles: g.tuple.clone(),
        },
        empty_reason: Some(
            "counted for the plan (an empty group is written with its refusal)".into(),
        ),
        one_particle_irreducible: true,
    };
    match count_group_diagrams(model, scheme, &request) {
        Ok(per_loops) => GroupCount::Counted {
            per_loops,
            seconds: t.elapsed().as_secs_f64(),
        },
        Err(e) => GroupCount::Error {
            message: e.to_string(),
            seconds: t.elapsed().as_secs_f64(),
        },
    }
}

/// The refusal the generator gives for a group with no graph (the text of
/// [`GroupError::NoGraphs`]).
pub fn no_graphs_reason(g: &PlanGroup, order: usize, per_loops: &BTreeMap<usize, usize>) -> String {
    GroupError::NoGraphs {
        group: g.class_fields.join("_"),
        order,
        per_loops: per_loops.clone(),
    }
    .to_string()
}

/// The chunks of a group of `total` graphs (sorted by id) for at most `max`
/// graphs per chunk: `ceil(total / max)` contiguous half-open ranges of
/// balanced sizes; no chunk for an empty group.
///
/// ```
/// use feynkit_renorm::group_plan::chunk_bounds;
/// assert_eq!(chunk_bounds(139, 50), vec![(0, 46), (46, 92), (92, 139)]);
/// assert_eq!(chunk_bounds(10, 50), vec![(0, 10)]);
/// assert!(chunk_bounds(0, 50).is_empty());
/// ```
pub fn chunk_bounds(total: usize, max: usize) -> Vec<(usize, usize)> {
    if total == 0 {
        return Vec::new();
    }
    let max = max.max(1);
    let n = total.div_ceil(max);
    (0..n)
        .map(|k| (k * total / n, (k + 1) * total / n))
        .collect()
}

/// The plan entry of a group.
pub fn group_entry(
    g: &PlanGroup,
    order: usize,
    count: Option<&GroupCount>,
    max_chunk: usize,
) -> Value {
    let legs: Vec<Value> = g
        .legs
        .iter()
        .enumerate()
        .map(|(i, (f, p, a))| {
            let (c, r) = g.leg_extras.get(i).cloned().unwrap_or((Value::Null, Value::Null));
            json!({"field": f, "particle": p, "antiparticle": a, "component": c, "representation": r})
        })
        .collect();
    let mut entry = json!({
        "id": g.id,
        "class_id": g.class_id,
        "legs": legs,
        "n_point": g.class_fields.len(),
        "ghost_number": g.ghost_number,
        "has_source": g.has_source(),
        "field_kinds": g.field_kinds,
        "fields": g.fields(),
        "graphs": Value::Null,
        "no_graphs_reason": Value::Null,
        "chunks": Value::Null,
        "stage": g.stage.clone().unwrap_or_else(|| "unlisted".to_owned()),
        "orbit": if g.orbit.is_empty() {
            Value::Null
        } else {
            json!({
                "size": g.orbit.len(),
                "members": g.orbit.iter().map(|m| json!({"components": m.components, "permutation": m.permutation, "sign": m.sign})).collect::<Vec<_>>(),
            })
        },
    });
    if let Some(r) = &g.refusal {
        entry["no_graphs_reason"] = json!(format!("refused before generation: {r}"));
        return entry;
    }
    match count {
        None => {}
        Some(GroupCount::Error { message, .. }) => {
            entry["no_graphs_reason"] =
                json!(format!("the generator refused or failed: {message}"));
        }
        Some(GroupCount::Counted { per_loops, seconds }) => {
            let total: usize = per_loops.values().sum();
            let mut graphs = serde_json::Map::new();
            for l in 1..=order {
                graphs.insert(
                    l.to_string(),
                    json!(per_loops.get(&l).copied().unwrap_or(0)),
                );
            }
            graphs.insert("total".into(), json!(total));
            entry["graphs"] = Value::Object(graphs);
            let _ = seconds;
            if total == 0 {
                entry["no_graphs_reason"] = json!(no_graphs_reason(g, order, per_loops));
            }
            // the number of chunks (the rule is the header's chunk_rule: chunk_bounds)
            entry["chunks"] = json!(chunk_bounds(total, max_chunk).len());
        }
    }
    entry
}

/// Whether every group that can be generated has a count.
pub fn counts_complete(groups: &[PlanGroup], counts: &BTreeMap<String, GroupCount>) -> bool {
    groups
        .iter()
        .filter(|g| g.refusal.is_none())
        .all(|g| counts.contains_key(&g.id))
}

/// The header fields that do not come from the groups.
#[derive(Debug, Clone)]
pub struct PlanHeader {
    pub generated_utc: String,
    pub order: usize,
    pub model_name: String,
    pub model_sha256: String,
    pub port_model: String,
    pub tool_commit: String,
    pub tool_binary_sha256: String,
    pub max_graphs_per_chunk: usize,
    /// The stage table's sha256 and the classes missing on either side.
    pub stages: Value,
}

/// The plan document.
pub fn plan_document(
    h: &PlanHeader,
    classes: &[(i32, Vec<String>)],
    groups: &[PlanGroup],
    counts: &BTreeMap<String, GroupCount>,
) -> Value {
    let complete = counts_complete(groups, counts);
    let entries: Vec<Value> = groups
        .iter()
        .map(|g| group_entry(g, h.order, counts.get(&g.id), h.max_graphs_per_chunk))
        .collect();
    let mut by_ghost: BTreeMap<String, Value> = BTreeMap::new();
    for ghost in [0, 1] {
        let cls = classes.iter().filter(|(gh, _)| *gh == ghost).count();
        let src = classes
            .iter()
            .filter(|(gh, _)| *gh == ghost)
            .filter(|(_, c)| {
                groups
                    .iter()
                    .find(|g| &g.class_fields == c)
                    .is_some_and(PlanGroup::has_source)
            })
            .count();
        let gs: Vec<&PlanGroup> = groups.iter().filter(|g| g.ghost_number == ghost).collect();
        let refused = gs.iter().filter(|g| g.refusal.is_some()).count();
        let counted: Vec<usize> = gs
            .iter()
            .filter_map(|g| counts.get(&g.id)?.total())
            .collect();
        let zero = counted.iter().filter(|n| **n == 0).count();
        let errors = gs
            .iter()
            .filter(|g| matches!(counts.get(&g.id), Some(GroupCount::Error { .. })))
            .count();
        by_ghost.insert(
            ghost.to_string(),
            json!({
                "classes": cls,
                "classes_with_source": src,
                "groups": gs.len() - refused,
                "tuples": gs.iter().filter(|g| g.refusal.is_none()).map(|g| g.orbit.len()).sum::<usize>(),
                "classes_refused_before_generation": refused,
                "groups_counted": counted.len(),
                "groups_without_graphs": zero,
                "groups_count_error": errors,
                "graphs_counted": counted.iter().sum::<usize>(),
            }),
        );
    }
    let mut by_n: BTreeMap<String, Value> = BTreeMap::new();
    for n in groups
        .iter()
        .map(|g| g.class_fields.len())
        .collect::<BTreeSet<_>>()
    {
        let gs: Vec<&PlanGroup> = groups
            .iter()
            .filter(|g| g.class_fields.len() == n && g.refusal.is_none())
            .collect();
        let classes_n = classes.iter().filter(|(_, c)| c.len() == n).count();
        let counted: Vec<usize> = gs
            .iter()
            .filter_map(|g| counts.get(&g.id)?.total())
            .collect();
        by_n.insert(
            n.to_string(),
            json!({
                "classes": classes_n,
                "groups": gs.len(),
                "tuples": gs.iter().map(|g| g.orbit.len()).sum::<usize>(),
                "groups_counted": counted.len(),
                "groups_without_graphs": counted.iter().filter(|x| **x == 0).count(),
                "graphs_counted": counted.iter().sum::<usize>(),
            }),
        );
    }
    let mut by_stage: BTreeMap<String, Value> = BTreeMap::new();
    let stage_of = |g: &PlanGroup| g.stage.clone().unwrap_or_else(|| "unlisted".to_owned());
    let mut stage_names: Vec<String> = STAGE_ORDER.iter().map(|s| (*s).to_owned()).collect();
    if groups
        .iter()
        .any(|g| g.refusal.is_none() && g.stage.is_none())
    {
        stage_names.push("unlisted".to_owned());
    }
    for st in stage_names {
        let gs: Vec<&PlanGroup> = groups
            .iter()
            .filter(|g| g.refusal.is_none() && stage_of(g) == st)
            .collect();
        let counted: Vec<usize> = gs
            .iter()
            .filter_map(|g| counts.get(&g.id)?.total())
            .collect();
        by_stage.insert(
            st,
            json!({
                "groups": gs.len(),
                "tuples": gs.iter().map(|g| g.orbit.len()).sum::<usize>(),
                "graphs_counted": counted.iter().sum::<usize>(),
                "groups_without_graphs": counted.iter().filter(|n| **n == 0).count(),
            }),
        );
    }
    let total_graphs: usize = counts.values().filter_map(GroupCount::total).sum();
    let mut per_loops: BTreeMap<String, usize> = BTreeMap::new();
    for c in counts.values() {
        if let GroupCount::Counted { per_loops: p, .. } = c {
            for (l, n) in p {
                *per_loops.entry(l.to_string()).or_default() += n;
            }
        }
    }
    json!({
        "format": PLAN_FORMAT,
        "generated_utc": h.generated_utc,
        "order": h.order,
        "model": {"name": h.model_name, "sha256": h.model_sha256},
        "port_model": h.port_model,
        "class_authority": CLASS_AUTHORITY,
        "tool_commit": h.tool_commit,
        "tool_binary_sha256": h.tool_binary_sha256,
        "counts_complete": complete,
        "chunk_rule": {"max_graphs_per_chunk": h.max_graphs_per_chunk, "rule": CHUNK_RULE},
        "orbit_convention": ORBIT_CONVENTION,
        "stages": h.stages,
        "selection": "per group: loops L=1..order separately; 1PI; self loops; total loop order = order; breaking vertices = ghost number; ct_singular = 0; bookkeeping-A rules vetoed (feynkit_renorm::group_graphs::options)",
        "totals": {
            "classes": classes.len(),
            "groups": groups.iter().filter(|g| g.refusal.is_none()).count(),
            "tuples": groups.iter().filter(|g| g.refusal.is_none()).map(|g| g.orbit.len()).sum::<usize>(),
            "classes_refused_before_generation": groups.iter().filter(|g| g.refusal.is_some()).count(),
            "groups_counted": counts.len(),
            "graphs_counted": total_graphs,
            "graphs_counted_per_loops": per_loops,
            "by_ghost_number": by_ghost,
            "by_n_point": by_n,
            "by_stage": by_stage,
            "groups_rule": "a group is the representative of its orbit (the component tuples of its class that differ only by a permutation of identical legs) and stands for the orbit's tuples (totals.tuples); a class refused before generation (no tuple, an entry without legs) is no group",
            "groups_without_graphs": groups.iter().filter(|g| g.refusal.is_none()).filter(|g| counts.get(&g.id).and_then(GroupCount::total) == Some(0)).count(),
            "classes_with_source": classes.iter().filter(|(_, c)| groups.iter().find(|g| &g.class_fields == c).is_some_and(PlanGroup::has_source)).count(),
            "groups_count_error": groups.iter().filter(|g| matches!(counts.get(&g.id), Some(GroupCount::Error { .. }))).count(),
        },
        "groups": entries,
    })
}

/// A UTC time stamp `YYYY-MM-DDTHH:MM:SSZ` of the system clock.
pub fn utc_now() -> String {
    let s = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0) as i64;
    let (days, rem) = (s.div_euclid(86_400), s.rem_euclid(86_400));
    // civil from days (H. Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chunks_cover_every_graph_once_in_balanced_slices() {
        for total in [1usize, 2, 7, 139, 5000, 5001, 269_316] {
            for max in [1usize, 3, 50, 5000] {
                let b = chunk_bounds(total, max);
                assert_eq!(b.len(), total.div_ceil(max));
                assert_eq!(b.first().unwrap().0, 0);
                assert_eq!(b.last().unwrap().1, total);
                for w in b.windows(2) {
                    assert_eq!(w[0].1, w[1].0);
                }
                let sizes: Vec<usize> = b.iter().map(|(a, e)| e - a).collect();
                assert!(sizes.iter().all(|s| *s <= max && *s >= 1));
                assert!(sizes.iter().max().unwrap() - sizes.iter().min().unwrap() <= 1);
            }
        }
    }

    #[test]
    fn counts_round_trip() {
        let c = GroupCount::Counted {
            per_loops: BTreeMap::from([(1, 22), (2, 117)]),
            seconds: 0.5,
        };
        assert_eq!(GroupCount::from_json(&c.to_json("x")), Some(c));
        let e = GroupCount::Error {
            message: "m".into(),
            seconds: 1.0,
        };
        assert_eq!(GroupCount::from_json(&e.to_json("x")), Some(e));
    }

    /// The three scopes, their stages and refusals (the ONE filter).
    #[test]
    fn the_three_stage_scopes_admit_their_stages_and_refuse_a_stageless_class_by_name() {
        use StageScope::{Full, NoStage5, Stages12};
        for s in StageScope::ALL {
            assert_eq!(StageScope::parse(s.label()), Ok(s));
        }
        assert!(StageScope::parse("stages_1_3").unwrap_err().starts_with("UnknownStageScope"));
        assert_eq!(StageScope::default(), Full);
        assert_eq!(Full.stages(), &STAGE_ORDER[..]);
        // full admits every class, a stageless one included (today's run)
        for st in [None, Some("unlisted"), Some("1"), Some("4"), Some("5")] {
            assert_eq!(Full.admits(st), Ok(true));
        }
        assert_eq!(NoStage5.admits(Some("4")), Ok(true));
        assert_eq!(NoStage5.admits(Some("5")), Ok(false));
        assert_eq!(Stages12.admits(Some("2c")), Ok(true));
        assert_eq!(Stages12.admits(Some("4")), Ok(false));
        assert_eq!(Stages12.admits(Some("5")), Ok(false));
        // PLANTED: a restricted scope never keeps nor drops a class without a stage, nor one of an unknown stage
        for s in [NoStage5, Stages12] {
            assert!(s.admits(None).unwrap_err().starts_with("UnlistedStageInScope"));
            assert!(s.admits(Some("unlisted")).unwrap_err().starts_with("UnlistedStageInScope"));
            assert!(s.admits(Some("3")).unwrap_err().starts_with("UnknownStageScope"));
        }
        assert!(Full.covers(NoStage5) && Full.covers(Stages12) && NoStage5.covers(Stages12));
        assert!(!Stages12.covers(NoStage5) && !NoStage5.covers(Full) && !Stages12.covers(Full));
        assert!(Full.checks_stage4() && NoStage5.checks_stage4() && !Stages12.checks_stage4());
    }

    /// The stamp. `full` writes nothing (byte-identical documents); a restricted scope is written and read back; a
    /// planted value is refused by name.
    #[test]
    fn the_stage_scope_stamp_is_absent_under_full_and_read_back_otherwise() {
        let mut d = json!({"a": 1});
        StageScope::Full.stamp(&mut d);
        assert_eq!(d, json!({"a": 1}));
        assert_eq!(StageScope::read_stamp(&d), Ok(StageScope::Full));
        assert_eq!(StageScope::read_stamp(&Value::Null), Ok(StageScope::Full));
        for s in [StageScope::NoStage5, StageScope::Stages12] {
            let mut d = json!({"a": 1});
            s.stamp(&mut d);
            assert_eq!(d[STAGE_SCOPE_FIELD], s.label());
            assert_eq!(StageScope::read_stamp(&d), Ok(s));
        }
        // PLANTED
        assert!(StageScope::read_stamp(&json!({"stage_scope": 2})).unwrap_err().starts_with("UnknownStageScope"));
        assert!(StageScope::read_stamp(&json!({"stage_scope": "all"})).unwrap_err().starts_with("UnknownStageScope"));
    }

    #[test]
    fn utc_now_has_the_form() {
        let s = utc_now();
        assert_eq!(s.len(), 20);
        assert!(s.ends_with('Z') && &s[10..11] == "T");
    }

    fn v(x: &[&str]) -> Vec<String> {
        x.iter().map(|s| (*s).to_owned()).collect()
    }

    fn extras(odd: &[&str]) -> BTreeMap<String, ParticleExtra> {
        [
            "W1", "W2", "W3", "gh_W1", "gh_W2", "gh_W3", "H1", "H2", "H1~", "H2~",
        ]
        .iter()
        .map(|p| {
            (
                (*p).to_owned(),
                ParticleExtra {
                    component: Value::Null,
                    representation: Value::Null,
                    odd: odd.contains(p),
                },
            )
        })
        .collect()
    }

    #[test]
    fn orbits_of_two_identical_vector_legs() {
        let class = v(&["W", "W"]);
        let tuples: Vec<Vec<String>> = ["W1", "W2", "W3"]
            .iter()
            .flat_map(|a| ["W1", "W2", "W3"].iter().map(move |b| v(&[a, b])))
            .collect();
        let o = orbits_of(&class, &tuples, &extras(&[]));
        assert_eq!(o.len(), 6, "W1W1 W1W2 W1W3 W2W2 W2W3 W3W3");
        assert_eq!(o.iter().map(|(_, m)| m.len()).sum::<usize>(), 9);
        let (rep, members) = o.iter().find(|(r, _)| *r == v(&["W1", "W2"])).unwrap();
        assert_eq!(
            members[0],
            OrbitMember {
                components: rep.clone(),
                permutation: vec![0, 1],
                sign: 1
            }
        );
        assert_eq!(
            members[1],
            OrbitMember {
                components: v(&["W2", "W1"]),
                permutation: vec![1, 0],
                sign: 1
            }
        );
        // the convention: components[i] = representative[permutation[i]]
        for (rep, members) in &o {
            for m in members {
                for i in 0..2 {
                    assert_eq!(m.components[i], rep[m.permutation[i]]);
                }
            }
        }
    }

    #[test]
    fn two_identical_odd_legs_change_the_sign_and_other_fields_never_mix() {
        let class = v(&["gh_W", "gh_W", "H"]);
        let tuples = vec![
            v(&["gh_W2", "gh_W1", "H1"]),
            v(&["gh_W1", "gh_W2", "H1"]),
            v(&["gh_W1", "gh_W2", "H2"]),
        ];
        let o = orbits_of(&class, &tuples, &extras(&["gh_W1", "gh_W2", "gh_W3"]));
        assert_eq!(o.len(), 2, "H1 and H2 are different orbits");
        let (rep, members) = &o[0];
        assert_eq!(*rep, v(&["gh_W1", "gh_W2", "H1"]));
        assert_eq!(members[1].components, v(&["gh_W2", "gh_W1", "H1"]));
        assert_eq!(members[1].permutation, vec![1, 0, 2]);
        assert_eq!(members[1].sign, -1);
        assert_eq!(
            orbit_permutation(
                &class,
                &v(&["gh_W1", "gh_W2", "H1"]),
                &v(&["gh_W1", "gh_W2", "H2"])
            ),
            None
        );
    }

    #[test]
    fn the_classes_are_the_ports_enumeration() {
        let port = crate::spec::Model::builtin("sm_one_family").unwrap();
        let c = plan_classes(&port).unwrap();
        let mut want = Vec::new();
        for g in [0, 1] {
            for k in crate::orders::model_fit_classes(&port, g).unwrap() {
                want.push((g, k));
            }
        }
        assert_eq!(c, want);
    }
}

/// The orbit key of a group under the permutations of its legs of the same
/// field: the class and, per field, the sorted multiset of its legs'
/// particles. Two groups of one class with the same key differ only by such
/// a permutation (their records would be relabellings of each other: the
/// legs' momenta and open indices, and the sign of a permutation of
/// Grassmann-odd legs).
///
/// ```
/// use feynkit_renorm::group_plan::orbit_key;
/// let f = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
/// assert_eq!(orbit_key(&f(&["W", "W"]), &f(&["W1", "W2"])), orbit_key(&f(&["W", "W"]), &f(&["W2", "W1"])));
/// assert_ne!(orbit_key(&f(&["W", "W"]), &f(&["W1", "W1"])), orbit_key(&f(&["W", "W"]), &f(&["W1", "W2"])));
/// ```
pub fn orbit_key(class: &[String], tuple: &[String]) -> String {
    let mut per: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for (f, p) in class.iter().zip(tuple) {
        per.entry(f.as_str()).or_default().push(p.as_str());
    }
    let parts: Vec<String> = per
        .into_iter()
        .map(|(f, mut ps)| {
            ps.sort_unstable();
            format!("{f}:{}", ps.join(","))
        })
        .collect();
    format!("{}|{}", class.join(" "), parts.join(";"))
}

/// Orbit counts of a plan document: groups and graphs with every ordering
/// and with one representative per orbit, by ghost number, and the orbits
/// whose members have different graph counts (a check: a relabelling keeps
/// the number of graphs).
pub fn orbit_summary(plan: &Value) -> Value {
    #[derive(Default)]
    struct Acc {
        groups: usize,
        graphs: usize,
        orbits: usize,
        orbit_graphs: usize,
        orbits_with_graphs: usize,
        groups_with_graphs: usize,
    }
    let mut orbits: BTreeMap<String, (i64, Vec<Option<u64>>)> = BTreeMap::new();
    for g in plan["groups"].as_array().into_iter().flatten() {
        let legs = g["legs"].as_array().cloned().unwrap_or_default();
        if legs.is_empty() {
            continue;
        }
        let class: Vec<String> = legs
            .iter()
            .map(|l| l["field"].as_str().unwrap_or("").to_owned())
            .collect();
        let tuple: Vec<String> = legs
            .iter()
            .map(|l| l["particle"].as_str().unwrap_or("").to_owned())
            .collect();
        let e = orbits
            .entry(orbit_key(&class, &tuple))
            .or_insert_with(|| (g["ghost_number"].as_i64().unwrap_or(0), Vec::new()));
        e.1.push(g["graphs"]["total"].as_u64());
    }
    let mut by: BTreeMap<String, Acc> = BTreeMap::new();
    let mut unequal = Vec::new();
    let mut uncounted = 0usize;
    for (key, (ghost, counts)) in &orbits {
        let a = by.entry(ghost.to_string()).or_default();
        a.groups += counts.len();
        a.orbits += 1;
        if counts.iter().any(Option::is_none) {
            uncounted += 1;
            continue;
        }
        let c: Vec<u64> = counts.iter().map(|x| x.unwrap_or(0)).collect();
        a.graphs += c.iter().sum::<u64>() as usize;
        a.orbit_graphs += c[0] as usize;
        a.groups_with_graphs += c.iter().filter(|n| **n > 0).count();
        if c[0] > 0 {
            a.orbits_with_graphs += 1;
        }
        if c.iter().any(|n| *n != c[0]) {
            unequal.push(json!({"orbit": key, "graphs": c}));
        }
    }
    let by_json: BTreeMap<String, Value> = by
        .iter()
        .map(|(k, a)| {
            (
                k.clone(),
                json!({"groups": a.groups, "groups_with_graphs": a.groups_with_graphs, "graphs": a.graphs,
                       "orbits": a.orbits, "orbits_with_graphs": a.orbits_with_graphs,
                       "graphs_one_per_orbit": a.orbit_graphs}),
            )
        })
        .collect();
    json!({
        "rule": "orbit = the groups of one class whose tuples differ only by a permutation of legs of the same field",
        "counts_complete": plan["counts_complete"],
        "orbits_not_fully_counted": uncounted,
        "by_ghost_number": by_json,
        "orbits_with_unequal_graph_counts": unequal,
    })
}
