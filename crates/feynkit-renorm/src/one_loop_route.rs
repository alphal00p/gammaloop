//! Route 4 of the proofs of vanishing, `one-loop-cycle`: the model has NO one-loop one-particle-irreducible graph with
//! the given external legs. A class without such a graph is zero as the sum over an empty set;
//! this module establishes the emptiness by its OWN enumeration, never by the plan's generator.
//!
//! # The statement and why the enumeration is exhaustive
//!
//! A connected graph with one loop is a cycle with trees attached; a one-particle-irreducible graph has no bridge, so
//! every vertex lies on the cycle and every slot that is not one of its two cycle slots is an external leg. So every
//! one-loop 1PI graph with `n` labelled external legs is a cyclic sequence of `k` vertices, `1 <= k <= n` (each vertex
//! carries at least one external leg unless a rule has exactly two propagating slots: such a rule is refused,
//! `TwoPointInsertion`, since the set of graphs would be unbounded), each vertex an admissible rule of the model with
//! two of its slots on the cycle (`in`, `out`) and the others matched to a set of the external legs, consecutive
//! vertices joined by an internal line: the `out` slot's particle `x` and the next vertex's `in` slot's particle
//! `anti(x)` (every vertex lists its particles incoming; an internal line of `X` has `X` at one end and its
//! antiparticle at the other), `x` propagating (its `propagating` flag and a propagator of it or of its
//! antiparticle). A self-loop is `k = 1`. Two sequences are the same graph iff they differ by a rotation or a
//! reflection of the cycle (the reflection reverses the order and swaps `in` and `out` at every vertex); external legs
//! are labelled; identical slots of one rule are interchangeable. [`search`] lists every such sequence and counts the
//! classes of this equivalence (its canonical form: the least of the `2k` images).
//!
//! The selection at ORDER 1 (the plan's, `crate::native_enumeration::SELECTION`, restated here and implemented here
//! from the model file's own fields): one loop, every vertex a rule of loop order 0 (roles `tree`, `source`,
//! `breaking`), exactly `g` breaking vertices for a class of ghost number `g`.
//!
//! AT ORDER 2, OF THE GRAPHS WITH A COUNTERTERM VERTEX ([`VertexCut::Counterterms`]): the loops and the vertices' loop
//! orders together are 2, so all of them have one loop and one vertex of loop order 1, the others of loop order 0. The
//! same cycles, but that one vertex is a rule of loop order 1 (none `ct_singular`, none of an operator of bookkeeping
//! `A`: the plan's selection). It may have no external leg, so `k <= n + 1`. Every other selection has graphs with
//! more loops and is refused (`OrderNotOne`).
//!
//! # The models the route may certify (MODEL ELIGIBILITY)
//!
//! The enumeration above is the generator's set of graphs only on models where the two agree on which particles
//! may run on an internal line and which rules are selected. Before the route proves anything,
//! [`CycleRules::from_text`] checks the model file ([`CycleRules::eligibility`]); a model outside is refused by name
//! (`IneligibleModel`) and no search runs:
//!
//! - E1 every particle has an antiparticle that is a declared particle, and `anti(anti(p)) = p`;
//! - E2 the internal-line predicate: the route lets `p` run on an internal line iff `p` says `propagating: true` and a
//!   propagator of `p` or of `anti(p)` is declared; FeynKit forbids an internal line exactly for a declared BRST source
//!   (`field_kind: "brst_source"`; `feynkit_model::Particle::is_external_only`; an absent field kind is read from the
//!   ghost number's sign, as FeynKit does). Required: the two predicates agree on EVERY particle, and a BRST source
//!   says `propagating: false` (the counterexample, `W` with `propagating: false` and its field kind unchanged, is
//!   refused here: FeynKit runs `W` on internal lines, the route would not);
//! - E3 every propagator names a declared particle;
//! - E4 the rules of loop order 0 (the order-1 selection): roles `tree`, `source` or `breaking` only, no rule of an
//!   operator with bookkeeping `A` (the generator vetoes those), no rule with exactly two slots both internal (an
//!   unbounded chain of insertions);
//! - E5 (per search) at most 31 external legs (the legs are a 32-bit mask).
//!
//! The eligibility verdict is part of every record. Both frozen models of the run pass (RUN).
//!
//! # Independence from the plan's generator
//!
//! The plan's counts come from FeynKit's generator (`crate::group_graphs::for_each_graph`:
//! `feynkit_generator::Process::generate_diagrams` on `feynkit_model::Model::from_json`, with the options of
//! `crate::group_graphs::options`: self-loops, `LoopOneParticleIrreducible`, total loop order, role counts, the veto of
//! bookkeeping-A rules; `crate::group_graphs::Scheme` for the particles). This module shares NONE of that code: it
//! reads the model file with its own reader ([`CycleRules::from_text`]: the particles' names, antinames and
//! `propagating` flags, the propagators' particles, the rules' particles, loop orders and roles), applies the
//! selection from those fields, and enumerates cycles itself. What the two share is the MODEL FILE (the data), the
//! list of the names that an operator's annotation can have (`crate::group_graphs::ANNOTATION_NAMES`) and the
//! SELECTION's statement. The positive controls (`feynkit-mu-ladder cycle-route`) compare its count with the
//! generator's on every class with graphs.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use crate::group_graphs::ANNOTATION_NAMES;
use crate::group_plan::vertex_cut::VertexCut;

/// The route's name in a plan's proof.
pub const ROUTE: &str = "one-loop-cycle";

/// The upper bound of the search's nodes (refused beyond it: `SearchTooLarge`).
pub const MAX_NODES: usize = 50_000_000;

/// One vertex rule as the route reads it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CycleRule {
    pub name: String,
    pub particles: Vec<String>,
    pub loop_order: i64,
    pub role: String,
    /// Its operator has the bookkeeping `A` (the generator vetoes it).
    pub bookkeeping_a: bool,
}

/// The model file as the route reads it (its own reader; module docs).
#[derive(Clone, Debug)]
pub struct CycleRules {
    /// The model's eligibility for the route (module docs, E1-E4): `Ok(verdict)` or `Err("IneligibleModel: ...")`.
    pub eligibility: Result<Value, String>,
    /// sha256 of the model file's bytes.
    pub model_sha256: String,
    /// Particle -> antiparticle.
    pub anti: BTreeMap<String, String>,
    /// The particles that propagate (the flag and a propagator of it or of its antiparticle).
    pub propagating: BTreeSet<String>,
    /// Every vertex rule.
    pub rules: Vec<CycleRule>,
}

impl CycleRules {
    /// From a model file's text (format 2).
    ///
    /// # Errors
    ///
    /// Not JSON; a particle or rule without the fields read; an operator with a bookkeeping other than `"ordinary"`,
    /// `"B"` and `"A"`.
    pub fn from_text(text: &str) -> Result<Self, String> {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("model: {e}"))?;
        let mut with_propagator = BTreeSet::new();
        for p in doc["propagators"]
            .as_array()
            .ok_or("model: no propagators")?
        {
            with_propagator.insert(
                p["particle"]
                    .as_str()
                    .ok_or("model: a propagator without particle")?
                    .to_owned(),
            );
        }
        let mut anti = BTreeMap::new();
        let mut flag = BTreeMap::new();
        let mut kind: BTreeMap<String, String> = BTreeMap::new();
        for p in doc["particles"].as_array().ok_or("model: no particles")? {
            let n = p["name"]
                .as_str()
                .ok_or("model: a particle without name")?
                .to_owned();
            // FeynKit's field kind: the declared one, else from the ghost number's sign
            let k = match p["field_kind"].as_str() {
                Some(k) => k.to_owned(),
                None => match p["ghost_number"].as_i64().unwrap_or(0).signum() {
                    1 => "ghost".to_owned(),
                    -1 => "antighost".to_owned(),
                    _ => "field".to_owned(),
                },
            };
            kind.insert(n.clone(), k);
            let a = p["antiname"]
                .as_str()
                .ok_or_else(|| format!("particle {n}: no antiname"))?
                .to_owned();
            let f = p["propagating"]
                .as_bool()
                .ok_or_else(|| format!("particle {n}: no propagating flag"))?;
            anti.insert(n.clone(), a);
            flag.insert(n, f);
        }
        let propagating = anti
            .iter()
            .filter(|(n, a)| {
                flag[*n] && (with_propagator.contains(*n) || with_propagator.contains(*a))
            })
            .map(|(n, _)| n.clone())
            .collect();
        let mut rules = Vec::new();
        for r in doc["vertex_rules"]
            .as_array()
            .ok_or("model: no vertex_rules")?
        {
            let name = r["name"]
                .as_str()
                .ok_or("model: a rule without name")?
                .to_owned();
            let particles: Vec<String> = r["particles"]
                .as_array()
                .ok_or_else(|| format!("rule {name}: no particles"))?
                .iter()
                .map(|x| {
                    x.as_str()
                        .map(str::to_owned)
                        .ok_or_else(|| format!("rule {name}: a particle is not a string"))
                })
                .collect::<Result<_, _>>()?;
            for p in &particles {
                if !anti.contains_key(p) {
                    return Err(format!("rule {name}: unknown particle {p}"));
                }
            }
            let loop_order = r["loop_order"]
                .as_i64()
                .ok_or_else(|| format!("rule {name}: no loop_order"))?;
            let role = r["role"]
                .as_str()
                .ok_or_else(|| format!("rule {name}: no role"))?
                .to_owned();
            rules.push(CycleRule {
                name,
                particles,
                loop_order,
                role,
                bookkeeping_a: false,
            });
        }
        let mut bookkeeping_a = BTreeSet::new();
        for (op, a) in doc
            .pointer("/extensions/hepkit_renorm/operators")
            .and_then(Value::as_object)
            .into_iter()
            .flatten()
        {
            let names = a
                .as_object()
                .ok_or_else(|| format!("operator {op}: the annotation is not an object"))?;
            if let Some(name) = names.keys().find(|k| !ANNOTATION_NAMES.contains(&k.as_str())) {
                return Err(format!("operator {op}: unknown name {name:?} in its annotation"));
            }
            match a.get("bookkeeping").map(Value::as_str) {
                None | Some(Some("ordinary" | "B")) => {}
                Some(Some("A")) => _ = bookkeeping_a.insert(op.clone()),
                Some(_) => return Err(format!("operator {op}: unknown bookkeeping {}", a["bookkeeping"])),
            }
        }
        let mut operator_of: BTreeMap<String, String> = BTreeMap::new();
        for r in doc["vertex_rules"].as_array().into_iter().flatten() {
            if let (Some(n), Some(o)) = (r["name"].as_str(), r["operator"].as_str()) {
                operator_of.insert(n.to_owned(), o.to_owned());
            }
        }
        for r in &mut rules {
            r.bookkeeping_a = operator_of.get(&r.name).is_some_and(|o| bookkeeping_a.contains(o));
        }
        let eligibility = eligibility(&Read {
            anti: &anti,
            flag: &flag,
            with_propagator: &with_propagator,
            propagating: &propagating,
            kind: &kind,
            rules: &rules,
        });
        // the model's digest by sha2 directly (the route uses no function of the generator's module)
        use sha2::Digest as _;
        let model_sha256 = sha2::Sha256::digest(text.as_bytes())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        Ok(Self {
            eligibility,
            model_sha256,
            anti,
            propagating,
            rules,
        })
    }

    fn joined(&self, x: &str, y: &str) -> bool {
        self.propagating.contains(x) && self.anti.get(x).is_some_and(|a| a == y)
    }
}

/// What the eligibility check reads.
struct Read<'a> {
    anti: &'a BTreeMap<String, String>,
    flag: &'a BTreeMap<String, bool>,
    with_propagator: &'a BTreeSet<String>,
    propagating: &'a BTreeSet<String>,
    kind: &'a BTreeMap<String, String>,
    rules: &'a [CycleRule],
}

/// The model eligibility of route 4 (module docs, E1-E4).
fn eligibility(r: &Read<'_>) -> Result<Value, String> {
    let mut bad = Vec::new();
    for (p, a) in r.anti {
        match r.anti.get(a) {
            None => bad.push(format!("E1: the antiparticle {a} of {p} is not declared")),
            Some(b) if b != p => bad.push(format!("E1: anti(anti({p})) = {b}")),
            _ => {}
        }
    }
    for p in r.anti.keys() {
        let route = r.propagating.contains(p);
        let source = r.kind.get(p).map(String::as_str) == Some("brst_source");
        if route == source {
            let prop = r.with_propagator.contains(p)
                || r.anti.get(p).is_some_and(|a| r.with_propagator.contains(a));
            bad.push(format!(
                "E2: particle {p}: the route {} it on internal lines (propagating {}, propagator {prop}), FeynKit {} (field kind {:?})",
                if route { "runs" } else { "does not run" },
                r.flag.get(p).copied().unwrap_or(false),
                if source { "does not" } else { "does" },
                r.kind.get(p)
            ));
        }
        if source && r.flag.get(p).copied().unwrap_or(false) {
            bad.push(format!("E2: the BRST source {p} says propagating: true"));
        }
    }
    for p in r.with_propagator {
        if !r.anti.contains_key(p) {
            bad.push(format!("E3: a propagator of the undeclared particle {p}"));
        }
    }
    let mut at0 = 0usize;
    for rule in r.rules.iter().filter(|x| x.loop_order == 0) {
        at0 += 1;
        if !["tree", "source", "breaking"].contains(&rule.role.as_str()) {
            bad.push(format!(
                "E4: rule {} of loop order 0 has the role {:?} (UnknownRole)",
                rule.name, rule.role
            ));
        }
        if rule.bookkeeping_a {
            bad.push(format!(
                "E4: rule {} of loop order 0 belongs to an operator of bookkeeping A (vetoed by the generator)",
                rule.name
            ));
        }
        if rule.particles.len() == 2 && rule.particles.iter().all(|p| r.propagating.contains(p)) {
            bad.push(format!(
                "E4: rule {} has exactly two slots, both internal (TwoPointInsertion: the one-loop graphs are unbounded)",
                rule.name
            ));
        }
    }
    if !bad.is_empty() {
        return Err(format!(
            "IneligibleModel: the route {ROUTE} cannot certify this model ({} findings): {}",
            bad.len(),
            bad.join("; ")
        ));
    }
    Ok(json!({
        "verdict": "eligible",
        "checks": [
            "E1 antiparticles declared and involutive",
            "E2 internal lines: propagating flag and a propagator <=> not a declared BRST source (FeynKit's is_external_only), on every particle; sources say propagating: false",
            "E3 propagators of declared particles",
            "E4 loop-order-0 rules: roles tree/source/breaking, no operator of bookkeeping A, no two-slot internal rule"
        ],
        "particles": r.anti.len(),
        "internal_particles": r.propagating.len(),
        "rules_at_loop_order_0": at0,
    }))
}

/// One vertex on the cycle: the rule (index into the admissible list), the external legs it carries (labels,
/// sorted), its `in` and `out` slots' particles.
type Placement = (usize, Vec<usize>, String, String);

/// What [`search`] found.
#[derive(Clone, Debug)]
pub struct CycleSearch {
    /// Every graph, as its canonical text (cycle order: `rule[legs](in>out)`).
    pub graphs: Vec<String>,
    /// The admissible rules by role.
    pub admissible_by_role: BTreeMap<String, usize>,
    /// The vertex placements tried (rule, legs, cycle slots).
    pub placements: usize,
    /// The order: 1, or 2 for its graphs with a counterterm vertex.
    pub order: usize,
    /// The largest number of vertices on a cycle (the number of legs, at order 2 one more).
    pub max_vertices: usize,
    /// Nodes of the search.
    pub nodes: usize,
}

/// [`search_under`] of a whole order (order 1).
///
/// # Errors
///
/// As [`search_under`].
pub fn search(rules: &CycleRules, legs: &[String], order: usize, breaking: usize) -> Result<CycleSearch, String> {
    search_under(rules, legs, (order, VertexCut::Uncut), breaking)
}

/// Every one-loop 1PI graph of the model `rules` with the external legs `legs` (particles, labelled by position) in the
/// selection `of` (the order and its cut) with exactly `breaking` breaking vertices (module docs).
///
/// # Errors
///
/// `OrderNotOne`, then `IneligibleModel` (module docs, E1-E4: checked before the search), `NoLegs`, `TooManyLegs`,
/// `UnknownParticle`, `UnknownRole`, `TwoPointInsertion`, `SearchTooLarge`.
pub fn search_under(
    rules: &CycleRules,
    legs: &[String],
    of: (usize, VertexCut),
    breaking: usize,
) -> Result<CycleSearch, String> {
    let order = of.0;
    // the loop orders of the vertices of one graph together
    let inserted = match of {
        (1, VertexCut::Uncut) => 0,
        (2, VertexCut::Counterterms) => 1,
        (_, cut) => {
            return Err(format!(
                "OrderNotOne: the route {ROUTE} is defined at order 1, and at order 2 for the graphs with a counterterm \
                 vertex (asked at order {order} with {})",
                cut.describe()
            ));
        }
    };
    rules.eligibility.as_ref().map_err(Clone::clone)?;
    if legs.is_empty() {
        return Err("NoLegs: a class without legs".into());
    }
    if legs.len() > 31 {
        return Err(format!(
            "TooManyLegs: {} legs (the route's masks hold 31)",
            legs.len()
        ));
    }
    for p in legs {
        if !rules.anti.contains_key(p) {
            return Err(format!(
                "UnknownParticle: leg {p} is no particle of the model"
            ));
        }
    }
    let n = legs.len();
    let selected = |r: &&CycleRule| r.loop_order == inserted && !r.bookkeeping_a && r.role != "ct_singular";
    let admissible: Vec<&CycleRule> = rules.rules.iter().filter(|r| r.loop_order == 0 || selected(r)).collect();
    let mut by_role: BTreeMap<String, usize> = BTreeMap::new();
    for r in &admissible {
        let known = ["tree", "source", "breaking"].contains(&r.role.as_str());
        if !known && (r.loop_order == 0 || r.role != "ct_finite") {
            return Err(format!(
                "UnknownRole: rule {} of loop order {} has the role {:?}",
                r.name, r.loop_order, r.role
            ));
        }
        *by_role.entry(r.role.clone()).or_default() += 1;
        if r.loop_order == 0 && r.particles.len() == 2 && r.particles.iter().all(|p| rules.propagating.contains(p)) {
            return Err(format!(
                "TwoPointInsertion: rule {} has exactly two slots, both propagating (the one-loop graphs are unbounded)",
                r.name
            ));
        }
    }
    // the placements of every admissible rule: two propagating cycle slots, the rest matched to a set of legs (no leg:
    // a counterterm of two slots)
    let mut placements: BTreeSet<Placement> = BTreeSet::new();
    for (ri, r) in admissible.iter().enumerate() {
        let m = r.particles.len();
        for i in 0..m {
            for j in 0..m {
                if i == j
                    || !rules.propagating.contains(&r.particles[i])
                    || !rules.propagating.contains(&r.particles[j])
                {
                    continue;
                }
                let mut rest: Vec<&String> = (0..m)
                    .filter(|k| *k != i && *k != j)
                    .map(|k| &r.particles[k])
                    .collect();
                rest.sort();
                if rest.len() > n {
                    continue;
                }
                for mask in 0u32..(1u32 << n) {
                    if mask.count_ones() as usize != rest.len() {
                        continue;
                    }
                    let labels: Vec<usize> = (0..n).filter(|b| mask & (1 << b) != 0).collect();
                    let mut ps: Vec<&String> = labels.iter().map(|b| &legs[*b]).collect();
                    ps.sort();
                    if ps == rest {
                        placements.insert((
                            ri,
                            labels,
                            r.particles[i].clone(),
                            r.particles[j].clone(),
                        ));
                    }
                }
            }
        }
    }
    let placements: Vec<Placement> = placements.into_iter().collect();
    let all: u32 = (1u32 << n) - 1;
    let mask_of = |p: &Placement| p.1.iter().fold(0u32, |m, b| m | (1 << b));
    let is_breaking = |p: &Placement| admissible[p.0].role == "breaking";
    let mut found: BTreeSet<Vec<(String, Vec<usize>, String, String)>> = BTreeSet::new();
    let mut nodes = 0usize;
    let loop_order = |p: &Placement| admissible[p.0].loop_order;
    // every cycle holds leg 0 exactly once: start there
    let mut stack: Vec<(Vec<usize>, u32, usize, i64)> = placements
        .iter()
        .enumerate()
        .filter(|(_, p)| p.1.contains(&0))
        .map(|(k, p)| (vec![k], mask_of(p), usize::from(is_breaking(p)), loop_order(p)))
        .filter(|(_, _, b, _)| *b <= breaking)
        .collect();
    while let Some((seq, used, b, orders)) = stack.pop() {
        nodes += 1;
        if nodes > MAX_NODES {
            return Err(format!("SearchTooLarge: more than {MAX_NODES} nodes"));
        }
        let last = &placements[*seq.last().expect("non-empty")];
        if used == all && orders == inserted {
            let first = &placements[seq[0]];
            if b == breaking && rules.joined(&last.3, &first.2) {
                let named: Vec<(String, Vec<usize>, String, String)> = seq
                    .iter()
                    .map(|k| {
                        let p = &placements[*k];
                        (
                            admissible[p.0].name.clone(),
                            p.1.clone(),
                            p.2.clone(),
                            p.3.clone(),
                        )
                    })
                    .collect();
                found.insert(canonical(&named));
            }
            continue;
        }
        for (k, p) in placements.iter().enumerate() {
            let m = mask_of(p);
            let bb = b + usize::from(is_breaking(p));
            let together = orders + loop_order(p);
            if m & used == 0 && bb <= breaking && together <= inserted && rules.joined(&last.3, &p.2) {
                let mut s = seq.clone();
                s.push(k);
                stack.push((s, used | m, bb, together));
            }
        }
    }
    Ok(CycleSearch {
        graphs: found
            .iter()
            .map(|g| {
                g.iter()
                    .map(|(r, l, a, b)| {
                        format!(
                            "{r}[{}]({a}>{b})",
                            l.iter()
                                .map(ToString::to_string)
                                .collect::<Vec<_>>()
                                .join(",")
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect(),
        admissible_by_role: by_role,
        placements: placements.len(),
        order,
        max_vertices: n + usize::from(inserted == 1),
        nodes,
    })
}

/// The least of the `2k` images of a cycle under rotation and reflection (module docs).
fn canonical(
    seq: &[(String, Vec<usize>, String, String)],
) -> Vec<(String, Vec<usize>, String, String)> {
    let k = seq.len();
    let reflected: Vec<(String, Vec<usize>, String, String)> = seq
        .iter()
        .rev()
        .map(|(r, l, a, b)| (r.clone(), l.clone(), b.clone(), a.clone()))
        .collect();
    let mut best: Option<Vec<(String, Vec<usize>, String, String)>> = None;
    for s in [seq.to_vec(), reflected] {
        for r in 0..k {
            let mut rot = s[r..].to_vec();
            rot.extend_from_slice(&s[..r]);
            if best.as_ref().is_none_or(|b| rot < *b) {
                best = Some(rot);
            }
        }
    }
    best.expect("k >= 1")
}

/// The route's proof record of an EMPTY search (deterministic: no time, no path): the route, the model's digest, the
/// order and the breaking vertices of the selection, the legs, the search's bounds, the count 0, and `why_not_others`
/// (the reasons routes 1, 2 and the structure route did not decide).
pub fn record(
    rules: &CycleRules,
    legs: &[String],
    breaking: usize,
    s: &CycleSearch,
    why_not_others: &str,
) -> Value {
    let (selection, vertices) = if s.order == 1 {
        ("under the selection of order 1 (one loop, every vertex a rule of loop order 0, exactly g breaking vertices)", "n")
    } else {
        (
            "among the graphs of order 2 with a counterterm vertex (one loop, one vertex a rule of loop order 1 that is \
             not ct_singular nor of bookkeeping A, every other one of loop order 0, exactly g breaking vertices)",
            "n + 1",
        )
    };
    json!({
        "route": ROUTE,
        "proof": {
            "statement": format!("the model has no one-loop one-particle-irreducible graph with these external legs {selection}: every such graph is a cycle of k <= {vertices} vertices, each with two cycle slots and its other slots on external legs; the route's own enumeration of the cycles (crate::one_loop_route) finds none"),
            "model_sha256": rules.model_sha256,
            "model_eligibility": rules.eligibility.as_ref().ok(),
            "order": s.order,
            "breaking_vertices": breaking,
            "legs": legs,
            "bounds": {"vertices_on_the_cycle": format!("1..={}", s.max_vertices), "admissible_rules_by_role": s.admissible_by_role,
                       "placements_tried": s.placements, "search_nodes": s.nodes, "propagating_particles": rules.propagating.len()},
            "graphs": s.graphs.len(),
            "routes_1_2_and_structure_did_not_decide": why_not_others,
        }
    })
}
