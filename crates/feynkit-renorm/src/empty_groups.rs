//! Proofs that a GROUP (one component tuple of a class) has no graph under the
//! selection of the order step, re-run from the vertex rules of the model file
//! (a graph without a generated diagram is never assumed zero; the proof is
//! recorded and re-run at admission).
//!
//! Three routes, each a statement about EVERY graph the selection admits (any
//! topology, any loop count `1..=l`), independent of the generator:
//!
//! 1. **No loop vertex for a leg** ([`EmptyProof::NoLoopVertex`]). In a
//!    one-particle-irreducible graph with at least one loop every vertex has
//!    at least two internal half-edges (a vertex with one internal line is
//!    joined to the rest by a bridge; one with none is the whole graph, a
//!    tree). An internal half-edge carries a particle that propagates (the
//!    model's `propagating` flag and a propagator; a source never does). So
//!    the external leg `k`, of particle `p`, needs an admissible rule with `p`
//!    on a slot and at least two propagating particles on its other slots.
//!    If there is none, the group has no graph. (This contains the port's
//!    class-level route "a leg field occurs only in vertex rules of fewer than
//!    three legs".)
//! 2. **A conserved charge** ([`EmptyProof::Charge`]). Write every particle as
//!    `+e_j` (`j` its particle/antiparticle pair, the particle of positive PDG
//!    code first) or `-e_j` (the antiparticle); a self-conjugate particle is
//!    `e_j` with `2 e_j = 0`. Every internal line has a particle at one end
//!    and its antiparticle at the other, so for every graph the external
//!    tuple's vector `t` (the particles at the external slots) is the sum of
//!    its vertices' vectors. Hence `t` lies in the lattice `Lambda` spanned
//!    over the integers by the admissible rules' vectors and the relations
//!    `2 e_j`. If it does not, a character of `Z^n / Lambda` separates it:
//!    a charge `q` (integers, or integers modulo `d`) that every admissible
//!    rule conserves and the tuple does not. It is found from the Smith form
//!    of the rules' matrix (exact integers, overflow refused) and then checked
//!    DIRECTLY on every admissible rule and on the tuple: the proof is the
//!    named charge, not the factorisation.
//!
//! The admissible rules of order `l` and ghost number `g`: never a rule of a
//! bookkeeping-A operator, never a `ct_singular` rule, a loop order at most
//! `l - 1` (an inserted vertex of order `l - L`, `L >= 1`), a `breaking` rule
//! only when `g >= 1` (the selection of `crate::group_graphs::options`).
//! 3. **Rigid SU(2)** ([`EmptyProof::RigidSu2`], a proof kind of its own): no
//!    invariant tensor of the legs' SU(2) representations has a component on
//!    the tuple (`crate::rigid_su2::tuple_has_invariant_component`, exact over
//!    Q(i)), ONLY with the premise that every vertex rule is rigidly invariant
//!    ([`Su2Premise::check`], `crate::rigid_su2::premise_check`, called at
//!    admission). A certificate for an empty tuple only.
//!
//! A one-point class that routes 1 and 2 do not decide is refused with the
//! generator's limit named. Anything else is UNDECIDED here and refused by the
//! caller.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use crate::group_graphs::{Bookkeeping, Role, Scheme};

/// The vertex rules and particles of a model file as the proofs read them.
#[derive(Clone, Debug)]
pub struct RuleSet {
    /// Rule name -> its particles (slot order).
    pub rules: BTreeMap<String, Vec<String>>,
    /// Particle -> whether it propagates (its `propagating` flag and a
    /// propagator of it or of its antiparticle).
    pub propagates: BTreeMap<String, bool>,
    /// Particle -> antiparticle.
    pub anti: BTreeMap<String, String>,
    /// Particle -> PDG code.
    pub pdg: BTreeMap<String, i64>,
}

impl RuleSet {
    /// From a model file's text (format 2).
    ///
    /// # Errors
    ///
    /// Not JSON, a particle or rule without its fields.
    pub fn from_text(text: &str) -> Result<Self, String> {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("model: {e}"))?;
        let mut propagators: BTreeSet<String> = BTreeSet::new();
        for p in doc["propagators"].as_array().into_iter().flatten() {
            if let Some(n) = p["particle"].as_str() {
                propagators.insert(n.to_owned());
            }
        }
        let mut anti = BTreeMap::new();
        let mut pdg = BTreeMap::new();
        let mut flag = BTreeMap::new();
        for p in doc["particles"].as_array().ok_or("model: no particles")? {
            let n = p["name"].as_str().ok_or("model: a particle without name")?;
            let a = p["antiname"]
                .as_str()
                .ok_or_else(|| format!("particle {n}: no antiname"))?;
            let f = p["propagating"]
                .as_bool()
                .ok_or_else(|| format!("particle {n}: no propagating flag"))?;
            anti.insert(n.to_owned(), a.to_owned());
            pdg.insert(
                n.to_owned(),
                p["pdg_code"]
                    .as_i64()
                    .ok_or_else(|| format!("particle {n}: no pdg_code"))?,
            );
            flag.insert(n.to_owned(), f);
        }
        let propagates = flag
            .iter()
            .map(|(n, f)| {
                let has = propagators.contains(n) || propagators.contains(&anti[n]);
                (n.clone(), *f && has)
            })
            .collect();
        let mut rules = BTreeMap::new();
        for r in doc["vertex_rules"]
            .as_array()
            .ok_or("model: no vertex_rules")?
        {
            let n = r["name"].as_str().ok_or("model: a rule without name")?;
            let ps: Vec<String> = r["particles"]
                .as_array()
                .ok_or_else(|| format!("rule {n}: no particles"))?
                .iter()
                .map(|x| x.as_str().map(str::to_owned))
                .collect::<Option<_>>()
                .ok_or_else(|| format!("rule {n}: particles"))?;
            for p in &ps {
                if !anti.contains_key(p) {
                    return Err(format!("rule {n}: unknown particle {p}"));
                }
            }
            rules.insert(n.to_owned(), ps);
        }
        Ok(Self {
            rules,
            propagates,
            anti,
            pdg,
        })
    }

    /// The pair coordinate of a particle and its sign (`+1` particle, `-1`
    /// antiparticle; a self-conjugate particle `+1`).
    fn coord(&self, p: &str) -> (String, i128) {
        let a = &self.anti[p];
        if a == p || self.pdg[p] > 0 {
            (p.to_owned(), 1)
        } else {
            (a.clone(), -1)
        }
    }
}

/// Whether a rule is admissible at order `order`, ghost number `ghost`
/// (module docs).
pub fn admissible(scheme: &Scheme, rule: &str, order: usize, ghost: i64) -> bool {
    let Some(info) = scheme.rules.get(rule) else {
        return false;
    };
    info.bookkeeping != Bookkeeping::A
        && info.role != Role::CtSingular
        && info.loop_order < order as u64
        && (info.role != Role::Breaking || ghost >= 1)
}

/// A proof that a group has no graph (module docs).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EmptyProof {
    /// No admissible rule can hold the leg in a 1PI loop graph.
    NoLoopVertex {
        /// The leg (class leg order).
        leg: usize,
        /// Its particle.
        particle: String,
        /// Admissible rules with the particle (0: the leg has no vertex at
        /// all under the selection).
        rules_with_particle: usize,
        /// The largest number of propagating particles on the other slots of
        /// such a rule (fewer than 2).
        max_other_propagating: usize,
        /// Up to five of those rules.
        examples: Vec<String>,
    },
    /// A charge every admissible rule conserves and the tuple does not.
    Charge {
        /// The modulus (`0`: an integer charge, a U(1)).
        modulus: i128,
        /// The charge of each particle/antiparticle pair (the particle of
        /// positive PDG code, or the self-conjugate particle), non-zero only.
        charges: BTreeMap<String, i128>,
        /// The tuple's charge (non-zero modulo `modulus`).
        tuple_charge: i128,
        /// Admissible rules checked against the charge.
        rules_checked: usize,
    },
    /// Rigid SU(2) invariance: the invariant tensors of the class's SU(2)
    /// representations have no component on the tuple (exact linear algebra over
    /// Q(i), `crate::rigid_su2::tuple_has_invariant_component`), on the premise
    /// that every vertex rule is rigidly SU(2) invariant
    /// (`crate::rigid_su2::premise_check`, called at admission).
    RigidSu2 {
        /// The legs' representations (`A`, `F`, `Fbar`, `-` for none).
        representations: Vec<String>,
        /// The dimension of the space of invariant tensors.
        invariants: usize,
        /// The premise's record (who checked it, on which model).
        premise: String,
    },
}

/// The premise of [`EmptyProof::RigidSu2`]: the rigid SU(2) invariance of every vertex rule of the
/// model, established by `crate::rigid_su2::premise_check`, called here; this module never asserts
/// it.
#[derive(Clone, Debug)]
pub struct Su2Premise {
    /// The record of the premise check (rules, relations, failures, model sha256).
    pub record: String,
    /// The representation table it was checked with.
    pub table: crate::rigid_su2::Su2Table,
}

impl Su2Premise {
    /// The premise of the model file `model_text` against the port model `port_model`
    /// ([`crate::rigid_su2::premise_check`]): `Ok` only when it PASSES.
    ///
    /// # Errors
    ///
    /// The check cannot be made, or it fails (the failing rules by name).
    pub fn check(model_text: &str, port_model: &str) -> Result<Self, String> {
        let (table, p) = crate::rigid_su2::premise_check(model_text, port_model)
            .map_err(|e| format!("the rigid SU(2) premise check could not be made: {e}"))?;
        match p.verdict() {
            crate::rigid_su2::PremiseVerdict::Pass => Ok(Self {
                record: format!(
                    "crate::rigid_su2::premise_check (su2_check) PASSED on the model sha256 {} against the port model {port_model}: {} rules, {} relations, {} failures",
                    crate::group_graphs::sha256_hex(model_text.as_bytes()),
                    p.rules,
                    p.relations,
                    p.failures_total
                ),
                table,
            }),
            crate::rigid_su2::PremiseVerdict::Fail {
                failing_rules,
                failures,
            } => Err(format!(
                "the rigid SU(2) premise FAILS ({failures} failures; rules {failing_rules:?})"
            )),
        }
    }
}

impl EmptyProof {
    /// As JSON.
    pub fn to_json(&self) -> Value {
        match self {
            EmptyProof::NoLoopVertex {
                leg,
                particle,
                rules_with_particle,
                max_other_propagating,
                examples,
            } => json!({
                "statement": if *rules_with_particle == 0 {
                    format!("leg {leg} ({particle}) is in no admissible rule: no graph has it")
                } else {
                    format!(
                        "leg {leg} ({particle}) is in {rules_with_particle} admissible rule(s) (e.g. {}), none with two propagating particles besides it (at most {max_other_propagating}): in a 1PI loop graph its vertex would need two internal lines",
                        examples.join(", ")
                    )
                },
                "route": if *rules_with_particle == 0 { "no vertex for the leg under the selection" }
                         else { "no loop vertex for the leg: every admissible rule with it has fewer than two other propagating slots" },
                "leg": leg, "particle": particle, "admissible_rules_with_particle": rules_with_particle,
                "max_other_propagating_slots": max_other_propagating, "examples": examples,
            }),
            EmptyProof::Charge {
                modulus,
                charges,
                tuple_charge,
                rules_checked,
            } => json!({
                "route": "conserved charge of the admissible rules",
                "charge": if *modulus == 0 { "U(1) (integer)".to_owned() } else { format!("Z_{modulus}") },
                "charges": charges.iter().map(|(k, v)| (k.clone(), json!(v.to_string()))).collect::<serde_json::Map<_, _>>(),
                "tuple_charge": tuple_charge.to_string(), "admissible_rules_checked": rules_checked,
            }),
            EmptyProof::RigidSu2 {
                representations,
                invariants,
                premise,
            } => json!({
                "route": "rigid SU(2) invariance (proof kind of its own: rests on the symmetry)",
                "statement": format!("the {invariants} invariant tensor(s) of {} have no component on this tuple", representations.join(" x ")),
                "premise": premise,
            }),
        }
    }

    /// The route's short name.
    pub fn route(&self) -> &'static str {
        match self {
            EmptyProof::NoLoopVertex {
                rules_with_particle: 0,
                ..
            } => "no-vertex",
            EmptyProof::NoLoopVertex { .. } => "no-loop-vertex",
            EmptyProof::Charge { .. } => "charge",
            EmptyProof::RigidSu2 { .. } => "rigid-su2",
        }
    }
}

/// Route 1 (module docs) for one tuple: the first leg without a loop vertex.
pub fn no_loop_vertex(
    rules: &RuleSet,
    scheme: &Scheme,
    order: usize,
    ghost: i64,
    tuple: &[String],
) -> Option<EmptyProof> {
    for (k, p) in tuple.iter().enumerate() {
        let mut with = 0usize;
        let mut best = 0usize;
        let mut examples = Vec::new();
        let mut hosts = false;
        for (name, ps) in &rules.rules {
            if !admissible(scheme, name, order, ghost) || !ps.contains(p) {
                continue;
            }
            with += 1;
            for s in (0..ps.len()).filter(|&s| &ps[s] == p) {
                let others = (0..ps.len())
                    .filter(|&o| o != s && rules.propagates[&ps[o]])
                    .count();
                best = best.max(others);
                if others >= 2 {
                    hosts = true;
                }
            }
            if examples.len() < 5 {
                examples.push(format!("{name} [{}]", ps.join(" ")));
            }
        }
        if !hosts {
            return Some(EmptyProof::NoLoopVertex {
                leg: k,
                particle: p.clone(),
                rules_with_particle: with,
                max_other_propagating: best,
                examples,
            });
        }
    }
    None
}

fn ck(x: Option<i128>) -> Result<i128, String> {
    x.ok_or_else(|| "integer overflow in the Smith form (undecided)".to_owned())
}

/// The Smith form of the rows `a` (each of length `n`) by row and column
/// operations: returns the pivots `d_0..d_{r-1}` and the column transform `V`
/// (`n x n`, `V[j][i]`): `x` is in the row lattice iff `(x V)_i = 0 mod d_i`
/// for `i < r` and `(x V)_i = 0` for `i >= r`.
#[allow(clippy::needless_range_loop)] // exact integer row and column operations by index
fn smith(mut a: Vec<Vec<i128>>, n: usize) -> Result<(Vec<i128>, Vec<Vec<i128>>), String> {
    let m = a.len();
    let mut v: Vec<Vec<i128>> = (0..n)
        .map(|j| (0..n).map(|i| i128::from(i == j)).collect())
        .collect();
    let swap_cols = |a: &mut Vec<Vec<i128>>, v: &mut Vec<Vec<i128>>, x: usize, y: usize| {
        for row in a.iter_mut() {
            row.swap(x, y);
        }
        for row in v.iter_mut() {
            row.swap(x, y);
        }
    };
    let mut t = 0;
    while t < m.min(n) {
        let mut best: Option<(usize, usize)> = None;
        for i in t..m {
            for j in t..n {
                if a[i][j] != 0 && best.is_none_or(|(bi, bj)| a[i][j].abs() < a[bi][bj].abs()) {
                    best = Some((i, j));
                }
            }
        }
        let Some((pi, pj)) = best else { break };
        a.swap(t, pi);
        swap_cols(&mut a, &mut v, t, pj);
        loop {
            let p = a[t][t];
            let mut clean = true;
            for i in t + 1..m {
                if a[i][t] != 0 {
                    let q = a[i][t] / p;
                    for j in t..n {
                        a[i][j] = ck(a[i][j].checked_sub(ck(q.checked_mul(a[t][j]))?))?;
                    }
                    if a[i][t] != 0 {
                        clean = false;
                    }
                }
            }
            for j in t + 1..n {
                if a[t][j] != 0 {
                    let q = a[t][j] / p;
                    for row in a.iter_mut() {
                        row[j] = ck(row[j].checked_sub(ck(q.checked_mul(row[t]))?))?;
                    }
                    for row in v.iter_mut() {
                        row[j] = ck(row[j].checked_sub(ck(q.checked_mul(row[t]))?))?;
                    }
                    if a[t][j] != 0 {
                        clean = false;
                    }
                }
            }
            if clean {
                break;
            }
            let mut sm: Option<(bool, usize)> = None;
            let mut val = i128::MAX;
            for i in t + 1..m {
                if a[i][t] != 0 && a[i][t].abs() < val {
                    val = a[i][t].abs();
                    sm = Some((true, i));
                }
            }
            for j in t + 1..n {
                if a[t][j] != 0 && a[t][j].abs() < val {
                    val = a[t][j].abs();
                    sm = Some((false, j));
                }
            }
            match sm {
                Some((true, i)) => a.swap(t, i),
                Some((false, j)) => swap_cols(&mut a, &mut v, t, j),
                None => break,
            }
        }
        t += 1;
    }
    Ok(((0..t).map(|i| a[i][i].abs()).collect(), v))
}

fn reduce(x: i128, d: i128) -> i128 {
    if d == 0 {
        return x;
    }
    let r = x.rem_euclid(d);
    if 2 * r > d { r - d } else { r }
}

/// Route 2 (module docs) for one tuple: a named charge, checked directly.
///
/// # Errors
///
/// An overflow of the exact integers (undecided).
#[allow(clippy::needless_range_loop)] // the charge as a column of the transform, by index
pub fn conserved_charge(
    rules: &RuleSet,
    scheme: &Scheme,
    order: usize,
    ghost: i64,
    tuple: &[String],
) -> Result<Option<EmptyProof>, String> {
    let coords: Vec<String> = rules
        .anti
        .keys()
        .map(|p| rules.coord(p).0)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let at: BTreeMap<&str, usize> = coords
        .iter()
        .enumerate()
        .map(|(i, c)| (c.as_str(), i))
        .collect();
    let n = coords.len();
    let vector = |ps: &[String]| -> Vec<i128> {
        let mut x = vec![0i128; n];
        for p in ps {
            let (c, s) = rules.coord(p);
            x[at[c.as_str()]] += s;
        }
        x
    };
    let admitted: Vec<(&String, &Vec<String>)> = rules
        .rules
        .iter()
        .filter(|(r, _)| admissible(scheme, r, order, ghost))
        .collect();
    let mut rows: BTreeSet<Vec<i128>> = admitted.iter().map(|(_, ps)| vector(ps)).collect();
    for (p, a) in &rules.anti {
        if p == a {
            let mut x = vec![0i128; n];
            x[at[p.as_str()]] = 2;
            rows.insert(x);
        }
    }
    rows.remove(&vec![0i128; n]);
    let (d, v) = smith(rows.into_iter().collect(), n)?;
    let t = vector(tuple);
    for i in 0..n {
        let modulus = d.get(i).copied().unwrap_or(0);
        if modulus == 1 {
            continue;
        }
        let q: Vec<i128> = (0..n).map(|j| reduce(v[j][i], modulus)).collect();
        let charge = |x: &[i128]| -> Result<i128, String> {
            let mut s: i128 = 0;
            for j in 0..n {
                s = ck(s.checked_add(ck(x[j].checked_mul(q[j]))?))?;
            }
            Ok(reduce(s, modulus))
        };
        let tc = charge(&t)?;
        if tc == 0 {
            continue;
        }
        // the proof: the charge checked directly on every admissible rule and relation
        for (r, ps) in &admitted {
            if charge(&vector(ps))? != 0 {
                return Err(format!(
                    "internal: the charge from the Smith form is not conserved by rule {r}"
                ));
            }
        }
        for (p, a) in &rules.anti {
            if p == a && reduce(2 * q[at[p.as_str()]], modulus) != 0 {
                return Err(format!(
                    "internal: the charge from the Smith form is not a charge of the self-conjugate {p}"
                ));
            }
        }
        return Ok(Some(EmptyProof::Charge {
            modulus,
            charges: coords
                .iter()
                .zip(&q)
                .filter(|(_, x)| **x != 0)
                .map(|(c, x)| (c.clone(), *x))
                .collect(),
            tuple_charge: tc,
            rules_checked: admitted.len(),
        }));
    }
    Ok(None)
}

/// The proof that the tuple `tuple` of `class` has no graph at order `order`
/// and ghost number `ghost`: route 1, else route 2 (module docs).
///
/// # Errors
///
/// Neither route proves it (UNDECIDED, with the reason).
pub fn prove_empty(
    rules: &RuleSet,
    scheme: &Scheme,
    order: usize,
    ghost: i64,
    class: &[String],
    tuple: &[String],
    premise: Result<&Su2Premise, &str>,
) -> Result<EmptyProof, String> {
    if class.len() != tuple.len() {
        return Err(format!(
            "class {class:?} and tuple {tuple:?} differ in length"
        ));
    }
    if let Some(p) = no_loop_vertex(rules, scheme, order, ghost, tuple) {
        return Ok(p);
    }
    if let Some(p) = conserved_charge(rules, scheme, order, ghost, tuple)? {
        return Ok(p);
    }
    if class.len() == 1 {
        return Err(
            "no generated graph and no proof: one-point class, generator limit (undecided)"
                .to_owned(),
        );
    }
    let _ = rules;
    match premise {
        Err(why) => Err(format!(
            "undecided: every leg has an admissible loop vertex and no conserved charge forbids the tuple; rigid SU(2) not tried: {why}"
        )),
        Ok(pr) => {
            let reps: Vec<Option<crate::rigid_su2::Su2Rep>> = tuple
                .iter()
                .map(|p| pr.table.particle(p).map(|x| x.rep))
                .collect::<Result<_, _>>()
                .map_err(|e| format!("rigid SU(2): {e}"))?;
            if crate::rigid_su2::tuple_has_invariant_component(&pr.table, tuple)
                .map_err(|e| format!("rigid SU(2): {e}"))?
            {
                return Err(
                    "undecided: every leg has an admissible loop vertex, no conserved charge forbids the tuple, and an invariant tensor of rigid SU(2) has a component on it"
                        .to_owned(),
                );
            }
            let invariants = crate::rigid_su2::invariant_space(&reps)
                .map_err(|e| format!("rigid SU(2): {e}"))?
                .dimension();
            Ok(EmptyProof::RigidSu2 {
                representations: reps
                    .iter()
                    .map(|r| r.map_or("-".to_owned(), |r| format!("{r:?}")))
                    .collect(),
                invariants,
                premise: pr.record.clone(),
            })
        }
    }
}
