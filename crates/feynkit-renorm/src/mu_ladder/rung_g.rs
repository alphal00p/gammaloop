//! Rung G: each multiplet graph against its component graphs, per component tuple.
//!
//! For a class `C` at order `L`, a component tuple `t` of `C` and a key `K` (a multiplet graph up to the colouring of
//! its lines: [`crate::group_graphs::multiplet_key_by`] with every vertex labelled by its MULTIPLET rule, a component
//! rule through the writer's pairing):
//!
//! ```text
//! sum_{G in K} N_col(G, t) w(G)  =  sum_{G_c in K, generated for t} w(G_c)        (orbit-stabiliser)
//! ```
//!
//! * `w` is the generator's OVERALL factor of the DOT, `AutG(n)^-1 * GrassmannSign(s)` = `s/n` (any other form is
//!   refused by name);
//! * `N_col(G, t)` is the number of assignments of components to the internal lines of `G` (externals fixed by `t`)
//!   such that at every vertex the coloured particles are, as a multiset, the particles of a component rule paired
//!   with the vertex's multiplet rule, counted with the number of such rules (the vertex table);
//! * the component graphs are generated IN MEMORY by the joined generator ([`crate::group_graphs::for_each_graph`],
//!   the run's selection rules) from the component model, one tuple at a time;
//! * the Wick signs are compared per key: every component graph of `K` carries the sign of the multiplet graph(s)
//!   of `K`.
//!
//! A slot of a vertex is the index into its rule's particle list (`source_slot`, `target_slot` of the DOT edge); the
//! rule's particle there is the edge's particle at the target end and its antiparticle at the source end
//! (self-conjugate: the same), checked on every half-edge. A component of a line is the reverse map's
//! `components` of the component particle; it is the same for a particle and its antiparticle (checked).
//!
//! The two planted defects of the rung are run in the same pass: (1) the DOT's `symmetry_factor` (`|Aut|`) used as
//! the weight instead of the overall factor; (2) one multiplet graph dropped (the first graph by id with a colouring),
//! re-compared without it.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;
use std::sync::Arc;

use feynkit_model::Model;
use rayon::prelude::*;
use serde_json::{Value, json};

use super::rational::Q;
use crate::group_graphs::{
    GroupError, GroupRequest, Legs, Scheme, dot, for_each_graph, multiplet_key_by,
};

pub type Res<T> = Result<T, String>;

/// A paired component rule: its sorted particles, its particles in leg order, its Grassmann order, its name.
type PairedRule<'a> = (Vec<String>, &'a Vec<String>, &'a Vec<usize>, &'a String);
/// The value of a vertex at an assignment of its variables: (colourings, signed colourings).
type VertexValue<'a> = dyn Fn(usize, &[u16]) -> (u32, i32) + 'a;
/// One tuple's result: the multiplet counts per graph (index, colourings, signed colourings) and the component side.
type TupleSides = (Vec<(usize, u128, i128)>, CompSide);

fn read(path: &Path) -> Res<String> {
    std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

/// One model: its scheme, FeynKit model, rule particle lists and reverse-map components.
pub struct Side {
    pub sha256: String,
    pub scheme: Scheme,
    pub model: Arc<Model>,
    /// rule -> its particles in slot order
    pub rule_particles: BTreeMap<String, Vec<String>>,
    /// particle -> its reverse map's `components` (JSON text)
    pub components: BTreeMap<String, String>,
    /// rule -> its `grassmann_order` (the slots of its Grassmann legs, in the order its value is written in)
    pub grassmann_order: BTreeMap<String, Vec<usize>>,
}

impl Side {
    pub fn load(path: &Path) -> Res<Self> {
        let text = read(path)?;
        let scheme = Scheme::from_text(&text).map_err(|e| format!("{}: {e}", path.display()))?;
        let model = Model::from_json(&text)
            .map_err(|e| format!("{}: FeynKit does not load it: {e}", path.display()))?;
        scheme
            .check_model(&model)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let v: Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
        let mut rule_particles = BTreeMap::new();
        let mut grassmann_order = BTreeMap::new();
        for r in v["vertex_rules"].as_array().ok_or("no vertex_rules")? {
            let name = r["name"].as_str().ok_or("a rule without name")?.to_owned();
            let ps: Vec<String> = r["particles"]
                .as_array()
                .ok_or_else(|| format!("rule {name}: particles"))?
                .iter()
                .map(|p| p.as_str().map(str::to_owned).ok_or("particle name"))
                .collect::<Result<_, _>>()?;
            let go: Vec<usize> = r["grassmann_order"]
                .as_array()
                .ok_or_else(|| format!("rule {name}: no grassmann_order"))?
                .iter()
                .map(|x| x.as_u64().map(|x| x as usize).ok_or("grassmann_order entry"))
                .collect::<Result<_, _>>()?;
            grassmann_order.insert(name.clone(), go);
            rule_particles.insert(name, ps);
        }
        let mut components = BTreeMap::new();
        let map = v
            .pointer("/extensions/hepkit_renorm/reverse_map/particles")
            .and_then(Value::as_object)
            .ok_or_else(|| format!("{}: no reverse map", path.display()))?;
        for (p, r) in map {
            components.insert(
                p.clone(),
                serde_json::to_string(r.get("components").ok_or_else(|| format!("{p}: no components"))?)
                    .map_err(|e| e.to_string())?,
            );
        }
        Ok(Self {
            sha256: crate::group_graphs::sha256_hex(text.as_bytes()),
            scheme,
            model: Arc::new(model),
            rule_particles,
            components,
            grassmann_order,
        })
    }

    pub fn field(&self, p: &str) -> Res<&str> {
        self.scheme
            .particles
            .get(p)
            .ok_or_else(|| format!("unknown particle {p}"))?
            .field
            .as_deref()
            .ok_or_else(|| format!("particle {p} has no field"))
    }

    fn anti(&self, p: &str) -> Res<&str> {
        Ok(self
            .scheme
            .particles
            .get(p)
            .ok_or_else(|| format!("unknown particle {p}"))?
            .antiname
            .as_str())
    }
}

/// The colouring data: component indices, the vertex tables, the pairing's inverse.
pub struct Ctx {
    pub mult: Side,
    pub comp: Side,
    /// components text -> id
    idx_ids: BTreeMap<String, u16>,
    /// field -> idx ids
    domain: HashMap<String, Vec<u16>>,
    /// multiplet rule -> (per-slot idx ids -> (multiplicity, sum of the Grassmann parities of the matching rules))
    tables: HashMap<String, HashMap<Vec<u16>, (u32, i32)>>,
    /// component rule -> multiplet rule
    pub pair_inv: HashMap<String, String>,
    pub pairing_sha256: String,
    /// statistics of the tables
    pub table_entries: usize,
}

impl Ctx {
    pub fn new(mult: Side, comp: Side, pairing: &Path) -> Res<Self> {
        let ptext = read(pairing)?;
        let pv: Value = serde_json::from_str(&ptext).map_err(|e| e.to_string())?;
        let mut idx_ids = BTreeMap::new();
        let mut comp_of = HashMap::new();
        let mut domain: HashMap<String, Vec<u16>> = HashMap::new();
        for (p, c) in &comp.components {
            let n = idx_ids.len() as u16;
            let id = *idx_ids.entry(c.clone()).or_insert(n);
            let f = comp.field(p)?.to_owned();
            if let Some(prev) = comp_of.insert((f.clone(), id), p.clone()) {
                return Err(format!(
                    "component model: particles {prev} and {p} of field {f} share the components {c}"
                ));
            }
            domain.entry(f).or_default().push(id);
            // a particle and its antiparticle carry the same components
            let a = comp.anti(p)?;
            let ca = comp
                .components
                .get(a)
                .ok_or_else(|| format!("antiparticle {a} of {p} not in the reverse map"))?;
            if ca != c {
                return Err(format!(
                    "{p} has components {c}, its antiparticle {a} has {ca}: refused (a line's component must not depend on its orientation)"
                ));
            }
        }
        for d in domain.values_mut() {
            d.sort_unstable();
        }
        let mut pair_inv = HashMap::new();
        let mut paired: HashMap<String, Vec<String>> = HashMap::new();
        for (m, cs) in pv["pairing"].as_object().ok_or("pairing: not a map of multiplet rules")? {
            let m = m.clone();
            if !mult.rule_particles.contains_key(&m) {
                return Err(format!("pairing: {m} is not a rule of the multiplet model"));
            }
            for c in cs.as_array().ok_or("pairing value")? {
                let c = c.as_str().ok_or("pairing component rule")?.to_owned();
                if !comp.rule_particles.contains_key(&c) {
                    return Err(format!("pairing: {c} is not a rule of the component model"));
                }
                if let Some(prev) = pair_inv.insert(c.clone(), m.clone()) {
                    return Err(format!("pairing: component rule {c} paired with {prev} and {m}"));
                }
                paired.entry(m.clone()).or_default().push(c);
            }
        }
        let mut tables = HashMap::new();
        let mut entries = 0;
        for (m, slots) in &mult.rule_particles {
            // per paired component rule: its sorted particles, its particles in leg order, its Grassmann order
            let mut rules_c: Vec<PairedRule<'_>> = paired
                .get(m)
                .into_iter()
                .flatten()
                .map(|c| {
                    let mut l = comp.rule_particles[c].clone();
                    l.sort();
                    (l, &comp.rule_particles[c], &comp.grassmann_order[c], c)
                })
                .collect();
            rules_c.sort();
            let gm = &mult.grassmann_order[m];
            let fields: Vec<String> = slots
                .iter()
                .map(|q| mult.field(q).map(str::to_owned))
                .collect::<Res<_>>()?;
            let doms: Vec<&Vec<u16>> = fields
                .iter()
                .map(|f| {
                    domain
                        .get(f)
                        .ok_or_else(|| format!("rule {m}: field {f} has no component particle"))
                })
                .collect::<Res<_>>()?;
            let mut table = HashMap::new();
            let mut idx = vec![0usize; slots.len()];
            loop {
                let assign: Vec<u16> = idx.iter().zip(&doms).map(|(i, d)| d[*i]).collect();
                let coloured: Vec<String> = assign
                    .iter()
                    .zip(&fields)
                    .map(|(c, f)| comp_of[&(f.clone(), *c)].clone())
                    .collect();
                let mut ms = coloured.clone();
                ms.sort();
                let (mut k, mut signed) = (0u32, 0i32);
                for (sorted, legs, gc, name) in &rules_c {
                    if *sorted != ms {
                        continue;
                    }
                    k += 1;
                    signed += grassmann_parity(&coloured, gm, legs, gc)
                        .map_err(|e| format!("rule {m} against {name}: {e}"))?;
                }
                if k > 0 {
                    table.insert(assign, (k, signed));
                }
                // odometer
                let mut j = 0;
                loop {
                    if j == idx.len() {
                        break;
                    }
                    idx[j] += 1;
                    if idx[j] < doms[j].len() {
                        break;
                    }
                    idx[j] = 0;
                    j += 1;
                }
                if j == idx.len() {
                    break;
                }
            }
            entries += table.len();
            tables.insert(m.clone(), table);
        }
        Ok(Self {
            mult,
            comp,
            idx_ids,
            domain,
            tables,
            pair_inv,
            pairing_sha256: crate::group_graphs::sha256_hex(ptext.as_bytes()),
            table_entries: entries,
        })
    }

    fn idx_of(&self, comp_particle: &str) -> Res<u16> {
        let c = self
            .comp
            .components
            .get(comp_particle)
            .ok_or_else(|| format!("{comp_particle} not in the component reverse map"))?;
        Ok(self.idx_ids[c])
    }
}

/// The sign of the permutation that takes the multiplet rule's Grassmann legs (its slots `gm`, in the order its value
/// is written in; slot `s` coloured `coloured[s]`) to the component rule's (`legs`, its Grassmann positions `gc`):
/// each multiplet slot is matched to the first unused leg of the component rule that carries its coloured particle
/// (legs of one particle matched in order). The DOT's Wick sign of a component graph is relative to its rules' own
/// Grassmann orders, so a component graph's sign is the multiplet graph's times the product of these parities.
pub fn grassmann_parity(coloured: &[String], gm: &[usize], legs: &[String], gc: &[usize]) -> Res<i32> {
    let mut used = vec![false; legs.len()];
    let mut pos = vec![0usize; coloured.len()];
    for (s, p) in coloured.iter().enumerate() {
        let j = (0..legs.len())
            .find(|j| !used[*j] && legs[*j] == *p)
            .ok_or_else(|| format!("no leg {p} left in {legs:?}"))?;
        used[j] = true;
        pos[s] = j;
    }
    if gm.len() != gc.len() {
        return Err(format!("{} Grassmann legs against {}", gm.len(), gc.len()));
    }
    let seq: Vec<usize> = gm
        .iter()
        .map(|s| {
            let p = *pos.get(*s).ok_or_else(|| format!("Grassmann slot {s} outside the rule"))?;
            gc.iter()
                .position(|g| *g == p)
                .ok_or_else(|| format!("slot {s} goes to leg {p}, not a Grassmann leg {gc:?} of the component rule"))
        })
        .collect::<Res<_>>()?;
    let mut inversions = 0usize;
    for i in 0..seq.len() {
        for j in i + 1..seq.len() {
            if seq[i] > seq[j] {
                inversions += 1;
            }
        }
    }
    Ok(if inversions.is_multiple_of(2) { 1 } else { -1 })
}

/// The weight `s/n` of an overall factor `(feynkit_generator_factor::{}::AutG(n))^(-1)*...::GrassmannSign(s)`.
pub fn overall_weight(text: &str) -> Res<(Q, i64, i128)> {
    const A: &str = "(feynkit_generator_factor::{}::AutG(";
    const B: &str = "))^(-1)*feynkit_generator_factor::{}::GrassmannSign(";
    let refuse = || format!("overall factor of an unknown form (refused): {text}");
    let rest = text.strip_prefix(A).ok_or_else(refuse)?;
    let (n, rest) = rest.split_once(B).ok_or_else(refuse)?;
    let s = rest.strip_suffix(')').ok_or_else(refuse)?;
    let n: i128 = n.parse().map_err(|_| refuse())?;
    let s: i64 = s.parse().map_err(|_| refuse())?;
    if n <= 0 || (s != 1 && s != -1) {
        return Err(refuse());
    }
    Ok((Q::new(s as i128, n)?, s, n))
}

#[derive(Clone, Debug)]
enum SlotRef {
    Var(usize),
    /// a class leg
    Ext(usize),
}

/// A multiplet graph prepared for counting colourings.
#[derive(Clone, Debug)]
pub struct MGraph {
    pub id: String,
    pub loops: usize,
    pub key: String,
    /// the overall factor `s/|Aut|`
    pub weight: Q,
    /// `1/|Aut|`
    pub unsigned_weight: Q,
    pub sign: i64,
    /// the PLANTED weight: sign times the DOT's `symmetry_factor`
    pub planted_weight: Q,
    /// the PLANTED unsigned weight: the DOT's `symmetry_factor`
    pub planted_unsigned: Q,
    vertices: Vec<(String, Vec<SlotRef>)>,
    vars: Vec<Vec<u16>>,
    /// per external slot: (vertex, slot, field of the rule particle there)
    ext_fields: Vec<(usize, String)>,
    pub n_vertices: usize,
}

fn attr<'a>(at: &'a BTreeMap<String, String>, k: &str) -> Res<&'a str> {
    at.get(k)
        .map(String::as_str)
        .ok_or_else(|| format!("no attribute {k}"))
}

impl MGraph {
    /// Reads a multiplet DOT; `position[i]` is the class leg of external index `i` (graphs.json).
    pub fn parse(ctx: &Ctx, id: &str, text: &str, position: &[usize], loops: usize) -> Res<Self> {
        let g = dot::parse(text).map_err(|e| format!("{id}: {e}"))?;
        let side = &ctx.mult;
        let key = multiplet_key_by(&g, &side.scheme, &|rule, _| Ok(rule.to_owned()))
            .map_err(|e| format!("{id}: key: {e}"))?;
        let (weight, sign, aut) = overall_weight(attr(&g.graph, "overall_factor")?)
            .map_err(|e| format!("{id}: {e}"))?;
        let sf: i128 = attr(&g.graph, "symmetry_factor")?
            .parse()
            .map_err(|e| format!("{id}: symmetry_factor: {e}"))?;
        let planted_weight = Q::int(sf).mul_int(sign as i128)?;
        let unsigned_weight = Q::new(1, aut)?;
        let planted_unsigned = Q::int(sf);
        let mut vindex: BTreeMap<&str, usize> = BTreeMap::new();
        let mut vertices: Vec<(String, Vec<Option<SlotRef>>)> = Vec::new();
        for (name, at) in &g.nodes {
            if let Some(rule) = at.get("interaction") {
                let n = side
                    .rule_particles
                    .get(rule)
                    .ok_or_else(|| format!("{id}: rule {rule} not in the multiplet model"))?
                    .len();
                vindex.insert(name.as_str(), vertices.len());
                vertices.push((rule.clone(), vec![None; n]));
            }
        }
        let mut vars: Vec<Vec<u16>> = Vec::new();
        let mut ext_fields = Vec::new();
        // the rule particle at (vertex, slot) must be the edge particle at the target end, its antiparticle at the
        // source end
        let check_end = |v: usize, slot: usize, particle: &str, target: bool| -> Res<String> {
            let rule = &vertices[v].0;
            let q = side.rule_particles[rule]
                .get(slot)
                .ok_or_else(|| format!("{id}: rule {rule} has no slot {slot}"))?;
            let expect = if target { particle } else { side.anti(particle)? };
            if q != expect {
                return Err(format!(
                    "{id}: rule {rule} slot {slot} holds {q}, the edge brings {expect} (refused)"
                ));
            }
            Ok(side.field(q)?.to_owned())
        };
        let mut placements: Vec<(usize, usize, SlotRef)> = Vec::new();
        for (a, b, at) in &g.edges {
            let particle = attr(at, "particle").map_err(|e| format!("{id}: {e}"))?;
            let slot = |k: &str| -> Res<usize> {
                attr(at, k)?.parse().map_err(|e| format!("{id}: {k}: {e}"))
            };
            let external = at.get("external").filter(|s| s.as_str() != "null");
            if let Some(ext) = external {
                let leg: Value = serde_json::from_str(ext).map_err(|e| format!("{id}: {e}"))?;
                let i = leg["index"].as_u64().ok_or_else(|| format!("{id}: external index"))? as usize;
                let k = *position
                    .get(i)
                    .ok_or_else(|| format!("{id}: external index {i} outside the positions"))?;
                let (v, s, target) = match (vindex.get(a.as_str()), vindex.get(b.as_str())) {
                    (Some(v), None) => (*v, slot("source_slot")?, false),
                    (None, Some(v)) => (*v, slot("target_slot")?, true),
                    _ => return Err(format!("{id}: an external edge without one vertex")),
                };
                let f = check_end(v, s, particle, target)?;
                ext_fields.push((k, f));
                placements.push((v, s, SlotRef::Ext(k)));
                continue;
            }
            let (Some(&va), Some(&vb)) = (vindex.get(a.as_str()), vindex.get(b.as_str())) else {
                return Err(format!("{id}: internal edge {a} -> {b} between unknown vertices"));
            };
            let (sa, sb) = (slot("source_slot")?, slot("target_slot")?);
            let fa = check_end(va, sa, particle, false)?;
            let fb = check_end(vb, sb, particle, true)?;
            let da = ctx.domain.get(&fa).ok_or_else(|| format!("{id}: field {fa} has no components"))?;
            let db = ctx.domain.get(&fb).ok_or_else(|| format!("{id}: field {fb} has no components"))?;
            if da != db {
                return Err(format!("{id}: the two ends of a {particle} line have different components"));
            }
            let j = vars.len();
            vars.push(da.clone());
            placements.push((va, sa, SlotRef::Var(j)));
            placements.push((vb, sb, SlotRef::Var(j)));
        }
        for (v, s, r) in placements {
            let cell = &mut vertices[v].1[s];
            if cell.is_some() {
                return Err(format!("{id}: vertex {v} slot {s} bound twice"));
            }
            *cell = Some(r);
        }
        let vertices: Vec<(String, Vec<SlotRef>)> = vertices
            .into_iter()
            .enumerate()
            .map(|(v, (rule, slots))| {
                let slots: Option<Vec<SlotRef>> = slots.into_iter().collect();
                slots
                    .map(|s| (rule.clone(), s))
                    .ok_or_else(|| format!("{id}: vertex {v} ({rule}) has an unbound slot"))
            })
            .collect::<Res<_>>()?;
        let n_vertices = vertices.len();
        Ok(Self {
            id: id.to_owned(),
            loops,
            key,
            weight,
            unsigned_weight,
            sign,
            planted_weight,
            planted_unsigned,
            vertices,
            vars,
            ext_fields,
            n_vertices,
        })
    }

    /// `N_col(G, t)`: the colourings of the internal lines with the class legs fixed by the component tuple `t`,
    /// counted with the vertex tables' multiplicities.
    pub fn colourings(&self, ctx: &Ctx, tuple: &[String]) -> Res<(u128, i128)> {
        // the externals' components; the slot's field must be the tuple particle's field
        let mut fixed: HashMap<usize, u16> = HashMap::new();
        for (k, f) in &self.ext_fields {
            let p = tuple.get(*k).ok_or_else(|| format!("{}: class leg {k} outside the tuple", self.id))?;
            let pf = ctx.comp.field(p)?;
            if pf != f {
                return Err(format!(
                    "{}: class leg {k}: the tuple's {p} has field {pf}, the vertex slot holds field {f} (refused)",
                    self.id
                ));
            }
            fixed.insert(*k, ctx.idx_of(p)?);
        }
        // the vertex at which each variable completes it
        let nv = self.vars.len();
        let mut at_var: Vec<Vec<usize>> = vec![Vec::new(); nv + 1];
        for (v, (_, slots)) in self.vertices.iter().enumerate() {
            let last = slots
                .iter()
                .filter_map(|s| match s {
                    SlotRef::Var(j) => Some(*j + 1),
                    SlotRef::Ext(_) => None,
                })
                .max()
                .unwrap_or(0);
            at_var[last].push(v);
        }
        let mut assign = vec![0u16; nv];
        let value = |v: usize, assign: &[u16]| -> (u32, i32) {
            let (rule, slots) = &self.vertices[v];
            let key: Vec<u16> = slots
                .iter()
                .map(|s| match s {
                    SlotRef::Var(j) => assign[*j],
                    SlotRef::Ext(k) => fixed[k],
                })
                .collect();
            ctx.tables
                .get(rule)
                .and_then(|t| t.get(&key))
                .copied()
                .unwrap_or((0, 0))
        };
        let (mut base, mut base_s): (u128, i128) = (1, 1);
        for v in &at_var[0] {
            let (k, s) = value(*v, &assign);
            base *= k as u128;
            base_s *= s as i128;
        }
        if base == 0 {
            return Ok((0, 0));
        }
        /// (colourings, signed colourings: each the product of the vertices' Grassmann parities)
        fn rec(
            j: usize,
            g: &MGraph,
            at_var: &[Vec<usize>],
            assign: &mut [u16],
            value: &VertexValue<'_>,
        ) -> (u128, i128) {
            if j == g.vars.len() {
                return (1, 1);
            }
            let (mut total, mut total_s) = (0u128, 0i128);
            for c in &g.vars[j] {
                assign[j] = *c;
                let (mut m, mut ms): (u128, i128) = (1, 1);
                for v in &at_var[j + 1] {
                    let (k, s) = value(*v, assign);
                    m *= k as u128;
                    ms *= s as i128;
                    if m == 0 {
                        break;
                    }
                }
                if m != 0 {
                    let (r, rs) = rec(j + 1, g, at_var, assign, value);
                    total += m * r;
                    total_s += ms * rs;
                }
            }
            (total, total_s)
        }
        let (r, rs) = rec(0, self, &at_var, &mut assign, &value);
        Ok((base * r, base_s * rs))
    }
}

/// The component side of one tuple: per key the summed weight (signed: the overall factor; unsigned: `1/|Aut|`),
/// the graphs.
#[derive(Default)]
struct CompSide {
    weight: BTreeMap<String, Q>,
    unsigned: BTreeMap<String, Q>,
    graphs: BTreeMap<String, Vec<String>>,
    count: usize,
}

fn add_to(m: &mut BTreeMap<String, Q>, key: &str, w: &Q) -> Res<()> {
    let e = m.entry(key.to_owned()).or_insert(Q::ZERO);
    *e = e.add(w)?;
    Ok(())
}

fn generate_component(ctx: &Ctx, fields: &[String], tuple: &[String], order: usize) -> Res<CompSide> {
    let request = GroupRequest {
        order,
        legs: Legs::ClassTuple {
            fields: fields.to_vec(),
            particles: tuple.to_vec(),
        },
        empty_reason: Some("rung G: a tuple without a graph is compared as such".into()),
        one_particle_irreducible: true,
    };
    let mut out = CompSide::default();
    let mut err: Option<String> = None;
    let label = |rule: &str, _: &crate::group_graphs::RuleInfo| -> Result<String, GroupError> {
        ctx.pair_inv.get(rule).cloned().ok_or_else(|| {
            GroupError::Dot(format!("component rule {rule} is not paired with a multiplet rule"))
        })
    };
    for_each_graph(&ctx.comp.model, &ctx.comp.scheme, &request, &mut |g| {
        let parsed = dot::parse(&g.dot)?;
        let key = multiplet_key_by(&parsed, &ctx.comp.scheme, &label)?;
        let of = parsed
            .graph
            .get("overall_factor")
            .ok_or_else(|| GroupError::Dot(format!("{}: no overall_factor", g.id)))?;
        let step = overall_weight(of).and_then(|(w, _, n)| {
            add_to(&mut out.weight, &key, &w)?;
            add_to(&mut out.unsigned, &key, &Q::new(1, n)?)
        });
        if let Err(x) = step {
            err = Some(format!("{}: {x}", g.id));
        }
        out.graphs.entry(key).or_default().push(g.id.clone());
        out.count += 1;
        Ok(())
    })
    .map_err(|e| format!("component generation of {tuple:?}: {e}"))?;
    if let Some(e) = err {
        return Err(e);
    }
    Ok(out)
}

/// The multiplet side of one tuple: per graph its colourings and signed colourings (graphs with a colouring only).
fn multiplet_counts(ctx: &Ctx, graphs: &[MGraph], tuple: &[String]) -> Res<Vec<(usize, u128, i128)>> {
    let mut out = Vec::new();
    for (i, g) in graphs.iter().enumerate() {
        let (n, s) = g.colourings(ctx, tuple)?;
        if n > 0 {
            out.push((i, n, s));
        }
    }
    Ok(out)
}

/// Which sum [`lhs`] forms.
#[derive(Clone, Copy)]
enum Sum {
    /// `sum N_col / |Aut|` (the counting identity)
    Unsigned,
    /// `sum N_signed * s / |Aut|` (the signs, with the vertices' Grassmann parities)
    Signed,
    /// PLANTED: `sum N_col * symmetry_factor`
    PlantedUnsigned,
}

/// Per key the multiplet side's sum over the counted graphs, leaving out graph `drop` if given.
fn lhs(
    graphs: &[MGraph],
    counts: &[(usize, u128, i128)],
    drop: Option<usize>,
    sum: Sum,
) -> Res<BTreeMap<String, Q>> {
    let mut out: BTreeMap<String, Q> = BTreeMap::new();
    for (i, n, s) in counts {
        if Some(*i) == drop {
            continue;
        }
        let g = &graphs[*i];
        let term = match sum {
            Sum::Unsigned => g.unsigned_weight.mul_int(*n as i128)?,
            Sum::Signed => g.weight.mul_int(*s)?,
            Sum::PlantedUnsigned => g.planted_unsigned.mul_int(*n as i128)?,
        };
        add_to(&mut out, &g.key, &term)?;
    }
    Ok(out)
}

/// The keys where the two sides differ.
fn differing(l: &BTreeMap<String, Q>, r: &BTreeMap<String, Q>) -> Vec<String> {
    let keys: BTreeSet<&String> = l.keys().chain(r.keys()).collect();
    keys.into_iter()
        .filter(|k| l.get(*k).copied().unwrap_or(Q::ZERO) != r.get(*k).copied().unwrap_or(Q::ZERO))
        .cloned()
        .collect()
}

/// Rung G on one class: the multiplet DOTs of `class_dir` (with its `graphs.json`) against the component graphs of
/// every tuple in `tuples`: per tuple and key the counting identity (unsigned) and the sign identity (signed, with
/// the vertices' Grassmann parities). Returns the class's verdict as JSON (every number computed here).
pub fn run_class(
    ctx: &Ctx,
    class_dir: &Path,
    fields: &[String],
    tuples: &[Vec<String>],
    order: usize,
) -> Res<Value> {
    let t0 = std::time::Instant::now();
    let gj: Value = serde_json::from_str(&read(&class_dir.join("graphs.json"))?).map_err(|e| e.to_string())?;
    let list = gj["graphs"].as_array().ok_or("graphs.json: no graphs")?;
    let mut graphs: Vec<MGraph> = list
        .par_iter()
        .map(|e| {
            let id = e["id"].as_str().ok_or("graph id")?;
            let position: Vec<usize> = e["position"]
                .as_array()
                .ok_or("position")?
                .iter()
                .map(|x| x.as_u64().map(|x| x as usize).ok_or("position entry"))
                .collect::<Result<_, _>>()?;
            let loops = e["loops"].as_u64().ok_or("loops")? as usize;
            let text = read(&class_dir.join(format!("{id}.dot")))?;
            MGraph::parse(ctx, id, &text, &position, loops)
        })
        .collect::<Res<_>>()?;
    graphs.sort_by(|a, b| a.id.cmp(&b.id));
    let keys: BTreeSet<&String> = graphs.iter().map(|g| &g.key).collect();
    let n_keys = keys.len();
    let per: Vec<Res<TupleSides>> = tuples
        .par_iter()
        .map(|t| {
            let counts = multiplet_counts(ctx, &graphs, t)?;
            let comp = generate_component(ctx, fields, t, order)?;
            Ok((counts, comp))
        })
        .collect();
    let per: Vec<TupleSides> = per.into_iter().collect::<Res<_>>()?;
    // the graph dropped by the plant: the first by id with a colouring at some tuple
    let mut coloured = vec![false; graphs.len()];
    for (counts, _) in &per {
        for (i, _, _) in counts {
            coloured[*i] = true;
        }
    }
    let drop = coloured.iter().position(|c| *c);
    let mut tuple_reports = Vec::new();
    let (mut pairs, mut equal, mut unequal, mut signed_unequal) = (0usize, 0usize, 0usize, 0usize);
    let (mut sym_fired, mut drop_fired, mut drop_expected, mut drop_exact) = (0usize, 0usize, 0usize, true);
    let mut comp_total = 0usize;
    let mut failures = Vec::new();
    for (t, (counts, comp)) in tuples.iter().zip(&per) {
        comp_total += comp.count;
        let lu = lhs(&graphs, counts, None, Sum::Unsigned)?;
        let ls = lhs(&graphs, counts, None, Sum::Signed)?;
        let diff_u = differing(&lu, &comp.unsigned);
        let diff_s = differing(&ls, &comp.weight);
        let all: BTreeSet<&String> = lu.keys().chain(comp.unsigned.keys()).collect();
        pairs += all.len();
        unequal += diff_u.len();
        signed_unequal += diff_s.len();
        equal += all.len() - diff_u.len();
        let both: BTreeSet<&String> = diff_u.iter().chain(diff_s.iter()).collect();
        for k in both {
            let mg: Vec<(&str, usize, usize, String, String)> = counts
                .iter()
                .filter(|(i, _, _)| graphs[*i].key == *k)
                .map(|(i, n, s)| {
                    (graphs[*i].id.as_str(), graphs[*i].loops, graphs[*i].n_vertices, n.to_string(), s.to_string())
                })
                .collect();
            let q = |m: &BTreeMap<String, Q>| m.get(k).map(|q| q.to_string()).unwrap_or("0".into());
            failures.push(json!({
                "tuple": t,
                "counting": {"multiplet": q(&lu), "component": q(&comp.unsigned), "equal": !diff_u.contains(k)},
                "signed": {"multiplet": q(&ls), "component": q(&comp.weight), "equal": !diff_s.contains(k)},
                "multiplet_graphs (id, loops, vertices, colourings, signed colourings)": mg,
                "component_graphs": comp.graphs.get(k).map(|v| v.iter().take(5).collect::<Vec<_>>()).unwrap_or_default(),
                "component_graph_count": comp.graphs.get(k).map(Vec::len).unwrap_or(0),
                "key": k,
            }));
        }
        // plants (on the counting identity)
        let lp = lhs(&graphs, counts, None, Sum::PlantedUnsigned)?;
        sym_fired += differing(&lp, &comp.unsigned).len();
        if let Some(d) = drop {
            let ld = lhs(&graphs, counts, Some(d), Sum::Unsigned)?;
            let fired: BTreeSet<String> = differing(&ld, &comp.unsigned).into_iter().collect();
            let expected: BTreeSet<String> = counts
                .iter()
                .filter(|(i, _, _)| *i == d)
                .map(|_| graphs[d].key.clone())
                .collect();
            let base: BTreeSet<String> = diff_u.iter().cloned().collect();
            let new_fired: BTreeSet<String> = fired.difference(&base).cloned().collect();
            drop_fired += new_fired.len();
            drop_expected += expected.len();
            if new_fired != expected {
                drop_exact = false;
            }
        }
        tuple_reports.push(json!({
            "tuple": t,
            "component_graphs": comp.count,
            "component_keys": comp.unsigned.len(),
            "multiplet_graphs_coloured": counts.len(),
            "multiplet_keys_coloured": lu.len(),
            "keys_compared": all.len(),
            "keys_unequal_counting": diff_u.len(),
            "keys_unequal_signed": diff_s.len(),
        }));
    }
    let uncoloured: Vec<&str> = graphs
        .iter()
        .zip(&coloured)
        .filter(|(_, c)| !**c)
        .map(|(g, _)| g.id.as_str())
        .collect();
    let sym_ne1 = graphs.iter().filter(|g| g.planted_unsigned != g.unsigned_weight).count();
    Ok(json!({
        "class": fields.join(" "),
        "order": order,
        "multiplet_graphs": graphs.len(),
        "multiplet_keys": n_keys,
        "tuples": tuples.len(),
        "component_graphs": comp_total,
        "pairs_compared": pairs,
        "pairs_equal": equal,
        "pairs_unequal": unequal,
        "pairs_unequal_signed": signed_unequal,
        "verdict": if unequal == 0 && signed_unequal == 0 { "pass" } else { "fail" },
        "keys_shared_by_several_graphs": graphs.len() - n_keys,
        "multiplet_graphs_without_colouring": uncoloured,
        "failures": failures,
        "plants": {
            "symmetry_factor_as_weight": {"graphs_with_weight_changed": sym_ne1, "pairs_fired": sym_fired},
            "graph_dropped": {"graph": drop.map(|d| graphs[d].id.clone()), "pairs_expected": drop_expected,
                "pairs_fired": drop_fired, "fired_exactly_where_expected": drop_exact},
        },
        "per_tuple": tuple_reports,
        "seconds": t0.elapsed().as_secs_f64(),
    }))
}

/// The rung-G key of a component DOT (its rules labelled by the multiplet rules they are paired with).
pub fn component_key(ctx: &Ctx, dot_text: &str) -> Res<String> {
    let parsed = dot::parse(dot_text).map_err(|e| e.to_string())?;
    let label = |rule: &str, _: &crate::group_graphs::RuleInfo| -> Result<String, GroupError> {
        ctx.pair_inv.get(rule).cloned().ok_or_else(|| {
            GroupError::Dot(format!("component rule {rule} is not paired with a multiplet rule"))
        })
    };
    multiplet_key_by(&parsed, &ctx.comp.scheme, &label).map_err(|e| e.to_string())
}

/// The rung-G key of a multiplet DOT.
pub fn multiplet_dot_key(ctx: &Ctx, dot_text: &str) -> Res<String> {
    let parsed = dot::parse(dot_text).map_err(|e| e.to_string())?;
    multiplet_key_by(&parsed, &ctx.mult.scheme, &|rule, _| Ok(rule.to_owned())).map_err(|e| e.to_string())
}
