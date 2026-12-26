//! The brute-force contraction of a graph and decoration.
//!
//! Every edge carries ONE component (SU(2) component x colour component of its particle's field), the same at both
//! ends (the antiparticle end reads it as the conjugate component of the same index); the value at an external tuple
//! is the sum, over every assignment of the internal edges, of the product of the vertex tensors `G_t` of the
//! decoration's rows. The sum is enumerated depth first over the vertices with each vertex's non-zero entries indexed
//! by the components already fixed, so only non-zero products are visited; every product is one assignment of all
//! edges (internal and external), and the external tensor is filled in one pass. No invariant tensor and no
//! projection anywhere. Fail closed: each leg of each vertex bound exactly once, an edge's particle equal to the rule
//! leg's particle (target end) or its antiparticle (source end of a directed edge), an unknown rule refused by name,
//! an overflow refused.

use std::collections::{BTreeMap, HashMap};

use super::dot::DotGraph;
use super::invariance::{LegSpace, decode, strides};
use super::num::{K, Zs, gcd};
use super::vertex::{ModelData, VertexTensors};
use super::{Result, SecondError};

fn refuse(graph: &str, why: impl Into<String>) -> SecondError {
    SecondError::Refused(format!("graph {graph}: {}", why.into()))
}

/// A vertex of a bound graph.
#[derive(Clone, Debug)]
pub struct BoundVertex {
    pub id: i64,
    pub rule: String,
    /// Per leg, the edge variable it reads.
    pub legs: Vec<usize>,
}

/// A graph with every leg bound (the checks of the module documentation passed).
#[derive(Clone, Debug)]
pub struct BoundGraph {
    pub name: String,
    pub vertices: Vec<BoundVertex>,
    /// Per edge variable: its component space (the edge particle's).
    pub edge_spaces: Vec<LegSpace>,
    /// Per class leg (external index order): the edge variable, the incoming particle, the leg's space (the vertex
    /// leg's: the edge particle's space or its conjugate).
    pub externals: Vec<(usize, String, LegSpace)>,
    /// Edge variable -> DOT edge id.
    pub edge_ids: Vec<i64>,
}

/// Binds a DOT graph against the multiplet model and its vertex tensors.
///
/// # Errors
///
/// Every refusal of the module documentation, by name.
pub fn bind(
    dot: &DotGraph,
    mm: &ModelData,
    tensors: &BTreeMap<String, VertexTensors>,
) -> Result<BoundGraph> {
    let g = dot.name.as_str();
    let node_of: HashMap<&str, usize> = dot
        .vertices
        .iter()
        .enumerate()
        .map(|(i, v)| (v.node.as_str(), i))
        .collect();
    let mut legs: Vec<Vec<Option<usize>>> = Vec::new();
    for v in &dot.vertices {
        let t = tensors.get(&v.rule).ok_or_else(|| {
            refuse(
                g,
                format!("vertex {} has the unknown rule {:?}", v.id, v.rule),
            )
        })?;
        legs.push(vec![None; t.particles.len()]);
    }
    let mut edge_spaces = Vec::new();
    let mut edge_ids = Vec::new();
    let mut externals: BTreeMap<usize, (usize, String, LegSpace)> = BTreeMap::new();
    for (e_var, e) in dot.edges.iter().enumerate() {
        let p = mm.particle(&e.particle).map_err(|_| {
            refuse(
                g,
                format!("edge {}: unknown particle {:?}", e.id, e.particle),
            )
        })?;
        if !e.directed && p.antiname != p.name {
            return Err(refuse(
                g,
                format!(
                    "edge {}: undirected but its particle {} is not self-conjugate",
                    e.id, p.name
                ),
            ));
        }
        edge_spaces.push(p.space);
        edge_ids.push(e.id);
        let anti = p.antiname.clone();
        // (node, slot, the particle the rule's leg must be)
        let ends = [
            (
                &e.source,
                e.source_slot,
                if e.directed {
                    anti.clone()
                } else {
                    p.name.clone()
                },
            ),
            (&e.target, e.target_slot, p.name.clone()),
        ];
        let mut vertex_ends = 0;
        for (node, slot, want) in ends {
            let Some(&vi) = node_of.get(node.as_str()) else {
                continue;
            };
            vertex_ends += 1;
            let v = &dot.vertices[vi];
            let t = &tensors[&v.rule];
            let leg_particle = t.particles.get(slot).ok_or_else(|| {
                refuse(
                    g,
                    format!(
                        "edge {}: slot {slot} at vertex {} (rule {} has {} legs)",
                        e.id,
                        v.id,
                        v.rule,
                        t.particles.len()
                    ),
                )
            })?;
            if *leg_particle != want {
                return Err(refuse(
                    g,
                    format!(
                        "edge {} (particle {}): slot {slot} of vertex {} (rule {}) is a leg of {leg_particle}, the edge \
                         needs {want} there",
                        e.id, e.particle, v.id, v.rule
                    ),
                ));
            }
            if legs[vi][slot].is_some() {
                return Err(refuse(
                    g,
                    format!("vertex {} (rule {}): leg {slot} bound twice", v.id, v.rule),
                ));
            }
            legs[vi][slot] = Some(e_var);
            if let Some((idx, _)) = &e.external {
                let space = if want == p.name {
                    p.space
                } else {
                    p.space.conjugate()
                };
                if externals
                    .insert(*idx, (e_var, want.clone(), space))
                    .is_some()
                {
                    return Err(refuse(g, format!("external index {idx} twice")));
                }
            }
        }
        match (e.external.is_some(), vertex_ends) {
            (false, 2) | (true, 1) => {}
            _ => {
                return Err(refuse(
                    g,
                    format!(
                        "edge {} has {vertex_ends} vertex ends (external: {})",
                        e.id,
                        e.external.is_some()
                    ),
                ));
            }
        }
    }
    let n_ext = externals.len();
    if externals.keys().copied().ne(0..n_ext) {
        return Err(refuse(
            g,
            format!(
                "external indices {:?} are not 0..{n_ext}",
                externals.keys().collect::<Vec<_>>()
            ),
        ));
    }
    let mut vertices = Vec::new();
    for (vi, v) in dot.vertices.iter().enumerate() {
        let mut bound = Vec::new();
        for (k, l) in legs[vi].iter().enumerate() {
            bound.push(l.ok_or_else(|| {
                refuse(
                    g,
                    format!(
                        "vertex {} (rule {}): leg {k} is not bound by any edge",
                        v.id, v.rule
                    ),
                )
            })?);
        }
        vertices.push(BoundVertex {
            id: v.id,
            rule: v.rule.clone(),
            legs: bound,
        });
    }
    Ok(BoundGraph {
        name: dot.name.clone(),
        vertices,
        edge_spaces,
        externals: externals.into_values().collect(),
        edge_ids,
    })
}

/// A decoration: per DOT vertex id with a labelled rule, the row index (0-based) chosen there.
pub type Decoration = BTreeMap<i64, usize>;

/// Every decoration of a bound graph (the product of the rows of its labelled occurrences; one empty decoration for
/// a label-free graph), each with its label monomial `[(label id, vertex id)]`.
pub fn decorations(
    graph: &BoundGraph,
    tensors: &BTreeMap<String, VertexTensors>,
) -> Vec<(Decoration, Vec<(i64, i64)>)> {
    let mut out: Vec<(Decoration, Vec<(i64, i64)>)> = vec![(Decoration::new(), Vec::new())];
    for v in &graph.vertices {
        let t = &tensors[&v.rule];
        if t.labels.len() < 2 && t.labels.iter().all(Option::is_none) {
            continue;
        }
        let mut next = Vec::new();
        for (d, mono) in &out {
            for (row, lab) in t.labels.iter().enumerate() {
                let mut d2 = d.clone();
                d2.insert(v.id, row);
                let mut m2 = mono.clone();
                m2.push((lab.expect("a labelled rule"), v.id));
                m2.sort();
                next.push((d2, m2));
            }
        }
        out = next;
    }
    out
}

/// The contracted tensor of one graph and decoration, over the class legs (external index order).
#[derive(Clone, Debug)]
pub struct Contracted {
    pub legs: Vec<LegSpace>,
    pub dense: Vec<K>,
    /// Complete assignments visited (non-zero products).
    pub assignments: u64,
}

struct SparseVertex {
    /// The edge variables of its legs.
    vars: Vec<usize>,
    /// Legs whose variable is fixed before this vertex (in the depth-first order).
    fixed_legs: Vec<usize>,
    /// Pairs of legs of this vertex on the same edge (a self-loop): their components must agree.
    loops: Vec<(usize, usize)>,
    /// The non-zero entries: per leg components, the numerator (over the vertex's common denominator).
    entries: Vec<(Vec<usize>, Zs)>,
    /// fixed-leg components -> entry indices.
    index: HashMap<Vec<usize>, Vec<usize>>,
    den: i128,
}

fn lcm(a: i128, b: i128) -> Result<i128> {
    (a / gcd(a, b))
        .checked_mul(b)
        .ok_or_else(|| SecondError::Overflow("a common denominator left i128".into()))
}

/// Contracts one graph and decoration.
///
/// # Errors
///
/// An overflow (refused by name), a decoration that does not fit the graph.
pub fn contract(
    graph: &BoundGraph,
    tensors: &BTreeMap<String, VertexTensors>,
    decoration: &Decoration,
) -> Result<Contracted> {
    let g = graph.name.as_str();
    let nv = graph.vertices.len();
    // depth-first order: breadth-first from vertex 0 over shared edges, then any leftover component
    let mut order: Vec<usize> = Vec::new();
    let mut seen = vec![false; nv];
    for start in 0..nv {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut queue = std::collections::VecDeque::from([start]);
        while let Some(v) = queue.pop_front() {
            order.push(v);
            for (w, wv) in graph.vertices.iter().enumerate() {
                if !seen[w] && wv.legs.iter().any(|e| graph.vertices[v].legs.contains(e)) {
                    seen[w] = true;
                    queue.push_back(w);
                }
            }
        }
    }
    let mut assigned = vec![false; graph.edge_spaces.len()];
    let mut sparse: Vec<SparseVertex> = Vec::new();
    for &vi in &order {
        let v = &graph.vertices[vi];
        let t = &tensors[&v.rule];
        let row = match decoration.get(&v.id) {
            Some(r) => *r,
            None if t.labels.len() == 1 => 0,
            None => {
                return Err(refuse(
                    g,
                    format!(
                        "vertex {} (rule {}) has no row in the decoration",
                        v.id, v.rule
                    ),
                ));
            }
        };
        let dense = t
            .dense
            .get(row)
            .ok_or_else(|| refuse(g, format!("vertex {}: row {row} of rule {}", v.id, v.rule)))?;
        let dims: Vec<usize> = t.legs.iter().map(LegSpace::dim).collect();
        // the leg's space must have the dimension of its edge (the same field or its conjugate)
        for (k, e) in v.legs.iter().enumerate() {
            if dims[k] != graph.edge_spaces[*e].dim() {
                return Err(refuse(
                    g,
                    format!("vertex {} leg {k}: dimension against its edge", v.id),
                ));
            }
        }
        let mut den = 1i128;
        for x in dense.iter().filter(|x| !x.is_zero()) {
            den = lcm(den, x.d)?;
        }
        let mut entries = Vec::new();
        for (flat, x) in dense.iter().enumerate() {
            if x.is_zero() {
                continue;
            }
            entries.push((decode(flat, &dims), x.n.scale(den / x.d)?));
        }
        let fixed_legs: Vec<usize> = (0..v.legs.len()).filter(|k| assigned[v.legs[*k]]).collect();
        let mut loops = Vec::new();
        for a in 0..v.legs.len() {
            for b in a + 1..v.legs.len() {
                if v.legs[a] == v.legs[b] {
                    loops.push((a, b));
                }
            }
        }
        let mut index: HashMap<Vec<usize>, Vec<usize>> = HashMap::new();
        for (i, (comps, _)) in entries.iter().enumerate() {
            if loops.iter().any(|(a, b)| comps[*a] != comps[*b]) {
                continue;
            }
            index
                .entry(fixed_legs.iter().map(|k| comps[*k]).collect())
                .or_default()
                .push(i);
        }
        for e in &v.legs {
            assigned[*e] = true;
        }
        sparse.push(SparseVertex {
            vars: v.legs.clone(),
            fixed_legs,
            loops,
            entries,
            index,
            den,
        });
    }
    let ext_dims: Vec<usize> = graph.externals.iter().map(|(_, _, s)| s.dim()).collect();
    let ext_strides = strides(&ext_dims);
    let total: usize = ext_dims.iter().product();
    let mut acc = vec![Zs::ZERO; total];
    let mut values = vec![usize::MAX; graph.edge_spaces.len()];
    let mut assignments = 0u64;
    let ext_vars: Vec<usize> = graph.externals.iter().map(|(e, _, _)| *e).collect();

    fn rec(
        depth: usize,
        prod: Zs,
        sparse: &[SparseVertex],
        values: &mut [usize],
        ext_vars: &[usize],
        ext_strides: &[usize],
        acc: &mut [Zs],
        assignments: &mut u64,
    ) -> Result<()> {
        if depth == sparse.len() {
            let flat: usize = ext_vars
                .iter()
                .zip(ext_strides)
                .map(|(e, s)| values[*e] * s)
                .sum();
            acc[flat] = acc[flat].add(&prod)?;
            *assignments += 1;
            return Ok(());
        }
        let sv = &sparse[depth];
        let key: Vec<usize> = sv.fixed_legs.iter().map(|k| values[sv.vars[*k]]).collect();
        let Some(list) = sv.index.get(&key) else {
            return Ok(());
        };
        for &i in list {
            let (comps, x) = &sv.entries[i];
            // set the free legs' variables
            let mut set = Vec::new();
            for (k, e) in sv.vars.iter().enumerate() {
                if values[*e] == usize::MAX {
                    values[*e] = comps[k];
                    set.push(*e);
                }
            }
            let _ = &sv.loops;
            let p = prod.mul(x)?;
            rec(
                depth + 1,
                p,
                sparse,
                values,
                ext_vars,
                ext_strides,
                acc,
                assignments,
            )?;
            for e in set {
                values[e] = usize::MAX;
            }
        }
        Ok(())
    }

    rec(
        0,
        Zs::int(1),
        &sparse,
        &mut values,
        &ext_vars,
        &ext_strides,
        &mut acc,
        &mut assignments,
    )?;
    let mut den = 1i128;
    for sv in &sparse {
        den = den.checked_mul(sv.den).ok_or_else(|| {
            SecondError::Overflow(format!("graph {g}: the product of the vertex denominators"))
        })?;
    }
    let dense: Vec<K> = acc.iter().map(|z| K::new(*z, den)).collect::<Result<_>>()?;
    Ok(Contracted {
        legs: graph.externals.iter().map(|(_, _, s)| *s).collect(),
        dense,
        assignments,
    })
}

/// [`bind`] with the external legs put in CLASS order by the second contraction's own leg join
/// ([`super::join::leg_join`]; for a multiplet model the class field of a leg is its particle); the join is returned
/// for the comparison with production's.
///
/// # Errors
///
/// Every refusal of [`bind`] and of the join.
pub fn bind_class(
    dot: &DotGraph,
    mm: &ModelData,
    tensors: &BTreeMap<String, VertexTensors>,
    class_fields: &[String],
) -> Result<(BoundGraph, Vec<super::join::LegJoin>)> {
    let mut b = bind(dot, mm, tensors)?;
    let g = dot.name.as_str();
    // a class entry is a particle name (graphs.json tuples) or a class field (class_bases legs): compare FIELDS
    let fields: Vec<String> = class_fields
        .iter()
        .map(|c| mm.particle_of_class_field(c).map(|p| p.field.clone()))
        .collect::<Result<_>>()?;
    let join = super::join::leg_join(
        dot,
        &fields,
        &|rule: &str, slot: usize| {
            tensors
                .get(rule)
                .and_then(|t| t.particles.get(slot))
                .cloned()
                .ok_or_else(|| refuse(g, format!("rule {rule} has no leg {slot}")))
        },
        &|p: &str| mm.particle(p).map(|x| x.antiname.clone()),
        &|p: &str| mm.particle(p).map(|x| x.field.clone()),
    )?;
    let mut ordered = Vec::with_capacity(join.len());
    for j in &join {
        let x = b
            .externals
            .get(j.external_index)
            .cloned()
            .ok_or_else(|| refuse(g, format!("no external index {}", j.external_index)))?;
        if x.1 != j.particle {
            return Err(refuse(
                g,
                format!(
                    "external index {}: the binding has {} where the join has {}",
                    j.external_index, x.1, j.particle
                ),
            ));
        }
        ordered.push(x);
    }
    b.externals = ordered;
    Ok((b, join))
}
